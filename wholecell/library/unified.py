"""Unified structure builder (library preset `unified_v1`, next build; PLANNING_NOTES 2026-12-02 PLAN revision B and
2026-12-03 DECISIONS). One builder for both cells, in the core library (no structure code in the vendored yeast engine):

  monomers       full-length AlphaFold DB model (fragment F1) of every protein, UniProt-annotated cleaved peptides
                 (SIGNAL, TRANSIT, PROPEP) removed first; disorder by the rolling rule (window 11, mean pLDDT < 50, disordered
                 runs < 10 residues kept rigid, core islands < 10 inside disorder made disordered; TRANSMEM residues always
                 core); a protein with D > 50 disordered residues = confident core (explicit residues, adaptive sphere tree)
                 + one coarse blob per disordered segment (volume 1.5 x 110 Da/residue x 1.21 nm3/kDa, centred one radius
                 beyond its anchor residue, pushed away from the core centroid); no core at all = one sphere; others = the
                 whole mature model explicit (adaptive tree). AFDB fragment models (proteins > 2,700 residues): residues the
                 F1 model does not cover are one coarse blob too (flag `uncovered`).
  AF complexes   AFDB homodimers / 2-protein heterodimers (full length): the same cleaved-peptide removal and core + blob
                 rule per chain, no pLDDT trimming.
  PDB assemblies an RCSB assembly file with an explicit chain -> UniProt map (from the assembly stage; SIFTS numbering);
                 the deposited residues are built as they are (observed residues are never cleaved, nothing is
                 grafted from AF models); residues of the mature UniProt sequence (cleaved peptides excluded) that
                 the structure does not show = one coarse blob per contiguous segment (the AF blob rule: volume 1.5x,
                 terminal segments anchored on the adjacent observed residue, internal ones on the midpoint of the
                 two flanking observed residues; preset missing_blobs).
  membranes      cleaved peptides are removed BEFORE orientation. Monomers: the summed TRANSMEM direction -> +z (as v10/v9),
                 sides from UniProt TOPO_DOM (no annotation: signal peptide -> N-terminal block lumenal, else the largest
                 soluble block cytoplasmic, alternating across TM segments: the Jurkat reorient_tm rule, now for both cells),
                 1-2-pass monomers: soluble core blocks >= 30 residues moved out of the slab (|z| >= 2.3 nm; Jurkat
                 reorient_tm, now for both cells). Outer-membrane beta-barrels (integral multi-pass, no TRANSMEM): strands
                 as TM residues, slab scan. Complexes (AF and PDB): slab scan (membrane_orient.orient numerics: >= 60 %
                 of the TM residues in the slab, score >= 0.45; no rescue below that); a membrane complex that cannot be
                 oriented is rejected (status orient_failed, no entry). Blobs of membrane entries are kept
                 out of the slab (|z| >= 2.3 nm + radius, on the side of their anchor / topology).
  sphere trees   adaptive rule for packing in both cells: KMeans trees at 30, 15, 8, 5 residues per sphere, the first whose
                 union volume <= 2.5 x 1.21 nm3/kDa x mass of the explicit residues (else the finest); entries with
                 > 20,000 explicit residues keep one tree at 40 per sphere (volume grid too costly; compact assemblies).
                 The packing tree (st_c, st_r) = core tree + blobs.

Library entries are kept in memory as dicts and written PACKED (PackedLib: one npz of concatenated arrays + offsets and
one TSV of per-entry scalars per library), never one file per protein (file-count quota of the work file system).

Entry arrays: beads (n,3 float32 nm, explicit residues), kind (int8), chain (int16 chain index), resnum (int32 UniProt
numbering), plddt (float32; PDB: -1), st_c / st_r (packing tree), blob_c / blob_r / blob_n / blob_chain / blob_a /
blob_b (coarse segments: centre, radius, residues, chain, first and last UniProt residue), coarse_xyz (AF positions of the
coarse residues in the entry frame, display only), frame_R / frame_t (AF or PDB coordinates (nm) -> entry frame, fitted
on the TM residues of membrane entries, else on all explicit residues). Scalars: see ENTRY_COLS.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import re
import tarfile

import numpy as np

from .builders import BEAD_R, rot_to_z, sphere_tree

# ------------------------------------------------------------------ preset unified_v1 (2026-12-03 DECISIONS)
PRESET = dict(
    window=11, plddt=50.0, lmin=10, imin=10,          # rolling disorder rule (hybrid_disorder_cutoff_2026-12-02)
    d_max=50,                                         # > d_max disordered residues -> core + blobs
    blob_factor=1.5, res_da=110.0, vol_per_kda=1.21,  # blob volume = 1.5 x n x 110 Da x 1.21 nm3/kDa
    tree_pers=(30, 15, 8, 5), max_ratio=2.5,          # adaptive sphere trees
    max_tree_beads=20000, large_per=40,
    slab=2.3, min_block=30,                           # membrane: soluble blocks / blobs out of |z| < 2.3 nm
    nucleoplasm_side=-1,                              # TOPO_DOM 'Nuclear'/'Nucleoplasm' -> -z (the NE is one surface
                                                      # whose normal points to the cytoplasm; Jurkat reorient_tm rule)
    cleave=("SIGNAL", "TRANSIT", "PROPEP"),
    min_core=10,                                      # a core of < 10 residues is no core (one sphere)
    seq_map_min_identity=0.9,                         # AF model sequence != UniProt: features mapped through a pairwise
                                                      # alignment when >= 90 % of the aligned pairs are identical
    missing_blobs=True,                               # PDB chains: residues of the mature UniProt sequence not in the
                                                      # structure -> one 1.5x blob per contiguous segment (AF blob rule)
)

AA_MASS = dict(A=71.0788, R=156.1875, N=114.1038, D=115.0886, C=103.1388, E=129.1155, Q=128.1307, G=57.0519,
               H=137.1411, I=113.1594, L=113.1594, K=128.1741, M=131.1926, F=147.1766, P=97.1167, S=87.0782,
               T=101.1051, W=186.2132, Y=163.1760, V=99.1326, U=150.0388, O=237.3018)
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H",
         "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
         "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M"}
P_SIDE = re.compile(r"lumen|extracellular|vacuol|intermembrane|perinuclear|periplasm|peroxisom|exoplasm", re.I)
C_SIDE = re.compile(r"cytoplasm|matrix", re.I)
NUC_SIDE = re.compile(r"nucle", re.I)


def res_mass(aa):
    return float(sum(AA_MASS.get(a, 110.0) for a in aa))


def rad(vol):
    return (3.0 * vol / (4.0 * np.pi)) ** (1.0 / 3.0)


# ------------------------------------------------------------------ UniProt features (frozen table)
_FT = re.compile(r"\b(SIGNAL|TRANSIT|PROPEP) (\d+)(?:\.\.(\d+))?(?=;|\s|$)")
_RANGE = lambda key: re.compile(key + r" (\d+)\.\.(\d+)(?=;|\s|$)(?:;\s*/note=\"([^\"]*)\")?")   # noqa: E731


def parse_cleaved(*fields):
    """[(kind, start, end)] of SIGNAL / TRANSIT / PROPEP features with known integer ends (uncertain '?' ends skipped)"""
    out = []
    for f in fields:
        if not isinstance(f, str):
            continue
        for m in _FT.finditer(f):
            a = int(m.group(2)); b = int(m.group(3) or m.group(2))
            out.append((m.group(1), a, b))
    return sorted(out, key=lambda x: x[1])


def parse_ranges(s, key):
    if not isinstance(s, str):
        return []
    return [(int(m.group(1)), int(m.group(2)), m.group(3) or "") for m in _RANGE(key).finditer(s)]


def load_features(path, accs=None):
    """frozen UniProt REST table (accession, reviewed, genes, length, mass, ft_signal, ft_transit, ft_propep,
    ft_transmem, ft_topo_dom, ft_intramem, cc_subcellular_location, sequence) -> {acc: dict(length, seq, cleaved, tm,
    topo, barrel)}. barrel = 'Multi-pass membrane protein' without TRANSMEM (outer-membrane beta-barrels)."""
    import pandas as pd
    T = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if accs is not None:
        T = T[T.Entry.isin(set(accs))]
    out = {}
    for r in T.to_dict("records"):
        tm = parse_ranges(r.get("Transmembrane", ""), "TRANSMEM")
        out[r["Entry"]] = dict(
            length=int(r["Length"]) if r.get("Length") else 0, seq=r.get("Sequence", ""),
            gene=r.get("Gene Names (primary)", ""),
            cleaved=parse_cleaved(r.get("Signal peptide", ""), r.get("Transit peptide", ""), r.get("Propeptide", "")),
            tm=tm, topo=parse_ranges(r.get("Topological domain", ""), "TOPO_DOM"),
            barrel=(not tm) and not r.get("Intramembrane", "") and
            "Multi-pass membrane protein" in r.get("Subcellular location [CC]", ""))
    return out


def side_of_note(note, nucleoplasm_side=-1):
    if P_SIDE.search(note):
        return -1
    if C_SIDE.search(note):
        return 1
    if NUC_SIDE.search(note):
        return int(nucleoplasm_side)
    return 0


# ------------------------------------------------------------------ disorder rule
def runs(m):
    """(start, end, value) runs of a boolean array"""
    m = np.asarray(m, bool)
    if not len(m):
        return []
    d = np.flatnonzero(np.diff(m.astype(np.int8))) + 1
    s = np.r_[0, d]; e = np.r_[d, len(m)]
    return [(int(a), int(b), bool(m[a])) for a, b in zip(s, e)]


def disorder_mask(pl, window=11, plddt=50.0, lmin=10, imin=10, force_core=None):
    """rolling-window rule (hybrid_disorder_cutoff_2026-12-02/code/scan.py:mask, unchanged numerics): centred mean
    pLDDT over `window` residues (edge-normalised) < plddt = disordered; core islands < imin inside disorder ->
    disordered; disordered runs < lmin -> core. force_core (TRANSMEM residues) are always core; the run rule is applied
    again after forcing. No core left: everything disordered."""
    p = np.asarray(pl, float)
    if not len(p):
        return np.zeros(0, bool)
    if window > 1:
        k = np.ones(window)
        sm = np.convolve(p, k, "same") / np.convolve(np.ones(len(p)), k, "same")
    else:
        sm = p
    m = sm < plddt
    for a, b, v in runs(m):
        if not v and b - a < imin and (a > 0 and b < len(m)):
            m[a:b] = True
    if force_core is not None and np.any(force_core):
        m &= ~np.asarray(force_core, bool)
    for a, b, v in runs(m):
        if v and b - a < lmin:
            m[a:b] = False
    if not (~m).any():
        m[:] = True
    return m


# ------------------------------------------------------------------ sphere trees
def st_volume(c, r, h=0.5):
    """union volume of spheres on an h-nm grid (lib_refine_st.st_volume numerics), chunked over the grid"""
    c = np.asarray(c, float); r = np.asarray(r, float)
    if not len(r):
        return 0.0
    lo = (c - r[:, None]).min(0); hi = (c + r[:, None]).max(0)
    axes = [np.arange(a, b, h) for a, b in zip(lo, hi)]
    n = 0
    gx = axes[0]
    for i0 in range(0, len(gx), 32):
        g = np.stack(np.meshgrid(gx[i0:i0 + 32], axes[1], axes[2], indexing="ij"), -1).reshape(-1, 3)
        inside = np.zeros(len(g), bool)
        for cc, rr in zip(c, r):
            inside |= ((g - cc) ** 2).sum(1) < rr * rr
        n += int(inside.sum())
    return n * h ** 3


def adaptive_tree(xyz, kda, P=PRESET):
    """(centres, radii, per, ratio): the first per in tree_pers whose tree volume <= max_ratio x vol_per_kda x kDa"""
    xyz = np.asarray(xyz, float)
    if len(xyz) > P["max_tree_beads"]:
        c, r = sphere_tree(xyz, per=P["large_per"])
        return c, r, P["large_per"], float("nan")
    vp = max(kda * P["vol_per_kda"], 1.0)
    best = None
    for per in P["tree_pers"]:
        c, r = sphere_tree(xyz, per=per)
        rat = st_volume(c, r) / vp
        best = (c, r, per, rat)
        if rat <= P["max_ratio"]:
            break
    return best


# ------------------------------------------------------------------ geometry helpers
def kabsch(A, B):
    """R, t with B ~ A @ R.T + t (least squares)"""
    ca, cb = A.mean(0), B.mean(0)
    H = (A - ca).T @ (B - cb)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, cb - ca @ R.T


def pieces(xyz, chain=None, gap=0.45):
    """connected pieces of the explicit chain: consecutive residues (same chain) further apart than gap nm break it"""
    if len(xyz) == 0:
        return 0
    d = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
    brk = d > gap
    if chain is not None:
        brk |= np.diff(np.asarray(chain)) != 0
    return int(1 + brk.sum())


def rg(xyz, w=None):
    xyz = np.asarray(xyz, float)
    if not len(xyz):
        return 0.0
    w = np.ones(len(xyz)) if w is None else np.asarray(w, float)
    c = (xyz * w[:, None]).sum(0) / w.sum()
    return float(np.sqrt((w * ((xyz - c) ** 2).sum(1)).sum() / w.sum()))


def tree_rg(c, r):
    """radius of gyration of a sphere set (each sphere a uniform ball, weight r^3, overlaps ignored)"""
    c = np.asarray(c, float); r = np.asarray(r, float)
    if not len(r):
        return 0.0
    w = r ** 3
    cen = (c * w[:, None]).sum(0) / w.sum()
    return float(np.sqrt((w * (((c - cen) ** 2).sum(1) + 0.6 * r ** 2)).sum() / w.sum()))


# ------------------------------------------------------------------ membrane orientation (membrane_orient numerics)
HALF = 1.6
MIN_TM_BEADS = 10
BARREL_MIN_SCORE = 0.3


def strands(xyz, min_len=5):
    """beta-strand residues from CA geometry: runs of >= min_len with CA(i-1)-CA(i+1) > 0.6 nm (membrane_orient.strands)"""
    d = np.r_[0, np.linalg.norm(xyz[2:] - xyz[:-2], axis=1), 0]
    out = np.zeros(len(xyz), bool)
    i = 0
    while i < len(d):
        j = i
        while j < len(d) and d[j] > 0.60:
            j += 1
        if j - i >= min_len:
            out[i:j] = True
        i = max(j, i + 1)
    return out


def _hemisphere(n):
    i = np.arange(n) + 0.5
    z = i / n
    phi = np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z * z)
    return np.c_[r * np.cos(phi), r * np.sin(phi), z]


def _score(X, tm, dirs, out):
    z = X @ dirs.T
    zc = np.median(z[tm], axis=0)
    inside = np.abs(z - zc) < HALF
    s_tm = inside[tm].mean(0)
    s_out = inside[out].mean(0) if out.any() else np.zeros(len(dirs))
    return s_tm - s_out, s_tm, zc


def orient_slab(xyz, tm, ns, ps, seed=0, out=None, min_score=0.45, min_in=0.6):
    """membrane_orient.orient (unchanged numerics): the normal that puts the most TM residues in a +-1.6 nm slab and the
    fewest others; sign from N-side / P-side residues, else the side with more soluble mass is cytoplasmic. Accepted
    when >= min_in of the TM residues are in the slab and score >= min_score. Returns (oriented xyz, info) or
    (None, info)."""
    info = dict(n_tm=int(tm.sum()))
    if tm.sum() < MIN_TM_BEADS:
        info["fail"] = "too few TM residues in the structure"
        return None, info
    outm = ~tm if out is None else out
    c0 = xyz[tm].mean(0); X = xyz - c0
    best = None
    for chunk in np.array_split(_hemisphere(4000), max(8, len(X) * 4000 // 20_000_000 + 1)):
        sc, stm, zc = _score(X, tm, chunk, outm)
        k = int(np.argmax(sc))
        if best is None or sc[k] > best[0]:
            best = (sc[k], chunk[k], stm[k])
    rng = np.random.default_rng(seed)
    for step in (0.08, 0.03, 0.01):
        cand = best[1] + rng.normal(0, step, (400, 3)); cand /= np.linalg.norm(cand, axis=1, keepdims=True)
        sc, stm, zc = _score(X, tm, cand, outm)
        k = int(np.argmax(sc))
        if sc[k] > best[0]:
            best = (sc[k], cand[k], stm[k])
    n = best[1]
    o = X @ rot_to_z(n).T
    o[:, 2] -= np.median(o[tm, 2])
    o[:, :2] -= o[tm, :2].mean(0)
    if ns.any() or ps.any():
        zn = o[ns, 2].mean() if ns.any() else 0.0
        zp = o[ps, 2].mean() if ps.any() else 0.0
        if zn - zp < 0:
            o[:, 1:] *= -1
        info["sign_from"] = "topology"
    else:
        sol = ~tm
        if (o[sol, 2] > HALF).sum() < (o[sol, 2] < -HALF).sum():
            o[:, 1:] *= -1
        info["sign_from"] = "soluble mass"
    info.update(score=round(float(best[0]), 3), frac_tm_in_slab=round(float(best[2]), 3))
    if best[2] < min_in or best[0] < min_score:
        info["fail"] = "no convincing membrane slab"
        return None, info
    return o, info


def orient_helix_axis(xyz, seg_masks, side, signal, P=PRESET):
    """monomer TM orientation (builders.build_af + legacy jlib_reorient_tm, one rule for both cells): summed TRANSMEM
    direction -> +z, origin at the TM centroid; the cytoplasmic side (+z) from the topology side per residue (`side`:
    +1 cytoplasmic, -1 exoplasmic/lumenal, 0 unannotated); soluble blocks (runs of non-TM residues) without annotation
    get sides by the reorient_tm rule; 1-2-pass proteins: blocks >= min_block residues moved rigidly out of the slab.
    Returns (xyz, info) or (None, info) when no TM segment has >= 5 residues."""
    tm = np.zeros(len(xyz), bool)
    vecs = []
    for m in seg_masks:
        tm |= m
        if m.sum() >= 5:
            p = xyz[m]; vecs.append(p[-1] - p[0])
    if not vecs:
        return None, dict(fail="no TM segment with >= 5 residues")
    vecs = np.array(vecs)
    n = sum(v if v @ vecs[0] >= 0 else -v for v in vecs)
    o = (xyz - xyz[tm].mean(0)) @ rot_to_z(n).T
    sd = np.asarray(side, np.int8)
    if (sd != 0).any():
        # sign from the TM-flanking residues (<= 5 positions from a TM end) when both sides are annotated there (large
        # domains packed beside a helix do not decide it), else from every annotated residue (builders.build_af rule)
        idx = np.arange(len(sd)); near = np.zeros(len(sd), bool)
        for m in seg_masks:
            w = idx[m]
            if len(w):
                near |= ((idx >= w[0] - 5) & (idx < w[0])) | ((idx > w[-1]) & (idx <= w[-1] + 5))
        sf = np.where(near & ~tm, sd, 0)
        use = sf if ((sf > 0).any() and (sf < 0).any()) else sd
        zn = o[use > 0, 2].mean() if (use > 0).any() else 0.0
        zp = o[use < 0, 2].mean() if (use < 0).any() else 0.0
        if zn - zp < 0:
            o[:, 1:] *= -1
    edges = np.flatnonzero(np.diff(np.r_[0, (~tm).astype(int), 0]))
    blocks = [np.arange(a, b) for a, b in zip(edges[::2], edges[1::2])]
    signs = []
    for bl in blocks:
        ann = sd[bl]
        signs.append(int(np.sign(ann.sum())) if (ann != 0).any() else 0)
    sign_from = "topology" if (sd != 0).any() else "inferred"
    if not any(signs) and blocks:
        if signal and not tm[0]:
            signs[0] = -1
        else:
            signs[int(np.argmax([len(b) for b in blocks]))] = 1
    for _ in range(len(blocks)):
        for k in range(len(blocks)):
            if signs[k] == 0:
                nb = [signs[j] for j in (k - 1, k + 1) if 0 <= j < len(blocks) and signs[j] != 0]
                if nb:
                    signs[k] = -nb[0]
    if not (sd != 0).any() and blocks and sum(len(b) * s * o[b, 2].mean() for b, s in zip(blocks, signs)) < 0:
        o[:, 1:] *= -1
    moved = 0
    in0 = int((np.abs(o[~tm, 2]) < 2.0).sum())
    if 1 <= len(seg_masks) <= 2:
        for bl, s in zip(blocks, signs):
            if len(bl) < P["min_block"]:
                continue
            if s == 0:
                s = 1 if o[bl, 2].mean() >= 0 else -1
            lo = (s * o[bl, 2]).min()
            if lo < P["slab"]:
                o[bl, 2] += s * (P["slab"] - lo); moved += len(bl)
    in1 = int((np.abs(o[~tm, 2]) < 2.0).sum())
    return o, dict(method="helix_axis", sign_from=sign_from, n_tm_seg=len(seg_masks), moved=moved,
                   in_slab_soluble_before=in0, in_slab_soluble_after=in1)


# ------------------------------------------------------------------ chains (one chain of a model, prepared)
class Chain:
    """one protein chain: xyz (nm), resnum (UniProt numbering), plddt (-1 = experimental), aa (one letter), acc"""

    def __init__(self, xyz, resnum, plddt, aa, acc, kind=None):
        self.xyz = np.asarray(xyz, float); self.resnum = np.asarray(resnum, int)
        self.plddt = np.asarray(plddt, float); self.aa = np.asarray(list(aa) if isinstance(aa, str) else aa)
        self.acc = acc
        self.kind = np.zeros(len(self.xyz), np.int8) if kind is None else np.asarray(kind, np.int8)


def read_model_text(text, name):
    """gemmi structure from text of a .cif(.gz) / .pdb model"""
    import gemmi
    if name.endswith(".cif") or name.endswith(".cif.gz"):
        return gemmi.make_structure_from_block(gemmi.cif.read_string(text)[0])
    return gemmi.read_pdb_string(text)


def chains_from_af(st, accs):
    """[Chain] of an AlphaFold model (author numbering = UniProt numbering; B-factor = pLDDT); accs per chain in order"""
    out = []
    for ch, acc in zip(st[0], accs):
        x, n, p, a = [], [], [], []
        for res in ch:
            at = res.find_atom("CA", "*")
            if at is None:
                continue
            x.append((at.pos.x / 10, at.pos.y / 10, at.pos.z / 10)); n.append(res.seqid.num); p.append(at.b_iso)
            a.append(THREE.get(res.name, "X"))
        out.append(Chain(x, n, p, a, acc))
    return out


# ------------------------------------------------------------------ sequence mapping (AF model vs UniProt sequence)
_NW = []


def _nw_semiglobal(a, b, match=2, mismatch=-1, gap=-3):
    """global alignment of a (model) to b (UniProt) with free end gaps in b; returns ai (index in b of each residue of
    a, -1 = insertion)"""
    if not _NW:
        _NW.append(_nw_compile())
    A = np.frombuffer(a.encode(), np.uint8); B = np.frombuffer(b.encode(), np.uint8)
    return _NW[0](A, B, match, mismatch, gap)


def _nw_compile():
    import numba

    @numba.njit(cache=False)
    def _run(A, B, match, mismatch, gap):
        n, m = len(A), len(B)
        H = np.zeros((n + 1, m + 1), np.int32)
        T = np.zeros((n + 1, m + 1), np.int8)          # 0 diag, 1 up (gap in b: a residue inserted), 2 left (gap in a)
        for i in range(1, n + 1):
            H[i, 0] = H[i - 1, 0] + gap; T[i, 0] = 1
        for j in range(1, m + 1):
            H[0, j] = 0; T[0, j] = 2                   # free leading gap in a (model starts later in b)
        for i in range(1, n + 1):
            for j in range(1, m + 1):
                s = H[i - 1, j - 1] + (match if A[i - 1] == B[j - 1] else mismatch)
                u = H[i - 1, j] + gap
                l = H[i, j - 1] + (0 if i == n else gap)   # free trailing gap in a
                if s >= u and s >= l:
                    H[i, j] = s; T[i, j] = 0
                elif u >= l:
                    H[i, j] = u; T[i, j] = 1
                else:
                    H[i, j] = l; T[i, j] = 2
        out = -np.ones(n, np.int64)
        i, j = n, m
        while i > 0:
            t = T[i, j] if j > 0 else 1
            if t == 0:
                out[i - 1] = j - 1; i -= 1; j -= 1
            elif t == 1:
                i -= 1
            else:
                j -= 1
        return out
    return _run


def map_to_uniprot(aa, useq, min_identity=0.9):
    """UniProt numbering of a model sequence that differs from the UniProt sequence (isoform / sequence version):
    pairwise alignment (free end gaps in UniProt); residues without a UniProt counterpart take the preceding mapped
    number. Returns (resnum array or None, dict(note, identity, aligned))"""
    ai = _nw_semiglobal(aa, useq)
    al = ai >= 0
    if al.sum() < max(10, 0.5 * len(aa)):
        return None, dict(note=f"seq_map failed: {int(al.sum())}/{len(aa)} aligned", identity=0.0, aligned=int(al.sum()))
    ident = float(np.mean([aa[i] == useq[j] for i, j in zip(np.nonzero(al)[0], ai[al])]))
    note = f"seq_map {int(al.sum())}/{len(aa)} aligned, identity {ident:.3f}, {int((~al).sum())} inserted, {len(useq) - int(al.sum())} UniProt residues unmatched"
    if ident < min_identity:
        return None, dict(note="failed: " + note, identity=ident, aligned=int(al.sum()))
    rn = np.empty(len(aa), np.int64)
    last = int(ai[al][0]) + 1
    for i, j in enumerate(ai):
        if j >= 0:
            last = int(j) + 1
        rn[i] = last
    return rn, dict(note=note, identity=ident, aligned=int(al.sum()))


# ------------------------------------------------------------------ core of one entry
def prepare_chain(ch, feat, P=PRESET, af=True, cleave=True, no_blob=()):
    """cleaved-peptide removal, sequence check, TM / side masks, disorder mask. Returns dict with the kept chain arrays
    and per-residue masks (tm, side, dis), class, counts. Cleaved peptides (P['cleave']) are cut from AF models (the
    precursor sequence); a deposited (PDB) chain keeps every residue it shows, and cleaved ranges are only left out of
    its missing-residue blobs (af=False). no_blob: UniProt residue ranges [(first, last)] whose unobserved residues are
    not built at all (no blob; config library.unified.no_blobs: residues another pre-placed structure represents, e.g. the
    FG segments the yeast FG mesh threads); observed residues in them stay explicit."""
    f = feat or {}
    L = len(ch.resnum)
    seq_ok = True
    seq_map = ""
    useq = f.get("seq", "")
    if useq and L:
        idx = ch.resnum - 1
        ok = (idx >= 0) & (idx < len(useq))
        match = np.array([useq[i] == a for i, a in zip(idx[ok], ch.aa[ok])]) if ok.any() else np.zeros(0, bool)
        seq_ok = bool(ok.all() and (match.mean() if len(match) else 0) >= 0.9)
        if not seq_ok and af:                             # AF model of another sequence version: map by alignment
            rn2, st = map_to_uniprot("".join(ch.aa), useq, P.get("seq_map_min_identity", 0.9))
            seq_map = st["note"]
            if rn2 is not None:
                ch = Chain(ch.xyz, rn2, ch.plddt, ch.aa, ch.acc, ch.kind)
                seq_ok = True
    cut = np.zeros(L, bool)
    cut_kinds = []
    if cleave and af and seq_ok:                          # AF models only: observed PDB residues are never cut
        for k, a, b in f.get("cleaved", []):
            if k in P["cleave"]:
                m = (ch.resnum >= a) & (ch.resnum <= b)
                if m.any():
                    cut |= m; cut_kinds.append(f"{k}:{a}-{b}")
    keep = ~cut
    xyz, rn, pl, aa, kd = ch.xyz[keep], ch.resnum[keep], ch.plddt[keep], ch.aa[keep], ch.kind[keep]
    # experimental chains: residues of the mature UniProt sequence the structure does not show (unobserved, construct
    # boundaries) are added as disordered residues -> one blob per contiguous segment (_blobs, the AF rule). Their
    # coordinates are interpolated along the chain (display / frame only; never explicit beads).
    miss = np.zeros(len(rn), bool)
    n_unbuilt = 0
    if not af and P.get("missing_blobs") and seq_ok and useq and len(rn) and not kd.any():
        want = np.ones(len(useq) + 1, bool); want[0] = False
        for k, a, b in (f.get("cleaved", []) if cleave else []):
            if k in P["cleave"]:
                want[max(a, 1):b + 1] = False
        want[rn] = False
        for a, b in no_blob:
            n_unbuilt += int(want[max(int(a), 1):int(b) + 1].sum())
            want[max(int(a), 1):int(b) + 1] = False
        add = np.flatnonzero(want)
        if len(add):
            o = np.argsort(rn, kind="stable")
            ax = np.stack([np.interp(add, rn[o], xyz[o, d]) for d in range(3)], 1)
            o = np.argsort(np.r_[rn, add], kind="stable")
            xyz, rn = np.vstack([xyz, ax])[o], np.r_[rn, add][o]
            pl, aa = np.r_[pl, -np.ones(len(add))][o], np.r_[aa, [useq[i - 1] for i in add]][o]
            kd, miss = np.r_[kd, np.zeros(len(add), np.int8)][o], np.r_[miss, np.ones(len(add), bool)][o]
    tmseg = []
    tm = np.zeros(len(rn), bool)
    if seq_ok or not useq:
        for a, b, _ in f.get("tm", []):
            m = (rn >= a) & (rn <= b) & ~miss
            if m.sum() >= 5:                              # a TM segment cleaved off (GPI-anchor propeptide) is dropped
                tmseg.append(m); tm |= m
    side = np.zeros(len(rn), np.int8)
    for a, b, note in f.get("topo", []):
        s = side_of_note(note, P["nucleoplasm_side"])
        if s:
            side[(rn >= a) & (rn <= b)] = s
    barrel = bool(f.get("barrel")) and not tmseg
    if af and len(rn):
        dis = disorder_mask(pl, P["window"], P["plddt"], P["lmin"], P["imin"], force_core=tm)
    else:
        dis = np.zeros(len(rn), bool)
    D = int(dis.sum())
    if af and D > P["d_max"] and (dis.all() or (~dis).sum() < P["min_core"]):
        cls = "disordered"
        dis = np.ones(len(rn), bool)
    elif af and D > P["d_max"]:
        cls = "core_blobs"
    elif miss.any():                                      # experimental chain with unobserved residues
        cls = "core_blobs"
        dis = miss
    else:
        cls = "full"
        dis = np.zeros(len(rn), bool)
    nt = kd == 1
    mass_all = res_mass("".join(aa[~nt])) + 330.0 * int(nt.sum())
    mass_core = res_mass("".join(aa[~dis & ~nt])) + 330.0 * int((nt & ~dis).sum())
    unc = 0
    if af and f.get("length") and L:                     # AFDB fragment model: residues after the model's last one
        last = int(ch.resnum.max())
        tail = np.arange(last + 1, int(f["length"]) + 1)
        if len(tail):
            cutm = np.zeros(len(tail), bool)
            for k, a, b in f.get("cleaved", []):
                if k in P["cleave"]:
                    cutm |= (tail >= a) & (tail <= b)
            unc = int((~cutm).sum())
    return dict(xyz=xyz, resnum=rn, plddt=pl, aa=aa, kind=kd, tm=tm, tmseg=tmseg, side=side, dis=dis, cls=cls,
                D=D, n_cut=int(cut.sum()), cut=";".join(cut_kinds), seq_ok=seq_ok, seq_map=seq_map, barrel=barrel,
                signal=any(k == "SIGNAL" for k, _, _ in f.get("cleaved", [])), acc=ch.acc,
                length=int(f.get("length") or 0), mass_core=mass_core, mass_all=mass_all, uncovered=unc,
                model_last=int(ch.resnum.max()) if L else 0, n_missing=int(miss.sum()), n_unbuilt=n_unbuilt)


def _blobs(prep, ci, xyz, cen, P):
    """blobs of the disordered runs of one prepared chain (xyz = its residues in the working frame)"""
    out = []
    m = prep["dis"]; L = len(m)
    if prep["cls"] != "core_blobs":
        return out
    for a, b, v in runs(m):
        if not v:
            continue
        n = b - a
        rb = rad(P["blob_factor"] * n * P["res_da"] / 1e3 * P["vol_per_kda"])
        if b == L:
            anc = xyz[a - 1]; side_hint = prep["side"][a - 1]
        elif a == 0:
            anc = xyz[b]; side_hint = prep["side"][b]
        else:
            anc = 0.5 * (xyz[a - 1] + xyz[b]); side_hint = prep["side"][a - 1] or prep["side"][b]
        sd = prep["side"][a:b]
        if (sd != 0).any():
            side_hint = int(np.sign(sd.sum())) or side_hint
        u = anc - cen; u = u / (np.linalg.norm(u) + 1e-9)
        out.append(dict(c=anc + u * rb, r=rb, n=n, chain=ci, a=int(prep["resnum"][a]), b=int(prep["resnum"][b - 1]),
                        anchor=anc, side=int(side_hint), idx=(a, b)))
    return out


def _uncovered_blob(prep, ci, xyz, cen, P):
    """AFDB fragment model shorter than the UniProt sequence: the uncovered C-terminal residues as one blob"""
    n = prep["uncovered"]
    if n < 1 or not len(prep["resnum"]):
        return None
    last, L = prep["model_last"], prep["length"]
    rb = rad(P["blob_factor"] * n * P["res_da"] / 1e3 * P["vol_per_kda"])
    anc = xyz[-1]
    u = anc - cen; u = u / (np.linalg.norm(u) + 1e-9)
    return dict(c=anc + u * rb, r=rb, n=n, chain=ci, a=last + 1, b=L, anchor=anc, side=int(prep["side"][-1]),
                idx=None, uncovered=True)


def assemble(preps, src, membrane="auto", P=PRESET, orient_kw=None, ident=""):
    """one library entry from prepared chains: orientation (if any chain has TM residues or is a barrel), adaptive
    core tree, blobs. Returns (entry dict, info) or (None, info) when a membrane entry cannot be oriented."""
    info = dict(src=src)
    preps = [p for p in preps if len(p["xyz"])]           # chains left empty by the cleavage (a peptide-only chain)
    if not preps:
        info.update(status="no_residues")
        return None, info
    n_chain = len(preps)
    xyz_all = np.concatenate([p["xyz"] for p in preps]) if preps else np.zeros((0, 3))
    ch_all = np.concatenate([np.full(len(p["xyz"]), i, np.int16) for i, p in enumerate(preps)])
    dis_all = np.concatenate([p["dis"] for p in preps])
    tm_all = np.concatenate([p["tm"] for p in preps])
    core = ~dis_all
    has_tm = tm_all.any() or any(p["barrel"] for p in preps)
    work = xyz_all.copy()
    memb = False
    oinfo = {}
    if has_tm and membrane != "none":
        if n_chain == 1 and not preps[0]["barrel"]:
            p = preps[0]
            segs = [m[core] for m in p["tmseg"]]
            o, oinfo = orient_helix_axis(xyz_all[core], segs, p["side"][core], p["signal"], P)
            if o is not None:
                work[core] = o
                # disordered residues follow the rigid transform of the TM residues (display only)
                R, t = kabsch(xyz_all[core][tm_all[core]], o[tm_all[core]])
                work[~core] = xyz_all[~core] @ R.T + t
                memb = True
        else:
            tmm = tm_all.copy()
            barrel = any(p["barrel"] for p in preps)
            if barrel:
                off = 0
                for p in preps:
                    if p["barrel"]:
                        sel = np.arange(off, off + len(p["xyz"]))
                        sel = sel[core[sel]]
                        tmm[sel[strands(xyz_all[sel])]] = True
                    off += len(p["xyz"])
            side_all = np.concatenate([p["side"] for p in preps])
            ns, ps = (side_all > 0) & core, (side_all < 0) & core
            ms = BARREL_MIN_SCORE if barrel else 0.45
            o, oinfo = orient_slab(xyz_all[core], tmm[core], ns[core], ps[core], min_score=ms, **(orient_kw or {}))
            if o is None and barrel and n_chain == 1:     # annotated integral barrel monomer: best slab even if weak
                o, oinfo = orient_slab(xyz_all[core], tmm[core], ns[core], ps[core], min_score=0.0, min_in=0.0)
                oinfo["low_confidence"] = True
            if o is not None:
                work[core] = o
                R, t = kabsch(xyz_all[core], o)
                work[~core] = xyz_all[~core] @ R.T + t
                memb = True
                oinfo["method"] = "slab_barrel" if barrel else "slab"
        if not memb:
            info.update(status="orient_failed", orient=oinfo)
            return None, info
    else:
        work = work - work[core].mean(0) if core.any() else work - work.mean(0)
    # explicit residues + core tree
    ex = work[core]
    kda_core = sum(p["mass_core"] for p in preps) / 1e3
    blobs = []
    cen = ex.mean(0) if len(ex) else np.zeros(3)
    off = 0
    for i, p in enumerate(preps):
        x = work[off:off + len(p["xyz"])]
        blobs += _blobs(p, i, x, cen, P)
        if p["cls"] == "disordered":                       # no core in this chain: one sphere at its AF centroid
            n = len(p["xyz"])
            r_ = rad(P["blob_factor"] * n * P["res_da"] / 1e3 * P["vol_per_kda"])
            c_ = x.mean(0) if n_chain > 1 and len(ex) else np.zeros(3)
            blobs.append(dict(c=c_, r=r_, n=n, chain=i, a=int(p["resnum"][0]) if n else 0,
                              b=int(p["resnum"][-1]) if n else 0, anchor=c_, side=0, idx=(0, n)))
        ub = _uncovered_blob(p, i, x, cen, P)
        if ub is not None:
            blobs.append(ub)
        off += len(p["xyz"])
    if memb:                                             # blobs out of the slab, on their side
        for b in blobs:
            lim = P["slab"] + b["r"]
            if abs(b["c"][2]) < lim:
                s = b["side"] or (1 if b["anchor"][2] >= 0 else -1)
                b["c"] = np.array([b["c"][0], b["c"][1], s * lim])
    if len(ex):
        tc, tr, per, ratio = adaptive_tree(ex, kda_core, P)
    else:
        tc, tr, per, ratio = np.zeros((0, 3)), np.zeros(0), 0, float("nan")
    bc = np.array([b["c"] for b in blobs]).reshape(-1, 3); br = np.array([b["r"] for b in blobs])
    C = np.concatenate([tc, bc]); R_ = np.concatenate([tr, br])
    if not memb:                                         # soluble shapes centred on the sphere centres
        shift = -C.mean(0) if len(C) else np.zeros(3)
    else:
        shift = np.zeros(3)
    work = work + shift; ex = ex + shift; tc = tc + shift; bc = bc + shift; C = C + shift
    # frame: input coordinates -> entry frame (TM residues of membrane entries, else all explicit residues)
    fit = (tm_all & core) if (memb and (tm_all & core).sum() >= 3) else core
    if fit.sum() >= 3:
        Rf, tf = kabsch(xyz_all[fit], work[fit])
    else:
        Rf, tf = np.eye(3), (work.mean(0) - xyz_all.mean(0)) if len(work) else np.zeros(3)
    n_res = int(sum(len(p["xyz"]) for p in preps))
    n_unc = int(sum(b["n"] for b in blobs if b.get("uncovered")))
    total_kda = (sum(p["mass_all"] for p in preps) + n_unc * P["res_da"]) / 1e3
    vol_tree = st_volume(C, R_) if len(C) and len(ex) <= P["max_tree_beads"] else float("nan")
    cls = "+".join(sorted({p["cls"] for p in preps}))
    e = dict(
        beads=ex.astype(np.float32), kind=np.concatenate([p["kind"] for p in preps])[core].astype(np.int8),
        chain=ch_all[core].astype(np.int16), resnum=np.concatenate([p["resnum"] for p in preps])[core].astype(np.int32),
        plddt=np.concatenate([p["plddt"] for p in preps])[core].astype(np.float32),
        tm=tm_all[core].astype(bool),
        st_c=C.astype(np.float32), st_r=R_.astype(np.float32),
        blob_c=bc.astype(np.float32), blob_r=br.astype(np.float32),
        blob_n=np.array([b["n"] for b in blobs], np.int32), blob_chain=np.array([b["chain"] for b in blobs], np.int16),
        blob_a=np.array([b["a"] for b in blobs], np.int32), blob_b=np.array([b["b"] for b in blobs], np.int32),
        coarse_xyz=work[~core].astype(np.float32), coarse_resnum=np.concatenate([p["resnum"] for p in preps])[~core].astype(np.int32),
        frame_R=Rf.astype(np.float32), frame_t=np.asarray(tf, np.float32))
    meta = dict(id=ident, src=src, cls=cls, n_chain=n_chain, accs=";".join(p["acc"] or "" for p in preps),
                membrane="TM" if memb else "", n_res=n_res + n_unc, n_explicit=int(core.sum()),
                n_coarse=int((~core).sum()) + n_unc, n_uncovered=n_unc, n_blobs=len(blobs),
                n_cut=int(sum(p["n_cut"] for p in preps)), cut="|".join(p["cut"] for p in preps if p["cut"]),
                seq_ok=all(p["seq_ok"] for p in preps), seq_map="|".join(p.get("seq_map", "") for p in preps if p.get("seq_map")),
                D=int(sum(p["D"] for p in preps)),
                n_missing=int(sum(p.get("n_missing", 0) for p in preps)),
                n_unbuilt=int(sum(p.get("n_unbuilt", 0) for p in preps)),
                tree_per=per, n_core_spheres=len(tr), n_spheres=len(R_), mass_kda=round(total_kda, 3),
                core_kda=round(kda_core, 3), tree_ratio_core=round(ratio, 3) if ratio == ratio else float("nan"),
                tree_ratio_total=round(vol_tree / max(total_kda * P["vol_per_kda"], 1.0), 3) if vol_tree == vol_tree else float("nan"),
                rg_beads=round(rg(ex), 3), rg_tree=round(tree_rg(C, R_), 3),
                bounding_r=round(float((np.linalg.norm(C, axis=1) + R_).max()), 3) if len(R_) else 0.0,
                pieces=pieces(ex, ch_all[core]), orient=json.dumps(oinfo, sort_keys=True) if oinfo else "",
                status="ok")
    info.update(status="ok", orient=oinfo)
    return dict(arrays=e, meta=meta), info


# ------------------------------------------------------------------ builders
def build_monomer(acc, model_text, model_name, feat, P=PRESET, ident=None):
    """AFDB monomer (fragment F1) of one accession -> (entry, info)"""
    st = read_model_text(model_text, model_name)
    st.remove_hydrogens()
    ch = chains_from_af(st, [acc])[0]
    prep = prepare_chain(ch, feat, P, af=True)
    return assemble([prep], f"afdb_monomer:{acc}", P=P, ident=ident or acc)


def build_af_complex(model_path, accs, feats, P=PRESET, ident=None, model_id=None):
    """AFDB complex model (homodimer / 2-protein heterodimer), full length; accs per chain in the model's chain order"""
    import gemmi
    st = gemmi.read_structure(model_path)
    st.remove_hydrogens()
    chs = chains_from_af(st, accs)
    if len(chs) != len(accs):
        return None, dict(status="error", fail=f"{len(chs)} chains in the model, {len(accs)} accessions given")
    preps = [prepare_chain(c, feats.get(c.acc), P, af=True) for c in chs]
    mid = model_id or os.path.basename(model_path).split(".")[0]
    return assemble(preps, f"afdb_complex:{mid}", P=P, ident=ident or mid)


# RNA chains of a complex: the complex's own RNA, never rRNA / spacers / tRNA / mRNA (yeast engine assemblies.py rule)
RNA_KEEP = re.compile(r"sno|snR|\bU\d+\b|RPR1|NME1|SCR1|7SL|SRP RNA|TLC1|telomerase|RNase (P|MRP) RNA|guide", re.I)
RNA_SKIP = re.compile(r"rRNA|\bETS\b|\bITS|tRNA|mRNA|messenger|ribosomal", re.I)


def sifts_segments(sifts_df, pdb):
    """{chain: [(res_beg, res_end, acc, sp_beg)]} from a SIFTS pdb_chain_uniprot frame (SEQRES numbering)"""
    s = sifts_df[sifts_df.PDB == str(pdb).lower()]
    seg = {}
    for r in s.itertuples():
        try:
            seg.setdefault(r.CHAIN, []).append((int(r.RES_BEG), int(r.RES_END), r.SP_PRIMARY, int(r.SP_BEG)))
        except (ValueError, TypeError):
            pass
    return seg


def chains_from_pdb(st, seg, chain_map, keep_nucleic=(), match_copies=False):
    """[Chain] of an RCSB assembly: protein chains named in chain_map ({exact chain name of the assembly file: accession};
    symmetry copies such as 'A-2' are built only when listed themselves), residues numbered in UniProt through SIFTS
    (a copy uses the SIFTS segments of its author chain 'A'; residues outside a segment of that accession are dropped);
    nucleic-acid chains listed in keep_nucleic (exact names) kept as kind 1. match_copies: a copy 'A-2' follows 'A'
    (the assembly's chain table, which discovers every chain of the file from the SIFTS author-chain map and then lists
    them by exact name; and the TRANSITION for assembly outputs before rev. 2026-12-03 without PDB chain maps).
    Returns (chains, dropped chain names)."""
    import gemmi
    out, dropped = [], []
    for ch in st[0]:
        base = ch.name.split("-")[0]
        acc = chain_map.get(ch.name) or (chain_map.get(base) if match_copies else None)
        x, n, a, k = [], [], [], []
        if acc:
            segs = [s for s in seg.get(base, []) if s[2] == acc]
            for res in ch:
                info = gemmi.find_tabulated_residue(res.name)
                if info is None or not info.is_amino_acid():
                    continue
                at = res.find_atom("CA", "*")
                if at is None or res.label_seq is None:
                    continue
                p = -1
                for b, e, sp, spb in segs:
                    if b <= res.label_seq <= e:
                        p = spb + res.label_seq - b; break
                if p < 0:
                    continue
                x.append((at.pos.x / 10, at.pos.y / 10, at.pos.z / 10)); n.append(p); a.append(THREE.get(res.name, "X")); k.append(0)
            if x:
                c = Chain(x, n, -np.ones(len(x)), a, acc, k); c.name = ch.name; out.append(c)
            else:
                dropped.append(ch.name)
        elif ch.name in keep_nucleic:
            for res in ch:
                info = gemmi.find_tabulated_residue(res.name)
                if info is None or not info.is_nucleic_acid():
                    continue
                at = res.find_atom("P", "*") or res.find_atom("C4'", "*")
                if at is None:
                    continue
                x.append((at.pos.x / 10, at.pos.y / 10, at.pos.z / 10)); n.append(res.seqid.num); a.append("X"); k.append(1)
            if x:
                c = Chain(x, n, -np.ones(len(x)), a, "", k); c.name = ch.name; out.append(c)
        else:
            dropped.append(ch.name)
    return out, dropped


def build_pdb_assembly(path, pdb, chain_map, feats, sifts_df, P=PRESET, ident=None, keep_nucleic=(), orient="auto",
                       membrane=None, match_copies=False, no_blobs=None):
    """RCSB assembly file + chain -> accession map -> (entry, info). orient: auto (the ordinary rule: slab scan when
    TM residues are observed; failure rejects, status orient_failed) | none | ring_axis (NPC-type rings:
    smallest-variance axis, midplane at the median z). The deposited chains are built as they are (no residues
    grafted from AF models: the assembly uses a membrane PDB entry only when >= 50 % of its TM residues are resolved).
    no_blobs: {accession: [(first, last)]} UniProt ranges whose unobserved residues get no blob (prepare_chain no_blob)."""
    import gemmi
    st = gemmi.read_structure(path)
    st.remove_hydrogens(); st.remove_ligands_and_waters(); st.setup_entities()
    seg = sifts_segments(sifts_df, pdb)
    chs, dropped = chains_from_pdb(st, seg, chain_map, keep_nucleic, match_copies=match_copies)
    if not chs:
        return None, dict(status="no_chains", dropped=dropped)
    nb = no_blobs or {}
    preps = [prepare_chain(c, feats.get(c.acc) if c.acc else None, P, af=False, no_blob=nb.get(c.acc, ())) for c in chs]
    src = f"pdb:{pdb}"
    if orient == "ring_axis":
        X = np.concatenate([p["xyz"] for p in preps]); obs = ~np.concatenate([p["dis"] for p in preps])
        X = X - X[obs].mean(0)                            # axes from the observed residues (not the interpolated ones)
        w, V = np.linalg.eigh(np.cov(X[obs].T)); o = X @ rot_to_z(V[:, 0]).T; o[:, 2] -= np.median(o[obs, 2])
        off = 0
        for p in preps:
            p["xyz"] = o[off:off + len(p["xyz"])]; p["tm"] = np.zeros(len(p["xyz"]), bool); p["tmseg"] = []
            p["barrel"] = False; off += len(p["xyz"])
        e, info = assemble(preps, src, membrane="none", P=P, ident=ident or pdb)
        if e is not None:
            e["meta"]["membrane"] = membrane or "NE"; e["meta"]["orient"] = json.dumps(dict(method="ring_axis"))
        info["dropped"] = dropped
        return e, info
    e, info = assemble(preps, src, membrane="none" if orient == "none" else "auto", P=P, ident=ident or pdb)
    info["dropped"] = dropped
    if e is not None:
        e["meta"]["dropped_chains"] = ",".join(dropped)
    return e, info


# ------------------------------------------------------------------ reference frames / composite templates
# A reference file (npz) holds C-alpha positions of a structure's protein residues keyed by (UniProt accession, copy, residue
# number): ref_acc, ref_copy (k-th chain of that accession in the entry's chain order; 0 when absent), ref_resnum, ref_xyz
# (nm), ref_structure. The entry built from the same structure has the same keys, so the superposition of its residues on
# the reference residues is exact (deviation ~0; FRAME_TOL_NM guards against a reference of another structure).
#   frames (library.unified.frames {species: file}): the entry is moved rigidly into the reference frame (e.g. the
#     nucleosome into the 1KX5 frame of the v10 entry, in which the frozen chromatin's instances are oriented).
#   composites (library.unified.composites {template: {base: species, add: file}}): template = the base species' entry +
#     the beads add_xyz / add_kind of the file (reference frame) carried into the base entry's frame; base beads first, in
#     their order, then the added beads (n0 = beads of the base: the yeast RAC rule); tree = base tree + sphere_tree(added
#     beads, 30 per sphere), the vendored rac_spheres rule.
FRAME_TOL_NM = 0.05


def entry_keys(arrays, accs):
    """{(accession, copy, residue number): bead index} of an entry's explicit protein residues; copy = rank of the chain
    among the entry's chains of the same accession"""
    ch = np.asarray(arrays["chain"], np.int64); rn = np.asarray(arrays["resnum"], np.int64); kd = np.asarray(arrays["kind"])
    accs = list(accs)
    copy = {}
    cnt = {}
    for c, a in enumerate(accs):
        copy[c] = cnt.get(a, 0); cnt[a] = copy[c] + 1
    out = {}
    for i in np.where(kd == 0)[0]:
        a = accs[ch[i]] if ch[i] < len(accs) else ""
        if a:
            out.setdefault((a, copy[int(ch[i])], int(rn[i])), int(i))
    return out


def fit_reference(arrays, accs, z, label="", tol=FRAME_TOL_NM):
    """R, t (entry frame -> reference frame) by Kabsch on the shared keys; raises when < 50 are shared or the rms
    deviation exceeds tol (a reference of another structure) -> (R, t, info)"""
    keys = entry_keys(arrays, accs)
    cp = z["ref_copy"] if "ref_copy" in z.files else np.zeros(len(z["ref_acc"]), np.int64)
    I, J = [], []
    for j, k in enumerate(zip(z["ref_acc"], cp, z["ref_resnum"])):
        i = keys.get((str(k[0]), int(k[1]), int(k[2])))
        if i is not None:
            I.append(i); J.append(j)
    if len(I) < 50:
        raise ValueError(f"reference {label}: {len(I)} residues shared with the entry (< 50)")
    X = np.asarray(arrays["beads"], np.float64)[I]; Y = np.asarray(z["ref_xyz"], np.float64)[J]
    R, t = kabsch(X, Y)
    rms = float(np.sqrt(((X @ R.T + t - Y) ** 2).sum(1).mean()))
    if rms > tol:
        raise ValueError(f"reference {label}: rms deviation {rms:.3f} nm > {tol} nm on {len(I)} residues (another structure?)")
    return R, t, dict(reference=label, ref_structure=str(z["ref_structure"]), shared=len(I), of_reference=int(len(z["ref_acc"])),
                      rms_nm=round(rms, 5))


def move_entry(e, R, t):
    """the entry moved rigidly (x -> x R^T + t): positions, trees, blobs, coarse residues and the source -> entry frame"""
    a = dict(e["arrays"])
    for k in ("beads", "st_c", "blob_c", "coarse_xyz"):
        x = np.asarray(a[k], np.float64).reshape(-1, 3)
        a[k] = (x @ R.T + t).astype(np.float32)
    a["frame_R"] = (R @ np.asarray(a["frame_R"], np.float64)).astype(np.float32)
    a["frame_t"] = (R @ np.asarray(a["frame_t"], np.float64) + t).astype(np.float32)
    m = dict(e["meta"])
    C, Rr = np.asarray(a["st_c"], np.float64), np.asarray(a["st_r"], np.float64)
    m["bounding_r"] = round(float((np.linalg.norm(C, axis=1) + Rr).max()), 3) if len(Rr) else 0.0
    return dict(arrays=a, meta=m)


def framed_entry(e, z, label=""):
    """library.unified.frames: entry e moved into the frame of reference z -> (entry, info); membrane entries refused
    (their frame is the membrane slab)"""
    if e["meta"].get("membrane") == "TM":
        raise ValueError(f"frames: {e['meta']['id']} is a membrane entry (slab frame), not re-framed")
    accs = str(e["meta"].get("accs", "")).split(";")
    R, t, info = fit_reference(e["arrays"], accs, z, label)
    out = move_entry(e, R, t)
    out["meta"]["frame_ref"] = json.dumps(info, sort_keys=True)
    return out, info


def composite_entry(base, z, ident, label=""):
    """library.unified.composites: base entry + the added beads of reference z carried into the base frame -> (entry,
    info)"""
    accs = str(base["meta"].get("accs", "")).split(";")
    R, t, info = fit_reference(base["arrays"], accs, z, label)            # base -> reference
    X = (np.asarray(z["add_xyz"], np.float64) - t) @ R                    # reference -> base (inverse)
    kd = np.asarray(z["add_kind"], np.int8) if "add_kind" in z.files else np.zeros(len(X), np.int8)
    b = base["arrays"]
    nch = int(np.asarray(b["chain"]).max()) + 1 if len(b["chain"]) else 0
    rc, rr = sphere_tree(X, per=30)
    a = dict(b)
    a.update(beads=np.concatenate([np.asarray(b["beads"], np.float32), X.astype(np.float32)]),
             kind=np.concatenate([np.asarray(b["kind"], np.int8), kd]),
             chain=np.concatenate([np.asarray(b["chain"], np.int16), np.full(len(X), nch, np.int16)]),
             resnum=np.concatenate([np.asarray(b["resnum"], np.int32), np.zeros(len(X), np.int32)]),
             plddt=np.concatenate([np.asarray(b["plddt"], np.float32), -np.ones(len(X), np.float32)]),
             tm=np.concatenate([np.asarray(b["tm"], bool), np.zeros(len(X), bool)]),
             st_c=np.concatenate([np.asarray(b["st_c"], np.float32), rc.astype(np.float32)]),
             st_r=np.concatenate([np.asarray(b["st_r"], np.float32), rr.astype(np.float32)]))
    from scipy.spatial import cKDTree
    dmin = cKDTree(np.asarray(b["beads"], np.float64)).query(X)[0] if len(X) and len(b["beads"]) else np.zeros(len(X))
    m = dict(base["meta"])
    C, Rr = np.asarray(a["st_c"], np.float64), np.asarray(a["st_r"], np.float64)
    m.update(id=ident, src=f"composite:{m.get('id')}+{label}", accs=f"{m.get('accs', '')};", n_chain=int(m.get("n_chain", nch)) + 1,
             n_explicit=len(a["beads"]), n_res=int(m.get("n_res", 0)) + len(X), n_spheres=len(Rr),
             mass_kda=round(float(m.get("mass_kda", 0.0)) + len(X) * PRESET["res_da"] / 1e3, 3),
             bounding_r=round(float((np.linalg.norm(C, axis=1) + Rr).max()), 3) if len(Rr) else 0.0)
    info = dict(info, base=base["meta"]["id"], n_base=len(b["beads"]), n_added=len(X), added_spheres=len(rr),
                added_min_dist_nm=round(float(dmin.min()), 3) if len(X) else None,
                added_within_0p5nm=int((dmin < 0.5).sum()))
    m["frame_ref"] = json.dumps(info, sort_keys=True)
    return dict(arrays=a, meta=m), info


def build_placeholder(acc, feat, P=PRESET, ident=None):
    """protein without an AFDB model (selenoproteins, recent UniProt entries): coarse placeholder of the mature length
    (builders.placeholder_beads: a ball of the protein volume; TRANSMEM segments as helices across the slab), explicit
    residues, adaptive tree; src fallback:placeholder:<acc>"""
    from .builders import placeholder_beads
    f = feat or {}
    L = int(f.get("length") or 0)
    if L < 1:
        return None, dict(status="no_model", fail="no UniProt length")
    cut = np.zeros(L + 1, bool)
    for k, a, b in f.get("cleaved", []):
        if k in P["cleave"]:
            cut[max(a, 1):min(b, L) + 1] = True
    shift = np.cumsum(cut)                                # residues removed up to each position
    n = int(L - cut[1:].sum())
    tm = [(int(a - shift[a]), int(b - shift[b]), nt) for a, b, nt in f.get("tm", []) if b <= L and (b - a + 1) - (shift[b] - shift[a - 1]) >= 5]
    topo = [(int(a - shift[min(a, L)]), int(b - shift[min(b, L)]), nt) for a, b, nt in f.get("topo", [])]
    xyz, memb = placeholder_beads(n, tm, topo)
    seq = "".join(ch for i, ch in enumerate(f.get("seq", ""), 1) if i <= L and not cut[i]) or "X" * n
    rn = np.array([i for i in range(1, L + 1) if not cut[i]])
    ch = Chain(xyz, rn, np.full(n, 100.0), seq[:n].ljust(n, "X"), acc)
    feat2 = dict(f, cleaved=[], seq="")                   # already cut; the placeholder numbering is the mature chain
    prep = prepare_chain(ch, feat2, P, af=False, cleave=False)
    prep["xyz"] = xyz; prep["n_cut"] = int(cut[1:].sum())
    prep["cut"] = ";".join(f"{k}:{a}-{b}" for k, a, b in f.get("cleaved", []) if k in P["cleave"])
    prep["tm"] = np.zeros(n, bool); prep["tmseg"] = []; prep["barrel"] = False
    e, info = assemble([prep], f"fallback:placeholder:{acc}", membrane="none", P=P, ident=ident or acc)
    if e is not None:
        e["meta"]["cls"] = "placeholder"
        if memb:
            e["meta"]["membrane"] = "TM"
            e["meta"]["orient"] = json.dumps(dict(method="placeholder_helices"))
            # keep the placeholder's own membrane frame (assemble centred it): undo the centring shift in z
            dz = float(xyz[:, 2].mean() - e["arrays"]["beads"][:, 2].astype(float).mean())
            for k in ("beads", "st_c"):
                e["arrays"][k] = (e["arrays"][k].astype(float) + np.array([0, 0, dz])).astype(np.float32)
    return e, info


# ------------------------------------------------------------------ AFDB tar access
def tar_index(tar_path, cache=None):
    """{accession: (offset, size)} of the F1 cif.gz members (cached as JSON next to `cache` if given)"""
    if cache and os.path.exists(cache):
        return {k: tuple(v) for k, v in json.load(open(cache)).items()}
    idx = {}
    with tarfile.open(tar_path) as tf:
        for m in tf:
            n = os.path.basename(m.name)
            if n.endswith(".cif.gz") and "-F1-" in n:
                idx[n.split("-")[1]] = (m.offset_data, m.size)
    if cache:
        tmp = cache + f".tmp{os.getpid()}"
        json.dump(idx, open(tmp, "w")); os.replace(tmp, cache)
    return idx


def tar_fragment_index(tar_path, cache=None):
    """{accession: [(fragment number, offset, size)]} of the proteins with more than one AFDB fragment model (proteins
    > 2,700 residues: F1..Fn, 1,400-residue windows every 200 residues), cached as JSON"""
    if cache and os.path.exists(cache):
        return {k: [tuple(x) for x in v] for k, v in json.load(open(cache)).items()}
    idx = {}
    with tarfile.open(tar_path) as tf:
        for m in tf:
            n = os.path.basename(m.name)
            mm = re.match(r"AF-(\w+)-F(\d+)-model_v\d+\.cif\.gz$", n)
            if mm:
                idx.setdefault(mm.group(1), []).append((int(mm.group(2)), m.offset_data, m.size))
    idx = {k: sorted(v) for k, v in idx.items() if len(v) > 1}
    if cache:
        tmp = cache + f".tmp{os.getpid()}"
        json.dump(idx, open(tmp, "w")); os.replace(tmp, cache)
    return idx


def _frag_chain(text, acc):
    st = read_model_text(text, "f.cif.gz"); st.remove_hydrogens()
    blk = __import__("gemmi").cif.read_string(text)[0]
    b = blk.find_value("_ma_target_ref_db_details.seq_db_align_begin")
    off = int(b) - 1 if b not in (None, "?", ".") else 0
    c = chains_from_af(st, [acc])[0]
    c.resnum = c.resnum + off
    return c


def stitch_fragments(texts, acc, seam_half=100, min_plddt=70.0):
    """one full-length chain from AFDB fragment models (in fragment order): each next fragment is superposed on the
    chain built so far by its confident CA (pLDDT >= 70 in both; else all) within +-seam_half residues of the overlap
    midpoint, and contributes the residues after that midpoint. Returns (Chain, info)."""
    chs = [_frag_chain(t, acc) for t in texts]
    cur = chs[0]
    rms = []
    for nx in chs[1:]:
        lo, hi = int(nx.resnum.min()), int(cur.resnum.max())
        if hi < lo:
            raise ValueError("fragments do not overlap")
        mid = (lo + hi) // 2
        a = {r: i for i, r in enumerate(cur.resnum)}; b = {r: i for i, r in enumerate(nx.resnum)}
        ov = [r for r in range(max(lo, mid - seam_half), min(hi, mid + seam_half) + 1) if r in a and r in b]
        good = [r for r in ov if cur.plddt[a[r]] >= min_plddt and nx.plddt[b[r]] >= min_plddt]
        use = good if len(good) >= 20 else ov
        R, t = kabsch(nx.xyz[[b[r] for r in use]], cur.xyz[[a[r] for r in use]])
        x = nx.xyz @ R.T + t
        rms.append(float(np.sqrt(((x[[b[r] for r in use]] - cur.xyz[[a[r] for r in use]]) ** 2).sum(1).mean())))
        k1 = cur.resnum <= mid; k2 = nx.resnum > mid
        cur = Chain(np.r_[cur.xyz[k1], x[k2]], np.r_[cur.resnum[k1], nx.resnum[k2]], np.r_[cur.plddt[k1], nx.plddt[k2]],
                    np.r_[cur.aa[k1], nx.aa[k2]], acc)
    return cur, dict(fragments=len(chs), seam_rmsd_nm=[round(v, 3) for v in rms])


def build_monomer_stitched(acc, texts, feat, P=PRESET, ident=None):
    """AFDB fragment models of a long protein stitched into one chain (stitch_fragments), then the monomer rule"""
    ch, sinfo = stitch_fragments(texts, acc)
    prep = prepare_chain(ch, feat, P, af=True)
    e, info = assemble([prep], f"afdb_monomer:{acc}", P=P, ident=ident or acc)
    if e is not None:
        e["meta"]["stitched"] = json.dumps(sinfo)
    info["stitched"] = sinfo
    return e, info


def read_member(tar_path, off, size):
    with open(tar_path, "rb") as fh:
        fh.seek(off)
        return gzip.decompress(fh.read(size)).decode()


def read_f1(tar_path, idx, acc):
    if acc not in idx:
        return None
    off, size = idx[acc]
    with open(tar_path, "rb") as fh:
        fh.seek(off)
        return gzip.decompress(fh.read(size)).decode()


# ------------------------------------------------------------------ packed library
ARRAY_KEYS = ("beads", "kind", "chain", "resnum", "plddt", "tm", "st_c", "st_r", "blob_c", "blob_r", "blob_n",
              "blob_chain", "blob_a", "blob_b", "coarse_xyz", "coarse_resnum", "frame_R", "frame_t")
ENTRY_COLS = ["id", "src", "cls", "n_chain", "accs", "membrane", "n_res", "n_explicit", "n_coarse", "n_uncovered",
              "n_blobs", "n_cut", "cut", "seq_ok", "D", "tree_per", "n_core_spheres", "n_spheres", "mass_kda", "core_kda",
              "tree_ratio_core", "tree_ratio_total", "rg_beads", "rg_tree", "bounding_r", "pieces", "orient", "status",
              "dropped_chains", "stitched", "sig"]


def entry_sig(arrays):
    h = hashlib.md5()
    for k in ARRAY_KEYS:
        a = np.ascontiguousarray(arrays[k])
        h.update(k.encode()); h.update(str(a.dtype).encode()); h.update(str(a.shape).encode()); h.update(a.tobytes())
    return h.hexdigest()


class PackedLib:
    """entries in memory -> <prefix>.npz (per array key: concatenated values + offsets) + <prefix>.tsv.gz (scalars)"""

    def __init__(self):
        self.E = {}

    def add(self, entry):
        m = entry["meta"]
        m["sig"] = entry_sig(entry["arrays"])
        self.E[m["id"]] = entry

    def __contains__(self, i):
        return i in self.E

    def __len__(self):
        return len(self.E)

    def write(self, prefix):
        import pandas as pd
        ids = sorted(self.E)
        out = dict(ids=np.array(ids))
        for k in ARRAY_KEYS:
            vals = [np.asarray(self.E[i]["arrays"][k]) for i in ids]
            lens = [len(v) if v.ndim else 1 for v in vals]
            out[f"{k}__off"] = np.r_[0, np.cumsum(lens)].astype(np.int64)
            out[k] = np.concatenate([v.reshape((-1,) + v.shape[1:]) if v.ndim else v.reshape(1) for v in vals]) if vals else np.zeros(0)
        tmp = f"{prefix}.npz.tmp{os.getpid()}.npz"
        np.savez_compressed(tmp, **out); os.replace(tmp, f"{prefix}.npz")
        M = pd.DataFrame([self.E[i]["meta"] for i in ids])
        for c in ENTRY_COLS:
            if c not in M.columns:
                M[c] = ""
        M = M[ENTRY_COLS + [c for c in M.columns if c not in ENTRY_COLS]]
        M.to_csv(f"{prefix}.tsv.gz", sep="\t", index=False)
        return len(ids)

    def write_pack_trees(self, out_dir, tag="adaptive"):
        """pack_shapes layout (pack_trees_<tag>.npz: ids, sig, off, C, R; pack_meta.npz: ids, BR, src, pdb, memb, nbeads)
        from the entries' own packing trees (core tree + blobs; never re-treed)"""
        os.makedirs(out_dir, exist_ok=True)
        ids = sorted(self.E)
        C = [np.asarray(self.E[i]["arrays"]["st_c"], np.float64) for i in ids]
        R = [np.asarray(self.E[i]["arrays"]["st_r"], np.float64) for i in ids]
        off = np.r_[0, np.cumsum([len(r) for r in R])]
        np.savez(os.path.join(out_dir, f"pack_trees_{tag}.npz"), ids=np.array(ids),
                 sig=np.array([self.E[i]["meta"]["sig"] for i in ids]), off=off, C=np.concatenate(C), R=np.concatenate(R))
        src = [self.E[i]["meta"]["src"] for i in ids]
        np.savez(os.path.join(out_dir, "pack_meta.npz" if tag == "adaptive" else f"pack_meta_{tag}.npz"), ids=np.array(ids),
                 BR=np.array([float((np.linalg.norm(c, axis=1) + r).max()) if len(r) else 0.0 for c, r in zip(C, R)]),
                 src=np.array(src), pdb=np.array([s.split(":", 1)[1] if s.startswith("pdb:") else "" for s in src]),
                 memb=np.array([bool(self.E[i]["meta"]["membrane"]) for i in ids]),
                 nbeads=np.array([len(self.E[i]["arrays"]["beads"]) for i in ids]))


def load_packed(prefix):
    """{id: arrays dict} reader of a PackedLib npz (lazy per id: returns a function)"""
    z = np.load(f"{prefix}.npz", allow_pickle=False)
    ids = [str(i) for i in z["ids"]]
    pos = {i: k for k, i in enumerate(ids)}
    cache = {k: (z[k], z[f"{k}__off"]) for k in ARRAY_KEYS}

    def get(i):
        k = pos[i]
        return {key: v[o[k]:o[k + 1]] for key, (v, o) in cache.items()}
    return ids, get


def materialise(prefix, lib_dir, ids=None):
    """write per-id npz files (library layout beads, kind, st_c, st_r, membrane, src, ...) for stages that need them;
    only for the ids asked (inode quota)"""
    import pandas as pd
    allids, get = load_packed(prefix)
    M = pd.read_csv(f"{prefix}.tsv.gz", sep="\t", keep_default_na=False).set_index("id")
    os.makedirs(lib_dir, exist_ok=True)
    for i in (ids or allids):
        a = get(i)
        d = dict(a, src=np.array(M.loc[i, "src"]))
        if M.loc[i, "membrane"]:
            d["membrane"] = np.array(M.loc[i, "membrane"])
        np.savez_compressed(os.path.join(lib_dir, f"{i}.npz"), **d)
