# new in wholecell (next build, 2026-12-04)
"""Pre-placement geometry derived from the library entries themselves (next build: NPC, 80S ribosome and nucleosome are
PDB-built entries of the unified library, in the frame the library builder gives them; contract rev. 2026-12-03).

Before, the builders read side files computed once for the curated v10 / v9 entries and stored next to them (FG
anchors, mRNA channel, disome pose). A packed library holds no side files, and its frames change whenever the library
builder changes. Rule: whatever can be read off the entry is computed from the entry, in the pre-placed stage, each
quantity by one rule:

  NPC orientation   the library builder puts the ring axis on z (orient `ring_axis`); core.npc_pores puts library +z on
                    the pore normal (cytoplasm side). Check (npc_axis): the beads of the cytoplasmic-filament nups
                    (params.cyto_accs) lie at z > 0, the ring centre on the axis (|mean x, y| < 2 nm).
  FG anchors        (fg_anchors) per chain of an FG nucleoporin (accession -> gene, first FG residue): anchor = the bead of
                    the chain's lowest explicit residue number, residues to thread = that number - first FG residue
                    (chains with < 20 skipped), start direction = towards the ring axis (-x, -y, 0)/|..|. The same rule
                    the vendored yeast fg_mesh.anchors applied to 7N9F, read off the entry's own chains and residue
                    numbers (UniProt numbering) instead of a re-read and superposed PDB file.
  mRNA channel,     cannot be read off the entry: the 80S entries (yeast 4V88, Jurkat 8YOO) have no mRNA, and the disome
  disome pose       pose needs a second structure (6I7O). Minimal frozen input: one small reference file per ribosome
                    species (ribosome_reference): the channel polyline (5'->3') and the UNPUSHED disome pose (trailing
                    ribosome in the leading one's frame) in the coordinates of a reference structure, together with the
                    C-alpha positions of that structure's ribosomal proteins keyed by (UniProt accession, residue
                    number). In the build (ribosome_geometry): the reference residues are superposed on the same residues
                    of the library entry (trimmed Kabsch, the rac / channel_path rule), the channel and the disome pose
                    are carried into the entry frame, and the disome push (trailing ribosome moved along the centre line
                    in 0.25 nm steps until the sphere trees clear: the vendored polysome.disome_pose rule) is recomputed
                    on the entry's own trees. Exact (deviation ~0) when the entry is built from the reference structure;
                    valid for any structure of the same ribosome with UniProt-numbered proteins.
  Pol I frame       (yeast rDNA builder) the same rule with a reference file of the DNA axis / RNA exit of the
                    elongation complex 5M3F in the 4C2M frame (polymerase_frame): the vendored rdna.pol_frame asserted
                    that the library PolI entry IS 4C2M (v9); the v5 PolI is 4C3I.
  nucleosome        no side file in the builders. 2026-12-04: the library stores the nucleosome (with its DNA, machines.tsv
                    keep_nucleic I,J) in the frame of the old entry its consumers were oriented with (library.unified
                    .frames, wholecell/library/unified.py fit_reference): Jurkat 8GUK in the v10 1KX5 frame of the frozen
                    chromatin's 28M instances, yeast 1ID3 in the v9 frame (1ID3 beads - mean). Reference files made once
                    by make_frame_reference (8GUK -> 1KX5 by the histone C-alphas of chains A-H paired by name).
  RAC template      (yeast ribosome_80S_RAC) library.unified.composites: the ribosome_80S entry + the v9 RAC beads in the
                    4V88 frame (make_composite_reference), carried onto the entry by the same 4V88 C-alphas.

Reference files (+ .json provenance), written once (`python -m wholecell.preplaced.libframe ribosome-ref ... |
polymerase-ref ...`; inputs: the v9 yeast caches / vendored pol_frame results, the assembly files, the v5 entries):
  plugins/yeast/preplaced/data/ribosome_80S_reference.npz   4V88 coordinates (yeast 80S entry pdb:4v88)
  plugins/jurkat/preplaced/data/RIBO80S_reference.npz       8YOO coordinates (rRNA superposition 4V88 -> 8YOO)
  plugins/yeast/preplaced/data/PolI_reference.npz           4C3I coordinates (C-alpha superposition 4C2M -> 4C3I)
  plugins/yeast/preplaced/data/PolII_reference.npz          1WCM coordinates
  plugins/jurkat/preplaced/data/NUCLEOSOME_frame_reference.npz  8GUK C-alphas in the v10 1KX5 frame (library frames)
  plugins/yeast/preplaced/data/nucleosome_frame_reference.npz   1ID3 C-alphas in the v9 frame (library frames)
  plugins/yeast/preplaced/data/ribosome_80S_RAC_reference.npz   RAC beads + 4V88 C-alphas (library composites)
A reference only needs re-making when the entry's structure changes to one that shares fewer than 100 residues
(UniProt accession + number) with it; frame changes of the library builder need nothing.
"""
from __future__ import annotations

import json
import os

import numpy as np

from wholecell.library import access

FG_YEAST = {"P14907": ("NSP1", 1), "P48837": ("NUP57", 1), "Q02199": ("NUP49", 1), "P40477": ("NUP159", 388)}
# origin: yeast pipeline/fg_mesh.py FG @ e3b7448 (first FG residue; None there = 1)


# ------------------------------------------------------------------ entries
def entry(ctx, species):
    """(entry, chain accessions) of a species of the build's PACKED library (the pre-placed context's build folder);
    the derived rules need the per-chain UniProt accessions and residue numbers only packed entries carry"""
    pre = access.packed_prefix(ctx.bdir)
    if pre is None:
        raise FileNotFoundError(f"libframe: {ctx.bdir}/library has no packed library (derived pre-placement geometry "
                                f"needs the unified library); species {species}")
    r = access.packed_manifest(ctx.bdir).get(species)
    if r is None:
        raise KeyError(f"libframe: species {species} not in the packed library of {ctx.bdir}")
    return access.load(r), access.chain_accs(r)


def kabsch(P, Q):
    """R, t minimising |P R^T + t - Q|"""
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def trimmed(P, Q, rounds=6):
    """Kabsch with iterative trimming (keep residuals < max(0.3 nm, 75th percentile); yeast rac._trimmed /
    channel_path rule) -> R, t, median residual of the kept pairs (nm), kept fraction"""
    R, t = kabsch(P, Q)
    keep = np.ones(len(P), bool)
    for _ in range(rounds):
        res = np.linalg.norm(P @ R.T + t - Q, axis=1)
        keep = res < max(0.3, np.percentile(res, 75))
        R, t = kabsch(P[keep], Q[keep])
    res = np.linalg.norm(P @ R.T + t - Q, axis=1)
    return R, t, float(np.median(res[keep])), float(keep.mean())


def quat_of(R):
    from scipy.spatial.transform import Rotation
    x, y, z, w = Rotation.from_matrix(R).as_quat()
    return np.array([w, x, y, z])                       # pack3d convention (w, x, y, z)


def mat_of(q):
    from scipy.spatial.transform import Rotation
    return Rotation.from_quat([q[1], q[2], q[3], q[0]]).as_matrix()


def protein_keys(E, accs):
    """{(accession, residue number): bead index} of the entry's protein residues, keys present once only"""
    ch = np.asarray(E["chain"], np.int64); rn = np.asarray(E["resnum"], np.int64); kd = np.asarray(E["kind"])
    acc = np.asarray(accs, dtype=object)[ch] if len(accs) else np.full(len(ch), "", dtype=object)
    seen, dup = {}, set()
    for i in np.where((kd == 0) & (acc != ""))[0]:
        k = (acc[i], int(rn[i]))
        if k in seen:
            dup.add(k)
        else:
            seen[k] = int(i)
    for k in dup:
        del seen[k]
    return seen


# ------------------------------------------------------------------ NPC
def npc_axis(E, accs, cyto_accs):
    """check of the NPC frame: ring centre on z, cytoplasmic-filament nups at z > 0 -> dict (raises if not)"""
    B = np.asarray(E["beads"], np.float64)
    ch = np.asarray(E["chain"], np.int64)
    k = np.isin(ch, np.where(np.isin(np.asarray(accs, dtype=object), list(cyto_accs)))[0])
    out = dict(centre_xy=[round(float(x), 2) for x in B[:, :2].mean(0)], cyto_beads=int(k.sum()),
               cyto_z=round(float(B[k, 2].mean()), 2) if k.any() else None,
               z_range=[round(float(B[:, 2].min()), 1), round(float(B[:, 2].max()), 1)],
               radius_max=round(float(np.hypot(B[:, 0], B[:, 1]).max()), 1))
    if not k.any() or out["cyto_z"] <= 0 or np.hypot(*out["centre_xy"]) > 2.0:
        raise ValueError(f"NPC entry frame: ring axis / cytoplasm side not +z ({out})")
    return out


def fg_anchors(E, accs, fg=None, min_res=20):
    """FG chain starts of the NPC entry (library frame): pos (n, 3), dir (n, 3), residues (n,), gene (n,) (rule: module
    docstring)"""
    fg = FG_YEAST if fg is None else fg
    B = np.asarray(E["beads"], np.float64); ch = np.asarray(E["chain"], np.int64); rn = np.asarray(E["resnum"], np.int64)
    accs = np.asarray(accs, dtype=object)
    P, D, N, G = [], [], [], []
    for a, (gene, first) in fg.items():
        for c in np.where(accs == a)[0]:
            k = np.where(ch == c)[0]
            if not len(k):
                continue
            i0 = k[np.argmin(rn[k])]
            n = int(rn[i0]) - int(first or 1)
            if n < min_res:
                continue
            v = -np.r_[B[i0, :2], 0.0]; v /= max(np.linalg.norm(v), 1e-9)
            P.append(B[i0]); D.append(v); N.append(n); G.append(gene)
    return np.array(P).reshape(-1, 3), np.array(D).reshape(-1, 3), np.array(N, np.int64), np.array(G)


# ------------------------------------------------------------------ ribosome
def fit_reference(E, accs, z, ref_path=""):
    """reference frame -> entry frame: trimmed Kabsch of the reference residues (ref_acc, ref_resnum, ref_xyz) on the
    entry's residues with the same (UniProt accession, residue number) -> R, t, fit dict"""
    keys = protein_keys(E, accs)
    B = np.asarray(E["beads"], np.float64)
    I, J = [], []
    for j, (a, r) in enumerate(zip(z["ref_acc"], z["ref_resnum"])):
        i = keys.get((str(a), int(r)))
        if i is not None:
            I.append(i); J.append(j)
    if len(I) < 100:
        raise ValueError(f"reference {ref_path}: {len(I)} residues shared with the library entry (< 100)")
    R, t, med, kept = trimmed(z["ref_xyz"].astype(np.float64)[J], B[I])
    return R, t, dict(reference=os.path.basename(ref_path), ref_structure=str(z["ref_structure"]), shared_residues=len(I),
                      of_reference=int(len(z["ref_acc"])), median_dev_nm=round(med, 4), kept_fraction=round(kept, 3))


def polymerase_frame(E, accs, ref_path):
    """RNA polymerase I elongation frame of the reference file (DNA axis point c and direction u in the cleft, RNA exit
    point e and direction d; yeast rdna.pol_frame of 5M3F on 4C2M) in the entry frame -> (c, u, e, d, fit dict)"""
    z = np.load(ref_path, allow_pickle=False)
    R, t, fit = fit_reference(E, accs, z, ref_path)
    return z["c_dna"] @ R.T + t, z["u_dna"] @ R.T, z["e_exit"] @ R.T + t, z["d_exit"] @ R.T, fit


def ribosome_geometry(E, accs, ref_path):
    """mRNA channel (n, 3; 5'->3') and unpushed disome pose (M 3x3, t) of the reference file, in the entry frame, by the
    superposition of the reference residues on the entry's -> (channel, M, t, fit dict)"""
    z = np.load(ref_path, allow_pickle=False)
    R, t, fit = fit_reference(E, accs, z, ref_path)
    ch = z["channel"].astype(np.float64) @ R.T + t
    M0, t0 = mat_of(z["disome_q"]), z["disome_t"].astype(np.float64)
    M = R @ M0 @ R.T
    td = R @ t0 + t - M @ t
    return ch, M, td, fit


def disome_push(M, t, trees, tol, step=0.25):
    """push (nm) of the trailing ribosome along the centre line until no sphere of `trees` (each (C, R) in the entry
    frame) overlaps its copy in pose (M, t) by more than tol (origin: yeast polysome.disome_pose push loop)"""
    u = t / np.linalg.norm(t)
    push = 0.0
    while any((np.linalg.norm(C[:, None] - (C @ M.T + t + push * u)[None], axis=2) - R[:, None] - R[None]).min() < -tol
              for C, R in trees):
        push += step
    return push


# ------------------------------------------------------------------ reference files (one-off)
def _cif_beads(path):
    """CA / P (C4') beads per residue (nm) of an assembly file, as structlib.beads_from_structure"""
    import gemmi
    st = gemmi.read_structure(path); st.remove_ligands_and_waters()
    X = []
    for ch in st[0]:
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            a = None
            if info is not None and info.is_amino_acid():
                a = res.find_atom("CA", "*")
            elif info is not None and info.is_nucleic_acid():
                a = res.find_atom("P", "*") or res.find_atom("C4'", "*")
            if a is not None:
                X.append([a.pos.x, a.pos.y, a.pos.z])
    return st, np.asarray(X, np.float64) / 10.0


def _rna_chains(st, min_len=100):
    import gemmi
    out = {}
    for ch in st[0]:
        seq, P = [], []
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_nucleic_acid():
                continue
            a = res.find_atom("P", "*")
            if a is None:
                continue
            seq.append(info.one_letter_code.upper()); P.append([a.pos.x, a.pos.y, a.pos.z])
        if len(seq) > min_len:
            out[ch.name] = ("".join(seq), np.asarray(P) / 10.0)
    return out


def _aligned_pairs(s1, s2):
    import gemmi
    al = gemmi.align_string_sequences(list(s1), list(s2), [])
    i = j = 0; pairs = []
    for c in al.cigar_str().replace("M", "M ").replace("I", "I ").replace("D", "D ").split():
        n, op = int(c[:-1]), c[-1]
        if op == "M":
            for _ in range(n):
                if s1[i] == s2[j]:
                    pairs.append((i, j))
                i += 1; j += 1
        elif op == "I":
            i += n
        else:
            j += n
    return pairs


def rrna_superposition(st_a, st_b):
    """structure a -> b (nm) by the rRNA phosphates paired by sequence alignment (identical aligned nucleotides),
    trimmed (scripts/dev/ribosome_channel_transfer.py rule) -> R, t, median dev, kept fraction, pairs"""
    ca, cb = _rna_chains(st_a), _rna_chains(st_b)
    P, Q, rows = [], [], []
    for a in sorted(ca, key=lambda k: -len(ca[k][0])):
        best = max(cb, key=lambda b: len(_aligned_pairs(ca[a][0], cb[b][0])) if 0.5 < len(cb[b][0]) / len(ca[a][0]) < 2.0 else -1)
        pr = _aligned_pairs(ca[a][0], cb[best][0])
        if len(pr) < 50:
            continue
        I, J = np.array(pr).T
        P.append(ca[a][1][I]); Q.append(cb[best][1][J]); rows.append(dict(a=a, b=best, pairs=len(pr)))
    R, t, med, kept = trimmed(np.vstack(P), np.vstack(Q))
    return R, t, med, kept, rows


def _prot_chains(st, min_len=30):
    import gemmi
    out = {}
    for ch in st[0]:
        seq, X = [], []
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_amino_acid():
                continue
            a = res.find_atom("CA", "*")
            if a is None:
                continue
            seq.append(info.one_letter_code.upper()); X.append([a.pos.x, a.pos.y, a.pos.z])
        if len(seq) > min_len:
            out[ch.name] = ("".join(seq), np.asarray(X) / 10.0)
    return out


def protein_superposition(st_a, st_b):
    """structure a -> b (nm) by C-alphas paired by sequence alignment chain to chain (each chain of a to the unused chain
    of b with the most identical aligned residues, >= 60 % of the shorter chain), trimmed Kabsch"""
    ca, cb = _prot_chains(st_a), _prot_chains(st_b)
    P, Q, rows, used = [], [], [], set()
    for a in sorted(ca, key=lambda k: -len(ca[k][0])):
        cand = [b for b in cb if b not in used]
        if not cand:
            break
        best = max(cand, key=lambda b: len(_aligned_pairs(ca[a][0], cb[b][0])))
        pr = _aligned_pairs(ca[a][0], cb[best][0])
        if len(pr) < 0.6 * min(len(ca[a][0]), len(cb[best][0])):
            continue
        used.add(best)
        I, J = np.array(pr).T
        P.append(ca[a][1][I]); Q.append(cb[best][1][J]); rows.append(dict(a=a, b=best, pairs=len(pr)))
    R, t, med, kept = trimmed(np.vstack(P), np.vstack(Q))
    return R, t, med, kept, rows


def make_polymerase_reference(v9_frame_npz, cif_4c2m, cif_to, packed_prefix, species, structure, out):
    """yeast Pol I: the elongation frame of the vendored rdna.pol_frame (5M3F on 4C2M, v9 PolI frame = 4C2M beads - their
    mean; v9_frame_npz: c_dna, u_dna, e_exit, d_exit of that run) carried to the structure of the library entry (4C3I) by
    a C-alpha superposition of the sequence-aligned chains; reference residues = the library entry's"""
    import gemmi
    sa, xa = _cif_beads(cif_4c2m)
    off = xa.mean(0)
    sb = gemmi.read_structure(cif_to); sb.remove_ligands_and_waters()
    R, t, med, kept, rows = protein_superposition(sa, sb)
    z = np.load(v9_frame_npz)
    c = (z["c_dna"] + off) @ R.T + t; e = (z["e_exit"] + off) @ R.T + t
    u = z["u_dna"] @ R.T; d = z["d_exit"] @ R.T
    P = access.packed(packed_prefix)
    eid = P.resolve(species)
    E = access.Entry(P, eid); accs = access.chain_accs(access.ref(packed_prefix, eid))
    acc, rn, X = _ref_residues(E, accs)
    np.savez(out, c_dna=c, u_dna=u, e_exit=e, d_exit=d, ref_acc=acc, ref_resnum=rn.astype(np.int32),
             ref_xyz=X.astype(np.float32), ref_structure=np.array(structure))
    info = dict(file=os.path.basename(out), ref_structure=structure, ref_residues=int(len(acc)),
                method=f"vendored rdna.pol_frame (5M3F elongation complex on 4C2M, v9 engine library) carried 4C2M -> "
                       f"{structure} by sequence-aligned C-alphas (identical aligned residues), trimmed Kabsch",
                protein_chains=rows, ca_median_dev_nm=round(med, 3), ca_kept_fraction=round(kept, 3),
                note="DNA axis point c_dna / direction u_dna (downstream) and RNA exit point e_exit / direction d_exit in "
                     "the reference structure's coordinates (nm); ref_* = C-alphas of the library entry built from it by "
                     "(UniProt accession, residue number). Mapped into the entry frame in the build (polymerase_frame).",
                inputs=dict(v9_frame=v9_frame_npz, cif_from=cif_4c2m, cif_to=cif_to, library=packed_prefix))
    json.dump(info, open(out[:-4] + ".json", "w"), indent=1)
    return info


def _ref_residues(E, accs):
    """reference residues of an entry in its SOURCE structure frame (entry frame_R / frame_t inverted)"""
    keys = protein_keys(E, accs)
    idx = np.array(sorted(keys.values()), np.int64)
    R, t = E["frame_R"].astype(np.float64), E["frame_t"].astype(np.float64)
    X = (np.asarray(E["beads"], np.float64)[idx] - t) @ R           # entry = X R^T + t
    acc = np.asarray(accs, dtype=object)[np.asarray(E["chain"], np.int64)[idx]].astype(str)
    return acc, np.asarray(E["resnum"], np.int64)[idx], X


def write_reference(out, channel, M, t, E, accs, structure, info):
    acc, rn, X = _ref_residues(E, accs)
    np.savez(out, channel=np.asarray(channel, np.float32), disome_q=quat_of(M), disome_t=np.asarray(t, np.float64),
             ref_acc=acc, ref_resnum=rn.astype(np.int32), ref_xyz=X.astype(np.float32), ref_structure=np.array(structure))
    info = dict(info, file=os.path.basename(out), ref_structure=structure, ref_residues=int(len(acc)),
                channel_points=int(len(channel)),
                note="channel (5'->3') and unpushed disome pose (trailing ribosome in the leading one's frame; "
                     "[w,x,y,z] quaternion, translation nm) in the coordinates of the reference structure (nm); ref_* = "
                     "C-alpha positions of its ribosomal proteins by (UniProt accession, residue number). Mapped into the "
                     "library entry frame in the build (wholecell/preplaced/libframe.py ribosome_geometry).")
    json.dump(info, open(out[:-4] + ".json", "w"), indent=1)
    return info


def make_ribosome_reference_yeast(v9_lib, cif_4v88, packed_prefix, out, species="ribosome_80S"):
    """yeast: the v9 caches (channel from 7ZW0, disome from 6I7O; frame = 4V88 beads - their mean) -> 4V88 frame"""
    _, xs = _cif_beads(cif_4v88)
    off = xs.mean(0)
    v9 = np.load(os.path.join(v9_lib, f"{species}.npz"))["beads"].astype(np.float64)
    dev = float(np.abs(v9 - (xs - off)).max())
    ch = np.load(os.path.join(v9_lib, f"{species}_mrna_channel.npy")).astype(np.float64) + off
    a = np.load(os.path.join(v9_lib, f"{species}_disome_6I7O.npy")).astype(np.float64)
    M = mat_of(a[:4]); tp = a[4:7]; push = float(a[7]); u = tp / np.linalg.norm(tp)
    t0 = tp - push * u                                          # unpushed, v9 frame
    t = t0 + off - M @ off                                      # 4V88 frame
    P = access.packed(packed_prefix)
    eid = P.resolve(species)
    E = access.Entry(P, eid); accs = access.chain_accs(access.ref(packed_prefix, eid))
    return write_reference(out, ch, M, t, E, accs, "4V88", dict(
        method="v9 yeast caches (channel_path: 7ZW0 mRNA superposed on 4V88; disome_pose: 6I7O, push removed) moved "
               "from the v9 library frame (4V88 beads - their mean) to the 4V88 frame", v9_frame_max_dev_nm=dev,
        v9_push_nm=push, inputs=dict(v9_lib=v9_lib, cif=cif_4v88, library=packed_prefix)))


def make_ribosome_reference_transfer(ref_in, cif_from, cif_to, packed_prefix, species, structure, out):
    """another species' ribosome: the reference of cif_from (e.g. yeast 4V88) carried to cif_to (e.g. human 8YOO) by the
    rRNA phosphate superposition (scripts/dev/ribosome_channel_transfer.py rule; the Jurkat v10 channel was made so)"""
    import gemmi
    z = np.load(ref_in)
    sa = gemmi.read_structure(cif_from); sa.remove_ligands_and_waters()
    sb = gemmi.read_structure(cif_to); sb.remove_ligands_and_waters()
    R, t, med, kept, rows = rrna_superposition(sa, sb)
    ch = z["channel"].astype(np.float64) @ R.T + t
    M0, t0 = mat_of(z["disome_q"]), z["disome_t"].astype(np.float64)
    M = R @ M0 @ R.T; td = R @ t0 + t - M @ t
    P = access.packed(packed_prefix)
    eid = P.resolve(species)
    E = access.Entry(P, eid); accs = access.chain_accs(access.ref(packed_prefix, eid))
    return write_reference(out, ch, M, td, E, accs, structure, dict(
        method=f"reference {os.path.basename(ref_in)} ({str(z['ref_structure'])}) carried to {structure} by rRNA "
               "phosphates paired by sequence alignment (identical aligned nucleotides), trimmed Kabsch",
        rrna_chains=rows, rrna_median_dev_nm=round(med, 3), rrna_kept_fraction=round(kept, 3),
        inputs=dict(reference=ref_in, cif_from=cif_from, cif_to=cif_to, library=packed_prefix)))


# ------------------------------------------------------------------ library frame / composite references (one-off)
def _entry_source_residues(E, accs):
    """explicit protein residues of a library entry keyed by (accession, copy, residue) with their positions in the
    entry's SOURCE structure frame (frame_R / frame_t inverted) -> acc, copy, resnum, X"""
    from wholecell.library.unified import entry_keys
    keys = entry_keys(E, accs)
    ks = sorted(keys, key=lambda k: keys[k])
    idx = np.array([keys[k] for k in ks], np.int64)
    R, t = np.asarray(E["frame_R"], np.float64), np.asarray(E["frame_t"], np.float64)
    X = (np.asarray(E["beads"], np.float64)[idx] - t) @ R           # entry = X R^T + t
    return (np.array([k[0] for k in ks]), np.array([k[1] for k in ks], np.int32), np.array([k[2] for k in ks], np.int32), X)


def named_chain_superposition(st_a, st_b, pairs):
    """structure a -> b (nm) by C-alphas of the named chain pairs [(chain a, chain b)] paired by sequence alignment
    (identical aligned residues), plain Kabsch (no trimming: the deviation is reported) -> R, t, rms, n, rows"""
    ca, cb = _prot_chains(st_a), _prot_chains(st_b)
    P, Q, rows = [], [], []
    for a, b in pairs:
        pr = _aligned_pairs(ca[a][0], cb[b][0])
        I, J = np.array(pr).T
        P.append(ca[a][1][I]); Q.append(cb[b][1][J]); rows.append(dict(a=a, b=b, pairs=len(pr)))
    P, Q = np.vstack(P), np.vstack(Q)
    R, t = kabsch(P, Q)
    rms = float(np.sqrt(((P @ R.T + t - Q) ** 2).sum(1).mean()))
    return R, t, rms, len(P), rows


def make_frame_reference(packed_prefix, species, cif_entry, cif_ref, pairs, out, frame_note):
    """library.unified.frames reference: the C-alphas of the library entry `species` (built from cif_entry) in the frame
    of an old library entry = the beads of cif_ref minus their mean (the v10 / v9 curated-entry convention; e.g. v10
    NUCLEOSOME = 1KX5 beads - mean), by the C-alpha superposition of the named chain pairs (cif_entry chain, cif_ref
    chain), sequence-aligned identical residues. Keys (accession, copy, residue) of the entry (unified.entry_keys)."""
    import gemmi
    P = access.packed(packed_prefix)
    eid = P.resolve(species)
    E = access.Entry(P, eid); accs = list(access.chain_accs(access.ref(packed_prefix, eid)))
    acc, cp, rn, X = _entry_source_residues(E, accs)
    sa = gemmi.read_structure(cif_entry); sa.remove_ligands_and_waters()
    sb, xb = _cif_beads(cif_ref)
    R, t, rms, n, rows = named_chain_superposition(sa, sb, pairs)
    off = xb.mean(0)
    Y = X @ R.T + t - off
    np.savez(out, ref_acc=acc, ref_copy=cp, ref_resnum=rn, ref_xyz=Y.astype(np.float32),
             ref_structure=np.array(os.path.basename(cif_entry).split("-")[0].upper()))
    info = dict(file=os.path.basename(out), species=species, entry=eid, ref_residues=int(len(acc)),
                frame=frame_note, method="library entry residues (source frame) -> reference structure by C-alphas of the "
                "named chain pairs (sequence-aligned identical residues, Kabsch), minus the mean of the reference structure's "
                "beads (CA / P or C4')", chain_pairs=rows, ca_rms_nm=round(rms, 3), ca_pairs=n,
                inputs=dict(library=packed_prefix, cif_entry=cif_entry, cif_ref=cif_ref))
    json.dump(info, open(out[:-4] + ".json", "w"), indent=1)
    return info


def make_composite_reference(v9_template, v9_base, cif_base, ribo_reference, out, note):
    """library.unified.composites reference: the beads a v9 template adds to its base entry (template beads after the
    base's; v9 frame = cif_base beads - their mean) in the cif_base frame, with the reference residues (ref_*) of
    ribo_reference (the same structure's C-alphas keyed by (accession, residue))"""
    t = np.load(v9_template); b = np.load(v9_base)
    n0 = len(b["beads"])
    if np.abs(t["beads"][:n0] - b["beads"]).max() > 1e-4:
        raise ValueError("template does not start with the base beads")
    _, xs = _cif_beads(cif_base)
    off = xs.mean(0)
    if np.abs(b["beads"] - (xs - off)).max() > 1e-3:
        raise ValueError(f"{v9_base} is not {cif_base} beads - mean")
    z = np.load(ribo_reference)
    add = t["beads"][n0:].astype(np.float64) + off
    np.savez(out, add_xyz=add.astype(np.float32), add_kind=t["kind"][n0:].astype(np.int8), ref_acc=z["ref_acc"],
             ref_resnum=z["ref_resnum"], ref_xyz=z["ref_xyz"], ref_structure=z["ref_structure"])
    info = dict(file=os.path.basename(out), added_beads=int(len(add)), ref_residues=int(len(z["ref_acc"])),
                ref_structure=str(z["ref_structure"]), note=note,
                inputs=dict(v9_template=v9_template, v9_base=v9_base, cif_base=cif_base, ribo_reference=ribo_reference))
    json.dump(info, open(out[:-4] + ".json", "w"), indent=1)
    return info


if __name__ == "__main__":                      # one-off: python -m wholecell.preplaced.libframe ribosome-ref <...>
    import sys
    a = sys.argv[1:]
    if a[:2] == ["ribosome-ref", "yeast"]:
        print(json.dumps(make_ribosome_reference_yeast(*a[2:6]), indent=1))
    elif a[:1] == ["polymerase-ref"]:
        print(json.dumps(make_polymerase_reference(*a[1:8]), indent=1))
    elif a[:2] == ["ribosome-ref", "transfer"]:
        print(json.dumps(make_ribosome_reference_transfer(*a[2:9]), indent=1))
    else:
        raise SystemExit("usage: libframe ribosome-ref yeast <v9 lib> <4V88 cif> <packed prefix> <out.npz> | "
                         "ribosome-ref transfer <ref.npz> <cif from> <cif to> <packed prefix> <species> <structure> <out.npz>")
