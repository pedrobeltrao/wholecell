# new in wholecell (next build, 2026-12-07): no legacy origin
"""Put a Golgi SOURCE into a Jurkat package (package N -> N+1; em_cell1_v8r -> em_cell1_v9g, approved by P. Beltrao).

Cell 1 of jrc_jurkat-1 has no segmented Golgi stacks; up to em_cell1_v8r the Golgi was a procedural blob around the
centrioles (jgolgi_ribbon.py) cut into repeating cisternal layers (section golgi_cis, jgolgi.py, engine param CIS_CLR).
This step replaces it by any placed Golgi given as a SOURCE (format golgi_source_v1, a folder):
  fields/golgi.npz      signed distance to the cisternal membrane midsurface (negative in the lumen), model frame
  fields/golgi_env.npz  signed distance to the stack envelope (negative inside; contains the lumen)
  golgi_source.json     grid, provenance, measures (golgi_seg_um3, expected_area_um2)
The source is placed but UNCUT. Today's source: the main golgi_seg ribbon of donor cell 10 of the same dataset, rigid
transform to cell 1's centrosome (data/derived/golgi_source/jurkat_cell1_donor10_2026-12-07, from the prototype
data/derived/golgi_transplant_2026-12-07); a Golgi segmented in cell 1's own EM would enter through the same path.

Space rules (Pedro 2026-12-07: trimming other organelles is preferred where biologically sensible):
  1. nucleus / NE, mitochondria and the PM cortex win: the Golgi (lumen and envelope) yields to the nucleus, the NE and
     mitochondrial OM (CLR = 10 nm clearance, = the old CIS_CLR) and to everything within PM_CLR = 150 nm of the PM
     (and outside it).
  2. endosomes (field endo: endosomes, lysosomes, vesicles): an endosome object (26-connected piece of endo < 0 on its
     16 nm nodes) with more than ENDO_FRAC = 50 % of its volume inside the stack envelope is removed whole (never cut
     in half); for the others the Golgi yields (CLR).
  3. the ER yields to the stack envelope + ER_CLR = 20 nm (the ER is dynamic and normally lies next to the cis face):
     er := max(er, ER_CLR - golgi_env) where golgi_env is resolved (|golgi_env| < 64 nm); ER pieces CUT OFF by this
     carve (connected pieces of the carved ER whose piece before the carve lost volume, not reaching the edit box) and
     smaller than ER_FRAG_MIN_UM3 are dropped.
  A removed object / fragment: the nodes nearer to it than to the kept organelle get the (positive) distance to the kept
  organelle (16 nm EDT, half-voxel corrected, clamped). Only bricks of the er / endo fields inside the edit box change;
  all other bricks are byte-identical.
Package changes: fields/golgi.npz replaced, fields/golgi_env.npz added (slot 7; rule table row golgi_intercisternal =
field:golgi_env < 0 outside the lumen), fields/er.npz and fields/endo.npz edited, sections/golgi_cis.npz removed;
manifest (fields, summary, label_rule GIC row, membranes GOLGI derivation, layers re-declared, generator) and
validation.json rewritten. Every other file is carried byte-identical (cp -a of the parent, checked by sha256).

usage: OMP_NUM_THREADS=6 NUMBA_NUM_THREADS=6 python -m toolkits.em.jgolgi_place <source dir>
           [src={geom_root}/jurkat/em_cell1_v8r] [geometry_id=em_cell1_v9g | dry (report only)] [report=<json path>]
"""
import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
from scipy import ndimage as ndi

CODE = ("toolkits/em/jgolgi_place.py", "wholecell/geometry/engines/cellgeom_eval_v1.py",
        "config/geometry/rules/sdf_sections_v1.yaml")
CLR = 10.0                 # nm, Golgi clearance from the NE, mitochondrial OM and kept endosomes
PM_CLR = 150.0             # nm, PM cortex (the Golgi stays deeper than this below the PM)
ER_CLR = 20.0              # nm, ER removed within this distance of the stack envelope
ENDO_FRAC = 0.5            # endosome objects with more of their volume inside the envelope are removed whole
ER_FRAG_MIN_UM3 = 0.002    # um3, cut-off ER pieces smaller than this are dropped (= a 50 nm tubule ~1 um long;
                           # 490 nodes of 16 nm)
SLAB = 64                  # x-planes of the Golgi grid per evaluation slab (memory)
MARGIN = 1024.0            # nm, edit box = Golgi source grid + MARGIN (whole endosome / ER pieces inside)
ENV_SLOT = 7
GIC_RULE = {"if": [{"field": "golgi_env", "lt": 0}], "label": "golgi_intercisternal"}
HARD_LABELS = ("exterior", "outside_imaged_volume", "perinuclear_space", "nucleoplasm", "nucleolus", "nuclear_speck",
               "nuclear_pore_channel", "mito_ims", "mito_matrix")


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ------------------------------------------------------------------ sparse brick fields: dense box decode / local edit
def dense_box(h10, idx, data, i0, shape):
    """nodes i0 .. i0 + shape - 1 of a brick field (node grid of the field) -> dense float32"""
    B = int(h10[7]); nb = np.array(h10[4:7], int); cin, cout = float(h10[8]), float(h10[9])
    out = np.full(shape, cout, np.float32)
    i0 = np.asarray(i0, int); i1 = i0 + np.asarray(shape) - 1
    b0 = np.maximum(i0 // B - 1, 0); b1 = np.minimum(i1 // B, nb - 1)
    I = np.asarray(idx).astype(np.int64).reshape(tuple(nb)); n1 = B + 1
    for bx in range(b0[0], b1[0] + 1):
        for by in range(b0[1], b1[1] + 1):
            for bz in range(b0[2], b1[2] + 1):
                k = I[bx, by, bz]
                n0 = np.array([bx, by, bz]) * B
                lo = np.maximum(n0, i0); hi = np.minimum(n0 + B, i1)
                if np.any(hi < lo):
                    continue
                if k == -2:
                    v = cout
                elif k == -1:
                    v = -cin
                else:
                    blk = np.asarray(data[k * n1 ** 3:(k + 1) * n1 ** 3], np.float32).reshape(n1, n1, n1)
                    v = blk[lo[0] - n0[0]:hi[0] - n0[0] + 1, lo[1] - n0[1]:hi[1] - n0[1] + 1, lo[2] - n0[2]:hi[2] - n0[2] + 1]
                out[lo[0] - i0[0]:hi[0] - i0[0] + 1, lo[1] - i0[1]:hi[1] - i0[1] + 1, lo[2] - i0[2]:hi[2] - i0[2] + 1] = v
    return out


def splice_box(h10, idx, data, i0, new):
    """write the dense node values `new` (box at node i0) back into the brick field. Only bricks whose 9^3 nodes lie
    inside the box may change (asserted for the others); a changed brick is re-classified (-1 all <= -clamp_in, -2 all
    >= clamp_out, else stored). Unchanged bricks keep their bytes. -> (idx int32, data float32, changed bricks)"""
    B = int(h10[7]); nb = np.array(h10[4:7], int); cin, cout = float(h10[8]), float(h10[9]); n1 = B + 1
    new = np.clip(new, -cin, cout).astype(np.float32)
    old = dense_box(h10, idx, data, i0, new.shape)
    diff = old != new
    I = np.asarray(idx).astype(np.int64).reshape(tuple(nb))
    blocks = {}                                              # brick -> new status / values
    if diff.any():
        nz = np.argwhere(diff) + np.asarray(i0)
        cand = set()
        for d in np.array(np.meshgrid([0, -1], [0, -1], [0, -1], indexing="ij")).reshape(3, -1).T:   # node on a brick face: both bricks
            b = (nz // B) + d
            ok = np.all((b >= 0) & (b < nb), axis=1) & np.all(nz - b * B <= B, axis=1)
            cand |= set(map(tuple, np.unique(b[ok], axis=0)))
        for b in sorted(cand):
            n0 = np.array(b) * B
            lo = n0 - np.asarray(i0)
            assert np.all(lo >= 0) and np.all(lo + B < np.array(new.shape)), f"edit reaches brick {b} at the box edge"
            v = new[lo[0]:lo[0] + n1, lo[1]:lo[1] + n1, lo[2]:lo[2] + n1]
            blocks[b] = -1 if v.max() <= -cin else (-2 if v.min() >= cout else v.ravel())
    old_k = I.ravel()
    out_idx = np.empty(len(old_k), np.int32); chunks = []; nxt = 0
    flat = {int(np.ravel_multi_index(b, tuple(nb))): v for b, v in blocks.items()}
    for j in np.argsort(np.where(old_k >= 0, old_k, np.iinfo(np.int64).max), kind="stable"):   # keep the stored order
        k = old_k[j]
        if j in flat:
            v = flat[j]
            if isinstance(v, int):
                out_idx[j] = v
            else:
                out_idx[j] = nxt; chunks.append(v); nxt += 1
        elif k >= 0:
            out_idx[j] = nxt; chunks.append(np.asarray(data[k * n1 ** 3:(k + 1) * n1 ** 3], np.float32)); nxt += 1
        else:
            out_idx[j] = k
    return out_idx, (np.concatenate(chunks) if chunks else np.zeros(0, np.float32)), len(blocks)


def bricks(sdf, lo, h, band_in, band_out, B=8):
    """dense SDF -> (header12, index, data) (cellgeom write_field_npz layout; as golgi_transplant s4_transplant.bricks)"""
    n = np.array(sdf.shape); nb = -(-(n - 1) // B); pad = nb * B + 1 - n
    S = np.clip(np.pad(sdf, [(0, p) for p in pad], mode="edge"), -band_in, band_out).astype(np.float32)
    idx = np.empty(tuple(nb), np.int32); data = []
    for bx in range(nb[0]):
        for by in range(nb[1]):
            for bz in range(nb[2]):
                blk = S[bx * B:bx * B + B + 1, by * B:by * B + B + 1, bz * B:bz * B + B + 1]
                if blk.max() <= -band_in: idx[bx, by, bz] = -1
                elif blk.min() >= band_out: idx[bx, by, bz] = -2
                else: idx[bx, by, bz] = len(data); data.append(blk.ravel())
    head = np.array([lo[0], lo[1], lo[2], h, nb[0], nb[1], nb[2], B, band_in, band_out, 0.0, float(idx.size)])
    return head, idx.ravel(), (np.concatenate(data) if data else np.zeros(0, np.float32))


def mc_area_um2(a, h, level=0.0, step=128):
    """marching-cubes area (um2) of the level set of a dense array, in slabs"""
    from skimage.measure import marching_cubes
    area = 0.0
    for s in range(0, a.shape[0] - 1, step):
        sub = a[s:min(s + step + 1, a.shape[0])]
        if sub.min() < level < sub.max():
            v, f, _, _ = marching_cubes(sub, level, spacing=(h,) * 3)
            area += float(np.linalg.norm(np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]]), axis=1).sum() / 2)
    return area / 1e6


def remove_objects(F, keep, drop, h, cout):
    """F (dense SDF box) without the objects `drop` (bool): nodes nearer to them than to `keep` (bool, kept interior)
    get the distance to `keep` (16 nm EDT, half-voxel corrected), clamped to cout -> (F, nodes changed)"""
    if not drop.any():
        return F, 0
    F = F.copy()
    m = int(np.ceil(2 * (cout + 2 * h) / h))                 # sub-box: a kept object outside it is > cout away
    nz = np.argwhere(drop); a = np.maximum(nz.min(0) - m, 0); b = np.minimum(nz.max(0) + m + 1, drop.shape)
    sl = tuple(slice(int(x), int(y)) for x, y in zip(a, b))
    k_, d_, f_ = keep[sl], drop[sl], F[sl]
    d_keep = ndi.distance_transform_edt(~k_, sampling=h).astype(np.float32) if k_.any() else np.full(k_.shape, 1e9, np.float32)
    d_drop = ndi.distance_transform_edt(~d_, sampling=h).astype(np.float32)
    R = (d_drop < d_keep) & (d_drop <= cout + h)
    f_[R] = np.minimum(np.maximum(d_keep[R] - 0.5 * h, f_[R]), cout)
    f_[d_] = np.maximum(f_[d_], 0.5 * h)
    return F, int(R.sum())


# ------------------------------------------------------------------ integration
def integrate(cell, src_dir, log=print):
    """-> dict(golgi=(h10, idx, data), golgi_env=..., er=..., endo=..., report)"""
    from wholecell.geometry import cellgeom
    t0 = time.time()
    man = cell.manifest
    S = json.load(open(os.path.join(src_dir, "golgi_source.json")))
    assert S["format"] == "golgi_source_v1"
    hm, im, dm = cellgeom.read_field_npz(os.path.join(src_dir, S["fields"]["golgi"]["file"]))
    he, ie, de = cellgeom.read_field_npz(os.path.join(src_dir, S["fields"]["golgi_env"]["file"]))
    assert np.array_equal(hm, he), "golgi and golgi_env must share one grid"
    H = float(hm[3]); B = int(hm[7]); BAND = float(hm[8]); lo = hm[:3].copy()
    n = (np.array(hm[4:7], int) * B) + 1
    mid = dense_box(hm, im, dm, (0, 0, 0), tuple(n)); env = dense_box(he, ie, de, (0, 0, 0), tuple(n))
    np.minimum(env, mid, out=env)
    rep = dict(source=os.path.abspath(src_dir), source_format=S["format"], grid=dict(lo_model_nm=lo.tolist(), h_nm=H, nodes=n.tolist()),
               rules=dict(CLR_nm=CLR, PM_CLR_nm=PM_CLR, ER_CLR_nm=ER_CLR, ENDO_FRAC=ENDO_FRAC, ER_FRAG_MIN_UM3=ER_FRAG_MIN_UM3,
                          margin_nm=MARGIN))
    v8 = H ** 3 / 1e9
    rep["uncut"] = dict(lumen_um3=float((mid < 0).sum() * v8), envelope_um3=float((env < 0).sum() * v8))
    M = {m["name"]: m["engine_code"] for m in man["membranes"]}
    mh = np.array(man["engine"]["params"]["MEM_HALF"])
    hard_codes = np.array([cell.name_to_code[x] for x in HARD_LABELS if x in cell.name_to_code])
    # membrane SDFs at their field clamp (far away) set no constraint (else the clamp would cap the Golgi fields)
    sat = np.array([float(man["fields"]["ne_mid"]["clamp_out_nm"]) - 0.5 * float(man["engine"]["params"]["PERI_W"]),
                    float(man["fields"]["mito"]["clamp_out_nm"])]) - 1e-3
    sat_pm = float(man["fields"]["cell"]["clamp_in_nm"]) - 1e-3
    # 1. the Golgi yields to nucleus / NE, mitochondria, PM cortex (+ exterior); slabs of SLAB x-planes (memory)
    carve = {f"{w}_by_{nm_}_um3": 0.0 for w in ("lumen", "envelope") for nm_ in ("NE_nucleus", "mito", "PM_cortex")}
    for i0 in range(0, n[0], SLAB):
        ms, es = mid[i0:i0 + SLAB], env[i0:i0 + SLAB]                       # views
        jj = np.nonzero(es.ravel() < BAND)[0]
        for a in range(0, len(jj), 4_000_000):
            ii = jj[a:a + 4_000_000]
            P = (np.stack(np.unravel_index(ii, es.shape), -1) + [i0, 0, 0]) * H + lo
            L = cell.labels(P); Sm = cell.mems(P)
            Sx = Sm[:, [M["NE"], M["MITO_OM"]]]
            d = np.abs(Sx) - mh[[M["NE"], M["MITO_OM"]]]
            d[Sx >= sat] = np.inf
            dmin = d.min(1)
            inside = np.isin(L, hard_codes)
            qo = np.where(inside, -(dmin + CLR), dmin - CLR)
            qp = np.where(Sm[:, M["PM"]] >= sat_pm, np.inf, Sm[:, M["PM"]] - PM_CLR)
            qh = np.minimum(qo, qp); cls = np.where(qp < qo, 2, np.argmin(d, 1))    # 0 NE / nucleus, 1 mito, 2 PM cortex
            mv = ms.reshape(-1)[ii]; ev = es.reshape(-1)[ii]
            for c_, nm_ in ((0, "NE_nucleus"), (1, "mito"), (2, "PM_cortex")):
                carve[f"lumen_by_{nm_}_um3"] += float(((mv < 0) & (qh < 0) & (cls == c_)).sum() * v8)
                carve[f"envelope_by_{nm_}_um3"] += float(((ev < 0) & (qh < 0) & (cls == c_)).sum() * v8)
            for code in np.unique(L[mv < 0]):
                k_ = f"uncut_lumen_in_{cell.code_to_name[int(code)]}_um3"
                carve[k_] = carve.get(k_, 0.0) + float(((mv < 0) & (L == code)).sum() * v8)
            ms.reshape(-1)[ii] = np.minimum(np.maximum(mv, -qh), BAND); es.reshape(-1)[ii] = np.minimum(np.maximum(ev, -qh), BAND)
    log(f"golgi yields to nucleus / mito / PM cortex: {carve} ({time.time() - t0:.0f} s)")
    # edit box on the er / endo lattice (16 nm nodes nesting the Golgi grid)
    fE = man["fields"]["er"]; fN = man["fields"]["endo"]
    assert fE["origin_nm"] == fN["origin_nm"] and fE["h_nm"] == fN["h_nm"] and fE["bricks"] == fN["bricks"]
    h = float(fE["h_nm"]); O = np.array(fE["origin_nm"])
    s = int(round(h / H)); assert np.allclose((lo - O) / h, np.round((lo - O) / h)) and s * H == h, "Golgi grid not nested in the er lattice"
    b0 = np.round((lo - MARGIN - O) / h).astype(int); b0 = np.maximum(b0, 0)
    nfield = np.array(fE["bricks"]) * int(fE["brick"]) + 1
    b1 = np.minimum(np.round((lo + (n - 1) * H + MARGIN - O) / h).astype(int), nfield - 1)
    shp = tuple(b1 - b0 + 1)
    g0 = np.round((lo - O) / h).astype(int) - b0                            # Golgi grid even nodes in the box
    ng = (n - 1) // s + 1

    def env16():                                           # envelope on the box nodes (the Golgi grid may overhang the box)
        e = np.full(shp, BAND, np.float32)
        a0 = np.maximum(g0, 0); a1 = np.minimum(g0 + ng, np.array(shp))
        if np.all(a1 > a0):
            src = env[::s, ::s, ::s]
            e[a0[0]:a1[0], a0[1]:a1[1], a0[2]:a1[2]] = src[a0[0] - g0[0]:a1[0] - g0[0], a0[1] - g0[1]:a1[1] - g0[1], a0[2] - g0[2]:a1[2] - g0[2]]
        return e
    ER = cellgeom.read_field_npz(os.path.join(cell.package_dir, fE["file"]))
    EN = cellgeom.read_field_npz(os.path.join(cell.package_dir, fN["file"]))
    er0 = dense_box(*ER, b0, shp); en0 = dense_box(*EN, b0, shp)
    vb = h ** 3 / 1e9
    # 2. endosome objects
    lab_e, ne_ = ndi.label(en0 < 0, np.ones((3, 3, 3)))
    E16 = env16()
    sizes = np.bincount(lab_e.ravel(), minlength=ne_ + 1)
    inenv = np.bincount(lab_e[E16 < 0].ravel(), minlength=ne_ + 1)
    edge = np.unique(np.concatenate([lab_e[0].ravel(), lab_e[-1].ravel(), lab_e[:, 0].ravel(), lab_e[:, -1].ravel(),
                                     lab_e[:, :, 0].ravel(), lab_e[:, :, -1].ravel()]))
    touched = [k for k in range(1, ne_ + 1) if inenv[k] > 0]
    frac = {k: inenv[k] / sizes[k] for k in touched}
    rm = [k for k in touched if frac[k] > ENDO_FRAC and k not in set(edge.tolist())]
    assert not [k for k in touched if frac[k] > ENDO_FRAC and k in set(edge.tolist())], "endosome to remove reaches the edit box edge"
    drop_e = np.isin(lab_e, rm); keep_e = (en0 < 0) & ~drop_e
    en1, nch_e = remove_objects(en0, keep_e, drop_e, h, float(EN[0][9]))
    rep["endosomes"] = dict(objects_in_box=int(ne_), objects_touching_envelope=len(touched), removed=len(rm),
                            removed_um3_nodes=float(sizes[rm].sum() * vb) if rm else 0.0,
                            removed_objects=[dict(nodes=int(sizes[k]), um3=float(sizes[k] * vb), frac_in_envelope=round(float(frac[k]), 3)) for k in rm],
                            kept_touching=[dict(nodes=int(sizes[k]), um3=float(sizes[k] * vb), frac_in_envelope=round(float(frac[k]), 3)) for k in touched if k not in rm],
                            nodes_changed=nch_e)
    log(f"endosomes: {len(touched)} objects touch the envelope, {len(rm)} removed whole ({time.time() - t0:.0f} s)")
    del lab_e
    # 3. the Golgi yields to the kept endosomes (CLR)
    me = mh[M["ENDO"]]
    lum1 = int((mid < 0).sum()); env1 = int((env < 0).sum())
    for i0 in range(0, n[0], SLAB):
        ms, es = mid[i0:i0 + SLAB], env[i0:i0 + SLAB]
        jj = np.nonzero(es.ravel() < BAND)[0]
        for a in range(0, len(jj), 4_000_000):
            ii = jj[a:a + 4_000_000]
            P = np.stack(np.unravel_index(ii, es.shape), -1) + [i0, 0, 0]      # Golgi nodes -> box node coordinates
            X = (P * H + lo - (O + b0 * h)) / h
            e = ndi.map_coordinates(en1, X.T, order=1, mode="nearest").astype(np.float32)
            d = np.abs(e) - me
            qe = np.where(e < 0, -(d + CLR), np.where(e >= float(EN[0][9]) - 1e-3, np.inf, d - CLR))
            ms.reshape(-1)[ii] = np.minimum(np.maximum(ms.reshape(-1)[ii], -qe), BAND)
            es.reshape(-1)[ii] = np.minimum(np.maximum(es.reshape(-1)[ii], -qe), BAND)
    carve["lumen_by_kept_endosomes_um3"] = float((lum1 - int((mid < 0).sum())) * v8)
    carve["envelope_by_kept_endosomes_um3"] = float((env1 - int((env < 0).sum())) * v8)
    # 4. the ER yields to the envelope + ER_CLR; cut-off pieces < ER_FRAG_MIN_UM3 dropped
    E16 = env16()
    res = E16 < BAND
    er1 = er0.copy(); er1[res] = np.maximum(er0[res], ER_CLR - E16[res])
    l0, n0_ = ndi.label(er0 < 0, np.ones((3, 3, 3))); l1, n1_ = ndi.label(er1 < 0, np.ones((3, 3, 3)))
    s0 = np.bincount(l0.ravel(), minlength=n0_ + 1); s1c = np.bincount(l1.ravel(), minlength=n1_ + 1)
    lost = np.bincount(l0[(er0 < 0) & ~(er1 < 0)].ravel(), minlength=n0_ + 1)
    parent = np.zeros(n1_ + 1, np.int64); parent[l1[er1 < 0]] = l0[er1 < 0]
    edge1 = set(np.unique(np.concatenate([l1[0].ravel(), l1[-1].ravel(), l1[:, 0].ravel(), l1[:, -1].ravel(),
                                          l1[:, :, 0].ravel(), l1[:, :, -1].ravel()])).tolist())
    cut = [k for k in range(1, n1_ + 1) if lost[parent[k]] > 0 and k not in edge1]
    frag = [k for k in cut if s1c[k] * vb < ER_FRAG_MIN_UM3]
    drop_r = np.isin(l1, frag); keep_r = (er1 < 0) & ~drop_r
    er2, nch_r = remove_objects(er1, keep_r, drop_r, h, float(ER[0][9]))
    rep["er"] = dict(carved_um3_nodes=float(((er0 < 0) & ~(er1 < 0)).sum() * vb), pieces_cut=len(cut),
                     cut_piece_um3=sorted([round(float(s1c[k] * vb), 5) for k in cut], reverse=True)[:40],
                     fragments_dropped=len(frag), fragments_dropped_um3=float(s1c[frag].sum() * vb) if frag else 0.0,
                     nodes_changed=int((er2 != er0).sum()))
    log(f"ER: carve {rep['er']['carved_um3_nodes']:.3f} um3, {len(cut)} pieces cut off, {len(frag)} < {ER_FRAG_MIN_UM3} um3 dropped "
        f"({rep['er']['fragments_dropped_um3']:.4f} um3) ({time.time() - t0:.0f} s)")
    del l0, l1
    # measures (box: before / after; 16 nm nodes for er / endo, 8 nm for the Golgi)
    rep["er"].update(vol_before_um3=float((er0 < 0).sum() * vb), vol_after_um3=float((er2 < 0).sum() * vb),
                     area_before_um2=mc_area_um2(er0, h), area_after_um2=mc_area_um2(er2, h))
    rep["endosomes"].update(vol_before_um3=float((en0 < 0).sum() * vb), vol_after_um3=float((en1 < 0).sum() * vb),
                            area_before_um2=mc_area_um2(en0, h), area_after_um2=mc_area_um2(en1, h))
    lum = float((mid < 0).sum() * v8); envv = float((env < 0).sum() * v8)
    area = mc_area_um2(mid, H)
    nzb = [np.nonzero((mid < 0).any(axis=ax))[0] for ax in ((1, 2), (0, 2), (0, 1))]
    crop = tuple(slice(int(x.min()), int(x.max()) + 1) for x in nzb)          # lumen bounding box (memory)
    lab_l, ncomp = ndi.label(mid[crop] < 0, np.ones((3, 3, 3)))
    psz = np.sort(np.bincount(lab_l.ravel())[1:])[::-1] * v8; del lab_l
    rep["golgi"] = dict(lumen_um3=lum, envelope_um3=envv, intercisternal_um3=envv - lum, membrane_area_um2_mc8nm=area,
                        lumen_pieces=int(ncomp), largest_lumen_pieces_um3=[round(float(x), 4) for x in psz[:5]], carve=carve)
    log(f"Golgi: lumen {lum:.3f} um3, envelope {envv:.3f} um3, area {area:.1f} um2, {ncomp} lumen pieces ({time.time() - t0:.0f} s)")
    out = dict(golgi=bricks(mid, lo, H, BAND, BAND), golgi_env=bricks(env, lo, H, BAND, BAND))
    ie2, de2, nbE = splice_box(*ER, b0, er2); in2, dn2, nbN = splice_box(*EN, b0, en1)
    out["er"] = (np.r_[ER[0], 0.0, float(len(ie2))], ie2, de2); out["endo"] = (np.r_[EN[0], 0.0, float(len(in2))], in2, dn2)
    rep["er"]["bricks_changed"] = nbE; rep["endosomes"]["bricks_changed"] = nbN
    rep["edit_box"] = dict(lo_model_nm=(O + b0 * h).tolist(), nodes=list(shp), h_nm=h)
    out["report"] = rep
    return out


def _gic_rule(rules):
    """label_rule with the section-gated GIC row replaced by the golgi_env row (same position)"""
    out = [copy.deepcopy(GIC_RULE) if any(c.get("has_section") == "golgi_cis" for c in r.get("if", [])) else copy.deepcopy(r)
           for r in rules]
    assert GIC_RULE in out, "parent label_rule has no golgi_cis GIC row"
    return out


def main(source, src="{geom_root}/jurkat/em_cell1_v8r", geometry_id="em_cell1_v9g", report=None):
    from wholecell.build import git_info
    from wholecell.config import REPO, load_site
    from wholecell.geometry import cellgeom
    t0 = time.time()
    site = load_site()
    src = src.format(**site); source = os.path.abspath(source.format(**site))
    cell = cellgeom.load(src)
    man0 = cell.manifest; msha0 = cell.manifest_sha256
    assert "golgi_env" not in man0["fields"] and ENV_SLOT not in man0["engine"]["field_slots"].values()
    S = json.load(open(os.path.join(source, "golgi_source.json")))
    res = integrate(cell, source, log=lambda m: print(m, flush=True))
    rep = res.pop("report")
    del cell
    if geometry_id == "dry":                               # report only (no package)
        if report:
            json.dump(rep, open(report, "w"), indent=1, default=float)
        print(json.dumps(rep, indent=1, default=float), flush=True)
        return None, rep
    dest = os.path.join(site["geom_root"], man0["cell_id"], geometry_id)
    w = cellgeom.PackageWriter(dest)
    # carry the parent (cp -a: bytes, modes, mtimes), then replace / add / remove this step's files
    subprocess.run(["cp", "-a", src + "/.", w.tmp + "/"], check=True)
    changed = ("fields/golgi.npz", "fields/er.npz", "fields/endo.npz", "sections/golgi_cis.npz")
    for rel in ("manifest.json", "validation.json") + changed:
        os.remove(os.path.join(w.tmp, rel))
    for rel, meta in man0["files"].items():                 # everything else byte-identical to the parent
        if rel not in changed:
            assert cellgeom.sha256_file(os.path.join(w.tmp, rel)) == meta["sha256"], rel
    w.fields = copy.deepcopy(man0["fields"])
    prov = dict(source=os.path.relpath(source, site["data_root"]), source_format=S["format"],
                source_json_sha256=_sha(os.path.join(source, "golgi_source.json")), source_provenance=S["provenance"],
                step="toolkits/em/jgolgi_place.py", rules=rep["rules"])
    for name, slot, desc in (("golgi", man0["fields"]["golgi"]["slot"], "Golgi cisternal membrane midsurface (" + S["description"] + ")"),
                             ("golgi_env", ENV_SLOT, "Golgi stack envelope (contains the lumen); label golgi_intercisternal outside the lumen")):
        h10, idx, data = res[name]
        cellgeom.write_field_npz(w.path(f"fields/{name}.npz"), h10[:10], idx, data, dtype=np.float32)
        w.fields[name] = dict(slot=int(slot), file=f"fields/{name}.npz", dtype="float32", h_nm=float(h10[3]), brick=int(h10[7]),
                              origin_nm=[float(x) for x in h10[:3]], bricks=[int(x) for x in h10[4:7]],
                              clamp_in_nm=float(h10[8]), clamp_out_nm=float(h10[9]), bricks_stored=int((idx >= 0).sum()),
                              sign="negative inside", description=desc, band_nm=[float(h10[8]), float(h10[9])],
                              provenance=dict(prov, source_file=S["fields"][name]["file"], source_md5=S["fields"][name]["md5"]))
    w.fields["golgi"]["replaces"] = f"procedural ribbon blob (jgolgi_ribbon.py) + cisternae section golgi_cis (jgolgi.py) of {man0['package_id']}"
    for name in ("er", "endo"):
        h10, idx, data = res[name]
        cellgeom.write_field_npz(w.path(f"fields/{name}.npz"), h10[:10], idx, data, dtype=np.float32)
        w.fields[name]["bricks_stored"] = int((idx >= 0).sum())
        key = "endosomes" if name == "endo" else "er"
        w.fields[name]["golgi_edit"] = dict(step="toolkits/em/jgolgi_place.py", parent=man0["package_id"],
                                            rule=("removed within ER_CLR of the Golgi stack envelope; cut-off pieces < ER_FRAG_MIN_UM3 dropped"
                                                  if name == "er" else "endosome objects with > ENDO_FRAC of their volume inside the Golgi envelope removed whole"),
                                            bricks_changed=rep[key]["bricks_changed"], edit_box=rep["edit_box"])
    w.sections = {k: copy.deepcopy(v) for k, v in man0["sections"].items() if k != "golgi_cis"}
    w.pores_meta = copy.deepcopy(man0["pores"])
    for name, L in man0["layers"].items():
        L = copy.deepcopy(L); L["depends_on"] = None; L["carried_from"] = man0["package_id"]
        w.layers[name] = L
    man = {k: copy.deepcopy(man0[k]) for k in ("description", "organism", "cell_line", "source", "frame", "domain",
                                               "labels", "membranes", "label_rule", "validation_waivers")}
    man.update(cell_id=man0["cell_id"], geometry_id=geometry_id)
    man["validation_waivers"]["eikonal"] = (
        "field golgi only: the cisternal midsurface SDF of a lamellar EM Golgi sampled at 8 nm has medial ridges between "
        "cisternae ~20-25 nm apart inside the +-48 nm test band (median |grad| ~0.88 in the golgi_source_v1 field "
        "itself, before any trimming); every other field passes (see checks.eikonal.fields)")
    man["description"] += ("; Golgi from a golgi_source_v1 (" + S["provenance"].get("kind", "") + "), stack envelope field golgi_env, "
                           "no procedural cisternae; ER and endosomes trimmed around the Golgi (toolkits/em/jgolgi_place.py)")
    man["engine"] = copy.deepcopy(man0["engine"])
    man["engine"]["field_slots"]["golgi_env"] = ENV_SLOT
    man["engine"]["params_notes"] = {"CIS_CLR": f"unused since {geometry_id} (no golgi_cis section); kept so the engine parameter vector is unchanged"}
    for m in man["membranes"]:
        if m["name"] == "GOLGI":
            m["derivation"] = "golgi (cisternal membrane midsurface of a golgi_source_v1)"
    man["label_rule"] = _gic_rule(man0["label_rule"])
    for L in man["labels"]:
        if L["name"] == "golgi_intercisternal":
            L["description"] = "cytosol between cisternae inside a Golgi stack envelope (field golgi_env < 0, not lumen)"
    summ = json.loads(json.dumps(man0["summary"]))
    g = rep["golgi"]; meas = S.get("measures", {})
    summ["golgi"] = dict(vol_sdf_um3=round(g["lumen_um3"], 3), area_um2=round(g["membrane_area_um2_mc8nm"], 1),
                         lumen_pieces=g["lumen_pieces"], golgi_seg_um3=meas.get("golgi_seg_um3"),
                         expected_area_um2=meas.get("expected_area_um2"), expected_area_rule=meas.get("expected_area_rule"),
                         method="8 nm nodes: lumen = golgi < 0; area = marching cubes of the midsurface at 8 nm",
                         carve=g["carve"], uncut=rep["uncut"], source=prov["source"],
                         replaced=dict(man0["summary"]["golgi"], note=f"procedural blob of {man0['package_id']}"))
    summ["golgi_env"] = dict(vol_sdf_um3=round(g["envelope_um3"], 3), intercisternal_um3=round(g["intercisternal_um3"], 3))
    for name, key in (("er", "er"), ("endo", "endosomes")):
        r = rep[key]; dv = r["vol_after_um3"] - r["vol_before_um3"]; da = r["area_after_um2"] - r["area_before_um2"]
        old = summ[name]
        summ[name] = dict(old, vol_sdf_um3=round(old["vol_sdf_um3"] + dv, 2), area_um2=round(old["area_um2"] + da, 1),
                          bricks_stored=w.fields[name]["bricks_stored"],
                          golgi_edit=dict({k: v for k, v in r.items() if not isinstance(v, list)}, vol_delta_um3=round(dv, 4),
                                          area_delta_um2=round(da, 2), before=dict(vol_sdf_um3=old["vol_sdf_um3"], area_um2=old["area_um2"])))
    man["summary"] = summ
    gi = git_info()
    man["generator"] = {"toolkit": "toolkits/em/jgolgi_place.py", "repo_commit": gi["commit"], "dirty": gi["dirty"],
                        "parent": {"package_id": man0["package_id"], "manifest_sha256": msha0},
                        "method": ("cp -a of the parent; fields golgi (replaced), golgi_env (new), er / endo (bricks in the Golgi "
                                   "edit box) written; section golgi_cis removed; all other content files carried byte-identical"),
                        "golgi_source": prov, "code_sha256": {f: _sha(os.path.join(REPO, f)) for f in CODE}}
    man_new, val = w.finalize(man)
    rep.update(package=man_new["package_id"], manifest_sha256=cellgeom.sha256_file(os.path.join(dest, "manifest.json")),
               validation=dict(passed=val["pass"], failed=val.get("failed_checks"), waived=val.get("waived_failures")),
               seconds=round(time.time() - t0))
    if report:
        json.dump(rep, open(report, "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("grid",)}, indent=1, default=float), flush=True)
    return man_new, val


if __name__ == "__main__":
    main(*sys.argv[1:5])
