# new in wholecell (next build, 2026-12-06): yeast arm of the DNA-constrained nucleosome placement (chromatin review
# 2026-12-05, prototype round 2, approved by P. Beltrao). Called by yeast.rabl_chromatin after the fibre walk.
"""DNA-constrained placement of the yeast arm nucleosomes (replaces the random positions / quaternions of the fibre walk).

Per arm segment (fibre-walk segment c, walk order = genome order), the shared grower wholecell.chromatin.dnachain
grows the nucleosome chain with real linker DNA:
  guide      the fibre-walk backbone point at which each nucleosome was placed (pack3d.fiber_walks, PORT PATCH 10),
             smoothed along the segment (Gaussian, GUIDE_SIGMA = 15 nucleosomes, as the prototype's guide): the raw
             backbone jumps back to the last nucleosome whenever the walk got stuck (up to the 60 nm fibre radius) and
             restarts at breaks; unsmoothed, the jumps forced 48 % of the links into escalation (2026-12-06 check run)
  1D         the measured dyads of the walk's nucleosomes (nucleosome map), sanitize_1d(lmin = 5 bp): overlapping dyads
             (18 % of map linkers < 0) shifted by the least amount; linker bp = |dyad step| - 147
  states     two states by the linker-histone rule shared with Jurkat (dnachain.h1_weights / h1_probability): weight by
             chromatin state (active promoter = dyad within 1 kb of the TSS of a Pol II-occupied gene (Pelechano 2010
             run-on, as yeast.pol2), gene body of such a gene, silent = Sir3-bound (silent_chromatin.sir_bound), else
             euchromatin), scaled to the HHO1 copies of the inventory; bound = closed (u0 = 0), else open (U_OPEN bp).
             yeast.linker_histone (below) then places one HHO1 on every bound nucleosome left after the thinning by
             yeast.pol2 / yeast.origins, and takes those copies out of the free HHO1 pool
  geometry   the library nucleosome entry itself (beads + kind with its DNA, the v9 1ID3 frame): its quaternions are the
             entry's frame, its DNA ends are where the linkers attach
  parameters dnachain.PARAMS["yeast"] (K 48, leash 60 nm = the fibre radius, sigma 30 nm)
  volume     8 nm field over the nucleus: allowed = nucleoplasm label; clearance = distance to the nearest membrane
             - HALF (bilayer half thickness), and outside the nucleolus sphere
  obstacles  the spheres placed before the chromatin (NPCs, spindle) and every arm segment grown before
  relax      without params.relax (yeast.yaml): wholecell.chromatin.relax hook per segment (identity until an
             implementation is registered), as before. With params.relax (next build, 2026-12-07; the rabl_chromatin
             builder's params, e.g. {impl: wholecell.chromatin.relax_gpu, python: "{yeast_python}"}): all segments are grown
             first, then relaxed together in ONE relax.relax_batch call as one chain with breaks (level 3, no DNA between
             segments), so every arm sees every other arm; fixed = the first and last nucleosome of each segment (as the
             per-segment hook); field = the nucleus field with the non-chromatin obstacle spheres (NPCs, spindle,
             kinetochores: OC / OR, which the grower avoided exactly) folded into the clearance (distance to the nearest
             sphere surface; the relaxation has no sphere obstacles of its own).
Outputs (pre): nuc_pos, nuc_q (entry frame), nuc_brk (segment starts + links placed freely, i.e. not physical),
nuc_link_level (per nucleosome: level of the link to the next one, -1 at segment ends), nuc_bp_placed (sanitised dyads),
nuc_guide (the guide point of each nucleosome; the relaxation's coarse path), nuc_h1 (bound flag),
nucdna_pts / nucdna_off (linker DNA polyline of link i = nucleosome i -> i+1: the exit-bp point of i, then the 3-bp
bead centres, the last = the entry-bp point of i+1; empty for segment ends and free placements; nucdna_off has
n + 1 entries, so the nucleosome thinning of later builders can drop links with their nucleosomes).
"""
import time

import numba as nb
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from wholecell.chromatin import dnachain as D
from wholecell.chromatin import relax as RX
from wholecell.registry import register

FH = 8.0
LMIN = 5
GUIDE_SIGMA = 15.0


def nucleus_field(cell, c3, glo, ghi, log=print):
    """(flo, fh, fok, fcl) on an 8 nm grid over [glo, ghi]"""
    ax = [np.arange(glo[a], ghi[a] + FH, FH) + 0.5 * FH for a in range(3)]
    a = cell.args(glo, ghi, margin=200.0)
    G = a[0]
    nlc, nlr = np.asarray(G[7:10], np.float64), float(G[10])
    ok = np.zeros(tuple(len(x) for x in ax), np.uint8); cl = np.zeros(ok.shape, np.float32)
    ys, zs = ax[1], ax[2]
    Y, Z = np.meshgrid(ys, zs, indexing="ij")
    for i0 in range(0, len(ax[0]), 16):
        xs = ax[0][i0:i0 + 16]
        lab = c3.label_grid(xs, ys, zs, *a)
        mg = c3.mem_grid(xs, ys, zs, *a)
        md = np.abs(mg).min(0) - c3.HALF
        dnl = np.sqrt((xs[:, None, None] - nlc[0]) ** 2 + (Y[None] - nlc[1]) ** 2 + (Z[None] - nlc[2]) ** 2) - nlr
        ok[i0:i0 + 16] = lab == c3.NUCP
        cl[i0:i0 + 16] = np.minimum(md, np.where(dnl > 0, dnl, -1.0))
    log(f"chromatin field: {ok.shape} at {FH} nm, nucleoplasm {ok.mean():.3f}")
    return (np.asarray(glo, np.float64) + 0.0, FH, ok, cl)


def yeast_states(ctx, chain, bp):
    """per nucleosome (chain = genome_map segment index, bp = dyad): active promoter, gene body, silent (bool arrays)"""
    gm, pol2, sc = ctx.mod("genome_map"), ctx.mod("pol2"), ctx.mod("silent_chromatin")
    segs = gm.segments()
    chrom = np.array([segs[int(c)][0] + 1 for c in chain], np.int64)
    p = pd.read_excel(pol2.PELECHANO_F, header=0).iloc[:, [0, 9]]; p.columns = ["orf", "pol"]
    p["pol"] = pd.to_numeric(p.pol, errors="coerce")
    expressed = set(p[p.pol > 0].orf)
    s = pd.read_csv(pol2.SGD_F, sep="\t", header=None, usecols=[1, 3, 8, 9, 10, 11], names=["type", "orf", "chrom", "a", "b", "strand"])
    s = s[(s.type == "ORF") & s.chrom.astype(str).str.isdigit() & s.orf.isin(expressed)].drop_duplicates("orf")
    s = s.astype({"chrom": int, "a": int, "b": int})
    prom = np.zeros(len(bp), bool); body = np.zeros(len(bp), bool)
    for c, g in s.groupby("chrom"):
        m = np.flatnonzero(chrom == c)
        if not len(m):
            continue
        x = np.asarray(bp)[m]
        tss = np.sort(g.a.values)                     # SGD start coordinate = TSS side on either strand
        j = np.clip(np.searchsorted(tss, x), 1, len(tss) - 1)
        prom[m] = np.minimum(np.abs(x - tss[j]), np.abs(x - tss[j - 1])) <= 1000
        lo = np.minimum(g.a.values, g.b.values); hi = np.maximum(g.a.values, g.b.values); o = np.argsort(lo); lo, hi = lo[o], hi[o]
        hmax = np.maximum.accumulate(hi)
        k = np.searchsorted(lo, x, side="right") - 1
        body[m] = (k >= 0) & (x <= hmax[np.clip(k, 0, None)])
    silent = np.asarray(sc.sir_bound(chrom, np.asarray(bp)), bool)
    return prom, body, silent


def h1_flags(ctx, chain, bp, seed, lib_id="HHO1"):
    """bound flag per arm nucleosome by the shared rule; budget = the inventory copies of the linker histone"""
    prom, body, silent = yeast_states(ctx, chain, bp)
    e = ctx.exp3
    budget = float(e.loc[e.lib_id == lib_id, "expected"].sum())
    w = D.h1_weights(prom, body, silent, np.ones(len(bp), bool))
    p = D.h1_probability(w, budget)
    flag = D.h1_bound(p, np.random.default_rng(seed))
    info = dict(lib_id=lib_id, budget=round(budget, 1), expected=round(float(p.sum()), 1), flagged=int(flag.sum()),
                frac_promoter=round(float(prom.mean()), 4), frac_body=round(float((body & ~prom).mean()), 4),
                frac_silent=round(float((silent & ~prom & ~body).mean()), 4))
    return flag, info


@nb.njit(cache=True)
def _sphere_clearance(fcl, flo, fh, C, R, reach):
    """fcl = min(fcl, |x - c| - r) on the grid cells within r + reach of each sphere (cell centres flo + (i + 0.5) fh)"""
    nx, ny, nz = fcl.shape
    for s in range(C.shape[0]):
        rr = R[s] + reach
        i0 = max(int((C[s, 0] - rr - flo[0]) / fh), 0); i1 = min(int((C[s, 0] + rr - flo[0]) / fh) + 1, nx - 1)
        j0 = max(int((C[s, 1] - rr - flo[1]) / fh), 0); j1 = min(int((C[s, 1] + rr - flo[1]) / fh) + 1, ny - 1)
        k0 = max(int((C[s, 2] - rr - flo[2]) / fh), 0); k1 = min(int((C[s, 2] + rr - flo[2]) / fh) + 1, nz - 1)
        for i in range(i0, i1 + 1):
            x = flo[0] + (i + 0.5) * fh - C[s, 0]
            for j in range(j0, j1 + 1):
                y = flo[1] + (j + 0.5) * fh - C[s, 1]
                for k in range(k0, k1 + 1):
                    z = flo[2] + (k + 0.5) * fh - C[s, 2]
                    d = np.sqrt(x * x + y * y + z * z) - R[s]
                    if d < fcl[i, j, k]:
                        fcl[i, j, k] = d


def field_with_spheres(field, OC, OR, reach=3 * FH):
    """the relaxation field: clearance also = distance to the nearest obstacle sphere surface (within reach)"""
    flo, fh, fok, fcl = field
    cl = np.array(fcl, np.float32, copy=True)
    if len(OC):
        _sphere_clearance(cl, np.asarray(flo, np.float64), float(fh), np.ascontiguousarray(OC, np.float64),
                          np.ascontiguousarray(OR, np.float64), float(reach))
    return (flo, fh, fok, cl)


def combined_chain(parts):
    """one chain of all segments (res dicts in order) with a non-physical link (level 3, no beads) between segments"""
    keys_n = ("pos", "Rm", "quat", "u0"); keys_b = ("beads", "beads_t", "beads_u", "beads_sb")
    out = {k: np.concatenate([np.asarray(r[k]) for r in parts]) for k in keys_n + keys_b}
    lev, uo, ui, lbp, boff, fixed = [], [], [], [], [], []
    nb0 = 0
    for c, r in enumerate(parts):
        m = len(r["pos"]); B = len(r["beads"])
        bo = np.asarray(r["boff"], np.int64)[:m - 1] + nb0
        boff.append(np.r_[bo, nb0 + B]); nb0 += B
        f = np.zeros(m, bool); f[0] = f[-1] = True; fixed.append(f)
        last = c == len(parts) - 1
        lev.append(np.r_[np.asarray(r["level"])[:m - 1], [] if last else [3]])
        uo.append(np.r_[np.asarray(r["unwrap_out"])[:m - 1], [] if last else [0]])
        ui.append(np.r_[np.asarray(r["unwrap_in"])[:m - 1], [] if last else [0]])
        lbp.append(np.r_[np.asarray(r["linker_bp"])[:m - 1], [] if last else [0]])
    out.update(level=np.concatenate(lev).astype(np.asarray(parts[0]["level"]).dtype),
               unwrap_out=np.concatenate(uo).astype(np.int64), unwrap_in=np.concatenate(ui).astype(np.int64),
               linker_bp=np.concatenate(lbp).astype(np.int64), boff=np.concatenate(boff).astype(np.int64))
    return out, np.concatenate(fixed)


def split_chain(rel, parts):
    """the relaxed combined chain back into per-segment res dicts (poses, frames and beads replaced)"""
    outs = []; n0 = 0; b0 = 0
    for r in parts:
        m = len(r["pos"]); B = len(r["beads"])
        o = dict(r)
        for k in ("pos", "Rm", "quat"):
            o[k] = np.asarray(rel[k])[n0:n0 + m]
        for k in ("beads", "beads_t", "beads_u"):
            o[k] = np.asarray(rel[k])[b0:b0 + B]
        outs.append(o); n0 += m; b0 += B
    return outs


def place_arms(ctx, li_nuc, glo, ghi, OC, OR, chain, bb, nuc_bp, seed, log=print, relax=None):
    c3 = ctx.mod("cell3d"); wc3d = ctx.mod("wc3d")
    lid = str(ctx.lp["ids"][li_nuc])
    z = np.load(f"{wc3d.LIB}/{lid}.npz")
    geom = D.nucleosome_geometry(z["beads"], z["kind"])
    assert len(geom["FP"]) >= 140, f"{lid}: nucleosome entry without its DNA ({len(geom['FP'])} bp)"
    t0 = time.time()
    field = nucleus_field(ctx.cell, c3, glo, ghi, log)
    params = dict(D.PARAMS["yeast"])
    n = len(chain)
    h1, h1info = h1_flags(ctx, chain, nuc_bp, seed + 1000)
    log(f"linker histone flags (shared rule): {h1info}")
    pos = np.zeros((n, 3), np.float64); quat = np.zeros((n, 4), np.float64); nrm = np.zeros((n, 3)); Rall = np.zeros((n, 3, 3))
    brk = np.zeros(n, np.int8); level = np.full(n, -1, np.int8); bp_placed = np.zeros(n, np.int64)
    link_pts = [np.zeros((0, 3), np.float32)] * n
    done = np.zeros(n, bool); beads_all = []; nlev = np.zeros(4, np.int64); stats = []
    guide_all = np.zeros((n, 3))
    parts = []

    def _store(res, idx):
        m = len(idx)
        pos[idx] = res["pos"]; quat[idx] = res["quat"]; nrm[idx] = np.einsum("nij,j->ni", res["Rm"], geom["nrm"]); Rall[idx] = res["Rm"]
        lev = res["level"]; level[idx[:-1]] = lev
        brk[idx[0]] = 1; brk[idx[1:]] = (lev >= 3).astype(np.int8)
        ep = D.exit_points(res["pos"], res["Rm"], geom, res["unwrap_out"])
        B = res["beads"]; bo = np.r_[res["boff"], len(B)]
        for k in range(m - 1):
            if lev[k] < 3 and bo[k + 1] > bo[k]:
                link_pts[idx[k]] = np.vstack([ep[k:k + 1], B[bo[k]:bo[k + 1]]]).astype(np.float32)

    for c in np.unique(chain):
        idx = np.flatnonzero(chain == c)
        if len(idx) == 0:
            continue
        guide = gaussian_filter1d(np.asarray(bb[idx], np.float64), GUIDE_SIGMA, axis=0, mode="nearest")
        guide_all[idx] = guide
        bp = D.sanitize_1d(np.asarray(nuc_bp[idx], np.int64), LMIN)
        bp_placed[idx] = bp
        lbp = np.abs(np.diff(bp)) - 147
        u0 = D.u0_two_state(h1[idx])
        lo = guide.min(0) - 150 - params["LEASH"]; hi = guide.max(0) + 150 + params["LEASH"]
        prev = np.flatnonzero(done)
        sel = prev[np.all((pos[prev] > lo - 20) & (pos[prev] < hi + 20), 1)]
        ob = np.concatenate(beads_all) if beads_all else np.zeros((0, 3), np.float32)
        ob = ob[np.all((ob > lo - 20) & (ob < hi + 20), 1)]
        ks = np.all((OC > lo - 20) & (OC < hi + 20), 1)
        res = D.run(seed + int(c), lbp, guide, field, pos[sel], Rall[sel], params, geom, u0=u0,
                    obstacle_beads=ob, obstacle_spheres=(OC[ks], OR[ks]), box=(lo, hi))
        if relax is None:
            out, diag = RX.relax(dict(res, linker_bp=lbp), geom, guide, pos[sel], nrm[sel], field, None, seed + int(c), ob)
            res = out
        else:
            res = dict(res, linker_bp=lbp); diag = dict(impl="batched after all segments")
        m = len(idx)
        if res["counters"]["links_done"] < m - 1:
            raise RuntimeError(f"segment {c}: grower stopped after {res['counters']['links_done']} of {m - 1} links")
        _store(res, idx)
        beads_all.append(res["beads"].astype(np.float32)); done[idx] = True
        lev = res["level"]
        nlev += np.bincount(lev, minlength=4)
        parts.append((idx, res, guide))
        stats.append(dict(segment=int(c), n=int(m), levels=np.bincount(lev, minlength=4).tolist(), relax=diag["impl"],
                          obstacles=int(len(sel)), backtracks=res["counters"]["backtracks"]))
    if relax is not None and parts:          # all arms in one relaxation call (one chain with breaks)
        t1 = time.time()
        comb, fixed = combined_chain([r for _, r, _ in parts])
        guide_c = np.concatenate([g for _, _, g in parts])
        fobs = field_with_spheres(field, OC, OR)
        outs, gd = RX.relax_batch([dict(res=comb, guide=guide_c, obs_pos=np.zeros((0, 3)), obs_nrm=np.zeros((0, 3)), field=fobs,
                                        seed=seed + 500, obs_beads=None, fixed=fixed)], geom, dict(relax))
        rel, rd = outs[0]
        for (idx, _, _), r in zip(parts, split_chain(rel, [r for _, r, _ in parts])):
            _store(r, idx)
        rinfo = {k: rd.get(k) for k in ("impl", "overlaps_before", "overlaps_after", "max_nuc_displacement_nm", "E_attr", "E_elastic", "sweeps", "eps")}
        rinfo.update(runtime_gpu_s=gd.get("runtime_s"), build_s=gd.get("build_s"), wall_s=round(time.time() - t1, 1), segments=len(parts),
                     fixed=int(fixed.sum()))
        log(f"chromatin relaxation (one batched call, {len(parts)} segments, {len(comb['pos'])} nucleosomes): {rinfo}")
        stats.append(dict(relax=rinfo))
        for s_ in stats:
            if "segment" in s_: s_["relax"] = rinfo["impl"]
    cnt = np.array([len(p) for p in link_pts], np.int64)
    off = np.r_[0, np.cumsum(cnt)]
    pts = np.concatenate(link_pts).astype(np.float32) if off[-1] else np.zeros((0, 3), np.float32)
    log(f"DNA-constrained arms ({lid} frame): {n} nucleosomes on {len(stats)} segments, links canonical / extra unwrap / "
        f"escalated / free {nlev.tolist()}, linker points {len(pts):,}, relax {stats[0]['relax'] if stats else '-'}, {time.time() - t0:.0f}s")
    stats.append(dict(h1=h1info))
    return dict(nuc_pos=pos.astype(np.float32), nuc_q=quat.astype(np.float32), nuc_brk=brk, nuc_link_level=level,
                nuc_bp_placed=bp_placed, nuc_h1=h1.astype(np.int8), nuc_guide=guide_all.astype(np.float32), nucdna_pts=pts, nucdna_off=off), stats


@register("preplaced", "yeast.linker_histone")
def linker_histone(ctx, params):
    """one linker histone (params.lib_id, default HHO1) on the dyad of every nucleosome flagged bound (pre nuc_h1, the
    flag the placement used for its closed stems), after the nucleosome thinning of yeast.pol2 / yeast.origins:
    dnachain.place_linker_histones against the arm chromatin (tail-free cores, linker DNA beyond H1_SKIP nm of each
    end), every other pre-placed instance and the nucleus field. The placed copies leave the free pool (exp3).
    pre: hho_pos, hho_q, li_hho, hho_nuc (nucleosome row), hho_flag (1 = least-overlap pose after H1_TRIES tries)."""
    pre, lp, exp3, log = ctx.pre, ctx.lp, ctx.exp3, ctx.log
    lib_id = params.get("lib_id", "HHO1")
    if "nuc_h1" not in pre:
        log("linker histone: no nuc_h1 flags (walk placement), nothing placed")
        return
    c3, wc3d = ctx.mod("cell3d"), ctx.mod("wc3d")
    ids = [str(x) for x in lp["ids"]]
    li = ids.index(lib_id); li_nuc = int(pre["li_nuc"])
    z = np.load(f"{wc3d.LIB}/{ids[li_nuc]}.npz")
    geom = D.nucleosome_geometry(z["beads"], z["kind"])
    pos = np.asarray(pre["nuc_pos"], np.float64); q = np.asarray(pre["nuc_q"], np.float64)
    q /= np.linalg.norm(q, axis=1, keepdims=True); Rm = D.quat_to_mat(q)
    n = len(pos)
    cn = ctx.cell.G[3:6]; rn = float(ctx.cell.G[11:14].max())
    glo = cn - rn - 80; ghi = cn + rn + 80
    t0 = time.time()
    # arm chromatin: cores (owner = row) and linker beads (owner = link row, contour from the link start / to its end)
    pts = np.asarray(pre["nucdna_pts"], np.float64); off = np.asarray(pre["nucdna_off"], np.int64)
    cnt = np.diff(off)
    keepb = np.ones(len(pts), bool); keepb[off[:-1][cnt > 0]] = False          # the first point of a link is its start, not a bead
    lid = np.repeat(np.arange(n), cnt)
    seg = np.r_[0.0, np.linalg.norm(np.diff(pts, axis=0), axis=1)]
    first = off[:-1][cnt > 0]; seg[first] = 0.0
    cs = np.cumsum(seg)
    sA = cs - cs[first[np.searchsorted(first, np.arange(len(pts)), "right") - 1]] if len(first) else cs
    tot = np.zeros(n); tot[cnt > 0] = sA[off[1:][cnt > 0] - 1]
    sB = tot[lid] - sA
    B, bl, bsa, bsb = pts[keepb], lid[keepb], sA[keepb], sB[keepb]
    gt, gp, gq = ctx.pre_instances()
    other = gt != li_nuc
    XC, XR = ctx.emit(gt[other], gp[other], gq[other], glo, ghi)
    hs = slice(int(lp["st_off"][li]), int(lp["st_off"][li + 1]))
    h_c = np.ascontiguousarray(lp["STC"][hs], np.float64); h_r = np.ascontiguousarray(lp["STR"][hs], np.float64)
    idx = np.flatnonzero(np.asarray(pre["nuc_h1"]) > 0)
    cap = n * 13 + len(B) + len(XR) + len(idx) * len(h_r) + 10000
    G = D.new_grid(glo, ghi, 6.5, cap)
    D.add_chain(G, pos, Rm, geom["sph"], np.arange(n, dtype=np.int64), np.ascontiguousarray(B), bl.astype(np.int64), bsa, bsb)
    D.add_obstacles(G, np.ascontiguousarray(XC, np.float64), np.ascontiguousarray(XR, np.float64), 3)
    flo, fh, fok, fcl = nucleus_field(ctx.cell, c3, glo, ghi, log)
    hp, hR, fl = D.place_linker_histones(ctx.seed(params.get("seed", 61)), idx, idx, pos, Rm, geom["dyad"], np.zeros(len(idx), np.int64),
                                         np.array([0, len(h_r)], np.int64), h_c, h_r, G, flo, fh, fok, fcl,
                                         D.H1_TRIES, D.H1_DMIN, D.H1_DMAX, D.H1_SKIP)
    pre.update(hho_pos=hp.astype(np.float32), hho_q=D.mats_to_quats(hR).astype(np.float32), li_hho=li,
               hho_nuc=idx.astype(np.int64), hho_flag=fl)
    m = exp3.lib_id == lib_id
    before = float(exp3.loc[m, "expected"].sum())
    exp3.loc[m, "expected"] = (exp3.loc[m, "expected"] - len(idx) * exp3.loc[m, "expected"] / max(before, 1e-9)).clip(lower=0)
    ctx.state["linker_histone"] = dict(lib_id=lib_id, bound_flagged=int(len(idx)), placed=int(len(idx)), least_overlap=int(fl.sum()),
                                       pool_before=round(before, 1), pool_after=round(float(exp3.loc[m, "expected"].sum()), 1))
    log(f"linker histone {lib_id}: {len(idx)} on flagged nucleosomes ({int(fl.sum())} least-overlap poses), free pool "
        f"{before:.0f} -> {float(exp3.loc[m, 'expected'].sum()):.0f}, {time.time() - t0:.0f}s")
