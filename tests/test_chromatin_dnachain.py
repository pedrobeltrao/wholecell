# new in wholecell (next build, 2026-12-06)
"""Tests of the shared nucleosome placement (wholecell/chromatin/dnachain.py) and the relaxation hook (relax.py):

    python tests/test_chromatin_dnachain.py        (or pytest tests/test_chromatin_dnachain.py; ~1 min with compilation)

  reproducible     the same seed gives bit-identical chains, another seed a different one
  round1           closed mode (u0 = 0) reproduces the round-1 prototype bit for bit (fixture round1_closed.npz)
  connectivity     every link is exact: polyline [exit bp of i, beads ...] has segment lengths 0.34 nm x bp, its last
                   bead is the entry bp of i+1 (open / closed ends at bp u0 / NB - u0 of the two-state rule)
  clashes          no core-core, linker-core (outside the attachment exclusion) or linker-linker overlap
  junction         a chain grown in two regions (the second from the FIXED last nucleosome of the first, its last link
                   inserted as link -1) is continuous and clash-free across the junction
  sanitize         sanitize_1d gives every linker >= lmin with the least shift; no-op on clean maps
  relax_identity   the relaxation hook returns its input until an implementation is registered
  h1_rule          the shared linker-histone occupancy rule: class precedence and weights (Jurkat s4), budget scaling
  h1_place         one linker histone on every flagged nucleosome, on its dyad, clear of everything but its own core
                   and the first H1_SKIP nm of its linkers
"""
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from wholecell.chromatin import dnachain as D  # noqa: E402
from wholecell.chromatin import relax as RX    # noqa: E402

FIX = os.path.join(REPO, "tests", "data", "chromatin")
SEED = 7
PARAMS = dict(D.PARAMS["jurkat"])


def synthetic(n, seed=3):
    """linker bp (40-70), a smooth wandering guide (~10 nm per nucleosome) and an all-allowed field"""
    rng = np.random.default_rng(seed)
    lbp = rng.integers(40, 71, n - 1)
    s = np.arange(n) * 1.0
    guide = np.c_[60 * np.cos(s / 40.0), 60 * np.sin(s / 40.0), 2.0 * s]
    lo = guide.min(0) - 300; hi = guide.max(0) + 300; h = 20.0
    shp = tuple(np.ceil((hi - lo) / h).astype(int) + 1)
    field = (lo, h, np.ones(shp, np.uint8), np.full(shp, 999.0, np.float32))
    return lbp, guide, field


def geom():
    return D.load_geometry(os.path.join(FIX, "nucleosome_1kx5.npz"))


def grow(n=150, u0=None, seed=SEED, **kw):
    lbp, guide, field = synthetic(n)
    return D.run(seed, lbp, guide, field, np.zeros((0, 3)), np.zeros((0, 3)), PARAMS, geom(), u0=u0, **kw), lbp, guide, field


def check_connectivity(res, lbp, g, tol=1e-6):
    FP = g["FP"]; NB = len(FP) - 1
    pos, Rm, boff, B, sb = res["pos"], res["Rm"], res["boff"], res["beads"].astype(np.float64), res["beads_sb"]
    n = len(pos); end = np.r_[boff[1:], len(B)]
    uo, ui = res["unwrap_out"], res["unwrap_in"]
    for k in range(n - 1):
        if res["level"][k] >= 3:
            continue
        P = np.vstack([Rm[k] @ FP[NB - uo[k]] + pos[k], B[boff[k]:end[k]]])
        seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
        assert np.allclose(seg, D.RISE * sb[boff[k]:end[k]], atol=1e-4), (k, seg[:5])     # beads are float32
        entry = Rm[k + 1] @ FP[ui[k]] + pos[k + 1]
        assert np.linalg.norm(P[-1] - entry) < 1e-3, (k, np.linalg.norm(P[-1] - entry))
        assert sb[boff[k]:end[k]].sum() == lbp[k] + 1 + uo[k] + ui[k]
        assert uo[k] >= res["u0"][k] and ui[k] >= res["u0"][k + 1]


def check_clashes(res, g):
    from scipy.spatial import cKDTree
    pos, Rm = res["pos"], res["Rm"]; n = len(pos)
    C = (np.einsum("nij,sj->nsi", Rm, g["sph"]) + pos[:, None]).reshape(-1, 3); own = np.repeat(np.arange(n), len(g["sph"]))
    tol = D.TOL
    pr = cKDTree(C).query_pairs(2 * D.R_SPH - tol, output_type="ndarray")
    assert not np.any(own[pr[:, 0]] != own[pr[:, 1]]), "core-core overlap"
    B = res["beads"].astype(np.float64); boff = res["boff"]; nb_ = len(B)
    lid = np.zeros(nb_, np.int64)
    for k in range(n - 1):
        lid[boff[k]:(boff[k + 1] if k + 1 < n else nb_)] = k
    lid[boff[n - 1]:] = n - 2
    sb = res["beads_sb"].astype(np.int64)
    sA = np.zeros(nb_); sB = np.zeros(nb_)
    for k in range(n - 1):
        a, b = boff[k], (boff[k + 1] if k + 1 < n else nb_)
        c = np.cumsum(sb[a:b]) * D.RISE; sA[a:b] = c; sB[a:b] = c[-1] - c if b > a else 0
    # bead - core: own flanking cores within EXCL of contour are exempt
    T = cKDTree(C)
    for i, js in enumerate(T.query_ball_point(B, D.R_SPH + D.R_BEAD - tol)):
        for j in js:
            o = own[j]
            if (o == lid[i] and sA[i] < D.EXCL) or (o == lid[i] + 1 and sB[i] < D.EXCL):
                continue
            raise AssertionError(f"bead {i} (link {lid[i]}) in core {o}")
    pr = cKDTree(B).query_pairs(2 * D.R_BEAD - tol, output_type="ndarray")
    i, j = pr[:, 0], pr[:, 1]
    same = (lid[i] == lid[j]) & (np.abs(sA[i] - sA[j]) < 3.5)
    adj = (np.abs(lid[i] - lid[j]) == 1)
    lo_ = np.where(lid[i] < lid[j], i, j); hi_ = np.where(lid[i] < lid[j], j, i)
    adj_ok = adj & (sB[lo_] < D.EXCL) & (sA[hi_] < D.EXCL)
    assert not np.any(~same & ~adj_ok), "linker-linker overlap"


def test_reproducible():
    a, *_ = grow(120)
    b, *_ = grow(120)
    c, *_ = grow(120, seed=SEED + 1)
    assert np.array_equal(a["pos"], b["pos"]) and np.array_equal(a["beads"], b["beads"]) and np.array_equal(a["quat"], b["quat"])
    assert not np.array_equal(a["pos"], c["pos"])


def test_round1():
    z = np.load(os.path.join(FIX, "round1_closed.npz"))
    a, *_ = grow(150, u0=np.zeros(150, np.int64))
    # positions to 1e-9 nm (floating-point summation order differs between machines by ~1e-12); beads and levels exact
    assert np.allclose(a["pos"], z["pos"], rtol=0, atol=1e-9) and np.array_equal(a["beads"], z["beads"]) and np.array_equal(a["level"], z["level"])


def test_connectivity_and_clashes():
    g = geom()
    rng = np.random.default_rng(1)
    u0 = D.u0_two_state(rng.random(200) < 0.8)
    res, lbp, guide, field = grow(200, u0=u0)
    assert res["counters"]["links_done"] == 199 and res["counters"]["free_placements"] == 0
    check_connectivity(res, lbp, g)
    check_clashes(res, g)
    k = np.flatnonzero(res["level"] == 0)
    assert np.all(res["unwrap_out"][k] == u0[k]) and np.all(res["unwrap_in"][k] == u0[k + 1])


def test_junction():
    g = geom()
    n = 160; m = 80
    lbp, guide, field = synthetic(n)
    u0 = D.u0_two_state(np.arange(n) % 5 != 0)
    a = D.run(SEED, lbp[:m - 1], guide[:m], field, np.zeros((0, 3)), np.zeros((0, 3)), PARAMS, g, u0=u0[:m])
    k = m - 2                                                     # last link of region 1 (m-2 -> m-1)
    lb = a["beads"][a["boff"][k]:]
    tot = lbp[k] + 1 + a["unwrap_out"][k] + a["unwrap_in"][k]
    # region 2 = nucleosomes m-1 .. n-1, nucleosome 0 fixed; region 1 (cores + other beads) as obstacles
    C = a["pos"][:m - 1]; Nn = a["Rm"][:m - 1]                     # exact cores of the placed region
    b = D.run(SEED + 1, lbp[m - 1:], guide[m - 1:], field, C, Nn, PARAMS, g, u0=u0[m - 1:],
              obstacle_beads=a["beads"][:a["boff"][k]], first=(a["Rm"][m - 1], a["pos"][m - 1]), prev_link=(lb, a["beads_sb"][a["boff"][k]:], tot))
    assert np.allclose(b["pos"][0], a["pos"][m - 1]) and np.allclose(b["Rm"][0], a["Rm"][m - 1])
    # merge and check the whole chain
    res = dict(pos=np.vstack([a["pos"], b["pos"][1:]]), Rm=np.vstack([a["Rm"], b["Rm"][1:]]), beads=np.vstack([a["beads"], b["beads"]]),
               beads_sb=np.r_[a["beads_sb"], b["beads_sb"]], boff=np.r_[a["boff"][:m - 1], len(a["beads"]) + b["boff"]],
               level=np.r_[a["level"], b["level"]], unwrap_out=np.r_[a["unwrap_out"], b["unwrap_out"]],
               unwrap_in=np.r_[a["unwrap_in"], b["unwrap_in"]], u0=u0)
    assert len(res["boff"]) == n and len(res["level"]) == n - 1
    check_connectivity(res, lbp, g)
    check_clashes(res, g)


def test_sanitize():
    bp = np.array([0, 100, 250, 500, 640])                      # overlapping dyads (linkers < 0)
    s = D.sanitize_1d(bp, 5)
    assert np.all(np.diff(s) - 147 >= 5)
    clean = np.cumsum(np.r_[0, np.full(20, 200)])
    assert np.array_equal(D.sanitize_1d(clean, 5), clean)
    assert np.array_equal(D.sanitize_1d(clean[::-1], 5), clean[::-1])


def test_relax_identity():
    a, lbp, guide, field = grow(60)
    out, diag = RX.relax(a, geom(), guide, np.zeros((0, 3)), np.zeros((0, 3)), field)
    assert diag["impl"] == "identity" and out is a


def test_h1_rule():
    prom = np.array([1, 1, 0, 0, 0, 0], bool); body = np.array([1, 0, 1, 0, 0, 0], bool)
    sil = np.array([1, 0, 1, 1, 0, 0], bool); eu = np.array([1, 0, 0, 1, 1, 0], bool)
    w = D.h1_weights(prom, body, sil, eu)
    assert np.allclose(w, [0.3, 0.3, 0.7, 1.0, 0.8, 0.95])
    p = D.h1_probability(np.full(1000, 0.8), 300)
    assert np.allclose(p, 0.3)
    f = D.h1_bound(D.h1_probability(D.h1_weights(*(np.zeros(20000, bool),) * 3, np.ones(20000, bool)), 2000), np.random.default_rng(1))
    assert abs(f.mean() - 0.1) < 0.01


def test_h1_place():
    from scipy.spatial import cKDTree
    g = geom()
    n = 120
    rng = np.random.default_rng(2)
    bound = rng.random(n) < 0.5
    res, lbp, guide, field = grow(n, u0=D.u0_two_state(bound))
    B = res["beads"].astype(np.float64); boff = np.r_[res["boff"], len(B)]
    lid = np.repeat(np.arange(n - 1), np.diff(boff)[:n - 1])
    sb = res["beads_sb"].astype(np.float64)
    sA = np.zeros(len(B)); sB = np.zeros(len(B))
    for k in range(n - 1):
        c = np.cumsum(sb[boff[k]:boff[k + 1]]) * D.RISE; sA[boff[k]:boff[k + 1]] = c; sB[boff[k]:boff[k + 1]] = c[-1] - c
    lo = guide.min(0) - 200; hi = guide.max(0) + 200
    G = D.new_grid(lo, hi, 6.5, n * 13 + len(B) + n * 40 + 1000)
    D.add_chain(G, res["pos"], res["Rm"], g["sph"], np.arange(n, dtype=np.int64), B, lid.astype(np.int64), sA, sB)
    hc = rng.normal(size=(20, 3)) * 1.5; hc -= hc.mean(0); hr = np.full(20, 1.0)       # a 20-sphere toy linker histone
    idx = np.flatnonzero(bound)
    hp, hR, fl = D.place_linker_histones(3, idx, idx, res["pos"], res["Rm"], g["dyad"], np.zeros(len(idx), np.int64), np.array([0, 20]),
                                         hc, hr, G, *field, D.H1_TRIES, D.H1_DMIN, D.H1_DMAX, D.H1_SKIP)
    assert len(hp) == len(idx) and fl.mean() < 0.2
    dw = np.einsum("nij,j->ni", res["Rm"][idx], g["dyad"])
    rel = hp - res["pos"][idx]
    d = np.einsum("ni,ni->n", rel, dw)
    assert np.all((d >= D.H1_DMIN - 1e-6) & (d <= D.H1_DMAX + 1e-6)) and np.allclose(np.linalg.norm(rel, axis=1), d)
    # clean poses: no sphere overlaps another core or a linker bead outside the exempt DNA
    C = (np.einsum("nij,sj->nsi", res["Rm"], g["sph"]) + res["pos"][:, None]).reshape(-1, 3); own = np.repeat(np.arange(n), len(g["sph"]))
    Tc, Tb = cKDTree(C), cKDTree(B)
    for k in np.flatnonzero(fl == 0):
        i = idx[k]; P = hR[k] @ hc.T
        P = P.T + hp[k]
        for js in Tc.query_ball_point(P, D.R_SPH + 1.0 - D.TOL - 1e-6):
            assert all(own[j] == i for j in js)
        for js in Tb.query_ball_point(P, D.R_BEAD + 1.0 - D.TOL - 1e-6):
            assert all((lid[j] == i - 1 and sB[j] < D.H1_SKIP) or (lid[j] == i and sA[j] < D.H1_SKIP) for j in js)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f(); print(name, "ok", flush=True)
