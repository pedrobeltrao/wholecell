# new in wholecell (next build, 2026-12-07)
"""Tests of the GPU chromatin relaxation (wholecell/chromatin/relax_gpu.py) through the hook API (relax.py):

    python tests/test_chromatin_relax_gpu.py      (or pytest; needs an NVIDIA GPU and the GPU env interpreter: cupy)

The tests run in the core env (no cupy) through the subprocess bridge (params python = the GPU env interpreter,
env WHOLECELL_GPU_PYTHON, default <repo>/../../conda_envs/yeast_x5/bin/python); skipped when that interpreter or a
GPU is missing.
  contract       relax.relax(params impl relax_gpu): same keys and bead counts, fixed nucleosomes unmoved, diag impl,
                 level / unwrapping / beads_sb unchanged, the chain moved
  connectivity   every link of the relaxed chain is exact (tests/test_chromatin_dnachain.check_connectivity)
  no_overlaps    overlaps after <= before (GPU count) and the explicit check (check_clashes) passes on the result
  reproducible   the same seed reproduces the run bit for bit; another queue length (QFAC / QMIN: other sets of
                 concurrent moves) gives the identical trajectory (serial equivalence); another seed differs
  batch          relax.relax_batch on two independent chains: per-item contract; identity params return the inputs
"""
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO); sys.path.insert(0, os.path.join(REPO, "tests"))

from wholecell.chromatin import relax as RX  # noqa: E402
import test_chromatin_dnachain as T          # noqa: E402

GPU_PY = os.environ.get("WHOLECELL_GPU_PYTHON") or os.path.normpath(os.path.join(REPO, "..", "..", "conda_envs", "yeast_x5", "bin", "python"))
SWEEPS = 40
PRM = dict(impl="wholecell.chromatin.relax_gpu", python=GPU_PY, SWEEPS=SWEEPS)


def _available():
    if not os.path.exists(GPU_PY):
        return False
    import subprocess
    r = subprocess.run([GPU_PY, "-c", "import cupy; cupy.zeros(1).sum()"], capture_output=True)
    return r.returncode == 0


def _skip(msg):
    try:
        import pytest
        pytest.skip(msg)
    except ImportError:
        print("SKIP", msg); raise SystemExit(0)


_CACHE = {}


def chain(seed=11, n=120):
    if seed not in _CACHE:
        u0 = np.where(np.arange(n) % 5 == 0, 10, 0).astype(np.int64)          # two states (every 5th open)
        res, lbp, guide, field = T.grow(n=n, u0=u0, seed=seed)
        res = dict(res, linker_bp=lbp)
        _CACHE[seed] = (res, lbp, guide, field)
    return _CACHE[seed]


def relax_once(seed=1, extra=None, cs=11):
    res, lbp, guide, field = chain(cs)
    fixed = np.zeros(len(res["pos"]), bool); fixed[[0, len(fixed) // 2, -1]] = True
    p = dict(PRM); p.update(extra or {})
    out, diag = RX.relax(res, T.geom(), guide, np.zeros((0, 3)), np.zeros((0, 3)), field, p, seed, None, fixed)
    return res, lbp, fixed, out, diag


def test_contract_connectivity_overlaps():
    if not _available():
        _skip(f"no GPU env interpreter with cupy / GPU ({GPU_PY})")
    res, lbp, fixed, out, diag = relax_once()
    assert sorted(out) == sorted(res)
    assert len(out["beads"]) == len(res["beads"]) and len(out["pos"]) == len(res["pos"])
    assert "impl" in diag and "relax_gpu" in diag["impl"]
    assert np.allclose(out["pos"][fixed], res["pos"][fixed], atol=1e-9)
    assert np.abs(out["pos"] - res["pos"]).max() > 0.1, "nothing moved"
    for k in ("level", "unwrap_out", "unwrap_in", "beads_sb", "u0", "boff"):
        assert np.array_equal(np.asarray(out[k]), np.asarray(res[k])), k
    assert diag["overlaps_after"] <= diag["overlaps_before"], (diag["overlaps_before"], diag["overlaps_after"])
    o = dict(out); o["Rm"] = np.asarray(out["Rm"], np.float64)
    T.check_connectivity(o, lbp, T.geom())
    T.check_clashes(o, T.geom())


def test_reproducible():
    if not _available():
        _skip("no GPU env")
    _, _, _, a, da = relax_once(seed=3)
    _, _, _, b, _ = relax_once(seed=3)
    _, _, _, c, dc = relax_once(seed=3, extra=dict(QFAC=1, QMIN=64))
    _, _, _, d, _ = relax_once(seed=4)
    for k in ("pos", "beads"):
        assert np.array_equal(a[k], b[k]), f"same seed not bit-identical ({k})"
        assert np.array_equal(a[k], c[k]), f"other queue length changed the trajectory ({k})"
    assert not np.array_equal(a["pos"], d["pos"]), "another seed gave the same chain"


def test_batch_and_identity():
    if not _available():
        _skip("no GPU env")
    items = []
    for cs in (11, 12):
        res, lbp, guide, field = chain(cs)
        items.append(dict(res=res, guide=guide, obs_pos=np.zeros((0, 3)), obs_nrm=np.zeros((0, 3)), field=field, seed=5, obs_beads=None, fixed=None))
    outs, gd = RX.relax_batch(items, T.geom(), PRM)
    assert len(outs) == 2 and gd.get("n_regions", 2) == 2
    for (o, d), it, cs in zip(outs, items, (11, 12)):
        res = it["res"]
        assert len(o["beads"]) == len(res["beads"])
        assert np.allclose(o["pos"][[0, -1]], res["pos"][[0, -1]], atol=1e-9)        # default fixed: first and last
        assert d["overlaps_after"] <= d["overlaps_before"]
        oo = dict(o); oo["Rm"] = np.asarray(o["Rm"], np.float64)
        T.check_connectivity(oo, chain(cs)[1], T.geom())
    idn, gi = RX.relax_batch(items, T.geom(), dict(impl="identity"))
    assert all(o is it["res"] for (o, _), it in zip(idn, items)) and gi["impl"] == "identity"


if __name__ == "__main__":
    for f in (test_contract_connectivity_overlaps, test_reproducible, test_batch_and_identity):
        f(); print("ok", f.__name__, flush=True)
