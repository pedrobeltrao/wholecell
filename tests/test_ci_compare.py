"""scripts/ci_compare_builds.py rules on two synthetic builds (seconds):

    python tests/test_ci_compare.py        (or pytest tests/test_ci_compare.py)

  noise            two builds that differ only in run noise are identical: gzip header time, numba_cache/, *.log,
                   JSON timing_s / runtime_s / date values / build folder / NaN, npz `sig` modification times; the
                   yeast BD diffusion files are listed under "stochastic", not as differences; --strict (the old
                   rules) reports all of these; a real change is still found in each format
  moved_build      a build moved after it was made: a dangling absolute link into its former folder (as the
                   engine/root links of older yeast builds) is resolved against the new folder; a link that cannot be
                   resolved is reported, not a crash
"""
import gzip
import json
import os
import shutil
import sys
import tempfile

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import ci_compare_builds as cc  # noqa: E402


def _build(root, name, run):
    """a small build folder; run (0/1) changes only the run noise"""
    b = os.path.join(root, name)
    for d in ("pack", "library", "engine/work/numba_cache", "engine/work/sweeps", "engine/work/validation",
              "engine/work/yc3d/web", "engine/root", "_code/pipeline"):
        os.makedirs(os.path.join(b, d), exist_ok=True)
    json.dump({"build_dir": b, "commit": "c" * 40, "commit7": "c" * 7}, open(os.path.join(b, "BUILD_STAMP.json"), "w"))
    json.dump({"n": 5, "lib": f"{b}/library/lib", "timing_s": {"a": 1.0 + run}, "runtime_s": 9 + run,
               "date": f"2026-11-2{6 + run}", "made": f"2026-11-2{6 + run}T10:00:0{run}+01:00", "x": float("nan")},
              open(os.path.join(b, "library", "library_meta.json"), "w"))
    with open(os.path.join(b, "engine/work/yc3d/web/t.bin.gz"), "wb") as f:
        f.write(gzip.compress(b"tile data", mtime=1000 + run))
    open(os.path.join(b, "engine/work/numba_cache", f"f.py31{run}.nbi"), "w").write(str(run))
    open(os.path.join(b, "engine/work/s3_pack.log"), "w").write(f"took {run} s")
    np.savez(os.path.join(b, "pack", "trees.npz"), sig=np.array([f"1:{1795641977 + run}", f"2:{1795641979 + run}"]),
             x=np.arange(3))
    json.dump({"D": [1.0, 2.0 + run]}, open(os.path.join(b, "engine/work/sweeps/cyto120_mf.json"), "w"))
    open(os.path.join(b, "engine/work/validation/diffusion_benchmark.tsv"), "w").write(f"p\tD\nGFP\t{12.7 + run}\n")
    open(os.path.join(b, "_code/pipeline/cell_meshes.npz"), "wb").write(b"meshes")
    os.symlink(os.path.join(b, "_code/pipeline/cell_meshes.npz"), os.path.join(b, "engine/root/cell_meshes.npz"))
    return b


def test_noise():
    with tempfile.TemporaryDirectory() as t:
        a, b = _build(t, "20261125-x-s0-rebuild", 0), _build(t, "20261127-x-s0-rebuild", 1)
        r = cc.compare(a, b)
        assert r["identical"] and not r["differ"], r["differ"]
        assert sorted(r["stochastic"]) == ["engine/work/sweeps/cyto120_mf.json",
                                           "engine/work/validation/diffusion_benchmark.tsv"], r["stochastic"]
        s = cc.compare(a, b, strict=True)
        assert not s["identical"] and not s["stochastic"]
        assert {"library/library_meta.json", "pack/trees.npz", "engine/work/yc3d/web/t.bin.gz",
                "engine/work/s3_pack.log", "engine/work/sweeps/cyto120_mf.json"} <= set(s["differ"]), s["differ"]
        assert s["only_in_a"] and s["only_in_b"]                     # numba cache files
        # real changes are still found
        json.dump({"n": 6}, open(os.path.join(b, "library", "library_meta.json"), "w"))
        with open(os.path.join(b, "engine/work/yc3d/web/t.bin.gz"), "wb") as f:
            f.write(gzip.compress(b"other tile", mtime=1))
        np.savez(os.path.join(b, "pack", "trees.npz"), sig=np.array(["1:1", "3:2"]), x=np.arange(3))
        r = cc.compare(a, b)
        assert set(r["differ"]) == {"library/library_meta.json", "engine/work/yc3d/web/t.bin.gz", "pack/trees.npz"}, r["differ"]
        assert cc.main([a, b]) == 1


def test_rounded_max_shard_size():
    with tempfile.TemporaryDirectory() as t:
        a, b = _build(t, "20261125-x-s0-rebuild", 0), _build(t, "20261127-x-s0-rebuild", 0)
        for root, size in ((a, 10.099), (b, 10.098)):
            web = os.path.join(root, "export", "web")
            os.makedirs(web, exist_ok=True)
            json.dump({"max_shard_mb": size, "count_equal": True},
                      open(os.path.join(web, "encode_check.json"), "w"))
        assert cc.compare(a, b)["identical"]
        assert not cc.compare(a, b, strict=True)["identical"]
        json.dump({"max_shard_mb": 10.096, "count_equal": True},
                  open(os.path.join(b, "export", "web", "encode_check.json"), "w"))
        assert "export/web/encode_check.json" in cc.compare(a, b)["differ"]


def test_moved_build():
    with tempfile.TemporaryDirectory() as t:
        a, b = _build(t, "20261125-x-s0-rebuild", 0), _build(t, "20261127-x-s0-rebuild", 0)
        moved = os.path.join(t, "elsewhere", os.path.basename(b))
        os.makedirs(os.path.dirname(moved))
        shutil.move(b, moved)
        link = os.path.join(moved, "engine/root/cell_meshes.npz")
        assert not os.path.exists(link) and os.readlink(link).startswith(b)          # dangling, into the old folder
        r = cc.compare(a, moved)
        assert r["identical"], r
        os.remove(link)
        os.symlink("/nowhere/at/all/cell_meshes.npz", link)
        r = cc.compare(a, moved)
        assert list(r["differ"]) == ["engine/root/cell_meshes.npz"] and "dangling link" in r["differ"][link[len(moved) + 1:]]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn(); print(name, "OK", flush=True)
    print("ci compare tests OK")
