"""Regression check of the old assembly presets against the builds they made (next build, 2026-12-03).

  legacy_v7 (Jurkat): the core assembly step list of the v10 build, re-run on the v10 inputs (inventory/v0/inventory_v0.tsv,
      inventory/secms/*) in a scratch folder; every assembly table compared by md5 with v10 inventory/assembly/.
  x5_secms (yeast): the same for the v9 build (inventory/yeast/protein_table.parquet, inventory/secms/*); engine layout
      in the scratch folder (root links, work = frozen work seed, lib = copy of the v9 engine library, pdb = link farm)
      so nothing is written into v9; tables compared with scripts/dev/assembly_x5_check.compare (row-keyed) + md5.

    WHOLECELL_SITE=<site file> PYTHONHASHSEED=0 python scripts/dev/assembly_regression_check.py {jurkat|yeast} OUT TAG
Nothing is written into the builds.
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import shutil
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "dev"))

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _devsite import VC as W, RESULTS, YEAST  # noqa: E402,F401  (release: site paths; W = site data_root)
V10 = f"{RESULTS}/jurkat/20261125-37dcd16-s20261115-v10"
V9 = f"{RESULTS}/yeast/20261123-329246b-s0-v9"


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def link_inputs(build, run, rels):
    for rel in rels:
        src, dst = os.path.join(build, rel), os.path.join(run, rel)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.isdir(src):
            os.makedirs(dst, exist_ok=True)
            for f in os.listdir(src):
                if not os.path.lexists(os.path.join(dst, f)):
                    os.symlink(os.path.join(src, f), os.path.join(dst, f))
        elif not os.path.lexists(dst):
            os.symlink(src, dst)


def yeast_engine(run, build=V9, lib="copy"):
    """engine layout under <run>/engine: root = links as the build's, work = frozen work seed copy, lib = copy of the
    build's engine library (lib='copy') or an empty folder with the listed files copied (lib=[names]), pdb = link farm"""
    from wholecell.config import load
    cfg = load("yeast")
    E = {k: os.path.join(run, "engine", k) for k in ("root", "work", "lib", "pdb")}
    for d in E.values():
        os.makedirs(d, exist_ok=True)
    for f in os.listdir(f"{build}/engine/root"):
        if not os.path.lexists(f"{E['root']}/{f}"):
            os.symlink(os.path.realpath(f"{build}/engine/root/{f}"), f"{E['root']}/{f}")
    seed = cfg.frozen("yeast_x5_work_seed")
    for dp, dn, fn in os.walk(seed):
        rel = os.path.relpath(dp, seed)
        os.makedirs(os.path.join(E["work"], rel), exist_ok=True)
        for f in fn:
            dst = os.path.join(E["work"], rel, f)
            if not os.path.exists(dst):
                shutil.copy2(os.path.join(dp, f), dst)
    src_lib = f"{build}/engine/lib"
    names = sorted(os.listdir(src_lib)) if lib == "copy" else list(lib)
    for f in names:
        if os.path.exists(f"{src_lib}/{f}") and not os.path.exists(f"{E['lib']}/{f}"):
            shutil.copy2(f"{src_lib}/{f}", f"{E['lib']}/{f}")
    pdb_src = cfg.frozen("yeast_pdb_cache")
    for f in os.listdir(pdb_src):
        if not os.path.lexists(f"{E['pdb']}/{f}"):
            os.symlink(f"{pdb_src}/{f}", f"{E['pdb']}/{f}")
    E.update(code=f"{REPO}/plugins/yeast/engine", inputs=os.path.join(cfg["_site"]["yeast_root"], "inputs"), seed=0, nproc=8)
    return E


def run_jurkat(out):
    from wholecell.config import load
    from wholecell.inventory.assembly import assembly_steps
    from wholecell.inventory.context import StepContext
    run = os.path.join(out, "run")
    if os.path.exists(os.path.join(run, "inventory", "assembly")):
        shutil.rmtree(os.path.join(run, "inventory", "assembly"))
    link_inputs(V10, run, ["inventory/v0/inventory_v0.tsv", "inventory/secms"])
    os.makedirs(os.path.join(run, "inventory", "assembly"), exist_ok=True)
    cfg = load("jurkat")
    t0 = time.time()
    assembly_steps(StepContext(cfg, run, "assembly"))
    res = {}
    for f in sorted(os.listdir(f"{V10}/inventory/assembly")):
        a, b = f"{V10}/inventory/assembly/{f}", f"{run}/inventory/assembly/{f}"
        res[f] = dict(ref=md5(a), new=md5(b) if os.path.exists(b) else None)
        res[f]["same"] = res[f]["ref"] == res[f]["new"]
    return res, time.time() - t0


def run_yeast(out):
    import assembly_x5_check as X
    from wholecell.config import load
    from wholecell.inventory.assembly import run_ingredients, options, check_params
    from wholecell.inventory.context import StepContext
    import plugins.yeast  # noqa: F401  (registers the plugin steps / hooks)
    run = os.path.join(out, "run")
    if os.path.exists(os.path.join(run, "inventory", "assembly")):
        shutil.rmtree(os.path.join(run, "inventory", "assembly"))
    link_inputs(V9, run, ["inventory/yeast/protein_table.parquet", "inventory/secms"])
    os.makedirs(os.path.join(run, "inventory", "assembly"), exist_ok=True)
    cfg = load("yeast")
    p = copy.deepcopy(cfg["inventory"]["params"]["assembly_steps"])
    p["engine"] = yeast_engine(run)
    t0 = time.time()
    ctx = StepContext(cfg, run, "assembly")
    o = options(p)
    check_params(p, o, True)
    ctx.inv = dict(ctx.inv, adapters=dict(ctx.inv.get("adapters") or {}, secms="secms_toolkit"))
    run_ingredients(ctx, p, o, has_secms=True)
    res = X.compare(f"{V9}/inventory/assembly", f"{run}/inventory/assembly")
    for f in sorted(os.listdir(f"{V9}/inventory/assembly")):
        a, b = f"{V9}/inventory/assembly/{f}", f"{run}/inventory/assembly/{f}"
        r = res.setdefault(f, {})
        r.update(ref_md5=md5(a), new_md5=md5(b) if os.path.exists(b) else None)
        r["same_md5"] = r["ref_md5"] == r["new_md5"]
    return res, time.time() - t0


if __name__ == "__main__":
    os.environ.setdefault("PYTHONHASHSEED", "0")
    cell, out, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    out = os.path.join(out, f"{cell}_{tag}")
    os.makedirs(out, exist_ok=True)
    res, wall = (run_jurkat if cell == "jurkat" else run_yeast)(out)
    head = os.popen(f"git -C {REPO} rev-parse --short HEAD").read().strip()
    dirty = bool(os.popen(f"git -C {REPO} status --porcelain --untracked-files=no").read().strip())
    ok = all(r.get("same", r.get("same_md5")) or r.get("level") == "E" for r in res.values()) if cell == "jurkat" else \
        all(r.get("level") == "E" or r.get("same_md5") for r in res.values())
    rep = dict(cell=cell, tag=tag, commit=head, dirty=dirty, wall_s=round(wall, 1), all_identical=ok, tables=res)
    json.dump(rep, open(os.path.join(out, "report.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in rep.items() if k != "tables"}, indent=1))
    for f, r in res.items():
        print(f, {k: v for k, v in r.items() if k in ("same", "same_md5", "level")})
    sys.exit(0 if ok else 1)
