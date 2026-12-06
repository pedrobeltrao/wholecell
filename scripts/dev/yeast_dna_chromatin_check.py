# new in wholecell (next build, 2026-12-06)
"""Yeast DNA-constrained chromatin check: the serial pre-placed builders up to yeast.linker_histone on the context of an
existing yeast build, with THIS checkout's engine code, into a scratch build folder (the source build is only read:
engine/work is copied, engine/lib / pdb / root and the geometry / inventory folders are symlinked; no builder writes
there when the models and caches exist).

    python scripts/dev/yeast_dna_chromatin_check.py <source build> <scratch dir> [last builder name]
    env WHOLECELL_DEV_RELAX='<json>' (2026-12-07): params.relax of the chromatin builder (batched relaxation of all arms,
    e.g. {"impl": "wholecell.chromatin.relax_gpu", "python": ".../conda_envs/yeast_x5/bin/python"})

Writes <scratch>/preplaced/serial/{preplaced.npz, layers/, serial_manifest.json, dna_chromatin.json}."""
import json
import os
import shutil
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)

import numpy as np  # noqa: E402

src, dst = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
os.makedirs(os.path.join(dst, "engine"), exist_ok=True)
for d in ("lib", "pdb", "root"):
    if not os.path.exists(os.path.join(dst, "engine", d)):
        os.symlink(os.path.join(src, "engine", d), os.path.join(dst, "engine", d))
if not os.path.exists(os.path.join(dst, "engine", "work")):
    shutil.copytree(os.path.join(src, "engine", "work"), os.path.join(dst, "engine", "work"), symlinks=True)
for d in ("geometry", "inventory", "library"):
    if not os.path.exists(os.path.join(dst, d)):
        os.symlink(os.path.join(src, d), os.path.join(dst, d))
cfg = json.load(open(os.path.join(src, "config.resolved.json")))
sc = cfg["preplaced"]["serial"]
sc["context_params"]["engine"]["code"] = os.path.join(REPO, "plugins", "yeast", "engine")
stop = sys.argv[3] if len(sys.argv) > 3 else "linker_histone"
names = [b["name"] for b in sc["builders"]]
bl = sc["builders"][:names.index("chromatin_sites") + 1] + [dict(name="linker_histone", builder="yeast.linker_histone", params=dict(seed=61, lib_id="HHO1"))]
if os.environ.get("WHOLECELL_DEV_RELAX"):
    for b in bl:
        if b.get("builder") == "yeast.rabl_chromatin":
            b["params"] = dict(b.get("params") or {}, relax=json.loads(os.environ["WHOLECELL_DEV_RELAX"]))
if stop != "linker_histone":
    bl = bl[:[b["name"] for b in bl].index(stop) + 1]
from wholecell import registry  # noqa: E402
from wholecell.preplaced import builders, context, serial  # noqa: E402,F401
import plugins.yeast.preplaced  # noqa: E402,F401
out = os.path.join(dst, "preplaced", "serial"); os.makedirs(out, exist_ok=True)
t0 = time.time()
ctx = registry.get("preplaced_context", sc["context"])(cfg, dst, dict(sc.get("context_params") or {}))
rows = serial.run_builders(ctx, bl, out)
np.savez(os.path.join(out, "preplaced.npz"), **ctx.pre)
np.save(os.path.join(out, "lib_ids.npy"), np.array([str(i) for i in ctx.lp["ids"]]))
json.dump(dict(builders=rows, seconds=round(time.time() - t0, 1)), open(os.path.join(out, "serial_manifest.json"), "w"), indent=1)
json.dump(dict(dna_chromatin=ctx.state.get("dna_chromatin"), linker_histone=ctx.state.get("linker_histone")),
          open(os.path.join(out, "dna_chromatin.json"), "w"), indent=1, default=str)
print(json.dumps(ctx.state.get("linker_histone")), flush=True)
