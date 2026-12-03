"""Standalone run of the unified assembly preset (unified_v1) on the inputs of the current builds (next build, 2026-12-03).

  jurkat: v10 inputs (inventory/v0/inventory_v0.tsv, inventory/copies/copies.tsv, inventory/secms/*), config
          config/cells/jurkat.yaml + config/fragments/next_assembly_jurkat.yaml
  yeast:  v9 inputs (inventory/yeast/protein_table.parquet, inventory/copies/copies.tsv, inventory/secms/*), engine layout
          in OUT/engine (root links, work = frozen work seed copy, lib = the few v9 library entries the plugin machines read,
          pdb = link farm), config yeast.yaml + config/fragments/next_assembly_yeast.yaml

    WHOLECELL_SITE=<site> PYTHONHASHSEED=0 python scripts/dev/next_assembly_run.py {jurkat|yeast} OUT
Outputs in OUT/inventory/assembly (never written into the builds).
"""
from __future__ import annotations

import copy
import json
import os
import shutil
import sys
import time

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "dev"))
from assembly_regression_check import V9, V10, link_inputs, yeast_engine  # noqa: E402

YEAST_LIB_FILES = ["preribosomes.json", "preribo_90S.npz", "preribo_60S_nucleolar.npz", "preribo_60S_nucleoplasm.npz",
                   "preribo_60S_cytoplasm.npz", "preribo_40S.npz", "ribosome_80S.npz", "er_ribosomes.json",
                   "ribosome_80S_Ssh1.npz", "ribosome_80S_Sec61.npz", "mitoribosome_74S_IM.json", "mitoribosome_74S_IM.npz",
                   "actin_branch.json", "Arp23.npz", "CP_cap.npz", "F_actin.npz"]


def main(cell, out, extra=None):
    os.environ.setdefault("PYTHONHASHSEED", "0")
    from wholecell.config import load
    from wholecell.inventory.assembly import run_standalone
    frag = yaml.safe_load(open(os.path.join(REPO, "config", "fragments", f"next_assembly_{cell}.yaml")))
    cfg = load(cell, overrides=frag)
    p = copy.deepcopy(cfg["inventory"]["params"]["assembly_unified"])
    if extra:                                                   # sensitivity runs: preset overrides as JSON
        from wholecell.config import _merge
        ex = json.loads(extra)
        p["data"].update(ex.pop("_data", {}))                  # cell data replaced (e.g. a curated table variant)
        p["overrides"] = _merge(p.get("overrides") or {}, ex)
    if os.path.exists(os.path.join(out, "inventory", "assembly")):
        shutil.rmtree(os.path.join(out, "inventory", "assembly"))
    if cell == "jurkat":
        link_inputs(V10, out, ["inventory/v0/inventory_v0.tsv", "inventory/copies/copies.tsv", "inventory/secms"])
        plugins = ["plugins.jurkat"]
    else:
        if cfg["inventory"]["copies"].get("adjustments"):
            link_inputs(V9, out, ["inventory/yeast/protein_table.parquet", "inventory/copies/copies.tsv", "inventory/secms"])
        else:
            # ribosome density = a check only (2026-12-03): the v9 copies before the density adjustment (copies /
            # adjust_factor of the adjusted proteins = the 3.5 pg inventory)
            import pandas as pd
            link_inputs(V9, out, ["inventory/secms"])
            os.makedirs(os.path.join(out, "inventory", "yeast"), exist_ok=True)
            os.makedirs(os.path.join(out, "inventory", "copies"), exist_ok=True)
            C = pd.read_csv(f"{V9}/inventory/copies/copies.tsv", sep="\t")
            adj = C.rule_ids.astype(str).str.contains("adjust.ribosomes_cryoet_density")
            C.loc[adj, "copies"] = C.loc[adj, "copies"] / C.loc[adj, "adjust_factor"]
            C.loc[adj, "rule_ids"] = C.loc[adj, "rule_ids"].str.replace(";adjust.ribosomes_cryoet_density", "", regex=False)
            C.loc[adj, "adjust_factor"] = 1.0
            P = pd.read_parquet(f"{V9}/inventory/yeast/protein_table.parquet")
            f = dict(zip(C.gene, C.copies))
            P["copies_per_cell"] = [f.get(g, c) if g in set(C.gene[adj]) else c for g, c in zip(P.gene, P.copies_per_cell)]
            for pth in ("inventory/copies/copies.tsv", "inventory/yeast/protein_table.parquet"):
                if os.path.islink(os.path.join(out, pth)):
                    os.unlink(os.path.join(out, pth))
            C.to_csv(os.path.join(out, "inventory/copies/copies.tsv"), sep="\t", index=False)
            P.to_parquet(os.path.join(out, "inventory/yeast/protein_table.parquet"))
            print(f"ribosome density adjustment undone for {int(adj.sum())} proteins; inventory "
                  f"{(P.copies_per_cell * P.mass_da).sum() / 6.02214076e23 * 1e12:.4f} pg", flush=True)
        p["engine"] = yeast_engine(out, lib=YEAST_LIB_FILES)
        ext = os.path.join(V9.split("/data/derived/")[0], "data", "inputs_cache", "yeast_pdb_assemblies_2026-12-03", "assemblies")
        for f in os.listdir(ext):                       # the engine (structure hook) reads assembly files from its pdb dir
            dst = os.path.join(p["engine"]["pdb"], f)
            if not os.path.lexists(dst):
                os.symlink(os.path.join(ext, f), dst)
        plugins = ["plugins.yeast"]
    t0 = time.time()
    import importlib
    for m in plugins:
        importlib.import_module(m)
    import wholecell.config as C
    orig = C.load
    C.load = lambda c, *a, **k: orig(c, overrides=frag)        # run_standalone loads the cell config itself
    try:
        st = run_standalone(out, p, cell=cell, plugins=plugins)
    finally:
        C.load = orig
    print(f"done in {time.time() - t0:.0f} s; {len(st.asm)} assemblies")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
