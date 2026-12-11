"""Run the Jurkat pack-table builder (assembly.unified) and the localisation rule sets jurkat.v4..v7_lamina with
copies_in_assembly: true on a unified standalone assembly (scripts/dev/next_assembly_run.py jurkat RUN): checks that
the rule sets accept the float, ledger-balanced table and change no copies.

    WHOLECELL_SITE=<site> PYTHONHASHSEED=0 python scripts/dev/next_assembly_rules_check.py RUN OUT
"""
from __future__ import annotations

import json
import os
import sys

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _devsite import RESULTS  # noqa: E402  (release: site paths)
V10 = f"{RESULTS}/jurkat/20261125-37dcd16-s20261115-v10"
SKIP = {"assembly", "ingredients", "rules", "pack_table.tsv", "pack_table_order.json", "library_table.tsv", "species.tsv",
        "species_loc.tsv", "field_provenance.tsv", "changes_all.tsv", "version_changes.tsv", "compare_legacy.json"}


def main(run, out):
    import pandas as pd
    import plugins.jurkat  # noqa: F401
    from wholecell.config import load
    from wholecell.inventory import stage
    from wholecell.inventory.context import StepContext
    frag = yaml.safe_load(open(os.path.join(REPO, "config", "fragments", "next_assembly_jurkat.yaml")))
    cfg = load("jurkat", overrides=frag)
    inv = os.path.join(out, "inventory")
    os.makedirs(os.path.join(inv, "assembly"), exist_ok=True)
    for f in os.listdir(f"{V10}/inventory"):
        if f not in SKIP and not os.path.lexists(os.path.join(inv, f)):
            os.symlink(f"{V10}/inventory/{f}", os.path.join(inv, f))
    for d in ("geometry", "preplaced"):                          # v6 / v7 read the build's geometry and pre-pass outputs
        if not os.path.lexists(os.path.join(out, d)):
            os.symlink(f"{V10}/{d}", os.path.join(out, d))
    for f in os.listdir(f"{run}/inventory/assembly"):
        if not os.path.lexists(os.path.join(inv, "assembly", f)):
            os.symlink(f"{run}/inventory/assembly/{f}", os.path.join(inv, "assembly", f))
    stage._register_core()
    ctx = StepContext(cfg, out, "ingredients")
    stage.step_ingredients(ctx)
    src = "ingredients/ingredients.tsv"
    I0 = pd.read_csv(os.path.join(inv, src), sep="\t")
    res = {"pack_table_rows": len(I0), "pack_table_pg": float(I0.mass_pg.sum())}
    for name in cfg["inventory"]["rule_sets"]:
        c = StepContext(cfg, out, f"rules:{name}")
        stage.step_rule(c, name, src)
        src = f"{stage.rule_dir(name)}/ingredients.tsv"
        T = pd.read_csv(os.path.join(inv, src), sep="\t")
        ch = pd.read_csv(os.path.join(inv, stage.rule_dir(name), "changes.tsv"), sep="\t")
        res[name] = dict(rows=len(T), pg=float((T.copies * T.mass_da).sum() / 6.02214076e23 * 1e12),
                         copy_changes=int((ch.field == "copies").sum()), changes=len(ch))
        print(name, res[name], flush=True)
    json.dump(res, open(os.path.join(out, "rules_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
