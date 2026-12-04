"""Next build (2026-12-03, rules rev. v6): the Jurkat inventory steps rna -> copies -> v0 with the next-build mapping fixes
of config/fragments/next_assembly_jurkat.yaml (copies.annotation.alt_accessions: the reviewed entry the proteome measured,
e.g. RPL36 Q9Y3U8 instead of the alt-ORF entry C0HME6; jurkat.rna_e61.split_primary_names: genes listed together in one
UniProt primary-name field, e.g. 'H2AC4; H2AC8', are kept in the RNA table). Geometry (nc_model volumes) linked from v10.
The SEC-MS tables are linked from v10 (the assembly reads them). Outputs in OUT/inventory/{rna,copies,v0,secms}; the
v10 build is never written.

    WHOLECELL_SITE=<site> PYTHONHASHSEED=0 python scripts/dev/next_inventory_run.py OUT
then  scripts/dev/next_assembly_run.py jurkat OUT2 --inventory OUT
"""
from __future__ import annotations

import os
import sys

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "dev"))
from assembly_regression_check import V10, link_inputs  # noqa: E402


def main(out):
    import importlib
    importlib.import_module("plugins.jurkat")
    from wholecell.config import load
    from wholecell.inventory import stage
    frag = yaml.safe_load(open(os.path.join(REPO, "config", "fragments", "next_assembly_jurkat.yaml")))
    cfg = load("jurkat", overrides=frag)
    link_inputs(V10, out, ["geometry", "inventory/secms"])
    for s in ("rna", "copies", "v0"):
        stage.run(cfg, out, step=s)
    print("done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
