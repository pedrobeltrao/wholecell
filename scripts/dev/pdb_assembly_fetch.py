"""Fetch the PDB assembly1 files the unified PDB selection rule will check for a cell (next build 2026-12-03, B2).

The unified rule (wholecell/inventory/assembly/unified.py best_assembly) ranks the entries that hold a Complex Portal
complex (SIFTS chain map, all of PDB), keeps those with >= min_coverage of the subunit mass and a SIFTS residue coverage
>= min_residue_coverage, and checks the best `verify_top` by resolution (wwPDB resolu.idx) on their assembly1 files.
This script lists those entries for every Complex Portal row of the cell and downloads the files that are not in the
cell's frozen assembly folder (only assembly1 files; nothing predicted):
    OUT/assemblies/<id>-assembly1.cif.gz, OUT/fetch_log.tsv, OUT/md5.txt

    WHOLECELL_SITE=<site> python scripts/dev/pdb_assembly_fetch.py yeast OUT
"""
from __future__ import annotations

import collections
import hashlib
import os
import re
import sys
import time

import pandas as pd
import requests
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _devsite import RESULTS  # noqa: E402  (release: site paths)
V9 = f"{RESULTS}/yeast/20261123-329246b-s0-v9"


def main(cell, out):
    import importlib
    importlib.import_module(f"plugins.{cell}")
    from wholecell.config import load
    from wholecell.inventory.assembly import options
    from wholecell.inventory.assembly.unified import SiftsPdbIndex
    frag = yaml.safe_load(open(os.path.join(REPO, "config", "fragments", f"next_assembly_{cell}.yaml")))
    cfg = load(cell, overrides=frag)
    p = cfg["inventory"]["params"]["assembly_unified"]
    so = options(p)["complex_portal"]["structure"]
    fr = lambda k: cfg.frozen(p["inputs"][k]) if "/" not in p["inputs"][k] else os.path.join(
        cfg.frozen(p["inputs"][k].split("/")[0]), p["inputs"][k].split("/", 1)[1])
    os.makedirs(f"{out}/assemblies", exist_ok=True)
    df = pd.read_parquet(f"{V9}/inventory/yeast/protein_table.parquet")
    g2a = dict(zip(df.gene, df.uniprot)); a2g = {a: g for g, a in g2a.items()}; mass = dict(zip(df.gene, df.mass_da))
    local = fr("pdb_assemblies")
    R = SiftsPdbIndex(fr("sifts"), [local, f"{out}/assemblies"], cfg.frozen(p["inputs"]["pdb_resolution"]),
                      accs=set(g2a.values()), universe="all")
    S = pd.read_csv(fr("sifts"), sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY", "SP_BEG", "SP_END"], dtype=str)
    S = S[S.SP_PRIMARY.isin(set(g2a.values()))]
    S["span"] = pd.to_numeric(S.SP_END, errors="coerce") - pd.to_numeric(S.SP_BEG, errors="coerce") + 1
    S["PDB"] = S.PDB.str.lower()
    spans = {(a, b): float(v) for (a, b), v in S.groupby(["PDB", "CHAIN", "SP_PRIMARY"]).span.sum().groupby(level=[0, 2]).max().items()}
    cp = pd.read_csv(fr("complex_portal"), sep="\t")
    ie = list(cp.columns).index("Expanded participant list")
    need = set()
    for r in cp.itertuples(index=False):
        txt = str(r[ie]) if str(r[ie]) not in ("-", "nan", "") else str(r[4])
        sub = {}
        for a, s in re.findall(r"([A-Z][A-Z0-9]{5,9})(?:-\w+)?\((\d+)\)", txt):
            if a in a2g:
                sub[a2g[a]] = sub.get(a2g[a], 0) + max(1, int(s))
        if len(sub) < 2:
            continue
        hits = collections.Counter()
        for g, s in sub.items():
            for e in R.entries_with(g2a[g]):
                hits[e] += mass[g] * s
        cand = [e for e, _ in hits.most_common(int(so["candidates"]))]
        info = R.entry_info(cand)
        tot = sum(mass[g] * s for g, s in sub.items()); tm = sum(mass[g] for g in sub)
        scored = []
        for e in cand:
            inf = info.get(e)
            if not inf or sum(mass[g] * s for g, s in sub.items() if g2a[g] in inf["uniprot"]) / tot < so["min_coverage"]:
                continue
            gg = [g for g in sub if g2a[g] in inf["uniprot"]]          # residue coverage of the covered subunits
            est = sum(mass[g] * min(1.0, spans.get((e, g2a[g]), 0.0) / (mass[g] / 110.0)) for g in gg) / (sum(mass[g] for g in gg) or 1)
            if est >= so["min_residue_coverage"]:
                mc = sum(mass[g] * s for g, s in sub.items() if g2a[g] in inf["uniprot"]) / tot
                scored.append((-round(mc, 2), inf["res"] if inf["res"] is not None else 99.0, e))
        need |= {e for _, _, e in sorted(scored)[:int(so["verify_top"]) + 2]}
    have = set(R.files)
    todo = sorted(need - have)
    print(f"{len(need)} entries to check, {len(todo)} to fetch", flush=True)
    log = []
    for i, pid in enumerate(todo):
        for k in range(6):
            try:
                rr = requests.get(f"https://files.rcsb.org/download/{pid.upper()}-assembly1.cif.gz", timeout=120)
            except requests.RequestException:
                time.sleep(3 * (k + 1)); continue
            if rr.status_code == 200:
                open(f"{out}/assemblies/{pid.upper()}-assembly1.cif.gz", "wb").write(rr.content)
                log.append((pid, "ok", len(rr.content))); break
            if rr.status_code == 404:
                log.append((pid, "404", 0)); break
            time.sleep(3 * (k + 1))
        else:
            log.append((pid, "failed", 0))
        if i % 100 == 0:
            print(f"  {i}/{len(todo)}", flush=True)
    pd.DataFrame(log, columns=["pdb", "status", "bytes"]).to_csv(f"{out}/fetch_log.tsv", sep="\t", index=False)
    with open(f"{out}/md5.txt", "w") as f:
        for fn in sorted(os.listdir(f"{out}/assemblies")):
            f.write(f"{hashlib.md5(open(f'{out}/assemblies/{fn}', 'rb').read()).hexdigest()}  assemblies/{fn}\n")
    print(f"done: {sum(1 for x in log if x[1] == 'ok')} fetched, {sum(1 for x in log if x[1] != 'ok')} not available", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
