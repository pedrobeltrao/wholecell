"""Fetch the PDB assembly1 files the unified homo-oligomer state rule (pdb_consensus, both cells since 2026-12-03) checks
for a cell, when the cell's frozen assembly folders lack them (yeast: the X5 cache only held the entries X5 queried).

Rule inputs (wholecell/inventory/assembly/unified.py _pdb_consensus_states): SIFTS entries with ONE UniProt accession of the
cell, a chain covering >= min_chain_coverage of the UniProt length, the first max_entries ids per accession. This script
lists exactly those entries and downloads the assembly1 files not present in any of the given folders (nothing predicted):
    OUT/assemblies/<ID>-assembly1.cif.gz, OUT/fetch_log.tsv, OUT/md5.txt

    python scripts/dev/pdb_homo_fetch.py OUT SIFTS LENGTHS_TSV ACCS_TSV DIR [DIR ...]
(LENGTHS_TSV: UniProt table with Entry, Length; ACCS_TSV: a table with a `uniprot` column = the cell's accessions)
"""
from __future__ import annotations

import hashlib
import os
import sys
import time

import pandas as pd
import requests


def main(out, sifts, lengths, accs_tsv, *dirs, min_cov=0.5, max_entries=8):
    accs = set(pd.read_csv(accs_tsv, sep="\t").uniprot.dropna())
    S = pd.read_csv(sifts, sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY", "SP_BEG", "SP_END"], dtype=str)
    S["PDB"] = S.PDB.str.lower()
    ent = S.groupby("PDB").SP_PRIMARY.agg(lambda s: set(s))
    homo = ent[ent.map(len) == 1].map(lambda s: next(iter(s)))
    homo = homo[homo.isin(accs)]
    L = pd.read_csv(lengths, sep="\t", usecols=["Entry", "Length"]).drop_duplicates("Entry").set_index("Entry").Length
    S = S[S.PDB.isin(set(homo.index))]
    S["span"] = pd.to_numeric(S.SP_END, errors="coerce") - pd.to_numeric(S.SP_BEG, errors="coerce") + 1
    cov = S.groupby(["PDB", "CHAIN", "SP_PRIMARY"]).span.sum().groupby(level=[0, 2]).max().reset_index()
    cov["frac"] = cov.span / cov.SP_PRIMARY.map(L)
    good = set(cov.loc[cov.frac >= min_cov, "PDB"])
    homo = homo[homo.index.isin(good)]
    need = {p for _, s in homo.groupby(homo) for p in sorted(s.index)[:max_entries]}
    have = set()
    for d in dirs:
        have |= {f.split("-")[0].lower() for f in os.listdir(d) if f.endswith("-assembly1.cif.gz")}
    todo = sorted(need - have)
    print(f"{len(need)} entries for {homo.nunique()} accessions; {len(todo)} to fetch", flush=True)
    os.makedirs(f"{out}/assemblies", exist_ok=True)
    log = []
    for i, pid in enumerate(todo):
        fn = f"{out}/assemblies/{pid.upper()}-assembly1.cif.gz"
        if os.path.exists(fn):
            log.append((pid, "ok", os.path.getsize(fn))); continue
        for k in range(6):
            try:
                rr = requests.get(f"https://files.rcsb.org/download/{pid.upper()}-assembly1.cif.gz", timeout=120)
            except requests.RequestException:
                time.sleep(3 * (k + 1)); continue
            if rr.status_code == 200:
                open(fn + ".part", "wb").write(rr.content); os.replace(fn + ".part", fn)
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
    main(*sys.argv[1:])
