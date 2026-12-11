"""Extend the frozen yeast RCSB cache for the unified assembly (next build 2026-12-03).

The X5 cache (wholecell_frozen/yeast_x5/work_seed/rcsb_cache.json) holds only the RCSB responses the X5 run asked for;
the unified rules ask for more (Complex Portal rows whose subunits X5 had in a curated machine or legacy oligomer, the
expanded participant lists, RPP1 freed, homo-oligomer candidates after complexes). This script makes the same queries
as the yeast engine (pipeline/assemblies.py entries_with / entry_info / homo_assembly, extend_complexes.entity_uniprot /
fetch_assembly) for what is missing and writes:
    OUT/rcsb_cache.json          frozen cache + the new keys (acc:, entry:, ent:, homo:)
    OUT/assemblies/<ID>-assembly1.cif.gz   assembly files not in the frozen yeast_pdb_cache
    OUT/fetch_log.tsv, OUT/md5.txt
Only metadata and assembly1 files are fetched (no models predicted).

    WHOLECELL_SITE=<site> python scripts/dev/yeast_rcsb_extend.py OUT
"""
from __future__ import annotations

import collections
import hashlib
import json
import os
import re
import sys
import time

import pandas as pd
import requests

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _devsite import VC as W, RESULTS  # noqa: E402,F401  (release: site paths; W = site data_root)
V9 = f"{RESULTS}/yeast/20261123-329246b-s0-v9"
SIFTS = f"{W}/data/structures/pdb/sifts/pdb_chain_uniprot.tsv.gz"
LOG = []


class Failed(RuntimeError):
    pass


def post(url, **kw):
    """POST with retries; 204 (search: no hit) is an answer; a request that keeps failing raises (never stored)"""
    for i in range(8):
        try:
            r = requests.post(url, timeout=120, **kw)
            if r.status_code in (200, 204):
                return r
            if r.status_code == 429:
                time.sleep(5 * (i + 1)); continue
        except requests.RequestException:
            pass
        time.sleep(2 * (i + 1))
    raise Failed(f"POST {url} failed")


def get(url):
    for i in range(8):
        try:
            r = requests.get(url, timeout=120)
            if r.status_code in (200, 404):
                return r
            if r.status_code == 429:
                time.sleep(5 * (i + 1)); continue
        except requests.RequestException:
            pass
        time.sleep(2 * (i + 1))
    raise Failed(f"GET {url} failed")


def main(out):
    from wholecell.config import load
    cfg = load("yeast")
    os.makedirs(f"{out}/assemblies", exist_ok=True)
    seed = os.path.join(cfg.frozen("yeast_x5_work_seed"), "rcsb_cache.json")
    cpath = f"{out}/rcsb_cache.json"
    C = json.load(open(cpath if os.path.exists(cpath) else seed))
    pdb_dir = cfg.frozen("yeast_pdb_cache")
    have_files = {f.split("-")[0] for f in os.listdir(pdb_dir)} | {f.split("-")[0] for f in os.listdir(f"{out}/assemblies")}
    df = pd.read_parquet(f"{V9}/inventory/yeast/protein_table.parquet")
    g2a = dict(zip(df.gene, df.uniprot)); a2g = {a: g for g, a in g2a.items()}
    mass = dict(zip(df.gene, df.mass_da)); length = dict(zip(df.gene, df.length))
    cp = pd.read_csv(os.path.join(cfg.frozen("yeast_pipeline_data"), "complexportal_559292.tsv"), sep="\t")
    rows = []
    for r in cp.itertuples(index=False):
        txt = str(r[cp.columns.get_loc("Expanded participant list")]) if "Expanded participant list" in cp.columns else str(r[4])
        if not txt or txt in ("-", "nan"):
            txt = str(r[4])
        sub = {}
        for a, s in re.findall(r"([A-Z][A-Z0-9]{5,9})(?:-\w+)?\((\d+)\)", txt):
            if a in a2g:
                sub[a2g[a]] = sub.get(a2g[a], 0) + max(1, int(s))
        if len(sub) >= 2:
            rows.append(sub)
    # 1. acc: for every Complex Portal subunit and every homo-oligomer candidate (copies >= 20)
    accs = sorted({g2a[g] for s in rows for g in s} | set(df.uniprot[df.copies_per_cell >= 20]))
    miss = [a for a in accs if f"acc:{a}" not in C]
    print(f"acc: {len(miss)} of {len(accs)} missing", flush=True)
    def one(a):
        q = {"query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": a}}, "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 1000}}}
        r = post("https://search.rcsb.org/rcsbsearch/v2/query", json=q)
        return a, ([x["identifier"] for x in r.json().get("result_set", [])] if (r.status_code == 200 and r.text) else [])
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as ex:
        for i, (a, ids) in enumerate(ex.map(one, miss)):
            C[f"acc:{a}"] = ids
            LOG.append(("acc", a, len(ids)))
            if i % 500 == 0:
                print(f"  acc {i}/{len(miss)}", flush=True)
    json.dump(C, open(cpath, "w"))
    print("acc done", flush=True)

    def entry_info(ids):
        need = [i for i in ids if f"entry:{i}" not in C]
        for k in range(0, len(need), 50):
            q = ('{ entries(entry_ids: %s) { rcsb_id rcsb_entry_info { resolution_combined } '
                 'polymer_entities { rcsb_polymer_entity_container_identifiers { uniprot_ids } } } }') % json.dumps(need[k:k + 50])
            r = post("https://data.rcsb.org/graphql", json={"query": q}).json()
            for e in r["data"]["entries"] or []:
                acc = sorted({x for pe in e["polymer_entities"] for x in (pe["rcsb_polymer_entity_container_identifiers"]["uniprot_ids"] or [])})
                C[f"entry:{e['rcsb_id']}"] = dict(uniprot=acc, res=(e["rcsb_entry_info"]["resolution_combined"] or [99.0])[0])
                LOG.append(("entry", e["rcsb_id"], ""))
        return {i: C.get(f"entry:{i}") for i in ids}

    def entity_uniprot(pid):
        if f"ent:{pid}" in C:
            return
        q = ('{ entry(entry_id:"%s"){ polymer_entities { rcsb_polymer_entity_container_identifiers { entity_id uniprot_ids } } } }') % pid
        r = post("https://data.rcsb.org/graphql", json={"query": q}).json()
        out_ = {}
        for pe in (r["data"]["entry"]["polymer_entities"] or []):
            ids = pe["rcsb_polymer_entity_container_identifiers"]
            out_[ids["entity_id"]] = sorted(ids["uniprot_ids"] or [])
        C[f"ent:{pid}"] = out_
        LOG.append(("ent", pid, len(out_)))

    def fetch(pid):
        if pid in have_files:
            return
        r = get(f"https://files.rcsb.org/download/{pid}-assembly1.cif.gz")
        if r is not None and r.status_code == 200:
            open(f"{out}/assemblies/{pid}-assembly1.cif.gz", "wb").write(r.content)
            have_files.add(pid)
            LOG.append(("assembly", pid, len(r.content)))
        else:
            LOG.append(("assembly_missing", pid, ""))

    # SIFTS residue spans (the unified rule's residue-coverage pre-filter, unified.sifts_spans)
    S = pd.read_csv(SIFTS, sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY", "SP_BEG", "SP_END"], dtype=str)
    S = S[S.SP_PRIMARY.isin(set(g2a.values()))]
    S["span"] = pd.to_numeric(S.SP_END, errors="coerce") - pd.to_numeric(S.SP_BEG, errors="coerce") + 1
    S["PDB"] = S.PDB.str.upper()
    spans = {(p, a): float(v) for (p, a), v in S.groupby(["PDB", "CHAIN", "SP_PRIMARY"]).span.sum().groupby(level=[0, 2]).max().items()}
    span_pdb = {p for p, _ in spans}

    # 2. per Complex Portal row: the candidate entries (top 40 by subunit mass), their info, and the best 4 by resolution
    #    passing the coverage pre-filter (what best_assembly reads): ent: + assembly file
    n_rows = 0
    todo = set()
    # entry info for every row's candidates first (batched)
    allc = set()
    for sub in rows:
        hits = collections.Counter()
        for g, s_ in sub.items():
            for e in C.get(f"acc:{g2a[g]}", []):
                hits[e] += mass[g] * s_
        allc |= {e for e, _ in hits.most_common(40)}
    need = sorted(e for e in allc if f"entry:{e}" not in C)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(lambda k: entry_info(need[k:k + 50]), range(0, len(need), 50)))
    print(f"entry info: {len(need)} fetched", flush=True)
    for sub in rows:
        hits = collections.Counter()
        for g, s in sub.items():
            for e in C.get(f"acc:{g2a[g]}", []):
                hits[e] += mass[g] * s
        cand = [e for e, _ in hits.most_common(40)]
        info = entry_info(cand)
        tot = sum(mass[g] * s for g, s in sub.items())
        scored = sorted((inf["res"], e) for e, inf in info.items() if inf and
                        sum(mass[g] * s for g, s in sub.items() if g2a[g] in inf["uniprot"]) / tot >= 0.8)
        tm = sum(mass[g] for g in sub)
        scored = [(r_, e) for r_, e in scored if e.upper() not in span_pdb or
                  sum(mass[g] * min(1.0, spans.get((e.upper(), g2a[g]), 0.0) / (mass[g] / 110.0)) for g in sub) / tm >= 0.6][:4]
        for _, pid in scored:
            todo.add(pid)
        n_rows += 1
    print(f"rows: {len(todo)} entries to check (ent + assembly file)", flush=True)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(lambda pid: (entity_uniprot(pid), fetch(pid)), sorted(todo)))
    json.dump(C, open(cpath, "w"))
    # 3. homo-oligomer states (UniProt n > 1, copies >= 20): homo:<acc>:<n> (engine homo_assembly) + its file
    for r in df[(df.copies_per_cell >= 20) & (df.oligomer_n > 1)].itertuples():
        key = f"homo:{r.uniprot}:{int(r.oligomer_n)}"
        if key in C:
            if C[key]:
                fetch(C[key])
            continue
        ids = C.get(f"acc:{r.uniprot}", [])
        info = entry_info(ids)
        best = None
        for res, pid in sorted((info[i]["res"], i) for i in ids if info.get(i) and info[i]["uniprot"] == [r.uniprot]):
            a = get(f"https://data.rcsb.org/rest/v1/core/assembly/{pid}/1")
            if a is None or a.status_code != 200:
                continue
            ai = a.json().get("rcsb_assembly_info", {})
            if ai.get("polymer_entity_count") == 1 and ai.get("polymer_entity_instance_count") == int(r.oligomer_n) \
                    and ai.get("modeled_polymer_monomer_count", 0) >= 0.6 * int(r.oligomer_n) * int(r.length):
                best = pid; break
        C[key] = best
        LOG.append(("homo", key, best))
        if best:
            fetch(best)
    json.dump(C, open(cpath, "w"))
    pd.DataFrame(LOG, columns=["kind", "key", "value"]).to_csv(f"{out}/fetch_log.tsv", sep="\t", index=False)
    with open(f"{out}/md5.txt", "w") as f:
        f.write(f"{hashlib.md5(open(cpath, 'rb').read()).hexdigest()}  rcsb_cache.json\n")
        for fn in sorted(os.listdir(f"{out}/assemblies")):
            f.write(f"{hashlib.md5(open(f'{out}/assemblies/{fn}', 'rb').read()).hexdigest()}  assemblies/{fn}\n")
    print(f"done: {len(LOG)} fetches; cache {len(C)} keys; {len(os.listdir(out + '/assemblies'))} new assembly files", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
