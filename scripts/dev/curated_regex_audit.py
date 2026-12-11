"""Scripted audit of the name / regex based curated rules (next build plan item 14, A6): every gene each pattern matches in
each cell, with its UniProt protein name; a match is flagged when the name lacks the pattern's expected keyword
(e.g. RPP1 = 'Ribonuclease P protein component 1' under an r-protein pattern) or when a gene is matched by the patterns
of two different machines (collision).

    python scripts/dev/curated_regex_audit.py OUTDIR      -> OUTDIR/regex_audit.tsv, OUTDIR/regex_audit.md
"""
from __future__ import annotations

import io
import os
import re
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _devsite import VC as W, RESULTS, YEAST  # noqa: E402,F401  (release: site paths; W = site data_root)
V10 = f"{RESULTS}/jurkat/20261125-37dcd16-s20261115-v10"
V9 = f"{RESULTS}/yeast/20261123-329246b-s0-v9"


def curated(path):
    txt = "".join(l for l in open(os.path.join(REPO, path)) if not l.startswith("#"))
    return pd.read_csv(io.StringIO(txt), sep="\t", dtype=str, keep_default_na=False)


def patterns():
    """(cell, rule, owner/machine, pattern, expected keyword regex on the protein name, status)"""
    P = []
    for cell, d in (("yeast", "plugins/yeast/data/assembly"), ("jurkat", "plugins/jurkat/data/assembly")):
        for sub, status in (("unified/curated_machine_subunits.tsv", "unified_v1"), ("curated_machine_subunits.tsv", "legacy")):
            if not os.path.exists(os.path.join(REPO, d, sub)):
                continue
            T = curated(f"{d}/{sub}")
            for r in T.itertuples():
                if r.members.startswith("re:"):
                    kw = {"ribosome_80S": r"ribosom|60S|40S|guanine nucleotide-binding protein subunit beta|Suppressor protein STM1|Ribosome-associated",
                          "NUCLEOSOME": r"[Hh]istone"}.get(r.machine, ".")
                    P.append((cell, f"{sub}", r.machine, r.members[3:], kw, status))
        caps = f"{d}/unified/free_pool_caps.tsv"
        if os.path.exists(os.path.join(REPO, caps)):
            for r in curated(caps).itertuples():
                if r.gene_regex:
                    P.append((cell, "unified/free_pool_caps.tsv (applied to the target's subunits only)", r.target, r.gene_regex,
                              r"ribosom|60S|40S" if "RP" in r.gene_regex else r"CD3|T-cell surface glycoprotein|CD247", "unified_v1"))
    H = curated("plugins/jurkat/data/assembly/histone_families.tsv")
    for r in H.itertuples():
        P.append(("jurkat", "histone_families.tsv", r.family, r.gene_regex, r"[Hh]istone", "legacy + unified (same regexes)"))
    P.append(("jurkat", "homo_oligomer_exclude_regex (config)", "polymers",
              r"^(ACT[BG]1|ACTA[12]|ACTC1|TUB[AB]\w*|SPT[AB]\w*|LMN[AB]\w*|VIM|KRT\d+\w*|SEPTIN\d+|NEFL|DES)$",
              r"[Aa]ctin|[Tt]ubulin|[Ss]pectrin|[Ll]amin|[Vv]imentin|[Kk]eratin|[Ss]eptin|[Nn]eurofilament|[Dd]esmin", "legacy + unified"))
    P.append(("yeast", "yeast_drop_free_rproteins (plugin, legacy x5)", "ribosome_80S", r"^RP[LS]\d", r"ribosom|60S|40S", "legacy"))
    P.append(("yeast", "engine preribosomes.RPROT", "preribosomes", r"^(RP[LS]\d+|RPP[012])[AB]?$|^ASC1$",
              r"ribosom|60S|40S|guanine nucleotide-binding protein subunit beta", "legacy + unified (engine, read-only)"))
    P.append(("yeast", "x5 free_pool_cap gene_regex (preset)", "NPC", r"^(NUP\d+|NSP1|NIC96|NDC1|POM\d+|ASM4|GLE1)$",
              r"[Nn]ucleoporin|[Nn]uclear pore|NUP|mRNA export", "legacy"))
    return P


def names():
    y = pd.read_parquet(f"{V9}/inventory/yeast/protein_table.parquet")[["gene", "name"]]
    up = pd.read_csv(f"{W}/data/reference/uniprot_human_full.tsv.gz", sep="\t", usecols=["Entry", "Protein names"])
    inv = pd.read_csv(f"{V10}/inventory/v0/inventory_v0.tsv", sep="\t", usecols=["gene", "uniprot"])
    j = inv.merge(up, left_on="uniprot", right_on="Entry", how="left")
    return {"yeast": dict(zip(y.gene, y.name.astype(str))), "jurkat": dict(zip(j.gene, j["Protein names"].astype(str)))}


def main(out):
    os.makedirs(out, exist_ok=True)
    N = names()
    rows = []
    for cell, rule, owner, pat, kw, status in patterns():
        rx = re.compile(pat)
        for g, nm in N[cell].items():
            if rx.match(str(g)):
                rows.append(dict(cell=cell, rule=rule, owner=owner, pattern=pat, status=status, gene=g, protein_name=nm,
                                 name_ok=bool(re.search(kw, nm))))
    T = pd.DataFrame(rows)
    mach = T[T.rule.str.contains("curated_machine_subunits") & (T.status == "unified_v1")]
    coll = mach.groupby(["cell", "gene"]).owner.nunique()
    coll = set(coll[coll > 1].index)
    T["collision"] = [(c, g) in coll for c, g in zip(T.cell, T.gene)]
    T.to_csv(f"{out}/regex_audit.tsv", sep="\t", index=False)
    L = ["# Curated regex audit (next build, 2026-12-03)", "",
         "Every gene matched by each name/regex rule in each cell (v10 / v9 inventories); flagged = protein name without the "
         "pattern's keyword, or a gene claimed by two machines' patterns. Full table: regex_audit.tsv.", "",
         "| cell | rule | owner | status | n matched | flagged (name without keyword) |", "|---|---|---|---|---|---|"]
    for (c, r, o, s), d in T.groupby(["cell", "rule", "owner", "status"], sort=False):
        bad = d[~d.name_ok]
        L.append(f"| {c} | {r} | {o} | {s} | {len(d)} | {', '.join(f'{g} ({n[:45]})' for g, n in zip(bad.gene, bad.protein_name)) or '-'} |")
    L += ["", f"Collisions between machines (unified patterns): {sorted(coll) or 'none'}"]
    open(f"{out}/regex_audit.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main(sys.argv[1])
