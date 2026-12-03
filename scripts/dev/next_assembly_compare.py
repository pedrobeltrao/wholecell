"""Compare the unified assembly (standalone run, scripts/dev/next_assembly_run.py) with the current build of the cell.

    python scripts/dev/next_assembly_compare.py {jurkat|yeast} RUN_DIR OUT_DIR
-> OUT_DIR/{cell}_summary.json, {cell}_kinds.tsv, {cell}_changes.tsv, {cell}_outliers.tsv (4x rule vs Complex Portal variants)
"""
from __future__ import annotations

import json
import os
import re
import sys

import numpy as np
import pandas as pd

AV = 6.02214076e23
W = "/cluster/work/beltrao/pbeltrao/agentic_ai/workspaces/virtualcell"
BUILD = {"jurkat": f"{W}/data/derived/wholecell_builds/jurkat/20261125-37dcd16-s20261115-v10",
         "yeast": f"{W}/data/derived/wholecell_builds/yeast/20261123-329246b-s0-v9"}
CP = {"jurkat": f"{W}/data/complexes/complex_portal/9606.tsv",
      "yeast": "/cluster/project/beltrao/gmagnus/yeast_cell_model/yeast_cell_viewer/yeast_cell_dev_bundle/pipeline/data/complexportal_559292.tsv"}


def pgm(c, m):
    return c * m / AV * 1e12


def old_species(cell):
    """current build species with a normalised kind and structure source"""
    S = pd.read_csv(f"{BUILD[cell]}/inventory/species.tsv", sep="\t")
    if cell == "yeast":
        I = pd.read_csv(f"{BUILD[cell]}/inventory/assembly/ingredients.csv")
        om = json.load(open(f"{BUILD[cell]}/inventory/assembly/oligo_map.json"))
        het = set(pd.read_csv(f"{BUILD[cell]}/inventory/assembly/heterodimers.csv").query("copies > 0").pipe(
            lambda d: [re.sub(r"\W+", "_", f"{a}-{b}").replace("-", "_") + "_het" for a, b in zip(d.a, d.b)]))
        curated = {"ribosome_80S", "proteasome_26S", "FAS", "CCT", "PolII", "PolI", "PolIII", "NPC", "Pma1_hexamer", "V-ATPase",
                   "nucleosome"} | {x for x in I.ing_id if str(x).startswith(("preribo_", "ribosome_80S_", "mitoribosome", "SC_", "Arp23"))}

        def kind(r):
            if r.ing_id in curated: return "machine"
            if r.ing_id in het: return "heterodimer"
            if r.ing_id in om: return "homo_oligomer"
            return "monomer" if r.kind == "protein" else "complex"

        def src(r):
            if r.ing_id in om:
                lib = om[r.ing_id][0]
                return "afdb_complex" if "AF dimer" in str(olig.get(r.ing_id.replace("__homo", ""), "")) else "pdb"
            if r.ing_id in het: return "afdb_complex"
            if r.ing_id in curated: return "curated"
            return "pdb" if isinstance(r.pdb, str) and r.pdb else "afdb_monomer"
        O = pd.read_csv(f"{BUILD[cell]}/inventory/assembly/oligomers.csv")
        olig = dict(zip(O.ing_id, O.decision))
        I["k"] = [kind(r) for r in I.itertuples()]
        I["src"] = [src(r) for r in I.itertuples()]
        I["mass_pg"] = pgm(I.copies_per_cell, I.mass_da)
        I["copies"] = I.copies_per_cell
        return I.rename(columns={"ing_id": "id"})[["id", "k", "src", "copies", "mass_pg", "genes"]]
    kmap = {"protein": "monomer", "complex": "complex", "oligomer": "homo_oligomer", "afdb_homodimer": "homo_oligomer",
            "afdb_heterodimer": "heterodimer"}
    S["k"] = S.kind.map(kmap).fillna(S.kind)
    S.loc[S.species_id.isin(["RIBO80S", "NPC", "NUCLEOSOME", "CPX-5183", "CPX-5223"]), "k"] = "machine"
    S["src"] = S.struct_src.astype(str).str.split(":").str[0]
    return S.rename(columns={"species_id": "id"})[["id", "k", "src", "copies", "mass_pg", "genes"]]


def main(cell, run, out):
    os.makedirs(out, exist_ok=True)
    A = f"{run}/inventory/assembly"
    I = pd.read_csv(f"{A}/ingredients.csv")
    I["mass_pg"] = pgm(I.copies_per_cell, I.mass_da)
    I["src"] = I.struct_src.astype(str).str.split(":").str[0]
    O = old_species(cell)
    kn = I.groupby(["kind", "src"]).agg(n=("ing_id", "size"), mass_pg=("mass_pg", "sum")).reset_index().assign(build="unified")
    ko = O.groupby(["k", "src"]).agg(n=("id", "size"), mass_pg=("mass_pg", "sum")).reset_index().rename(columns={"k": "kind"}).assign(
        build="current")
    K = pd.concat([ko, kn]).pivot_table(index=["kind", "src"], columns="build", values=["n", "mass_pg"], fill_value=0)
    K.columns = [f"{a}_{b}" for a, b in K.columns]
    K = K.reset_index()
    K.to_csv(f"{out}/{cell}_kinds.tsv", sep="\t", index=False)
    G = json.load(open(f"{A}/gate.json"))
    L = pd.read_csv(f"{A}/ledger.tsv", sep="\t")
    B = pd.read_csv(f"{A}/gene_balance.tsv", sep="\t")
    # per-gene packed (assemblies + free) vs inventory, both builds (unlogged overdraw)
    def per_gene(T, genes_col="genes", stoich=None):
        use = {}
        for r in T.itertuples():
            gs = str(getattr(r, genes_col)).split(";")
            ss = str(r.stoich).split(";") if stoich else ["1"] * len(gs)
            for g, s in zip(gs, ss):
                try:
                    s = float(s)
                except ValueError:
                    s = 1.0
                use[g] = use.get(g, 0.0) + r.copies_per_cell * s
        return pd.Series(use)
    newu = pd.Series(dtype=float)
    acc_ = {}
    for c_, sj in zip(I.copies_per_cell, I.subunits):
        for g, k in json.loads(sj).items():
            acc_[g] = acc_.get(g, 0.0) + c_ * k
    newu = pd.Series(acc_)
    inv = B.set_index("gene")
    over = (newu.reindex(inv.index).fillna(0) - inv.inventory).clip(lower=0)
    logged_raise = inv.raised
    unlogged = (over - logged_raise).clip(lower=0)
    summ = dict(cell=cell, gate=G["passed"], max_residual=G["max_abs_residual"], totals=G["totals"], by_rule_pg=G["by_rule_pg"],
                overdraw_pg=float(pgm(over, inv.mass_da).sum()), overdraw_unlogged_pg=float(pgm(unlogged, inv.mass_da).sum()),
                n_assemblies=int((I.kind != "monomer").sum()),
                kinds={k: int(v) for k, v in I.kind.value_counts().items()},
                src_assemblies={k: int(v) for k, v in I[I.kind != "monomer"].src.value_counts().items()})
    # raises / drops per rule and the top genes
    R = L[L.kind.isin(["raise", "drop", "reserve"])].groupby(["kind", "rule_id"]).agg(pg=("delta_pg", "sum"), n_genes=("gene", "nunique"))
    summ["raises_drops"] = {f"{k}|{r}": dict(pg=round(float(v.pg), 5), n_genes=int(v.n_genes)) for (k, r), v in R.iterrows()}
    top = L[L.kind.isin(["raise", "drop"])].groupby(["kind", "gene", "rule_id"]).delta_pg.sum().abs().sort_values(ascending=False).head(25)
    summ["top_raise_drop_genes"] = [dict(kind=k, gene=g, rule=r, pg=round(float(v), 5)) for (k, g, r), v in top.items()]
    # 4x rule: outliers vs Complex Portal variants
    cp = pd.read_csv(CP[cell], sep="\t")
    df_acc = pd.read_csv(f"{A}/gene_balance.tsv", sep="\t")[["gene"]]
    R2 = pd.read_csv(f"{A}/copies_rule.tsv", sep="\t")
    S = pd.read_csv(f"{A}/ingredients.csv")
    gene2acc = dict(zip(S[S.kind == "monomer"].genes, S[S.kind == "monomer"].uniprot))
    for t in ("protein_table",):
        pass
    sets = []
    for r in cp.itertuples(index=False):
        sets.append((r[0], r[1], set(re.findall(r"([A-Z][A-Z0-9]{5,9})(?:-\w+)?\(\d+\)", str(r[4])))))
    acc_of = gene2acc
    if cell == "jurkat":
        v0 = pd.read_csv(f"{BUILD[cell]}/inventory/v0/inventory_v0.tsv", sep="\t")
        acc_of = dict(zip(v0.gene, v0.uniprot))
    else:
        pt = pd.read_parquet(f"{BUILD[cell]}/inventory/yeast/protein_table.parquet")
        acc_of = dict(zip(pt.gene, pt.uniprot))
    rows = []
    for r in R2.itertuples():
        for col, how in (("excluded_outliers", "left out"), ("capped_by_outliers", "capped")):
            v = getattr(r, col)
            if not isinstance(v, str) or not v:
                continue
            asm = r.assembly
            mem = next((s for c, n, s in sets if c == asm), None)
            for g in v.split(";"):
                a = acc_of.get(g)
                variant = None
                if mem is not None and a:
                    # a Complex Portal complex = this one without the outlier (and sharing >= 60% of the rest): peripheral
                    rest = mem - {a}
                    variant = any(a not in s and len(rest & s) >= 0.6 * len(rest) and c != asm for c, n, s in sets)
                rows.append(dict(step=r.step, assembly=asm, outlier=g, how=how, cp_variant_without=variant,
                                 detail=r.outlier_detail, limiting=r.limiting, copies=r.copies, median=r.median_trusted))
    # baseline: the same test for the subunits that are NOT outliers in the assemblies with an outlier
    base = []
    for asm in {x["assembly"] for x in rows}:
        mem = next((s for c, n, s in sets if c == asm), None)
        if mem is None:
            continue
        outl = {acc_of.get(x["outlier"]) for x in rows if x["assembly"] == asm}
        for a in mem - outl:
            rest = mem - {a}
            base.append(any(a not in s and len(rest & s) >= 0.6 * len(rest) and c != asm for c, n, s in sets))
    Ot = pd.DataFrame(rows)
    Ot.to_csv(f"{out}/{cell}_outliers.tsv", sep="\t", index=False)
    if len(Ot):
        summ["outliers"] = dict(n=len(Ot), left_out=int((Ot.how == "left out").sum()), capped=int((Ot.how == "capped").sum()),
                                with_cp_variant_without=int(Ot.cp_variant_without.fillna(False).sum()),
                                evaluable=int(Ot.cp_variant_without.notna().sum()),
                                baseline_non_outliers=dict(n=len(base), with_cp_variant_without=int(sum(base))),
                                left_out_with_variant=int(Ot[Ot.how == "left out"].cp_variant_without.fillna(False).sum()),
                                capped_with_variant=int(Ot[Ot.how == "capped"].cp_variant_without.fillna(False).sum()))
    json.dump(summ, open(f"{out}/{cell}_summary.json", "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("top_raise_drop_genes",)}, indent=1, default=str))
    print(K.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:4])
