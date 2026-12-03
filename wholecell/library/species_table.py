"""Assembly -> library species table (library.mode unified; next build). Part of the library stage: the table the
unified builder reads is made here from this build's assembly output, written to <bdir>/library/species_unified.tsv
(inspectable; the library_meta.json input hash covers it).

Input (the assembly contract, wholecell/library/unified_stage.py docstring), <assembly dir> = library.unified.assembly
(default {build}/inventory/assembly):
    ingredients.csv              one row per species (contract rev. 2026-12-03, unified_stage.py docstring): ing_id, kind,
                                 genes (';'), accs (';', per gene), stoich (';'), subunits (JSON {gene: stoich}, wins over
                                 genes/stoich when present), struct_src (afdb_monomer | afdb_complex | pdb) + struct_id
                                 (accession | AFDB model id | <pdb>/<assembly>), chain_map (JSON {exact chain name:
                                 accession}, every chain to build listed, symmetry copies 'A-2' included), keep_nucleic
                                 (JSON list of RNA chains), orient (optional: auto | none | ring_axis)
                                 Older outputs still read: struct_src '<kind>:<id>' (incl. curated:<id>), chain_map
                                 {chain: gene}, no accs / keep_nucleic columns.
    inventory_v0_complexed.tsv   gene -> uniprot (rows without accs)
Orientation: the row's orient value, else config library.unified.orient {ing_id: mode} (NPC: ring_axis), else auto.
Output columns (the builder's table): ing_id, kind, genes, accs, stoich, struct_src, chain_map ('A=P12345,B=P67890'),
orient, keep_nucleic ('A,B').

Transition rule (until the assembly writes keep_nucleic): a PDB complex/machine without a keep_nucleic column keeps the
RNA chains that the core structure hook keeps (hook.rna_chain_belongs on the assembly-1 file), as the structures_v2
harness did. Rows are never dropped or added here: one output row per assembly row.
"""
from __future__ import annotations

import json
import os

ACC_COLS = ["ing_id", "kind", "genes", "accs", "stoich", "struct_src", "chain_map", "orient", "keep_nucleic"]


def _fmt(x):
    x = float(x)
    return str(int(x)) if x == int(x) else repr(x)


def pdb_file(dirs, pid, asm="1"):
    for d in dirs:
        for n in (f"{pid}-assembly{asm}.cif.gz", f"{pid.upper()}-assembly{asm}.cif.gz", f"{pid.lower()}-assembly{asm}.cif.gz"):
            if os.path.exists(os.path.join(d, n)):
                return os.path.join(d, n)
    return None


def kept_rna_chains(path, name):
    """RNA chains of a PDB assembly file that belong to the species (hook.rna_chain_belongs), sorted"""
    import gemmi
    from .chains import entity_descriptions
    from .hook import rna_chain_belongs
    desc = entity_descriptions(path)
    st = gemmi.read_structure(path)
    st.setup_entities()
    n_rna = sum(1 for e in st.entities if e.polymer_type == gemmi.PolymerType.Rna)
    if not n_rna:
        return []
    na = set()
    for ch in st[0]:
        for r in ch:
            t = gemmi.find_tabulated_residue(r.name)
            if t is not None and t.is_nucleic_acid():
                na.add(ch.name)
                break
    return sorted(c for c in na if rna_chain_belongs(name, desc.get(c, ""), n_rna))


def build(assembly_dir, pdb_dirs=(), log=print, orient=None):
    """the builder's species table (pandas DataFrame, ACC_COLS) from an assembly output folder; orient: {ing_id:
    auto | none | ring_axis} for rows without an orient column value (config library.unified.orient)"""
    orient = orient or {}
    import pandas as pd
    I = pd.read_csv(os.path.join(assembly_dir, "ingredients.csv"), keep_default_na=False, dtype=str)
    G = pd.read_csv(os.path.join(assembly_dir, "inventory_v0_complexed.tsv"), sep="\t", keep_default_na=False, dtype=str)
    acc = dict(zip(G.gene, G.uniprot))
    rows, n_gene_maps, n_rna_rule, missing = [], 0, 0, []
    for r in I.to_dict("records"):
        sub = json.loads(r["subunits"]) if r.get("subunits") else {}
        if sub:
            genes, st = list(sub), [_fmt(v) for v in sub.values()]
        else:
            genes = [g for g in r["genes"].split(";") if g]
            st = [s for s in r["stoich"].split(";") if s]
        # accession per subunit gene: the inventory's gene -> uniprot (the row's accs column has the same values; the
        # gene names of the subunits JSON are unambiguous where yeast names contain '; ')
        accs = [acc.get(g, "") for g in genes]
        src = r["struct_src"] if ":" in r["struct_src"] or not r.get("struct_id") else f"{r['struct_src']}:{r['struct_id']}"
        missing += [f"{r['ing_id']}:{g}" for g, a in zip(genes, accs) if not a]
        cm = r.get("chain_map", "") or ""
        if cm.startswith("{"):
            own = set(accs)
            m = {}
            for c, v in json.loads(cm).items():
                if v in own:                              # contract: {chain: accession}
                    m[c] = v
                elif acc.get(v):                          # transition: {chain: gene}
                    m[c] = acc[v]
                    n_gene_maps += 1
            cm = ",".join(f"{c}={a}" for c, a in m.items())
        kn = r.get("keep_nucleic", None)
        if kn is not None and kn != "":
            kn = ",".join(json.loads(kn)) if kn.startswith("[") else kn
        elif kn is None and src.startswith("pdb:") and r["kind"] in ("complex", "machine"):
            pid, _, asm = src[4:].partition("/")
            f = pdb_file(pdb_dirs, pid, asm or "1")
            kn = ",".join(kept_rna_chains(f, r.get("label") or r["ing_id"])) if f else ""
            n_rna_rule += 1
        rows.append(dict(ing_id=r["ing_id"], kind=r["kind"], genes=";".join(genes), accs=";".join(accs), stoich=";".join(st),
                         struct_src=src, chain_map=cm, orient=r.get("orient") or orient.get(r["ing_id"], "auto"),
                         keep_nucleic=kn or ""))
    S = pd.DataFrame(rows, columns=ACC_COLS)
    if missing:
        raise ValueError(f"species table: {len(missing)} subunits without a UniProt accession in inventory_v0_complexed.tsv "
                         f"(e.g. {missing[:5]})")
    log(f"species table: {len(S)} rows; {S.struct_src.str.split(':').str[0].value_counts().to_dict()}; chain maps "
        f"converted gene -> accession: {n_gene_maps} chains; keep_nucleic from the RNA-chain rule (no assembly column): "
        f"{n_rna_rule} rows, {(S.keep_nucleic != '').sum()} with kept nucleic-acid chains")
    return S


def write(cfg, bdir, out, log=print):
    """build the table of this build (config library.unified.assembly / pdb_dir / pdb_dirs_extra) and write it to out"""
    from .build import _path
    uc = cfg["library"]["unified"]
    adir = _path(cfg, bdir, uc.get("assembly", "{build}/inventory/assembly"))
    pdirs = [_path(cfg, bdir, uc["pdb_dir"])] + [_path(cfg, bdir, d) for d in uc.get("pdb_dirs_extra", [])] if uc.get("pdb_dir") else []
    S = build(adir, pdirs, log=log, orient=uc.get("orient") or {})
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + f".tmp{os.getpid()}"
    S.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, out)
    return S
