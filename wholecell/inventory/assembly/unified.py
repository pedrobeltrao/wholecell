"""Unified assembly (preset unified_v1, option `pools: unified`; next build 2026-12-03, rules simplified 2026-12-03 rev. 2).

One pool model for both cells: float copies per gene (the free pool) and a list of assemblies; no integer rounding here
(stochastic rounding at pack request time). Every copy edit is a ledger row (gene, step, rule_id, kind, delta copies,
reason): consume (free -> assembly), release (assembly -> free), raise (copies added), drop (copies removed), reserve
(free -> pre-placed structures, e.g. yeast F-actin); rows of kind exclude (delta 0) record subunits left out of an
assembly and structure chains that are not built. The gate (A9) checks per gene
    inventory + raised - dropped - reserved = in assemblies + free      (|residual| <= 1e-6 x max(1, inventory))
and fails the step otherwise.

Steps (core; a cell inserts plugin steps between them, e.g. the yeast pre-ribosomes):
  machines_geometry   listed machines whose copies come from the geometry (nucleosomes, NPCs): copies fixed, every
                      subunit consumed, shortfalls raised (rule geometry_count)
  machines            the other listed machines (ribosome, proteasome, ...): the copies rule
  complex_portal      Complex Portal, copies x mass descending; each complex from the subunit copies still free when its
                      turn comes (no skip rule, Pedro 2026-12-03 v7; overlapping variants share the pools), copies rule;
                      structure: two-protein 1:1 complexes -> AFDB model (when present and passing), else the best PDB
                      entry (mass coverage, residue coverage, resolution)
  homo_oligomers      PDB state (own chains of single-protein entries) >= 3 -> PDB; dimers -> AFDB homodimer when it
                      passes, else PDB; SEC-MS shares
  heterodimers        AFDB heterodimers, proportional allocation, bound fraction by evidence

ONE structure builder (pdb_species) for every PDB-built assembly (machines, Complex Portal, homo-oligomers, PDB
heterodimers): the chains of the assembly1 file as the library builds them (SIFTS chain -> UniProt, residues inside a
SIFTS segment; wholecell.library.unified.chains_from_pdb); subunits = proteins of the built chains, stoichiometry = their
chain counts (Complex Portal structures: divided by the counts' GCD, the chains of one copy kept), chain map = the kept
chains {chain: accession}, kept nucleic acids = the RNA chains of the structure (not tRNA / mRNA / spacers) plus the
nucleic-acid chains a machine list row names in its keep_nucleic column (data, e.g. the nucleosome DNA I,J); other DNA is
never kept.
Chains that are not built are named in the assembly row (dropped_chains) and the ledger (kind exclude).

Copies rule (A5, Pedro 2026-12-03): an assembly is built only if every subunit is EXPRESSED (inventory copies > 0, no
absent. / missing. rule); copies = median over the MEASURED subunits (no imputation / absence / override rule) of free /
stoich; a heteromeric assembly needs >= 2 measured subunit types; a measured subunit > outlier_ratio below the median is
left out (copies_rule.required_subunits are raised instead); the others below the median and the unmeasured subunits are
raised to it (ledger 'raise'); the excess stays free.
Compartments (A8): one class check for every assembly (soluble subunits in incompatible classes, e.g. lumen vs cytosol
vs mitochondrion, are not assembled); assembly weights = mass-weighted mean of the subunit weights unless listed.
"""
from __future__ import annotations

import collections
import gzip
import json
import math
import os
import re

import numpy as np
import pandas as pd

from .ingredient_steps import IngredientState, _k3, _lsum, read_fasta
from .steps import read_curated

AV = 6.02214076e23
TOL = 1e-6
NUC_SKIP = re.compile(r"tRNA|mRNA|messenger|\bETS\b|\bITS\d?\b", re.I)   # transient substrates, not machine subunits


def rna_rule(name=None):
    """which RNA chains of a structure belong to the assembly: a listed machine (name None) keeps every RNA chain but
    transient substrates (NUC_SKIP: tRNA, mRNA, spacers); a Complex Portal RNA complex keeps the chains of its own RNA
    (the structure hook's rule, wholecell.library.hook.rna_chain_belongs: e.g. no rRNA of a ribosome a factor is bound
    to); other assemblies keep none. DNA is never kept."""
    if name is None:
        return lambda desc, n_rna: not NUC_SKIP.search(desc)
    if name is False:
        return lambda desc, n_rna: False
    from ...library.hook import rna_chain_belongs
    return lambda desc, n_rna: rna_chain_belongs(name, desc, n_rna)


def pg(copies, mass_da):
    return copies * mass_da / AV * 1e12


# ------------------------------------------------------------------------------------------------ state
class UnifiedState(IngredientState):
    """free pool (gene -> float), assemblies (ing_id -> dict), ledger rows, trust / expression flags"""

    def __init__(self, ctx, params, o, df=None):
        self.ctx, self.o, self.params = ctx, o, params
        self.inputs = dict(params.get("inputs") or {})
        self.data = dict(params.get("data") or {})
        self._rcsb = None
        self._hooks = {}
        self.view = None
        self.legacy = {}
        self.oligo_map = {}
        self.df = df if df is not None else load_protein_table(self)
        self.df = self.df.drop_duplicates("gene").reset_index(drop=True)
        self.inv0 = dict(zip(self.df.gene, self.df.copies_per_cell.astype(float)))
        self.free = dict(self.inv0)
        self.mass = dict(zip(self.df.gene, self.df.mass_da.astype(float)))
        self.acc = dict(zip(self.df.gene, self.df.uniprot))
        self.gene_of = {a: g for g, a in self.acc.items() if isinstance(a, str) and a}
        self.w = {g: _w(x) for g, x in zip(self.df.gene, self.df.comp_weights)}
        self.ntm = dict(zip(self.df.gene, pd.to_numeric(self.df.n_tm, errors="coerce").fillna(0).astype(int)))
        self.asm = {}                                   # ing_id -> assembly dict
        self.ledger = []
        self.rule_rows = []                             # copies-rule decisions (copies_rule.tsv)
        self.step = None
        self.trusted, self.trust_reason, self.expressed = trust_flags(self)
        self.signal = signal_peptides(self)
        self.homo_state = {}                            # gene -> oligomeric state assigned by homo_oligomers
        self.struct_diag = {}                           # Complex Portal id -> structure selection diagnostics

    # ---- ledger
    def _row(self, g, kind, delta, rule, reason, assembly=""):
        self.ledger.append(dict(gene=g, step=self.step, rule_id=rule, kind=kind, delta_copies=float(delta),
                                delta_pg=pg(float(delta), self.mass.get(g, 0.0)), assembly=assembly, reason=reason))

    def raise_(self, g, n, rule, reason, assembly=""):
        if n <= 0:
            return
        if g not in self.free:
            raise KeyError(f"raise of unknown gene {g}")
        self.free[g] += n
        self.raised_g = getattr(self, "raised_g", {})
        self.raised_g[g] = self.raised_g.get(g, 0.0) + n
        self._row(g, "raise", n, rule, reason, assembly)

    def drop(self, g, n, rule, reason):
        if n <= 0:
            return
        if n > self.free[g] * (1 + 1e-12) + 1e-9:
            raise ValueError(f"drop {g}: {n} > free {self.free[g]}")
        self.free[g] = max(0.0, self.free[g] - n)
        self._row(g, "drop", -n, rule, reason)

    def reserve(self, g, n, rule, reason, assembly=""):
        if n <= 0:
            return
        self.free[g] = max(0.0, self.free[g] - n)
        self._row(g, "reserve", -n, rule, reason, assembly)

    # ---- assemblies
    def add(self, a, raise_ok=(), raise_rule="untrusted_subunit", raise_reason=""):
        """add assembly `a` (ing_id, kind, label, sub {gene: stoich}, copies, struct_src, struct_id, ...): consume copies x
        stoich of every subunit from the free pool; a shortfall of a gene in raise_ok is raised first (ledger), a
        float-rounding shortfall (<= 1e-9 relative) is raised as rule float_rounding, any other shortfall is an error"""
        n = float(a["copies"])
        if n <= 0:
            return None
        if a["ing_id"] in self.asm:
            raise ValueError(f"assembly {a['ing_id']} added twice")
        rule_of = dict(raise_ok) if isinstance(raise_ok, dict) else {g: raise_rule for g in raise_ok}
        raise_ok = set(rule_of)
        for g, s in a["sub"].items():                   # check first: an assembly is added whole or not at all
            need, have = n * s, self.free.get(g, 0.0)
            if need > have and g not in raise_ok and need - have > 1e-9 * max(need, 1.0):
                raise ValueError(f"{self.step}: {a['ing_id']} needs {need:.3f} of {g}, free {have:.3f} (not raisable)")
        for g, s in a["sub"].items():
            need, have = n * s, self.free.get(g, 0.0)
            if need > have:
                short = need - have
                if g in raise_ok:
                    self.raise_(g, short, rule_of[g], raise_reason or f"raised to {n:.1f} x {s:g} for {a['ing_id']} ({rule_of[g]})",
                                a["ing_id"])
                else:
                    self.raise_(g, short, "float_rounding", "float rounding of the copies rule", a["ing_id"])
            self.free[g] -= need
            if self.free[g] < 0:
                self.free[g] = 0.0
            self._row(g, "consume", -need, a.get("rule", self.step), f"into {a['ing_id']}", a["ing_id"])
        for g in a.get("excluded_genes") or ():          # A5: measured outliers left out of the core (no copies move)
            self._row(g, "exclude", 0.0, "median_rule_outlier", f"> {self.o['copies_rule']['outlier_ratio']}x below the median: "
                      f"left out of {a['ing_id']}", a["ing_id"])
        for d in a.get("dropped_chains") or ():          # structure chains that are not built (no copies move)
            g = self.gene_of.get(d.get("acc") or "")
            if g:
                self._row(g, "exclude", 0.0, "chain_not_built", f"chain {d['chain']} of {a.get('struct_id', '')} not built: "
                          f"{d['why']}", a["ing_id"])
        a = dict(a)
        a.pop("excluded_genes", None)
        a.setdefault("step", self.step)
        a["copies"] = n
        a.setdefault("mass_da", _lsum(self.mass.get(g, 0.0) * s for g, s in a["sub"].items()) + a.get("extra_mass_da", 0.0))
        if not a.get("comp_weights"):
            a["comp_weights"] = self.mass_weighted(a["sub"])
        a.setdefault("n_tm", int(_lsum(self.ntm.get(g, 0) * s for g, s in a["sub"].items())))
        self.asm[a["ing_id"]] = a
        return a

    def release(self, ing_id, n, reason, rule=None):
        """take n copies of an assembly apart: its subunits go back to the free pool (ledger 'release')"""
        a = self.asm[ing_id]
        n = min(n, a["copies"])
        for g, s in a["sub"].items():
            self.free[g] += n * s
            self._row(g, "release", n * s, rule or self.step, reason, ing_id)
        a["copies"] -= n
        if a["copies"] <= 1e-12:
            del self.asm[ing_id]

    def used_genes(self):
        return {g for a in self.asm.values() for g in a["sub"]}

    def in_assemblies(self):
        c = collections.Counter()
        for a in self.asm.values():
            for g, s in a["sub"].items():
                c[g] += a["copies"] * s
        return c

    # ---- compartments (A8)
    def mass_weighted(self, sub):
        w, tot = {}, 0.0
        for g, s in sub.items():
            m = self.mass.get(g, 0.0) * s
            tot += m
            for k, v in self.w.get(g, {}).items():
                w[k] = w.get(k, 0.0) + v * m
        if tot <= 0:
            return {"cytosol": 1.0}
        z = _lsum(w.values()) or 1.0
        return {k: round(v / z, 4) for k, v in sorted(w.items(), key=lambda kv: -kv[1]) if v / z >= 1e-4}

    def comp_class(self, g):
        cc = self.o["compartment_check"]
        if self.ntm.get(g, 0) > 0:
            return None
        if self.signal.get(self.acc.get(g), False):
            return cc["signal_peptide"]
        w = self.w.get(g, {})
        tot = _lsum(w.values()) or 1.0
        for c, keys in cc["classes"].items():
            if _lsum(v for k, v in w.items() if k in keys) / tot > cc["min_share"]:
                return c
        return None

    def compartments_ok(self, genes, ing_id=None):
        """None if the subunits can meet, else the reason (classes of the soluble subunits incompatible)"""
        cc = self.o["compartment_check"]
        keep = set(cc.get("keep") or [])
        if ing_id and ing_id in keep:
            return None
        gs = list(genes)
        if len(gs) == 2 and (f"{gs[0]}-{gs[1]}" in keep or f"{gs[1]}-{gs[0]}" in keep):
            return None
        bad = {frozenset(p) for p in cc["incompatible"]}
        cls = {g: self.comp_class(g) for g in gs}
        # a class counts when it holds >= min_class_mass_frac of the classified subunit mass or >= half of the classified
        # subunit types (so a pair is checked subunit by subunit, while one mis-localised subunit of a large complex is not
        # enough to reject it)
        cm = collections.Counter(); ct = collections.Counter()
        for g, c in cls.items():
            if c:
                cm[c] += self.mass.get(g, 0.0); ct[c] += 1
        tm, tt = _lsum(cm.values()) or 1.0, sum(ct.values()) or 1
        f = float(cc.get("min_class_mass_frac", 0.2))
        seen = sorted(c for c in cm if cm[c] / tm >= f or ct[c] / tt >= 0.5)
        for i, a in enumerate(seen):
            for b in seen[i + 1:]:
                if frozenset((a, b)) in bad:
                    ex = {c: sorted(g for g, x in cls.items() if x == c)[:3] for c in (a, b)}
                    return f"incompatible compartments {a} {ex[a]} vs {b} {ex[b]}"
        return None

    def not_expressed(self, genes):
        """the genes that are not expressed in this cell (inventory copies 0 or an absent. / missing. rule)"""
        return [g for g in genes if not self.expressed.get(g, False)]

    # ---- copies rule (A5)
    def copies_rule(self, units, label, record=True, rated=None, machine=False):
        """units: list of (unit_id, stoich, [genes]) (a unit = a gene or a family of genes encoding the same protein).
        Every unit must be expressed (any of its genes); >= 2 measured unit types for a heteromeric assembly; copies =
        the median over the measured units (any gene measured) of free / stoich when >= outlier_min_measured (3) measured
        types, where a measured unit > outlier_ratio below the median is left out unless it holds a
        copies_rule.required_subunits gene (raised instead); with 2 measured types (or a single-unit assembly) copies =
        the smaller of them (the limiting partner), nothing left out (Pedro 2026-12-03, rev. v6). Units below the copies
        and the unmeasured units are raised to it (raise_map: gene -> rule id).
        rated: unit ids that set the median (default: all; the yeast pre-ribosomes rate their assembly factors only);
        the other units are raised to it (rule median_rule) and never left out.
        machine: a listed machine (always built; Pedro 2026-12-04, v8c): the rule runs on the remaining pool, a measured
        unit used up by earlier assemblies counts as unmeasured (no vote, raised: untrusted_subunit:used_by_earlier), a
        partly used one votes with what is left; the 4x test compares its inventory copies with this median; no leftover
        cap. Other assemblies: the 4x test compares inventory copies with the inventory median and the leftover cap
        applies (a used-up measured unit = not built).
        Returns dict(n, excluded=[unit ids left out], untrusted=[unit ids], raise_map, why) (n = 0 with why)"""
        ro = self.o["copies_rule"]
        avail = {u: _lsum(self.free.get(g, 0.0) for g in gs) / s for u, s, gs in units}
        gen = {u: gs for u, s, gs in units}
        rated = set(gen) if rated is None else set(rated)
        trusted = [u for u, s, gs in units if u in rated and any(self.trusted.get(g, False) for g in gs)]
        untrusted = [u for u, s, gs in units if not any(self.trusted.get(g, False) for g in gs)]
        stoich = {u: s for u, s, gs in units}
        inv0 = getattr(self, "inv0", None) or self.free
        avail0 = {u: _lsum(inv0.get(g, 0.0) for g in gen[u]) / stoich[u] for u in gen}
        used = []
        if machine:     # listed machines (Pedro 2026-12-04, v8c): a measured unit used up by earlier assemblies counts as
            used = [u for u in trusted if avail[u] < 1.0 <= avail0[u]]     # unmeasured here: no vote, raised
            trusted = [u for u in trusted if u not in used]
            untrusted = untrusted + used
        out = dict(label=label, n=0.0, excluded=[], untrusted=untrusted, why="", median_trusted=None, raise_map={},
                   raised_trusted=[], limited_by=None, used_by_earlier=used)
        nexp = [u for u, s, gs in units if not any(self.expressed.get(g, False) for g in gs)]
        need = min(2, len(units))                       # a heteromeric assembly needs two measured subunit types
        if nexp:
            out["why"] = f"subunit not expressed: {nexp[:5]}"
        elif len(trusted) < need:
            out["why"] = f"{len(trusted)} measured subunit type(s), {need} needed"
        if out["why"]:
            if record:
                self.rule_rows.append(_rule_row(self.step, out, avail))
            return out
        req = set(ro.get("required_subunits") or ())     # obligate subunits: raised to the median, never left out
        # the 4x test is a test of the MEASUREMENT (Pedro 2026-12-04, v8): it reads the inventory copies, not the pool
        # left by earlier assemblies; copies come from the remaining pool
        if len(trusted) < int(ro["outlier_min_measured"]):   # 1-2 measured types: the limiting one, nothing left out
            med = float(min(avail[u] for u in trusted))
            low = lambda u: False
        else:                                            # >= 3: the median; a measured unit > outlier_ratio below is left out
            med = float(np.median([avail[u] for u in trusted]))
            med0 = med if machine else float(np.median([avail0[u] for u in trusted]))   # machines: vs the pool median
            low = lambda u: avail0[u] * float(ro["outlier_ratio"]) < med0
        out["median_trusted"] = med
        out["excluded"] = [u for u in trusted if low(u) and not req.intersection(gen[u])]
        keep = [u for u, _, _ in units if u not in out["excluded"]]
        if len(keep) < need:
            out["why"] = f"< 2 subunit types left after leaving out {out['excluded']}"
            if record:
                self.rule_rows.append(_rule_row(self.step, out, avail))
            return out
        # leftovers make an assembly smaller, never incomplete: a kept measured unit supplies its free copies plus the
        # raise its MEASUREMENT allows (up to the copies, minus what earlier assemblies already raised for it); a unit
        # untouched so far is never limiting (as before), one used up by earlier assemblies limits (0 copies: not built)
        rg = getattr(self, "raised_g", {})
        if machine:                     # listed machines are always built: no leftover cap (used-up units are raised above)
            caps = {}
        else:
            caps = {u: avail[u] + max(0.0, med - avail0[u] - _lsum(rg.get(g, 0.0) for g in gen[u]) / stoich[u])
                    for u in keep if u in rated and u not in untrusted}
        lim = min(sorted(caps), key=lambda u: caps[u]) if caps else None
        if lim is not None and caps[lim] < med * (1 - 1e-12):
            med = float(caps[lim])
            out["limited_by"] = lim
            if med < 1.0:
                out["why"] = f"subunit {lim} used up by earlier assemblies"
        out["n"] = med
        out["raised_trusted"] = [u for u in keep if u not in untrusted and avail[u] < med]
        if out.get("limited_by") and out["n"] < 1.0:
            out["n"] = 0.0
            if record:
                self.rule_rows.append(_rule_row(self.step, out, avail))
            return out
        out["raise_map"] = {g: ("untrusted_subunit:used_by_earlier" if u in used else "untrusted_subunit" if u in untrusted else
                                "median_rule" if u not in rated else
                                "required_subunit" if req.intersection(gen[u]) and low(u) else "median_rule")
                            for u in keep for g in gen[u]}
        if record:
            self.rule_rows.append(_rule_row(self.step, out, avail))
        return out

    # ---- outputs
    def write_tsv(self, df, name):
        from ... import build
        build.atomic_save(self.out(name), lambda t: df.to_csv(t, sep="\t", index=False))


def _rule_row(step, r, avail):
    return dict(step=step, assembly=r["label"], copies=r["n"], median_trusted=r["median_trusted"],
                raised_trusted=";".join(map(str, r.get("raised_trusted") or [])),
                excluded_outliers=";".join(map(str, r["excluded"])), untrusted_raised=";".join(map(str, r["untrusted"])),
                why=r["why"], limited_by=r.get("limited_by") or "", outlier_detail=json.dumps({str(u): round(avail[u], 1) for u in r["excluded"]}))


def _w(x):
    if isinstance(x, dict):
        return dict(x)
    if not isinstance(x, str) or not x:
        return {"cytosol": 1.0}
    if x.startswith("{"):
        return json.loads(x)
    out = {}
    for t in x.split(";"):
        k, v = t.split(":")
        out[k] = float(v)
    return out


# ------------------------------------------------------------------------------------------------ inputs
def load_protein_table(st):
    """inputs.protein_table: the yeast stage-1 protein table (parquet; columns gene, uniprot, name, copies_per_cell, mass_da,
    comp_weights, n_tm, oligomer_n) or the Jurkat inventory_v0.tsv (gene, uniprot, mass_da, copies, compartments,
    transmembrane) converted to that layout"""
    from .ingredient_steps import read_protein_table
    df = read_protein_table(st.frozen("protein_table"))
    if "copies_per_cell" not in df.columns:
        df = pd.DataFrame(dict(gene=df.gene, uniprot=df.uniprot.fillna(""), name=df.gene,
                               copies_per_cell=df.copies.astype(float), mass_da=df.mass_da.fillna(0.0).astype(float),
                               comp_weights=[json.dumps(_w(c)) for c in df.compartments],
                               n_tm=df.transmembrane.astype(str).eq("True").astype(int), oligomer_n=1))
    return df


def trust_flags(st):
    """measured (trusted) = inventory copies > 0 and no copies-table rule id with an untrusted prefix (imputation,
    absence, overrides: options.trust.untrusted_rule_prefixes); expressed = inventory copies > 0 and no rule id with a
    trust.not_expressed_rule_prefixes prefix (absent., missing.); proteins whose UniProt 'Encoded in' is one of
    trust.unmeasured_encoded_in (inputs.encoded_in; the mitochondrial genome) are unmeasured and expressed.
    Returns (trusted, reason, expressed)."""
    to = st.o["trust"]
    ct = pd.read_csv(st.frozen("copies_table"), sep="\t")
    ct = ct.drop_duplicates("gene").set_index("gene")
    pre = tuple(to.get("untrusted_rule_prefixes") or ())
    off = tuple(to.get("not_expressed_rule_prefixes") or ())
    org = set(to.get("unmeasured_encoded_in") or ())
    enc = set()
    if org and st.inputs.get("encoded_in"):           # genome of origin (UniProt 'Encoded in'): organelle-encoded proteins
        E = pd.read_csv(st.frozen("encoded_in"), sep="\t", dtype=str, keep_default_na=False)
        enc = set(E.Entry[E["Encoded in"].isin(org)])
    trusted, why, expressed = {}, {}, {}
    for g in st.free:
        rules = [x for x in str(ct.loc[g].get("rule_ids", "")).split(";") if x] if g in ct.index else []
        inv = float(st.inv0.get(g, 0.0))
        expressed[g] = inv > 0 and not (off and any(x.startswith(off) for x in rules))
        bad = [x for x in rules if x.startswith(pre)] if pre else []
        if st.acc.get(g) in enc:                      # unmeasured (raised, never left out) and expressed, also at 0 copies
            trusted[g], why[g], expressed[g] = False, f"encoded in {'/'.join(sorted(org))} (unmeasured)", True
        elif g not in ct.index:
            trusted[g], why[g] = False, "not in the copies table"
        elif not inv > 0:
            trusted[g], why[g] = False, "zero copies"
        elif bad:
            trusted[g], why[g] = False, f"rule {bad[0]}"
        else:
            trusted[g], why[g] = True, "measured"
    return trusted, why, expressed


def signal_peptides(st):
    """UniProt accession -> has an annotated signal peptide (inputs.uniprot_features: Entry, Signal peptide)"""
    if not st.inputs.get("uniprot_features"):
        return {}
    U = pd.read_csv(st.frozen("uniprot_features"), sep="\t", usecols=["Entry", "Signal peptide"])
    return dict(zip(U.Entry, U["Signal peptide"].notna() & (U["Signal peptide"].astype(str).str.len() > 0)))


def _resolve_input(st, v):
    head, _, rest = str(v).partition("/")
    if rest and head in (st.ctx.cfg.get("frozen_inputs") or {}):
        return os.path.join(st.ctx.frozen(head), rest)
    return st.ctx.resolve(v)


def pdb_dirs(st):
    """the cell's PDB assembly1 folders: inputs.pdb_assemblies, then inputs.pdb_assemblies_extra (one or a list)"""
    if getattr(st, "_pdb_dirs", None) is None:
        ex = st.inputs.get("pdb_assemblies_extra") or []
        ex = [ex] if isinstance(ex, str) else list(ex)
        st._pdb_dirs = [st.frozen("pdb_assemblies")] + [_resolve_input(st, v) for v in ex]
    return st._pdb_dirs


def _local_files(st):
    if getattr(st, "_files", None) is None:
        st._files = {}
        for d in pdb_dirs(st):
            for f in sorted(os.listdir(d)):
                if f.endswith("-assembly1.cif.gz"):
                    st._files.setdefault(f.split("-")[0].lower(), os.path.join(d, f))
    return st._files


def _local_assembly(st, pid):
    """assembly1 file of pid in the cell's PDB folders (first folder wins)"""
    return _local_files(st).get(str(pid).lower())


class SiftsPdbIndex:
    """entries_with(acc), entry_info(ids) from local data: SIFTS chain -> UniProt for the entries with a local assembly1
    file, wwPDB resolu.idx for the resolution. Ids lower case."""

    def __init__(self, sifts, files, resolu, accs=None, universe="local"):
        if isinstance(files, dict):
            self.files = dict(files)
        else:                                          # folders (scripts/dev/pdb_assembly_fetch.py)
            self.files = {}
            for d in ([files] if isinstance(files, str) else files):
                for f in sorted(os.listdir(d)):
                    if f.endswith("-assembly1.cif.gz"):
                        self.files.setdefault(f.split("-")[0].lower(), os.path.join(d, f))
        S = pd.read_csv(sifts, sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY"], dtype=str, keep_default_na=False)
        S["PDB"] = S.PDB.str.lower()
        S = S[S.SP_PRIMARY != ""]
        if accs is not None:                           # entries holding a protein of this cell (all their chains kept)
            S = S[S.PDB.isin(set(S.PDB[S.SP_PRIMARY.isin(accs)]))]
        if universe == "local":
            S = S[S.PDB.isin(set(self.files))]
        S = S.drop_duplicates()
        self.by_acc = S.groupby("SP_PRIMARY").PDB.agg(lambda s: sorted(set(s))).to_dict()
        self.up = S.groupby("PDB").SP_PRIMARY.agg(lambda s: sorted(set(s))).to_dict()
        self.res = {}
        for line in open(resolu):
            m = re.match(r"^(\w{4})\s*;\s*(-?[\d.]+)", line)
            if m:
                v = float(m.group(2))
                self.res[m.group(1).lower()] = v if v > 0 else None

    def entries_with(self, acc):
        return self.by_acc.get(acc, [])

    def entry_info(self, ids):
        return {i: (dict(uniprot=self.up[i], res=self.res.get(i, 99.0) or 99.0) if i in self.up else None) for i in ids}


def pdb_index(st):
    if st._rcsb is None:
        st._rcsb = SiftsPdbIndex(st.frozen("sifts"), _local_files(st), st.frozen("pdb_resolution"), accs=set(st.acc.values()))
    return st._rcsb


def _segments(st):
    """SIFTS of the entries holding a protein of this cell: ({pdb: {chain: [(res_beg, res_end, acc, sp_beg)]}} as
    wholecell.library.unified.sifts_segments, {pdb: {chain: accession with the most mapped residues}},
    {(pdb, acc): residues mapped in the best chain})"""
    if getattr(st, "_seg", None) is None:
        S = pd.read_csv(st.frozen("sifts"), sep="\t", comment="#",
                        usecols=["PDB", "CHAIN", "SP_PRIMARY", "RES_BEG", "RES_END", "SP_BEG", "SP_END"], dtype=str,
                        keep_default_na=False)
        S["PDB"] = S.PDB.str.lower()
        S = S[S.SP_PRIMARY != ""]
        S = S[S.PDB.isin(set(S.PDB[S.SP_PRIMARY.isin(set(st.acc.values()))]))]
        seg, span = {}, {}
        for p, c, a, rb, re_, sb, se in zip(S.PDB, S.CHAIN, S.SP_PRIMARY, S.RES_BEG, S.RES_END, S.SP_BEG, S.SP_END):
            try:
                t = (int(rb), int(re_), a, int(sb))
            except (ValueError, TypeError):
                continue
            seg.setdefault(p, {}).setdefault(c, []).append(t)
            try:
                n = int(se) - int(sb) + 1
            except (ValueError, TypeError):
                n = 0
            k = (p, c, a)
            span[k] = span.get(k, 0) + n
        cmap = {}
        for (p, c, a), n in sorted(span.items()):
            cur = cmap.setdefault(p, {}).get(c)
            if cur is None or n > span[(p, c, cur)]:
                cmap[p][c] = a
        best = {}
        for (p, c, a), n in span.items():
            best[(p, a)] = max(best.get((p, a), 0), n)
        st._seg, st._cmap, st._spans = seg, cmap, best
    return st._seg, st._cmap, st._spans


# ------------------------------------------------------------------------------------------------ PDB builder (one for all)
def pdb_chain_table(st, pid):
    """chains of the local assembly1 file of `pid` as the library builds them (wholecell.library.unified.chains_from_pdb on
    the SIFTS chain map of the entry). Returns dict(pid, title, n_res, chains=[dict(chain, kind protein|rna|dna|other,
    acc (SIFTS; '' if unmapped), n_res (residues the library builds; nucleic: nucleotides with a P / C4' atom), poly_len,
    desc (entity description), xyz (centroid, nm))]) or None when there is no local file. Cached per entry."""
    pid = str(pid).lower()
    cache = st.__dict__.setdefault("_ptab", {})
    if pid in cache:
        return cache[pid]
    fn = _local_assembly(st, pid)
    if fn is None:
        cache[pid] = None
        return None
    import gemmi
    from ...library.unified import chains_from_pdb
    blk = gemmi.cif.read(fn).sole_block()
    desc = {r[0]: gemmi.cif.as_string(r[1]) for r in blk.find("_entity.", ["id", "pdbx_description"])}
    title = gemmi.cif.as_string(blk.find_value("_struct.title") or "")
    s = gemmi.make_structure_from_block(blk)
    s.remove_hydrogens(); s.remove_ligands_and_waters(); s.setup_entities()
    seg, cmap, _ = _segments(st)
    # the SIFTS map names author chains; symmetry copies ('A-2') of the assembly file follow them here, and the chain_map
    # written for the library then lists every built chain by its exact name (the library builds exactly those)
    built, _ = chains_from_pdb(s, seg.get(pid, {}), cmap.get(pid, {}), match_copies=True)
    bmap = {c.name: c for c in built}
    rows, ntot = [], 0
    for ch in s[0]:
        pol = ch.get_polymer()
        if len(pol) == 0:
            continue
        pt = pol.check_polymer_type()
        kind = ("protein" if pt in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD) else
                "rna" if pt == gemmi.PolymerType.Rna else
                "dna" if pt in (gemmi.PolymerType.Dna, gemmi.PolymerType.DnaRnaHybrid) else "other")
        ent = s.get_entity_of(pol)
        base = ch.name.split("-")[0]
        acc = cmap.get(pid, {}).get(base, "") if kind == "protein" else ""
        rn = None
        if ch.name in bmap:
            xyz, n = bmap[ch.name].xyz.mean(0), len(bmap[ch.name].xyz)
            rn = np.unique(bmap[ch.name].resnum).astype(np.int32)
        else:
            at = [(a.pos.x / 10, a.pos.y / 10, a.pos.z / 10) for r in pol for a in r if a.name in ("CA", "P", "C4'")]
            xyz = np.mean(at, axis=0) if at else np.zeros(3)
            n = sum(1 for r in pol if r.find_atom("P", "*") or r.find_atom("C4'", "*")) if kind in ("rna", "dna") else 0
        ntot += len(pol)
        rows.append(dict(chain=ch.name, kind=kind, acc=acc, n_res=int(n), poly_len=len(pol), resnum=rn,
                         desc=desc.get(ent.name, "") if ent is not None else "", xyz=np.asarray(xyz, float)))
    cache[pid] = dict(pid=pid, title=title, n_res=ntot, chains=rows)
    return cache[pid]


def tm_segments(st):
    """UniProt accession -> TRANSMEM segments [(begin, end)] (inputs.uniprot_features, column Transmembrane)"""
    if getattr(st, "_tmseg", None) is None:
        st._tmseg = {}
        if st.inputs.get("uniprot_features"):
            U = pd.read_csv(st.frozen("uniprot_features"), sep="\t", usecols=["Entry", "Transmembrane"], dtype=str,
                            keep_default_na=False)
            for a, t in zip(U.Entry, U.Transmembrane):
                seg = [(int(x), int(y)) for x, y in re.findall(r"TRANSMEM (\d+)\.\.(\d+)", t)]
                if seg:
                    st._tmseg[a] = seg
    return st._tmseg


def tm_coverage(st, chains_by_gene, table):
    """share of the TRANSMEM residues of the assembly's TM proteins (per protein type, UniProt features) that are
    resolved in the kept chains of the entry (union over a protein's chains); None without TM proteins"""
    seg = tm_segments(st)
    rn = {c["chain"]: c.get("resnum") for c in table["chains"]}
    tot = got = 0
    for g, chs in chains_by_gene.items():
        sg = seg.get(st.acc.get(g))
        if not sg:
            continue
        tmres = set()
        for a, b in sg:
            tmres.update(range(a, b + 1))
        have = set()
        for c in chs:
            if rn.get(c) is not None:
                have.update(int(x) for x in rn[c])
        tot += len(tmres)
        got += len(tmres & have)
    return (got / tot) if tot else None


def pdb_species(st, pid, sub=None, divide=False, rna=None, keep=()):
    """the assembly a PDB entry gives (ONE builder for machines, Complex Portal complexes, homo-oligomers and PDB
    heterodimers). sub: {gene: stoich} of interest (None: every protein of the cell in the entry, a listed machine).
    Built protein chains whose accession is a gene of interest are the subunits; stoich = their chain counts, divided by
    the counts' GCD when `divide` (Complex Portal structures: crystal / symmetry copies; the chains of one copy are kept,
    greedily the nearest chain of a subunit still needed, starting from the first chain of the rarest subunit); RNA
    chains kept by `rna` (rna_rule: machines all but tRNA / mRNA / spacers; Complex Portal RNA complexes their own RNA;
    others none; with `divide`, those nearest to a kept protein chain); keep: nucleic-acid chains (RNA or DNA, exact
    names) kept whatever the RNA rule says (machine list column keep_nucleic; a listed chain that is not a nucleic-acid
    chain of the file is an error); other DNA never.
    Returns dict(pid, struct_id, title, stoich {gene: k}, chains {gene: [chain]}, chain_map {chain: acc}, keep_nucleic
    [chain], n_nt, dropped [dict(chain, acc, why)], res_cov, n_res, divisor) or None (no local file)."""
    T = pdb_chain_table(st, pid)
    if T is None:
        return None
    gof = {st.acc[g]: g for g in sub} if sub is not None else st.gene_of
    keep_rna = rna or rna_rule(None)
    keep = set(keep or ())
    bad = keep - {c["chain"] for c in T["chains"] if c["kind"] in ("rna", "dna")}
    if bad:
        raise ValueError(f"{pid}: keep_nucleic chains {sorted(bad)} are not nucleic-acid chains of the assembly file")
    n_rna = len({c["desc"] for c in T["chains"] if c["kind"] == "rna"})
    by, dropped, rna = {}, [], []
    for c in T["chains"]:
        if c["kind"] == "protein":
            g = gof.get(c["acc"]) if c["acc"] else None
            if g is None:
                if sub is None:                          # a listed machine: every chain is accounted for
                    dropped.append(dict(chain=c["chain"], acc=c["acc"], why="protein not in the inventory" if c["acc"]
                                        else f"no SIFTS chain map ({c['desc'][:40]})"))
                continue
            if c["n_res"] == 0:
                dropped.append(dict(chain=c["chain"], acc=c["acc"], why="no residue in a SIFTS segment"))
                continue
            by.setdefault(g, []).append(c)
        elif c["chain"] in keep or (c["kind"] == "rna" and keep_rna(c["desc"], n_rna)):
            rna.append(c)
    counts = {g: len(v) for g, v in by.items()}
    d = 1
    if divide and len(counts) > 1:
        d = 0
        for n in counts.values():
            d = math.gcd(d, n)
    if d > 1:
        need = {g: n // d for g, n in counts.items()}
        g0 = min(counts, key=lambda g: (counts[g], g))
        sel = [min(by[g0], key=lambda c: c["chain"])]
        names = {sel[0]["chain"]}
        need[g0] -= 1
        while any(v > 0 for v in need.values()):
            P = np.array([c["xyz"] for c in sel])
            cand = [c for g, v in by.items() if need[g] > 0 for c in v if c["chain"] not in names]
            best = min(cand, key=lambda c: (float(np.min(np.linalg.norm(P - c["xyz"], axis=1))), c["chain"]))
            sel.append(best); names.add(best["chain"])
            need[gof[best["acc"]]] -= 1
        allp = [c for v in by.values() for c in v]
        A = np.array([c["xyz"] for c in allp])
        rna = [r for r in rna if allp[int(np.argmin(np.linalg.norm(A - r["xyz"], axis=1)))]["chain"] in names]
        by = {g: [c for c in v if c["chain"] in names] for g, v in by.items()}
    mass = st.mass
    stoich = {g: float(len(v)) for g, v in by.items()}
    tot = _lsum(mass[g] for g in by) or 1.0
    res_cov = _lsum(mass[g] * min(1.0, max(c["n_res"] for c in v) / (mass[g] / 110.0)) for g, v in by.items()) / tot \
        if by else 0.0
    chains_by_gene = {g: [c["chain"] for c in v] for g, v in by.items()}
    return dict(pid=T["pid"], struct_id=f"{T['pid']}/1", title=T["title"], stoich=stoich, tm_cov=tm_coverage(st, chains_by_gene, T),
                chains={g: [c["chain"] for c in v] for g, v in by.items()},
                chain_map={c["chain"]: c["acc"] for v in by.values() for c in v},
                keep_nucleic=[r["chain"] for r in rna], n_nt=int(sum(r["n_res"] for r in rna)), dropped=dropped,
                res_cov=float(res_cov), n_res=T["n_res"], divisor=d)


def species_without(sp, genes):
    """the species with the chains of `genes` removed (subunits left out by the copies rule)"""
    genes = set(genes)
    if not genes:
        return sp
    out = dict(sp)
    out["stoich"] = {g: k for g, k in sp["stoich"].items() if g not in genes}
    out["chains"] = {g: v for g, v in sp["chains"].items() if g not in genes}
    out["chain_map"] = {c: sp["chain_map"][c] for v in out["chains"].values() for c in v}
    return out


def best_assembly(st, sub, so, log, diag=None, all_passing=False, rna_name=False):
    """the PDB selection rule (Pedro 2026-12-03) on the cell's PDB index: entries covering >= min_coverage of the
    complex mass (SIFTS), SIFTS residue pre-filter, ranked by mass covered then resolution; the best verify_top are built
    (pdb_species, divide = True) and the first with mass coverage >= min_coverage, residue coverage of the covered
    subunits >= min_residue_coverage and < max_residues residues is chosen. Returns the pdb_species dict (+ res,
    coverage) or None (all_passing: the list of every passing entry)"""
    R = pdb_index(st)
    mass, acc_of = st.mass, st.acc
    hits = collections.Counter()
    for g in sub:
        for e in R.entries_with(acc_of[g]):
            hits[e] += mass[g] * sub[g]
    cand = [e for e, _ in hits.most_common(int(so["candidates"]))]
    info = R.entry_info(cand)
    tot = _lsum(mass[g] * sub[g] for g in sub)
    scored = []
    for e in cand:
        inf = info.get(e)
        if not inf:
            continue
        cov = _lsum(mass[g] * sub[g] for g in sub if acc_of[g] in inf["uniprot"]) / tot
        if cov >= so["min_coverage"]:
            scored.append((inf["res"] if inf["res"] is not None else 99.0, e, cov))
    n_mass = len(scored)
    seg, _, sp = _segments(st)
    keep = []
    for res, e, mc in scored:                         # SIFTS estimate of the residue coverage of the covered subunits
        if e not in seg:
            keep.append((res, e, mc)); continue
        gg = [g for g in sub if acc_of[g] in info[e]["uniprot"]]
        tot_m = _lsum(mass[g] for g in gg) or 1.0
        est = _lsum(mass[g] * min(1.0, sp.get((e, acc_of[g]), 0.0) / (mass[g] / 110.0)) for g in gg) / tot_m
        if est >= so["min_residue_coverage"]:
            keep.append((res, e, mc))
    scored = keep
    order = [(r_, e) for r_, e, mc in sorted(scored, key=lambda x: (-round(x[2], 2), x[0], x[1]))][:int(so["verify_top"])]
    if diag is not None:
        best_mass = max([_lsum(mass[g] * sub[g] for g in sub if acc_of[g] in (info.get(e) or {}).get("uniprot", ())) / tot
                         for e in cand] or [0.0])
        diag.update(n_candidates=len(cand), n_mass_ok=n_mass, n_residue_prefilter_ok=len(scored),
                    best_entry_mass_cov=round(best_mass, 3), checked=[])
    passing = []
    for res, pid in order:
        try:
            b = pdb_species(st, pid, sub, divide=True, rna=rna_rule(rna_name))
        except Exception as ex:                                   # noqa: BLE001  (unreadable file: next candidate)
            log(f"  {pid}: {ex}"); b = None
        if b is None:
            if diag is not None:
                diag["checked"].append((pid, "no local file / unreadable"))
            continue
        present = _lsum(mass[g] * sub[g] for g in b["stoich"]) / tot
        if diag is not None:
            diag["checked"].append((pid, round(present, 2), round(b["res_cov"], 2), b["n_res"],
                                    None if b["tm_cov"] is None else round(b["tm_cov"], 2)))
        tm_ok = b["tm_cov"] is None or b["tm_cov"] >= so["min_tm_coverage"]   # Pedro 2026-12-04 (v8): TM residues resolved
        if present >= so["min_coverage"] and b["res_cov"] >= so["min_residue_coverage"] and b["n_res"] < so["max_residues"] and tm_ok:
            b.update(res=res, coverage=b["res_cov"], mass_coverage=present)
            if not all_passing:
                return b
            passing.append(b)
    return passing if all_passing else None
# ------------------------------------------------------------------------------------------------ AFDB tables
def af_table(st, key, kind):
    """AFDB dimer table normalised: acc_a, acc_b, model, iptm, ipsae, pdockq2, local (model listed in a manifest of
    params.afdb_model_inputs)"""
    T = pd.read_csv(st.frozen(key), sep="\t" if st.frozen(key).endswith((".tsv", ".tsv.gz")) else ",")
    c = T.columns
    a = "uniprot_ac_1" if "uniprot_ac_1" in c else ("uniprotAccession_1" if "uniprotAccession_1" in c else "uniprotAccession")
    b = "uniprot_ac_2" if "uniprot_ac_2" in c else ("uniprotAccession_2" if "uniprotAccession_2" in c else a)
    if "max_ipSAE" in c:
        ips = T.max_ipSAE
    else:
        ips = T[["ipSAE_AB", "ipSAE_BA"]].max(axis=1)
    if "max_pDockQ2" in c:
        pdq = T.max_pDockQ2
    elif "max_pDockQ2_AB" in c:
        pdq = T.max_pDockQ2_AB
    else:
        pdq = T[["pDockQ2_AB", "pDockQ2_BA"]].max(axis=1)
    out = pd.DataFrame(dict(acc_a=T[a], acc_b=T[b], model=T.modelEntityId, iptm=T.ipTM.astype(float),
                            ipsae=ips.astype(float), pdockq2=pdq.astype(float)))
    out["local"] = out.model.isin(af_models_available(st))
    return out


def af_models_available(st):
    """AFDB complex model ids the build can read: the files listed in the md5 manifests of the frozen inputs
    params.afdb_model_inputs (the same inputs as the library's afdb_complex_dirs; a file in the folder but not in a
    manifest is not available, as in the library)"""
    if getattr(st, "_af_have", None) is None:
        from ...library.stage import read_manifest
        names = st.params.get("afdb_model_inputs") or []
        if not names:
            raise KeyError("inventory.params.assembly_unified.afdb_model_inputs (frozen inputs with md5 manifests) is required")
        fi = st.ctx.cfg.get("frozen_inputs") or {}
        have = set()
        for n in names:
            man = (fi.get(n) or {}).get("manifest")
            if not man:
                raise ValueError(f"afdb_model_inputs {n}: not a frozen input with a manifest")
            have |= {r["file"].split(".")[0] for r in read_manifest(man)}
        st._af_have = have
    return st._af_have


def af_passes(st, r, annotated=False):
    """AFDB quality gate (one for both cells): AFDB flag (max ipSAE >= ipsae_min and max pDockQ2 >= pdockq2_min) and
    ipTM >= iptm_min; an annotated dimer (PDB / UniProt state 2) only needs ipTM >= iptm_min. A pair whose model file is
    not available (af_table `local` False: not in the manifests of params.afdb_model_inputs) does not pass."""
    q = st.o["af_quality"]
    if getattr(r, "local", np.nan) is False or (isinstance(getattr(r, "local", None), (bool, np.bool_)) and not r.local):
        return False                                    # no model file (AFDB 404): the pair cannot be built
    if annotated:
        return r.iptm >= q["iptm_min"]
    return r.ipsae >= q["ipsae_min"] and r.pdockq2 >= q["pdockq2_min"] and r.iptm >= q["iptm_min"]


def interface_agreement(st):
    """B2 guard: the AF-vs-PDB interface table of part B (inputs.af_pdb_interface: cell, acc_a, acc_b, kind, af_model,
    pdb, agree, status; agree = interface-residue Jaccard >= 0.3). Returns {frozenset(acc_a, acc_b): (verdict, pdb)} for
    this cell, verdict 'agree' | 'disagree' (the AF pair is not used: the PDB entry is) | 'no_contact' (the two proteins
    do not touch in the PDB biological assembly: not built as an AF pair). Pairs not in the table: no PDB to compare."""
    p = st.inputs.get("af_pdb_interface")
    if not p:
        return {}
    T = pd.read_csv(st.frozen("af_pdb_interface"), sep="\t", dtype=str, keep_default_na=False)
    cell = str(st.ctx.cfg.get("cell_id", ""))
    if "cell" in T.columns and cell:
        T = T[T.cell == cell]
    out = {}
    for a, b, p_, ag, stt in zip(T.acc_a, T.acc_b, T.pdb, T.agree, T.status):
        v = "no_contact" if stt == "no_contacting_pdb_pair" else ("agree" if ag.lower() in ("true", "1") else "disagree")
        out[frozenset((a, b))] = (v, p_)
    st.ctx.say(f"AF-vs-PDB interfaces ({cell}): " + str(collections.Counter(v for v, _ in out.values())))
    return out




# ------------------------------------------------------------------------------------------------ listed machines
def families(st):
    """data.paralog_families (family, regex, family_sub, reason): genes encoding the same protein (histone cluster genes,
    yeast r-protein A / B paralogs) are ONE machine subunit: a structure chain of any member stands for the family and
    the family's copies are consumed from its members by their free pool. Returns gene -> (family, [members])."""
    if getattr(st, "_fam", None) is None:
        st._fam = {}
        if st.data.get("paralog_families"):
            F = read_curated(st.data["paralog_families"])
            genes = list(st.free)
            for r in F.itertuples(index=False):
                pat, mem = re.compile(r.regex), {}
                for g in genes:
                    if pat.match(g):
                        mem.setdefault(r.family or re.sub(r.family_sub, "", g), []).append(g)
                for f, gs in mem.items():
                    for g in gs:
                        st._fam.setdefault(g, (f, gs))
    return st._fam


def _split_family(st, units, n):
    """sub {gene: stoich}: each family's n x stoich split over its members by their free pool (equal split if empty)"""
    sub = {}
    for f, s, gs in units:
        tot = _lsum(st.free.get(g, 0.0) for g in gs)
        for g in gs:
            share = st.free.get(g, 0.0) / tot if tot > 0 else 1.0 / len(gs)
            if share > 0:
                sub[g] = sub.get(g, 0.0) + s * share
    for f, s, gs in units:                         # a family without any copies: its first gene (raised)
        if gs and not any(g in sub for g in gs):
            sub[gs[0]] = s
    return sub


def _safe(fn, *a):
    """a structure hook call; an exception (e.g. an entry without usable beads) counts as a failed build"""
    try:
        return fn(*a)
    except Exception as ex:                                   # noqa: BLE001
        return None, {"fail": f"structure hook error: {type(ex).__name__}: {ex}"[:200]}


def _struct_fields(sp):
    """assembly fields of a PDB species (the library contract)"""
    return dict(struct_src="pdb", struct_id=sp["struct_id"], pdb=sp["pid"], chain_map=dict(sp["chain_map"]),
                keep_nucleic=list(sp["keep_nucleic"]), dropped_chains=list(sp["dropped"]),
                extra_mass_da=sp["n_nt"] * NT_MASS_DA)


NT_MASS_DA = 330.0                                     # Da per kept nucleotide (as the structure hooks)


def pdb_machine(st, mid, pid, copies, comp_weights=None, membrane="", rated=None, geometry=False, kind="machine",
                keep_nucleic=()):
    """one listed machine through the PDB builder: subunits, stoichiometry and chain map from the structure (the whole
    listed assembly is one particle: no GCD division), paralog families pooled (families()), copies from the geometry
    (copies: a number) or the copies rule (copies 'copies_rule'; rated: unit ids that set the median); keep_nucleic:
    nucleic-acid chains kept besides the RNA rule's (pdb_species keep; their nucleotides add to the mass). Returns
    (assembly or None, outcome)"""
    sp = pdb_species(st, pid, None, divide=False, keep=keep_nucleic)
    if sp is None:
        return None, f"no local assembly1 file for {pid}"
    fam = families(st)
    units, chain_unit = {}, {}
    for g, k in sp["stoich"].items():
        f, gs = fam.get(g, (g, [g]))
        s0, _ = units.get(f, (0.0, gs))
        units[f] = (s0 + k, gs)
        chain_unit[g] = f
    U = [(f, s, list(gs)) for f, (s, gs) in units.items()]
    if not U:
        return None, f"{pid}: no built chain of a protein of this cell"
    genes = sorted({g for _, _, gs in U for g in gs})
    why = st.compartments_ok(sorted(sp["stoich"]), mid)
    if why:
        return None, why
    excl = []
    if geometry:
        nexp = [f for f, s, gs in U if len(st.not_expressed(gs)) == len(gs)]
        if nexp:
            return None, f"subunit not expressed: {nexp[:5]}"
        n, note = float(copies), "geometry count"
        raise_rule = {g: "geometry_count" for g in genes}
    else:
        r = st.copies_rule(U, mid, rated=rated, machine=True)
        if r["n"] <= 0:
            return None, r["why"]
        n, note = r["n"], "median rule"
        excl = list(r["excluded"])
        raise_rule = r["raise_map"]
        if excl:
            note += f"; left out (> {st.o['copies_rule']['outlier_ratio']}x below): {excl}"
            U = [u for u in U if u[0] not in excl]
            sp = species_without(sp, [g for g, f in chain_unit.items() if f in excl])
        if r.get("used_by_earlier"):
            note += f"; used up by earlier assemblies, raised as unmeasured: {r['used_by_earlier']}"
    sub = _split_family(st, U, n)
    tm = any(st.ntm.get(g, 0) > 0 for g in sub)
    b = st.o["complex_portal"]["structure"].get("builder")
    if tm and not geometry and b and st.o["complex_portal"]["require_orientable_tm"]:
        built, info = _safe(st.hook(b).complex, mid, sp["title"], pid.upper(), None, {g: 1 for g in sp["stoich"]}, st.acc,
                            False, True)
        if built is None:
            return None, f"membrane orientation failed ({info.get('fail')})"
    excl_genes = [g for f in excl for g in units[f][1]]
    a = dict(ing_id=mid, cpx=mid if mid.startswith("CPX-") else "", kind=kind, label=sp["title"], sub=sub, copies=n,
             membrane=membrane or ("TM" if tm else ""), rule="geometry_count" if geometry else "copies_rule",
             comp_weights=json.loads(comp_weights) if comp_weights else None, note=note, excluded_genes=excl_genes,
             **_struct_fields(sp))
    a = st.add(a, raise_ok={g: raise_rule.get(g, "untrusted_subunit") for g in sub}, raise_reason=f"{mid}: {note}")
    return a, f"added: {n:,.0f} copies ({note}); {len(U)} subunit types, {len(sp['chain_map'])} chains, " \
              f"{len(sp['keep_nucleic'])} nucleic-acid chains, {len(sp['dropped'])} chains not built" + \
              ("" if sp.get("tm_cov") is None else f"; TM residues resolved {sp['tm_cov']:.2f}")


def _machines(st, geometry):
    """data.machines (machine, pdb, copies = copies_rule | hook:<name> | count:<n>, comp_weights, membrane, reason,
    optional keep_nucleic = comma-separated nucleic-acid chains of the assembly file kept besides the RNA rule's, e.g. the
    DNA of a nucleosome): the listed machines of this pass (geometry counts first, then the copies rule)"""
    if not st.data.get("machines"):
        return
    M = read_curated(st.data["machines"])
    rows = []
    for m in M.itertuples(index=False):
        rule = m.copies
        is_geo = rule.startswith(("hook:", "count:"))
        if is_geo != geometry:
            continue
        if rule.startswith("hook:"):
            n = float(st.hook(rule[5:])(st))
        elif rule.startswith("count:"):
            n = float(rule[6:])
        elif rule == "copies_rule":
            n = "copies_rule"
        else:
            raise ValueError(f"data.machines {m.machine}: copies '{rule}' (copies_rule | hook:<name> | count:<n>)")
        kn = [c.strip() for c in str(getattr(m, "keep_nucleic", "") or "").split(",") if c.strip()]
        a, out = pdb_machine(st, m.machine, m.pdb, n, comp_weights=m.comp_weights or None, membrane=m.membrane or "",
                             geometry=is_geo, keep_nucleic=kn)
        st.ctx.say(f"machine {m.machine} ({m.pdb}): {out}")
        rows.append(dict(machine=m.machine, pdb=m.pdb, outcome=out, copies=a["copies"] if a else 0.0,
                         label=a["label"] if a else "", n_types=len(a["sub"]) if a else 0,
                         dropped_chains=json.dumps(a["dropped_chains"]) if a else ""))
    st.machine_rows = getattr(st, "machine_rows", []) + rows


def machines_geometry(st):
    _machines(st, geometry=True)


def machines(st):
    _machines(st, geometry=False)


# ------------------------------------------------------------------------------------------------ Complex Portal
RNA_TERMS = re.compile(r"URS[0-9A-F]+|CHEBI:13333[56]")
RNA_NAMES = re.compile(r"snoRNP|ribonucleoprotein|ribonuclease P|ribonuclease MRP|recognition particle|telomerase|snRNP|spliceosom", re.I)


def _cp_rows(st, cp):
    """Complex Portal rows with >= 2 protein types mapped to the cell (expanded participant list: sub-complexes
    expanded into their proteins; else column 5); accessions not in the inventory are listed (not_in_inventory)"""
    rows = []
    cols = list(cp.columns)
    ie = cols.index("Expanded participant list") if "Expanded participant list" in cols else None
    il = cols.index("Ligand") if "Ligand" in cols else None
    for r in cp.itertuples(index=False):
        txt = str(r[ie]) if ie is not None else ""
        if not txt or txt in ("-", "nan"):
            txt = str(r[4])
        sub, miss = {}, []
        for a, s in re.findall(r"([A-Z][A-Z0-9]{5,9})(?:-\w+)?\((\d+)\)", txt):
            g = st.gene_of.get(a)
            if g:
                sub[g] = sub.get(g, 0) + max(1, int(s))
            elif a not in miss:
                miss.append(a)
        if len(sub) < 2:
            continue
        lig = str(r[il]) if il is not None else "-"
        rows.append(dict(cpx=r[0], name=r[1], sub=sub, not_in_inventory=miss,
                         rna=bool(RNA_TERMS.search(str(r[4])) or RNA_NAMES.search(r[1]) or re.search(r"ribosomal subunit", r[1], re.I)),
                         ligand=lig not in ("-", "nan", "")))
    return rows


def _ing_id(cpx, name):
    return cpx.replace("-", "_") + "_" + re.sub(r"\W+", "_", name)[:32]


def complex_portal(st):
    o, so = st.o["complex_portal"], st.o["complex_portal"]["structure"]
    log = st.ctx.say
    cp = pd.read_csv(st.frozen("complex_portal"), sep="\t")
    builder = st.hook(so["builder"]) if so.get("builder") else None
    het = af_table(st, "afdb_heterodimers", "hetero")
    het_ok = {}
    for r in het.itertuples():
        if af_passes(st, r):
            k = frozenset((r.acc_a, r.acc_b))
            if k not in het_ok or r.ipsae > het_ok[k].ipsae:
                het_ok[k] = r
    agree = interface_agreement(st)
    rows = _cp_rows(st, cp)
    units = lambda sub: [(g, float(s), [g]) for g, s in sub.items()]
    pre = _prefetch_structures(st, rows, so)
    for r in rows:
        est = st.copies_rule(units(r["sub"]), r["cpx"], record=False)
        r["est"] = est["n"]
        r["mass_per_cell"] = est["n"] * _lsum(st.mass.get(g, 0) * s for g, s in r["sub"].items())
    rows.sort(key=lambda r: (-r["mass_per_cell"], r["cpx"]))
    tried = []
    acc_of = st.acc
    for r in rows:
        sub = r["sub"]
        rec = dict(complex_ac=r["cpx"], name=r["name"], n_types=len(sub), outcome="", struct_src="", struct_id="",
                   coverage=None, copies=0.0, excluded="", untrusted_raised="", raised_trusted="", uncovered="",
                   not_in_inventory=";".join(r["not_in_inventory"]), dropped_chains="", label="")
        if any(a.get("cpx") == r["cpx"] for a in st.asm.values()):     # the same complex is a listed machine (Jurkat ids)
            rec["outcome"] = "built as a listed machine"; tried.append(rec); continue
        nexp = st.not_expressed(sub)
        if nexp:
            rec["outcome"] = f"subunit not expressed ({';'.join(nexp[:5])})"; tried.append(rec); continue
        why = st.compartments_ok(sub)
        if why:
            rec["outcome"] = why; tried.append(rec); continue
        # structure: an AFDB pair for two-protein 1:1 complexes, else the PDB rule
        sp, kind = None, "complex"
        pair = len(sub) == 2 and all(v == 1 for v in sub.values())
        if pair and not r["rna"] and not r["ligand"]:
            a_, b_ = (acc_of[g] for g in sub)
            m = het_ok.get(frozenset((a_, b_)))
            ag = agree.get(frozenset((a_, b_)))
            if m is not None and (ag is None or ag[0] == "agree"):
                sp, kind = dict(struct_src="afdb_complex", struct_id=m.model, stoich=dict(sub), chain_map={}, keep_nucleic=[],
                                dropped=[], n_nt=0, title="", coverage=None), "heterodimer"
            elif m is not None:
                rec["af_vs_pdb"] = ag[0]                 # disagree / no contact: the PDB rule decides
        if sp is None:
            if r["cpx"] in pre:
                b = pre[r["cpx"]]
            else:
                st.struct_diag[r["cpx"]] = {}
                b = best_assembly(st, sub, so, log, diag=st.struct_diag[r["cpx"]], rna_name=r["name"] if r["rna"] else False)
            if b is None:
                d = st.struct_diag.get(r["cpx"], {})
                rec["pdb_diag"] = json.dumps(d)
                why = ("no AFDB pair / PDB entry >= mass coverage" if not d.get("n_mass_ok") else
                       "no PDB entry passes the SIFTS residue-coverage pre-filter" if not d.get("n_residue_prefilter_ok") else
                       "PDB entries fail the TM-residue coverage" if any(len(x) == 5 and x[4] is not None and x[4] < so["min_tm_coverage"]
                                                                          and x[1] >= so["min_coverage"] and x[2] >= so["min_residue_coverage"]
                                                                          for x in d.get("checked", [])) else
                       "PDB entries fail the residue coverage / size check" if any(len(x) == 5 for x in d.get("checked", [])) else
                       "PDB entries not local")
                rec["outcome"] = f"no structure ({why})"; tried.append(rec); continue
            sp = b
        psub = dict(sp["stoich"])
        rec["uncovered"] = ";".join(g for g in sub if g not in psub)   # stay free for the later steps
        if len(psub) < 2:
            rec["outcome"] = "structure covers one subunit type only (left to the homo-oligomer step)"; tried.append(rec); continue
        cr = st.copies_rule(units(psub), r["cpx"])
        rec.update(excluded=";".join(cr["excluded"]), untrusted_raised=";".join(cr["untrusted"]),
                   raised_trusted=";".join(cr.get("raised_trusted") or []),
                   struct_src=sp.get("struct_src", "pdb"), struct_id=sp["struct_id"], coverage=sp.get("coverage"))
        n = cr["n"]
        if n < float(o["min_copies"]):
            rec["outcome"] = f"< {o['min_copies']} copy ({cr['why'] or 'median ' + str(round(n, 2))})"; tried.append(rec); continue
        if cr["excluded"] and kind == "complex":
            sp = species_without(sp, cr["excluded"])
        psub = {g: k for g, k in psub.items() if g not in cr["excluded"]}
        excl = list(cr["excluded"])
        ing_id = _ing_id(r["cpx"], r["name"]) if o["ing_id"] == "cpx_name" else r["cpx"]
        tm = any(st.ntm.get(g, 0) > 0 for g in psub)
        info = {}
        if builder is not None and kind == "complex" and tm and o["require_orientable_tm"]:
            built, info = _safe(builder.complex, ing_id, r["name"], sp["pid"].upper(), None, psub, acc_of, False, True)
            if built is None:                           # unorientable: the next entry passing the selection rule
                for b2 in best_assembly(st, sub, so, log, all_passing=True, rna_name=r["name"] if r["rna"] else False):
                    if b2["pid"] == sp["pid"]:
                        continue
                    if not len(b2["stoich"]) >= 2:
                        continue
                    built2, info2 = _safe(builder.complex, ing_id, r["name"], b2["pid"].upper(), None, b2["stoich"], acc_of,
                                          False, True)
                    if built2 is None:
                        continue
                    cr2 = st.copies_rule(units(b2["stoich"]), r["cpx"])
                    if cr2["n"] >= float(o["min_copies"]) and len(b2["stoich"]) - len(cr2["excluded"]) >= 2:
                        built, info, cr, n, excl = built2, info2, cr2, cr2["n"], list(cr2["excluded"])
                        sp = species_without(b2, excl)
                        psub = {g: k for g, k in b2["stoich"].items() if g not in excl}
                        rec.update(struct_id=sp["struct_id"], coverage=b2.get("coverage"), excluded=";".join(excl),
                                   uncovered=";".join(g for g in sub if g not in b2["stoich"]))
                        break
            if built is None:
                rec["outcome"] = f"membrane orientation failed ({info.get('fail')})"; tried.append(rec); continue
        lacking = [g for g in sub if g not in psub] + [a for a in r["not_in_inventory"]]
        label = r["name"] + (f" [without {', '.join(lacking[:6])}{' ...' if len(lacking) > 6 else ''}]" if lacking else "")
        a = dict(ing_id=ing_id, cpx=r["cpx"], kind=kind, label=label, sub={g: float(k) for g, k in psub.items()},
                 copies=n, rule="copies_rule", rna=r["rna"], membrane="TM" if tm else "", memb_score=info.get("score"),
                 excluded_genes=excl, resolution=sp.get("res"), coverage=sp.get("coverage"),
                 **(_struct_fields(sp) if kind == "complex" else
                    dict(struct_src="afdb_complex", struct_id=sp["struct_id"], pdb="", chain_map={}, keep_nucleic=[],
                         dropped_chains=[])))
        st.add(a, raise_ok={g: cr["raise_map"].get(g, "untrusted_subunit") for g in psub if g in cr["raise_map"]},
               raise_reason=f"{r['cpx']}: raised to the complex count")
        rec.update(outcome="added", copies=n, label=label, dropped_chains=json.dumps(a["dropped_chains"]))
        tried.append(rec)
    T = pd.DataFrame(tried)
    st.write_csv(T, "complexes_tried.csv")
    log(f"Complex Portal: {int((T.outcome == 'added').sum())} added; " +
        str(T.outcome.str.replace(r" \(.*|\[.*", "", regex=True).value_counts().head(8).to_dict()))


_PF = None


def _pf_one(args):
    cpx, sub, rna_name = args
    st, so = _PF
    diag = {}
    try:
        b = best_assembly(st, sub, so, lambda *a: None, diag=diag, rna_name=rna_name)
    except Exception as ex:                                   # noqa: BLE001
        return cpx, ("error", str(ex)), diag
    return cpx, b, diag


def _prefetch_structures(st, rows, so):
    """structure choice of every Complex Portal row in parallel (it depends on the subunits only, not on the pools; no
    structure hook): {cpx: best_assembly result} (workers = params.workers)"""
    import multiprocessing as mp
    global _PF
    nw = int(st.params.get("workers", 1))
    if nw <= 1:
        return {}
    pdb_index(st)
    _segments(st)                                         # loaded once, before the workers fork
    jobs = [(r["cpx"], r["sub"], r["name"] if r["rna"] else False) for r in rows if not st.not_expressed(r["sub"])]
    _PF = (st, so)
    out = {}
    with mp.get_context("fork").Pool(nw) as pool:
        for cpx, b, diag in pool.imap_unordered(_pf_one, jobs, chunksize=4):
            if isinstance(b, tuple) and b and b[0] == "error":
                raise RuntimeError(f"structure choice of {cpx} failed: {b[1]}")
            out[cpx] = b
            st.struct_diag[cpx] = diag
    _PF = None
    st.ctx.say(f"structure choice prefetched for {len(out)} Complex Portal rows ({nw} workers)")
    return out


# ------------------------------------------------------------------------------------------------ homo-oligomers
_HO = None


def homo_entry(st, pid, acc, min_res):
    """own chains of `acc` in the entry (built chains with >= min_res residues) and whether other proteins are present
    (a protein chain of >= min_res residues that is not `acc`: antibodies, partners; such an entry is no evidence for the
    state). Returns (own chain names, mixed) or (None, None) without a local file."""
    T = pdb_chain_table(st, pid)
    if T is None:
        return None, None
    own = [c["chain"] for c in T["chains"] if c["kind"] == "protein" and c["acc"] == acc and c["n_res"] >= min_res]
    mixed = any(c["kind"] == "protein" and c["acc"] != acc and c["poly_len"] >= min_res for c in T["chains"])
    return own, mixed


def homo_tm_ok(st, pid, acc, own):
    """the TM-residue rule (min_tm_coverage) for a homo-oligomer entry: own chains resolve >= half the TRANSMEM residues"""
    g = st.gene_of.get(acc)
    T = pdb_chain_table(st, pid)
    c = tm_coverage(st, {g: own}, T) if (g and T is not None) else None
    return c is None or c >= st.o["complex_portal"]["structure"]["min_tm_coverage"]


def _ho_one(job):
    pid, acc = job
    st, min_res = _HO
    try:
        own, mixed = homo_entry(st, pid, acc, min_res)
        tm = homo_tm_ok(st, pid, acc, own) if own else True
    except Exception:                                        # noqa: BLE001  (unreadable file: no evidence)
        own, mixed, tm = None, None, True
    return pid, acc, own, mixed, tm


def _pdb_consensus_states(st, genes):
    """ONE homo-oligomer state rule for both cells (2026-12-03): the local PDB entries whose SIFTS map holds this protein
    only, with a chain covering >= min_chain_coverage of the UniProt length, the first max_entries ids; per entry the
    number of OWN built chains (>= min_chain_residues residues); entries with another protein chain (antibodies,
    partners) are no evidence; state = most common count (support >= min_support_frac of the counted entries, states
    > large_state need >= large_state_min_support entries), entry = the best-resolution entry of that state.
    Returns gene -> (state, entry, support, own chain names)."""
    import multiprocessing as mp
    global _HO
    h = st.o["homo_oligomers"]["pdb_consensus"]
    files = _local_files(st)
    seg, _, spans = _segments(st)
    lkey = "uniprot_reviewed" if st.inputs.get("uniprot_reviewed") else "uniprot_full"
    L = pd.read_csv(st.frozen(lkey), sep="\t", usecols=["Entry", "Length"]).drop_duplicates("Entry").set_index("Entry").Length.to_dict()
    by_acc = {}
    for p in sorted(seg):
        if p not in files:
            continue
        accs = {t[2] for v in seg[p].values() for t in v}
        if len(accs) != 1:
            continue
        a = next(iter(accs))
        if L.get(a) and spans.get((p, a), 0) / L[a] >= h["min_chain_coverage"]:
            by_acc.setdefault(a, []).append(p)
    by_acc = {a: v[:int(h["max_entries"])] for a, v in by_acc.items()}
    jobs = sorted({(p, st.acc[g]) for g in genes if st.acc.get(g) in by_acc for p in by_acc[st.acc[g]]})
    _HO = (st, int(h["min_chain_residues"]))
    res, tmok = {}, {}
    nw = int(st.params.get("workers", 1))
    if nw > 1:
        with mp.get_context("fork").Pool(nw) as pool:
            for pid, acc, own, mixed, tm in pool.imap_unordered(_ho_one, jobs, chunksize=20):
                res[pid] = (own, mixed); tmok[pid] = tm
    else:
        for j in jobs:
            pid, acc, own, mixed, tm = _ho_one(j)
            res[pid] = (own, mixed); tmok[pid] = tm
    _HO = None
    R = pdb_index(st)
    out = {}
    st.homo_evidence = []
    for g in genes:
        acc = st.acc.get(g)
        pids = by_acc.get(acc, [])
        ok = [p for p in pids if res.get(p, (None, None))[0] is not None and not res[p][1] and len(res[p][0]) >= 1]
        st.homo_evidence += [dict(gene=g, pdb=p, own_chains=len(res[p][0]) if res[p][0] is not None else None,
                                  mixed=res[p][1]) for p in pids]
        counts = [len(res[p][0]) for p in ok]
        if not counts:
            continue
        state, support = collections.Counter(counts).most_common(1)[0]
        if state < 2 or support / len(counts) < h["min_support_frac"]:
            continue
        if state > h["large_state"] and support < h["large_state_min_support"]:
            continue
        cands = [p for p in ok if len(res[p][0]) == state and tmok.get(p, True)]   # v8: TM residues resolved
        if not cands:
            st.homo_tm_rejected = getattr(st, "homo_tm_rejected", 0) + 1
            continue
        rk = lambda p: (R.res.get(p) or 99.0, p)
        pid = min(cands, key=rk)
        # next candidates when an entry cannot be membrane-oriented (2026-12-04, no TM grafting): the other entries of
        # this state, then the entries of the other observed states (most entries first; e.g. a connexon hexamer after
        # the gap-junction 12-mers), each best resolution first; same evidence filters (own chains >= 2, no other
        # protein, TM residues resolved)
        sup = collections.Counter(counts)
        nxt = sorted((p for p in ok if p != pid and len(res[p][0]) >= 2 and tmok.get(p, True)),
                     key=lambda p: (len(res[p][0]) != state, -sup[len(res[p][0])], len(res[p][0])) + rk(p))
        out[g] = (state, pid, f"{support}/{len(counts)}", res[pid][0],
                  [(len(res[p][0]), p, f"{sup[len(res[p][0])]}/{len(counts)}", res[p][0]) for p in nxt])
    return out


def homo_oligomers(st):
    o = st.o["homo_oligomers"]
    log = st.ctx.say
    from .. import secms as S2
    builder = st.hook(o["builder"]) if o.get("builder") else None
    inasm = st.in_assemblies()
    excl = re.compile(st.data["homo_oligomer_exclude_regex"]) if st.data.get("homo_oligomer_exclude_regex") else None
    cand = [g for g in st.free if st.free[g] >= o["min_free_copies"] and st.expressed.get(g)
            and inasm.get(g, 0.0) < o["max_frac_in_assemblies"] * st.inv0.get(g, 0.0) + 1e-9
            and not (excl and excl.match(g)) and isinstance(st.acc.get(g), str) and st.acc.get(g)]
    states = _pdb_consensus_states(st, cand)
    afh = af_table(st, "afdb_homodimers", "homo")
    agree = interface_agreement(st)
    af = {}
    for r in afh.itertuples():
        if r.acc_a not in af or r.ipsae > af[r.acc_a].ipsae:
            af[r.acc_a] = r
    lo = {"homo_oligomer_share": o["share"], "afdb_homodimer_share": o["af_share"]}
    sa = st.view.legacy_sec_assembly(int(o["share"].get("apex_k", 2))).set_index("uniprot") if st.view is not None else \
        pd.DataFrame(columns=["apex_app_kda", "mono_kda"])
    aex = {}
    if st.data.get("apex_check_exclude"):
        from .steps import apex_check_exclude
        aex = apex_check_exclude(st)
    side = o["share"].get("apex_check_side", "below")
    min_res = int(o["pdb_consensus"]["min_chain_residues"])
    rows = []
    for g in sorted(cand, key=lambda x: (-st.free[x], x)):
        acc = st.acc[g]
        stt = states.get(g)
        state, pid, why, own = (stt[0], stt[1], stt[2], stt[3]) if stt else (None, None, "", [])
        d = af.get(acc)
        ag = agree.get(frozenset((acc,)))              # homodimer rows: acc_a == acc_b
        if d is not None and ag is not None and ag[0] != "agree":
            if ag[0] == "disagree" and state is None:  # the PDB entry of the comparison, under the same own-chain rule
                own2, mixed2 = homo_entry(st, ag[1], acc, min_res)
                if own2 is not None and not mixed2 and len(own2) >= 2 and homo_tm_ok(st, str(ag[1]).lower(), acc, own2):
                    state, pid, why, own = len(own2), str(ag[1]).lower(), "AF/PDB interfaces disagree: PDB entry", own2
            d = None                                   # B2: the AF homodimer is not used (disagree / no PDB contact)
        src, n_ch = None, None
        if state is not None and state >= 3:
            src, n_ch = "pdb", state
        elif state == 2 or state is None:
            if d is not None and af_passes(st, d, annotated=state == 2):
                src, n_ch = "afdb_complex", 2
            elif state == 2 and pid:
                src, n_ch = "pdb", 2
        sid = (f"{pid}/1" if src == "pdb" else d.model if src == "afdb_complex" else "")
        row = dict(gene=g, uniprot=acc, free=st.free[g], state_evidence=why, pdb_state=state, struct_src=src or "",
                   struct_id=sid, n_chains=n_ch, af_model=d.model if d is not None else "",
                   af_iptm=d.iptm if d is not None else None, af_ipsae=d.ipsae if d is not None else None, share=None,
                   decision="monomer")
        if src is None:
            rows.append(row); continue
        tm = st.ntm.get(g, 0) > 0
        if builder is not None and tm:
            lib_id = f"{g}_oligo"
            # the chosen structure, then the next candidates (PDB entries: _pdb_consensus_states; an AF homodimer that
            # fails falls to the PDB entries of state 2) until one can be membrane-oriented; none -> monomer
            tries = [(src, n_ch, pid, why, own)]
            if stt and (src == "pdb" or state == 2):
                tries += [("pdb", s2, p2, w2, o2) for s2, p2, w2, o2 in ([(state, stt[1], stt[2], stt[3])] if src != "pdb"
                                                                          else []) + list(stt[4])]
            failed = []
            for src2, n2, p2, w2, o2 in tries:
                if src2 == "afdb_complex":
                    built, info = _safe(builder.af_homodimer, lib_id, d.model, acc, tm)
                else:
                    built, info = _safe(builder.pdb_homo, lib_id, p2, n2, tm, acc)
                if built is not None:
                    break
                failed.append(d.model if src2 == "afdb_complex" else p2)
            if built is None:
                row["decision"] = f"membrane orientation failed ({info.get('fail')}; tried {';'.join(failed)})"
                rows.append(row); continue
            if failed:
                src, n_ch, pid, own = src2, n2, p2, o2
                why = f"{w2} (not orientable: {';'.join(failed)})"
                sid = f"{pid}/1" if src == "pdb" else d.model
                row.update(state_evidence=why, pdb_state=n_ch if src == "pdb" else state, struct_src=src, struct_id=sid,
                           n_chains=n_ch)
        # SEC-MS share
        from_af = src == "afdb_complex"
        ex = aex.get(acc)
        if from_af:
            share, k = S2.homodimer_share(st.view, acc, lo), lo["afdb_homodimer_share"].get("k")
        else:
            if ex is None and st.view is not None:
                a4 = st.view.a(acc, o["share"]["apex_check_min_k"])
                if not S2.homo_apex_ok(acc, n_ch, sa, a4, lo):
                    above = acc in sa.index and sa.apex_app_kda[acc] / (n_ch * sa.mono_kda[acc]) > o["share"]["apex_ratio"][1]
                    if not (side == "below" and above):
                        row["decision"] = "SEC apex check: monomer"; rows.append(row); continue
            v = ex["view"] if (ex is not None and ex["view"] is not None) else st.view
            share, k = S2.homo_share(v, acc, n_ch, lo)
        if share != share:
            share = float((lo["afdb_homodimer_share"] if from_af else lo["homo_oligomer_share"])["default"])
        share = float(min(max(share, 0.0), 1.0))
        n_olig = share * st.free[g] / n_ch
        row.update(share=share)
        if n_olig < o["min_oligomers"]:
            row["decision"] = "share x free < 1 oligomer"; rows.append(row); continue
        ing_id = f"{g}__homo{n_ch}"
        st.add(dict(ing_id=ing_id, kind="homo_oligomer", label=f"{g} homo-{n_ch}-mer", sub={g: float(n_ch)}, copies=n_olig,
                    struct_src=src, struct_id=sid, pdb=pid if src == "pdb" else "",
                    chain_map={c: acc for c in own} if src == "pdb" else {}, keep_nucleic=[], dropped_chains=[],
                    rule="secms_share", membrane="TM" if tm else ""))
        st.homo_state[g] = n_ch
        st.oligo_map[ing_id] = (ing_id, n_ch)
        row["decision"] = f"{'AF' if from_af else 'PDB'} {n_ch}-mer"
        rows.append(row)
    T = pd.DataFrame(rows)
    st.write_csv(T, "oligomers.csv")
    if getattr(st, "homo_evidence", None):
        st.write_tsv(pd.DataFrame(st.homo_evidence), "oligomer_evidence.tsv")
    log("homo-oligomers: " + str(T.decision.str.replace(r"\(.*", "", regex=True).value_counts().to_dict()) +
        f"; PDB state without an entry resolving >= half of the TM residues: {getattr(st, 'homo_tm_rejected', 0)}")


# ------------------------------------------------------------------------------------------------ heterodimers
def _string_scores(st, ev, accs):
    if ev.get("string_min") is None:
        return lambda a, b: 0
    sid = ev.get("string_id") or {}
    up = pd.read_csv(st.frozen("uniprot_full"), sep="\t")
    col, pre = sid.get("column", "STRING"), sid.get("prefix", "")
    ids = {}
    for e, v in zip(up.Entry, up[col]):
        if isinstance(v, str):
            ids[e] = [pre + x.strip() for x in v.replace(";", " ").split() if x.strip()]
    need = {x for a in accs for x in ids.get(a, [])}
    score = {}
    with gzip.open(st.frozen("string_links"), "rt") as f:
        next(f)
        for line in f:
            p1, p2, sc = line.split()
            if p1 in need and p2 in need:
                score[(p1, p2)] = int(sc)
    return lambda a, b: max([score.get((x, y), 0) for x in ids.get(a, []) for y in ids.get(b, [])] or [0])


def heterodimers(st):
    """AFDB heterodimers, the same evidence for both cells: AFDB quality gate, both partners free, not a larger
    homo-oligomer partner (state assigned by homo_oligomers), not two subunits of one assembly, native histone pairs
    only, a paralogue pair (sequence 3-mer share >= k3) needs Complex Portal evidence, SEC co-elution or STRING, the
    compartment check; bound fraction 1.0 for Complex Portal pairs, else 0.5; proportional allocation"""
    o = st.o["heterodimers"]
    log = st.ctx.say
    builder = st.hook(o["builder"]) if o.get("builder") else None
    H = af_table(st, "afdb_heterodimers", "hetero")
    H = H[H.acc_a != H.acc_b]
    SEQ = {}
    if st.inputs.get("proteome_fasta"):
        SEQ = read_fasta(st.frozen("proteome_fasta"))
    elif st.inputs.get("uniprot_full"):
        U = pd.read_csv(st.frozen("uniprot_full"), sep="\t", usecols=["Entry", "Sequence"])
        SEQ = dict(zip(U.Entry, U.Sequence))
    cp = pd.read_csv(st.frozen("complex_portal"), sep="\t")
    CP = set()
    for s in cp.iloc[:, 4]:
        accs = re.findall(r"([A-Z0-9]{6,10})(?:-\w+)?\(\d+\)", str(s))
        CP |= {frozenset((a, b)) for a in accs for b in accs if a != b}
    HIST = dict(zip(*[read_curated(st.data["histone_classes"])[c] for c in ("gene", "histone_class")])) \
        if st.data.get("histone_classes") else {}
    HPAIRS = {frozenset(p.split("+")) for p in o["native_histone_pairs"]}
    in_asm = collections.defaultdict(set)
    for a in st.asm.values():
        for g in a["sub"]:
            in_asm[g].add(a["ing_id"])
    ev = o.get("evidence") or {}
    sec = st.view.pair_r() if st.view is not None else (lambda a, b: np.nan)
    string = _string_scores(st, ev, set(H.acc_a) | set(H.acc_b))
    agree = interface_agreement(st)
    pf = o["paralog_filter"]
    rows, ok = [], []
    seen = set()
    for r in H.sort_values(["ipsae", "model"], ascending=[False, True]).itertuples():
        a, b = r.acc_a, r.acc_b
        k = frozenset((a, b))
        if k in seen:
            continue
        seen.add(k)
        ga, gb = st.gene_of.get(a), st.gene_of.get(b)
        if ga is None or gb is None:
            continue
        fa, fb = st.free.get(ga, 0.0), st.free.get(gb, 0.0)
        cpx = k in CP
        why = None
        if not af_passes(st, r): why = "AFDB quality gate"
        elif min(fa, fb) < o["min_pool"]: why = "partner not in the free pool"
        elif not cpx and (st.homo_state.get(ga, 1) > 2 or st.homo_state.get(gb, 1) > 2):
            why = "partner is a larger homo-oligomer"
        elif in_asm[ga] & in_asm[gb]: why = "both are subunits of one assembly"
        elif (ga in HIST or gb in HIST) and frozenset((HIST.get(ga, ga), HIST.get(gb, gb))) not in HPAIRS:
            why = "non-native histone-fold pair"
        elif pf["needs_evidence"] and not cpx and _k3(SEQ.get(a, ""), SEQ.get(b, "")) >= pf["k3"]:
            why = "paralogue pair without interaction evidence"
        sr, ss = sec(a, b), string(a, b)
        if why is None and ev and not ((ev.get("sec_r_min") is not None and sr == sr and sr >= ev["sec_r_min"]) or
                                       (ev.get("string_min") is not None and ss >= ev["string_min"])):
            why = "no SEC co-elution / STRING evidence"
        if why is None:
            why = st.compartments_ok([ga, gb])
        ag = agree.get(k)
        sp = None
        if why is None and ag is not None and ag[0] == "disagree":
            sp = pdb_species(st, ag[1], {ga: 1, gb: 1}, divide=True, rna=rna_rule(False))     # B2: AF and PDB disagree -> the PDB entry
            if sp is None or sp["stoich"] != {ga: 1.0, gb: 1.0}:
                why = "PDB entry (AF interface disagrees) is not a 1:1 pair of the two proteins"
            elif sp["tm_cov"] is not None and sp["tm_cov"] < st.o["complex_portal"]["structure"]["min_tm_coverage"]:
                why = "PDB entry (AF interface disagrees) resolves < half of the TM residues"
        elif why is None and ag is not None and ag[0] == "no_contact":
            why = "no contact between the partners in the PDB assembly"
        rows.append(dict(model=r.model, a=ga, b=gb, acc_a=a, acc_b=b, ipTM=r.iptm, ipSAE=r.ipsae, pDockQ2=r.pdockq2,
                         complex_portal=cpx, sec_r=sr, string=ss, af_local=r.local, decision=why or "accepted",
                         struct_src="pdb" if sp is not None else "afdb_complex",
                         struct_id=sp["struct_id"] if sp is not None else r.model, copies=0.0, _sp=sp))
        if why is None:
            ok.append(len(rows) - 1)
    partners = collections.defaultdict(list)
    for i in ok:
        partners[rows[i]["a"]].append(rows[i]["b"]); partners[rows[i]["b"]].append(rows[i]["a"])
    c0 = {g: st.free[g] for g in partners}
    offer = lambda x, y: c0[x] * c0[y] / _lsum(c0[z] for z in partners[x])
    bf = o["bound_fraction_by_evidence"]
    n_add = 0
    for i in ok:
        r = rows[i]
        frac = bf["complex_portal"] if r["complex_portal"] else bf["other"]
        n = frac * min(offer(r["a"], r["b"]), offer(r["b"], r["a"]))
        n = min(n, st.free[r["a"]], st.free[r["b"]])
        if n < o["min_copies"]:
            r["decision"] = "< min copies after allocation"; continue
        tm = st.ntm.get(r["a"], 0) > 0 or st.ntm.get(r["b"], 0) > 0
        lib_id = re.sub(r"\W+", "_", f"{r['a']}-{r['b']}").replace("-", "_") + "_het"
        sp = r["_sp"]
        if builder is not None and tm:
            if sp is not None:
                built, info = _safe(builder.complex, lib_id, r["a"] + "-" + r["b"], sp["pid"].upper(), None,
                                    {r["a"]: 1, r["b"]: 1}, st.acc, False, True)
            else:
                built, info = _safe(builder.heterodimer, lib_id, r["model"], r["acc_a"], r["acc_b"], tm)
            if built is None:
                r["decision"] = f"membrane orientation failed ({info.get('fail')})"; continue
        fields = _struct_fields(sp) if sp is not None else dict(struct_src="afdb_complex", struct_id=r["model"], pdb="",
                                                                chain_map={}, keep_nucleic=[], dropped_chains=[])
        st.add(dict(ing_id=lib_id, kind="heterodimer", label=f"{r['a']}-{r['b']} heterodimer", sub={r["a"]: 1.0, r["b"]: 1.0},
                    copies=n, rule="proportional", membrane="TM" if tm else "", **fields))
        r["copies"] = n
        n_add += 1
    T = pd.DataFrame(rows).drop(columns=["_sp"], errors="ignore")
    st.write_csv(T, "heterodimers.csv")
    log(f"heterodimers: {n_add} accepted; " + str(T.decision.str.replace(r" \(.*|\[.*", "", regex=True).value_counts().head(10).to_dict()))


# ------------------------------------------------------------------------------------------------ finish + gate (A9)
def _j(x):
    return json.dumps(x, sort_keys=False) if x else ""


def ingredient_table(st):
    """one row per assembly + one per free monomer (copies > 0), in the ingredient layout + the library contract:
    accs (';', per gene), struct_src (afdb_monomer | afdb_complex | pdb), struct_id (UniProt accession | AFDB model id |
    '<pdb>/<assembly>'), chain_map (pdb: JSON {chain: UniProt accession}, every chain to build), keep_nucleic (pdb: JSON
    list of the RNA chains to build), dropped_chains (pdb: JSON list of the chains not built, with the reason)"""
    rows = []
    for a in st.asm.values():
        gs = list(a["sub"])
        rows.append(dict(ing_id=a["ing_id"], label=a.get("label", ""), kind=a["kind"], genes=";".join(gs),
                         accs=";".join(st.acc.get(g, "") or "" for g in gs),
                         stoich=";".join(f"{a['sub'][g]:.12g}" for g in gs), n_subunit_types=len(gs),
                         copies_per_cell=a["copies"], comp_weights=json.dumps(a["comp_weights"]), mass_da=a["mass_da"],
                         pdb=a.get("pdb", "") or "", membrane=a.get("membrane", "") or "", oligomer_n=1, uniprot="",
                         n_tm=int(a.get("n_tm", 0)), struct_src=a["struct_src"], struct_id=a.get("struct_id", ""),
                         chain_map=_j(a.get("chain_map")), keep_nucleic=_j(a.get("keep_nucleic")),
                         dropped_chains=_j(a.get("dropped_chains")),
                         cpx=a.get("cpx", ""), step=a.get("step", ""), rule=a.get("rule", ""),
                         subunits=json.dumps(a["sub"])))     # {gene: stoich}: unambiguous (yeast names like 'HHT1; HHT2')
    for r in st.df.itertuples():
        c = st.free.get(r.gene, 0.0)
        if c <= 0:
            continue
        rows.append(dict(ing_id=r.gene, label=r.name, kind="monomer", genes=r.gene, accs=r.uniprot, stoich="1",
                         n_subunit_types=1, copies_per_cell=c, comp_weights=json.dumps(st.w[r.gene]), mass_da=float(r.mass_da),
                         pdb="", membrane="", oligomer_n=r.oligomer_n, uniprot=r.uniprot, n_tm=int(st.ntm.get(r.gene, 0)),
                         struct_src="afdb_monomer", struct_id=r.uniprot, chain_map="", keep_nucleic="", dropped_chains="",
                         cpx="", step="", rule="", subunits=json.dumps({r.gene: 1.0})))
    return pd.DataFrame(rows)


def gate(st):
    L = pd.DataFrame(st.ledger, columns=["gene", "step", "rule_id", "kind", "delta_copies", "delta_pg", "assembly", "reason"])
    by = L.groupby(["gene", "kind"]).delta_copies.sum().unstack(fill_value=0.0) if len(L) else pd.DataFrame()
    inasm = st.in_assemblies()
    rows = []
    for g in st.df.gene:
        k = lambda c: float(by.at[g, c]) if (c in by.columns and g in by.index) else 0.0
        inv, raised, dropped, reserved = st.inv0[g], k("raise"), -k("drop"), -k("reserve")
        res = inv + raised - dropped - reserved - inasm.get(g, 0.0) - st.free[g]
        led = -k("consume") - k("release") - inasm.get(g, 0.0)             # ledger consumption vs assembly rows
        rows.append(dict(gene=g, inventory=inv, in_assemblies=inasm.get(g, 0.0), free=st.free[g], raised=raised,
                         dropped=dropped, reserved=reserved, residual=res, ledger_vs_assemblies=led,
                         trusted=st.trusted.get(g), trust_reason=st.trust_reason.get(g), mass_da=st.mass[g]))
    B = pd.DataFrame(rows)
    tol = TOL * np.maximum(1.0, B.inventory.abs())
    bad = B[(B.residual.abs() > tol) | (B.ledger_vs_assemblies.abs() > tol)]
    return L, B, bad


def finish(st):
    from ... import build
    L, B, bad = gate(st)
    I = ingredient_table(st)
    st.write_csv(I, "ingredients.csv")
    st.write_tsv(L, "ledger.tsv")
    st.write_tsv(B, "gene_balance.tsv")
    st.write_tsv(pd.DataFrame(st.rule_rows), "copies_rule.tsv")
    st.write_csv(pd.DataFrame(getattr(st, "machine_rows", []), columns=["machine", "pdb", "outcome", "copies", "label",
                                                                       "n_types", "dropped_chains"]), "machines.csv")
    A = I[I.kind != "monomer"].copy()
    st.write_tsv(A, "assemblies.tsv")
    st.write_json({k: list(v) for k, v in st.oligo_map.items()}, "oligo_map.json", indent=0)
    # per-gene table in the layout of the inventory pools' inventory_v0_complexed.tsv (read by the Jurkat rule sets)
    C = pd.DataFrame(dict(gene=B.gene, uniprot=[st.acc.get(g, "") for g in B.gene], mass_da=B.mass_da, copies=B.inventory,
                          compartments=[";".join(f"{k}:{v:.4g}" for k, v in st.w.get(g, {}).items()) for g in B.gene],
                          transmembrane=[st.ntm.get(g, 0) > 0 for g in B.gene],
                          mass_pg=B.inventory * B.mass_da / AV * 1e12, copies_in_complexes=B.in_assemblies,
                          frac_in_complexes=(B.in_assemblies / B.inventory.replace(0, np.nan)).round(3)))
    st.write_tsv(C, "inventory_v0_complexed.tsv")
    inv_pg = float((B.inventory * B.mass_da).sum() / AV * 1e12)
    tot = dict(inventory_pg=inv_pg, assemblies_pg=float((A.copies_per_cell * A.mass_da).sum() / AV * 1e12),
               free_pg=float((B.free * B.mass_da).sum() / AV * 1e12),
               raised_pg=float((B.raised * B.mass_da).sum() / AV * 1e12),
               dropped_pg=float((B.dropped * B.mass_da).sum() / AV * 1e12),
               reserved_pg=float((B.reserved * B.mass_da).sum() / AV * 1e12),
               table_pg=float((I.copies_per_cell * I.mass_da).sum() / AV * 1e12))
    by_rule = L[L.kind.isin(["raise", "drop", "reserve"])].groupby(["kind", "rule_id"]).delta_pg.sum().round(6)
    g = dict(passed=bool(len(bad) == 0), n_genes=len(B), n_failing=len(bad), max_abs_residual=float(B.residual.abs().max()),
             tolerance="1e-6 x max(1, inventory copies)", totals=tot,
             by_rule_pg={f"{k}:{r}": float(v) for (k, r), v in by_rule.items()},
             failing=bad.head(20).to_dict("records"))
    build.atomic_save(st.out("gate.json"), lambda t: json.dump(g, open(t, "w"), indent=1, default=str))
    st.ctx.say(f"gate (A9): {'PASS' if g['passed'] else 'FAIL'}; inventory {inv_pg:.4f} pg, assemblies {tot['assemblies_pg']:.4f}, "
               f"free {tot['free_pg']:.4f}, raised {tot['raised_pg']:.4f}, dropped {tot['dropped_pg']:.4f}, "
               f"reserved {tot['reserved_pg']:.4f}; table {tot['table_pg']:.4f} pg")
    if not g["passed"]:
        raise AssertionError(f"assembly mass-balance gate failed for {len(bad)} genes, e.g. {bad.head(5).to_dict('records')}")


STEPS = {"machines_geometry": machines_geometry, "machines": machines, "complex_portal": complex_portal,
         "homo_oligomers": homo_oligomers, "heterodimers": heterodimers}
CORE_ORDER = ["machines_geometry", "machines", "complex_portal", "homo_oligomers", "heterodimers"]


def run(ctx, p, o, has_secms=False):
    from ... import build, registry
    st = UnifiedState(ctx, p, o)
    if o.get("secms"):
        if has_secms:
            from .. import secms as S2
            st.view = S2.SecView(ctx, o["secms"])
            ctx.say(f"SEC-MS rules read {st.view.source_id} / {st.view.condition} / {st.view.replicate}")
        else:
            ctx.say("no SEC-MS step: oligomer shares use the rule defaults")
    build.atomic_save(ctx.out("assembly/assembly_steps.json"),
                      lambda t: json.dump(dict(preset=o["preset"], steps=o["steps"], options=o,
                                               overrides=p.get("overrides") or {}), open(t, "w"), indent=1))
    ctx.say(f"assembly preset {o['preset']} (pools: unified): steps {' -> '.join(o['steps'])}")
    ctx.say(f"trusted genes {sum(st.trusted.values())} of {len(st.trusted)}; inventory "
            f"{_lsum(pg(st.inv0[g], st.mass[g]) for g in st.inv0):.4f} pg, untrusted "
            f"{_lsum(pg(st.inv0[g], st.mass[g]) for g in st.inv0 if not st.trusted[g]):.4f} pg")
    for s in o["steps"]:
        print(f"[assembly] {s}", flush=True)
        st.step = s
        (STEPS[s] if s in STEPS else registry.get("assembly_step", s))(st)
    st.step = "finish"
    finish(st)
    return st


# ------------------------------------------------------------------------------------------------ pack table (B4)
def pack_table(ctx):
    """inventory_builder assembly.unified: assembly/ingredients.csv of the unified preset in the core pack-table layout
    (schema.PACK_TABLE). Float copies (stochastic rounding at pack request time); struct_src per row = '<struct_src>:<struct_id>' of
    the assembly table (afdb_monomer:<acc> | afdb_complex:<model> | pdb:<id>/<assembly>; the pack-table layout of v10),
    stoich per gene; kind monomer -> 'protein'
    (pack-table convention of both cells), assemblies keep their kind (machine, complex, homo_oligomer, heterodimer);
    signal_frac = subunit-mass share with a UniProt signal peptide (params.uniprot_features); mito_om_frac = subunit-mass
    share annotated 'Mitochondrion outer membrane' in the UniProt subcellular location (the Jurkat v10 rule of
    ingredients_v0, plugins/jurkat/inventory/ingredients.py: params.inputs.uniprot_full, the table v10 / v9 read, else
    the uniprot_features table when it has the column); read by the pack mapping rule MITO_IM -> MITO_OM (>= 0.5).
    Gene -> UniProt from assembly/inventory_v0_complexed.tsv (every gene, also those fully inside assemblies)."""
    from .. import schema
    I = pd.read_csv(ctx.need("assembly/ingredients.csv"))
    p = ctx.params("assembly_unified")
    inp = p.get("inputs") or {}
    sig, om = {}, {}
    feats = inp.get("uniprot_features")
    if feats:
        U = pd.read_csv(ctx.resolve(feats), sep="\t", usecols=["Entry", "Signal peptide"], dtype=str)
        sig = dict(zip(U.Entry, U["Signal peptide"].notna()))
    loc_src = inp.get("uniprot_full") or feats
    if loc_src:
        f = ctx.resolve(loc_src)
        cols = pd.read_csv(f, sep="\t", nrows=0).columns
        if "Subcellular location [CC]" in cols:
            U = pd.read_csv(f, sep="\t", usecols=["Entry", "Subcellular location [CC]"], dtype=str)
            om = dict(zip(U.Entry, U["Subcellular location [CC]"].fillna("").str.contains("Mitochondrion outer membrane", regex=False)))
    B = pd.read_csv(ctx.need("assembly/gene_balance.tsv"), sep="\t").set_index("gene")
    acc = pd.read_csv(ctx.need("assembly/ingredients.csv")).query("kind == 'monomer'").set_index("ing_id").uniprot.to_dict()
    cpx = ctx.path("assembly/inventory_v0_complexed.tsv")
    if os.path.exists(cpx):                              # every gene (genes fully in assemblies have no monomer row)
        G = pd.read_csv(cpx, sep="\t", usecols=["gene", "uniprot"], dtype=str, keep_default_na=False)
        acc = {**dict(zip(G.gene, G.uniprot)), **{k: v for k, v in acc.items() if isinstance(v, str) and v}}
    mass = B.mass_da.to_dict()

    def mfrac(genes, stoich, flag):
        gs = str(genes).split(";"); ss = [float(x) for x in str(stoich).split(";")]
        tot = _lsum(mass.get(g, 0.0) * s for g, s in zip(gs, ss)) or 1.0
        return round(_lsum(mass.get(g, 0.0) * s for g, s in zip(gs, ss) if flag.get(acc.get(g, ""), False)) / tot, 3)

    def sfrac(genes, stoich):
        return mfrac(genes, stoich, sig)
    out = pd.DataFrame(dict(
        ing_id=I.ing_id, kind=I.kind.replace({"monomer": "protein"}), genes=I.genes, stoich=I.stoich.astype(str),
        copies=I.copies_per_cell.astype(float), mass_da=I.mass_da.astype(float), comp_weights=I.comp_weights.astype(str),
        transmembrane=(I.n_tm.fillna(0) > 0) | (I.membrane.fillna("").astype(str) != ""), n_tm=I.n_tm.fillna(0).astype(int),
        struct_src=I.struct_src.astype(str) + ":" + I.struct_id.astype(str), uniprot=I.uniprot.fillna("").astype(str),
        signal_frac=[sfrac(g, s) for g, s in zip(I.genes, I.stoich)],
        mito_om_frac=[mfrac(g, s, om) for g, s in zip(I.genes, I.stoich)]))
    out["mass_pg"] = out.copies * out.mass_da / schema.AVOGADRO * 1e12
    ctx.say(f"assembly.unified: mito_om_frac >= 0.5 for {int((out.mito_om_frac >= 0.5).sum())} species, signal_frac >= 0.5 for "
            f"{int((out.signal_frac >= 0.5).sum())}")
    ctx.say(f"assembly.unified: {len(out)} species, {out.copies.sum():,.0f} copies, {out.mass_pg.sum():.4f} pg; struct_src "
            + str(out.struct_src.str.split(":").str[0].value_counts().to_dict()))
    return out[schema.PACK_TABLE]


pack_table.PREV = ["assembly/ingredients.csv", "assembly/gene_balance.tsv"]


def _register():
    from ...registry import register
    register("inventory_builder", "assembly.unified")(pack_table)


_register()
