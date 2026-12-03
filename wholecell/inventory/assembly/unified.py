"""Unified assembly (preset unified_v1, option `pools: unified`; next build 2026-12-03, plan part A).

One pool model for both cells: float copies per gene (the free pool) and a list of assemblies; no integer rounding here
(stochastic rounding at pack request time). Every copy edit is a ledger row (gene, step, rule_id, kind, delta copies,
reason): consume (free -> assembly), release (assembly -> free), raise (copies added), drop (copies removed), reserve
(free -> pre-placed structures, e.g. yeast F-actin). The gate (A9) checks per gene
    inventory + raised - dropped - reserved = in assemblies + free      (|residual| <= 1e-6 x max(1, inventory))
and fails the step otherwise.

Steps (core; a cell inserts plugin steps between them, e.g. the yeast pre-ribosomes):
  machines_geometry   curated machines whose copies come from the geometry (nucleosomes, NPCs): copies fixed, every
                      subunit consumed, shortfalls raised (rule geometry_count)
  machines            the other curated machines (ribosomes, proteasome, ...): the trusted-minimum rule (A5)
  complex_portal      Complex Portal, copies x mass descending, skip_if_used (+ data.shared_subunits), trusted-minimum
                      rule; structure: two-protein 1:1 complexes -> AFDB model (when present and passing), else PDB by
                      the yeast selection rule (mass coverage, residue coverage, best resolution, PDB chain counts)
  free_pool_cap       deliberate drops (A7): free pool of an assembly's subunits capped at a fraction of the copies
                      assembled (data.free_pool_caps; exceptions data.free_pool_cap_exceptions)
  homo_oligomers      PDB state >= 3 -> PDB; dimers -> AFDB homodimer when it passes, else PDB; SEC-MS shares
  heterodimers        AFDB heterodimers, proportional allocation, bound fraction by evidence
Copies rule (A5): copies = min over TRUSTED subunits (directly measured: not imputed / zero / override / listed as
under-detected) of free / stoich; a trusted subunit > outlier_ratio x below the median of the other trusted subunits is
left out of the assembly when its mass share is < max_exclude_mass_frac and >= 2 subunit types remain, else it caps the
copies; untrusted subunits do not limit and are raised to the assembly count (ledger 'raise', rule untrusted_subunit).
Compartments (A8): one class check for every assembly (soluble subunits in incompatible classes, e.g. lumen vs cytosol
vs mitochondrion, are not assembled); assembly weights = mass-weighted mean of the subunit weights unless curated.
"""
from __future__ import annotations

import collections
import gzip
import json
import os
import re

import numpy as np
import pandas as pd

from .ingredient_steps import IngredientState, RcsbCache, _k3, _lsum, read_fasta
from .steps import read_curated

AV = 6.02214076e23
TOL = 1e-6


def pg(copies, mass_da):
    return copies * mass_da / AV * 1e12


# ------------------------------------------------------------------------------------------------ state
class UnifiedState(IngredientState):
    """free pool (gene -> float), assemblies (ing_id -> dict), ledger rows, trust flags"""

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
        self.trusted, self.trust_reason = trust_flags(self)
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
        """add assembly `a` (ing_id, kind, label, sub {gene: stoich}, copies, struct_src, ...): consume copies x stoich of
        every subunit from the free pool; a shortfall of a gene in raise_ok is raised first (ledger), a float-rounding
        shortfall (<= 1e-9 relative) is raised as rule float_rounding, any other shortfall is an error"""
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
        for g in a.get("excluded_genes") or ():          # A5: trusted outliers left out of the core (no copies move)
            self._row(g, "exclude", 0.0, "median_rule_outlier", f"> {self.o['copies_rule']['outlier_ratio']}x below the median: "
                      f"left out of {a['ing_id']}", a["ing_id"])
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

    def transfer(self, src_ids, n_each, new, extra_raise_ok=()):
        """n_each[i] copies of assemblies src_ids[i] become part of assembly `new` (e.g. 80S -> ER-docked 80S): released
        from the sources, then consumed by `new` (its sub must contain the sources' subunits x their multiplicity)"""
        for sid, k in zip(src_ids, n_each):
            self.release(sid, k, f"to {new['ing_id']}", rule=new.get("rule"))
        return self.add(new, raise_ok=extra_raise_ok)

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

    # ---- copies rule (A5)
    def copies_rule(self, units, label, mass_of_unit=None, record=True):
        """units: list of (unit_id, stoich, [genes]) (a unit = a gene or a pooled paralog family). Returns dict(n,
        excluded=[unit ids left out], capped_by, limiting, untrusted=[unit ids], why) or n = 0 with why"""
        ro = self.o["copies_rule"]
        avail = {u: _lsum(self.free.get(g, 0.0) for g in gs) / s for u, s, gs in units}
        trusted = [u for u, s, gs in units if any(self.trusted.get(g, False) for g in gs)]
        untrusted = [u for u, s, gs in units if u not in trusted]
        out = dict(label=label, n=0.0, excluded=[], capped_by=[], limiting=None, untrusted=untrusted, why="",
                   median_trusted=None)
        if not trusted:
            out["why"] = "no trusted subunit"
            if record:
                self.rule_rows.append(_rule_row(self.step, out, avail))
            return out
        mass_u = {u: (mass_of_unit or {}).get(u) for u, _, _ in units}
        for u, s, gs in units:
            if mass_u[u] is None:
                mass_u[u] = s * float(np.mean([self.mass.get(g, 0.0) for g in gs]))
        tot_m = _lsum(mass_u.values()) or 1.0
        gen = {u: gs for u, s, gs in units}
        if ro.get("method", "median") == "median":
            # copies = median over trusted units of free / stoich; trusted units > outlier_ratio below it are left out;
            # the others below it and the untrusted ones are raised to it (raise_map); >= 2 unit types must remain
            med = float(np.median([avail[u] for u in trusted]))
            out["median_trusted"] = med
            req = set(ro.get("required_subunits") or ())     # obligate subunits: raised to the median, never left out
            out["excluded"] = [u for u in trusted if avail[u] * float(ro["outlier_ratio"]) < med
                               and not req.intersection(gen[u])]
            keep = [u for u, _, _ in units if u not in out["excluded"]]
            if len(keep) < min(2, len(units)):          # a homo-oligomeric machine (one unit) is fine
                out["why"] = f"< 2 subunit types left after leaving out {out['excluded']}"
                if record:
                    self.rule_rows.append(_rule_row(self.step, out, avail))
                return out
            out["n"] = med
            out["limiting"] = None
            out["raised_trusted"] = [u for u in trusted if u not in out["excluded"] and avail[u] < med]
            out["raise_map"] = {g: ("untrusted_subunit" if u in untrusted else
                                    "required_subunit" if req.intersection(gen[u]) and avail[u] * float(ro["outlier_ratio"]) < med
                                    else "median_rule") for u in keep for g in gen[u]}
            if record:
                self.rule_rows.append(_rule_row(self.step, out, avail))
            return out
        outl = []
        for u in trusted:
            others = [avail[v] for v in trusted if v != u]
            if others and avail[u] * float(ro["outlier_ratio"]) < float(np.median(others)):
                outl.append(u)
        if outl:
            frac = _lsum(mass_u[u] for u in outl) / tot_m
            left_types = len(units) - len(outl)
            if frac < float(ro["max_exclude_mass_frac"]) and left_types >= 2 and len(trusted) > len(outl):
                out["excluded"] = outl
            else:
                out["capped_by"] = outl
        keep = [u for u in trusted if u not in out["excluded"]]
        out["raise_map"] = {g: "untrusted_subunit" for u in untrusted for g in gen[u]}
        out["n"] = float(min(avail[u] for u in keep))
        out["limiting"] = min(keep, key=lambda u: avail[u])
        out["median_trusted"] = float(np.median([avail[u] for u in trusted]))
        if record:
            self.rule_rows.append(_rule_row(self.step, out, avail))
        return out

    # ---- outputs
    def write_tsv(self, df, name):
        from ... import build
        build.atomic_save(self.out(name), lambda t: df.to_csv(t, sep="\t", index=False))


def _rule_row(step, r, avail):
    return dict(step=step, assembly=r["label"], copies=r["n"], limiting=r["limiting"],
                raised_trusted=";".join(map(str, r.get("raised_trusted") or [])),
                limiting_free=avail.get(r["limiting"]) if r["limiting"] else None, median_trusted=r["median_trusted"],
                excluded_outliers=";".join(map(str, r["excluded"])), capped_by_outliers=";".join(map(str, r["capped_by"])),
                untrusted_raised=";".join(map(str, r["untrusted"])), why=r["why"],
                outlier_detail=json.dumps({str(u): round(avail[u], 1) for u in list(r["excluded"]) + list(r["capped_by"])}))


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
    """trusted = directly measured: the copies table row's source is a measurement (options.trust.measured_sources), copies
    > 0, no rule id with an untrusted prefix (imputation, absence, overrides), not in data.under_detected"""
    to = st.o["trust"]
    ct = pd.read_csv(st.frozen("copies_table"), sep="\t")
    ct = ct.drop_duplicates("gene").set_index("gene")
    ud = {}
    if st.data.get("under_detected"):
        U = read_curated(st.data["under_detected"])
        ud = dict(zip(U.gene, U.reason))
    pre = tuple(to.get("untrusted_rule_prefixes") or ())
    src = set(to["measured_sources"])
    trusted, why = {}, {}
    for g in st.free:
        if g not in ct.index:
            trusted[g], why[g] = False, "not in the copies table"; continue
        r = ct.loc[g]
        rules = [x for x in str(r.get("rule_ids", "")).split(";") if x]
        bad = [x for x in rules if x.startswith(pre)] if pre else []
        if g in ud:
            trusted[g], why[g] = False, f"under-detected list: {ud[g]}"
        elif str(r.get("source")) not in src:
            trusted[g], why[g] = False, f"source {r.get('source')}"
        elif not float(st.inv0.get(g, 0.0)) > 0:
            trusted[g], why[g] = False, "zero copies"
        elif bad:
            trusted[g], why[g] = False, f"rule {bad[0]}"
        elif to.get("min_mass_kda") and float(st.mass.get(g, 0.0)) < 1e3 * float(to["min_mass_kda"]):
            trusted[g], why[g] = False, f"< {to['min_mass_kda']} kDa (small proteins under-detected; sensitivity option)"
        else:
            trusted[g], why[g] = True, "measured"
    return trusted, why


def signal_peptides(st):
    """UniProt accession -> has an annotated signal peptide (inputs.uniprot_features: Entry, Signal peptide)"""
    if not st.inputs.get("uniprot_features"):
        return {}
    U = pd.read_csv(st.frozen("uniprot_features"), sep="\t", usecols=["Entry", "Signal peptide"])
    return dict(zip(U.Entry, U["Signal peptide"].notna() & (U["Signal peptide"].astype(str).str.len() > 0)))


class SiftsPdbIndex:
    """RcsbCache interface (entries_with, entry_info, entity_uniprot) from local data: SIFTS chain -> UniProt for the
    entries with a local assembly1 file, wwPDB resolu.idx for the resolution, and per entry the assembly file's
    _pdbx_chain_remapping (assembly entity -> original author chain) -> UniProt. Ids lower case, as the local files."""

    def __init__(self, sifts, assemblies, resolu, cache_path=None, accs=None, universe="local"):
        dirs = [assemblies] if isinstance(assemblies, str) else list(assemblies)
        self.files = {}
        for d in dirs:
            for f in sorted(os.listdir(d)):
                if f.endswith("-assembly1.cif.gz"):
                    self.files.setdefault(f.split("-")[0].lower(), os.path.join(d, f))
        S = pd.read_csv(sifts, sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY"], dtype=str)
        S["PDB"] = S.PDB.str.lower()
        if accs is not None:                           # entries holding a protein of this cell (all their chains kept)
            S = S[S.PDB.isin(set(S.PDB[S.SP_PRIMARY.isin(accs)]))]
        if universe == "local":
            S = S[S.PDB.isin(set(self.files))]
        S = S.drop_duplicates()
        self.by_acc = S.groupby("SP_PRIMARY").PDB.agg(lambda s: sorted(set(s))).to_dict()
        self.up = S.groupby("PDB").SP_PRIMARY.agg(lambda s: sorted(set(s))).to_dict()
        self.chain = {}
        for p, c, a in zip(S.PDB, S.CHAIN, S.SP_PRIMARY):
            self.chain.setdefault((p, c), set()).add(a)
        self.res = {}
        for line in open(resolu):
            m = re.match(r"^(\w{4})\s*;\s*(-?[\d.]+)", line)
            if m:
                v = float(m.group(2))
                self.res[m.group(1).lower()] = v if v > 0 else None
        self.cache_path = cache_path
        self.ent = json.load(open(cache_path)) if cache_path and os.path.exists(cache_path) else {}

    def entries_with(self, acc):
        return self.by_acc.get(acc, [])

    def entry_info(self, ids):
        return {i: (dict(uniprot=self.up[i], res=self.res.get(i, 99.0) or 99.0) if i in self.up else None) for i in ids}

    def entity_uniprot(self, pid):
        pid = pid.lower()
        if pid not in self.ent:
            import gemmi
            b = gemmi.cif.read(self.files[pid.lower()]).sole_block()
            m = {}
            for e, oa in b.find("_pdbx_chain_remapping.", ["entity_id", "orig_auth_asym_id"]):
                m.setdefault(e, set()).update(self.chain.get((pid, oa), ()))
            self.ent[pid] = {k: sorted(v) for k, v in m.items()}
        return {k: set(v) for k, v in self.ent[pid].items()}

    def save(self):
        if self.cache_path:
            json.dump(self.ent, open(self.cache_path, "w"))


def sifts_spans(st):
    """(pdb id lower case, UniProt) -> residues mapped in the best chain (SIFTS SP_BEG..SP_END segments summed per chain,
    max over chains; as steps.pdb_homo_oligomers): the residue-coverage pre-filter of the PDB selection (B2), for the
    accessions of this cell"""
    if getattr(st, "_spans", None) is None:
        accs = set(st.acc.values())
        S = pd.read_csv(st.frozen("sifts"), sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY", "SP_BEG", "SP_END"],
                        dtype={"PDB": str, "CHAIN": str, "SP_PRIMARY": str})
        S = S[S.SP_PRIMARY.isin(accs)]
        S["span"] = pd.to_numeric(S.SP_END, errors="coerce") - pd.to_numeric(S.SP_BEG, errors="coerce") + 1
        S["PDB"] = S.PDB.str.lower()
        m = S.groupby(["PDB", "CHAIN", "SP_PRIMARY"]).span.sum().groupby(level=[0, 2]).max()
        st._spans = {(p, a): float(v) for (p, a), v in m.items()}
        st._spans_pdb = {p for p, _ in st._spans}
    return st._spans


def pdb_index(st):
    if st._rcsb is None:
        so = st.o["complex_portal"]["structure"]
        if so["source"] == "rcsb":
            st._rcsb = RcsbCache(st.frozen("rcsb_cache"))
        else:
            dirs = [st.frozen("pdb_assemblies")] + ([st.frozen("pdb_assemblies_extra")] if st.inputs.get("pdb_assemblies_extra") else [])
            st._rcsb = SiftsPdbIndex(st.frozen("sifts"), dirs, st.frozen("pdb_resolution"),
                                     cache_path=st.params.get("pdb_entity_cache"), accs=set(st.acc.values()))
    return st._rcsb


def _local_assembly(st, pid):
    """assembly1 file in inputs.pdb_assemblies, then inputs.pdb_assemblies_extra (files fetched for the next build)"""
    dirs = [st.frozen("pdb_assemblies")] + ([st.frozen("pdb_assemblies_extra")] if st.inputs.get("pdb_assemblies_extra") else [])
    for d in dirs:
        for p in (pid, pid.upper(), pid.lower()):
            fn = os.path.join(d, f"{p}-assembly1.cif.gz")
            if os.path.exists(fn):
                return fn
    return None


def _coverage(fn, sub, acc_of, mass, ent_acc, covered_only=False):
    """yeast extend_complexes.coverage (ingredient_steps._assembly_coverage) + the chain -> gene map of the subunits"""
    import gemmi
    st = gemmi.read_structure(fn); st.setup_entities()      # as the yeast code (the structure hooks get this object)
    b = gemmi.cif.read(fn).sole_block()
    present, obs, chain_map = {}, {}, {}
    gene_of = {acc_of[g]: g for g in sub}
    nres = 0
    for ch in st[0]:
        for span in ch.subchains():
            ent = st.get_entity_of(span)
            if ent is None or ent.entity_type != gemmi.EntityType.Polymer:
                continue
            nres += len(span)
            for a in ent_acc.get(ent.name, ()):
                present[a] = present.get(a, 0) + 1
                obs[a] = max(obs.get(a, 0), len(span))
                if a in gene_of and ch.name not in chain_map:
                    chain_map[ch.name] = gene_of[a]
    pdb_sub = {g: present[acc_of[g]] for g in sub if present.get(acc_of[g], 0) > 0}
    over = pdb_sub if (covered_only and pdb_sub) else sub      # residue coverage of the covered subunits (rule 2026-12-03)
    tot = _lsum(mass[g] for g in over)
    cov = _lsum(mass[g] * min(1.0, obs.get(acc_of[g], 0) / (mass[g] / 110.0)) for g in over) / tot
    res = None
    for tag in ["_refine.ls_d_res_high", "_em_3d_reconstruction.resolution", "_reflns.d_resolution_high"]:
        try:
            res = float(b.find_value(tag)); break
        except (TypeError, ValueError):
            pass
    return cov, res, nres, st, pdb_sub, chain_map


def best_assembly(st, sub, acc_of, so, log, prefer=None, diag=None, all_passing=False):
    """the yeast selection rule (ingredient_steps._best_assembly) on the cell's PDB index; returns (pid, res, residue
    coverage, structure, pdb_sub {gene: chains}, chain_map) or None"""
    R = pdb_index(st)
    mass = st.mass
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
    if so.get("residue_prefilter") == "sifts":
        # SIFTS estimate of the residue coverage (same formula as _coverage); entries SIFTS does not map are kept
        sp = sifts_spans(st)
        keep = []
        cov_only = so.get("residue_coverage_over", "all") == "covered"
        for res, e, mc in scored:
            if e.lower() not in st._spans_pdb:
                keep.append((res, e, mc)); continue
            gg = [g for g in sub if acc_of[g] in info[e]["uniprot"]] if cov_only else list(sub)
            tot_m = _lsum(mass[g] for g in gg) or 1.0
            est = _lsum(mass[g] * min(1.0, sp.get((e.lower(), acc_of[g]), 0.0) / (mass[g] / 110.0)) for g in gg) / tot_m
            if est >= so["min_residue_coverage"]:
                keep.append((res, e, mc))
        scored = keep
    if so.get("rank", "resolution") == "coverage_then_resolution":   # most complete entry first, resolution breaks ties
        order = [(r_, e) for r_, e, mc in sorted(scored, key=lambda x: (-round(x[2], 2), x[0], x[1]))][:int(so["verify_top"])]
    else:
        order = [(r_, e) for r_, e, mc in sorted(scored)][:int(so["verify_top"])]
    if prefer:
        order = [(None, prefer)] + [x for x in order if x[1] != prefer]
    if diag is not None:
        best_mass = max([_lsum(mass[g] * sub[g] for g in sub if acc_of[g] in (info.get(e) or {}).get("uniprot", ())) / tot
                         for e in cand] or [0.0])
        diag.update(n_candidates=len(cand), n_mass_ok=n_mass, n_residue_prefilter_ok=len(scored),
                    best_entry_mass_cov=round(best_mass, 3), checked=[])
    passing = []
    for res, pid in order:
        fn = _local_assembly(st, pid)
        if not fn:
            if diag is not None:
                diag["checked"].append((pid, "no local file"))
            continue
        ent = R.entity_uniprot(pid)
        try:
            cov, r_, nres, s, psub, cmap = _coverage(fn, sub, acc_of, mass, ent,
                                                     covered_only=so.get("residue_coverage_over", "all") == "covered")
        except Exception as ex:                                   # noqa: BLE001  (unreadable file: next candidate)
            log(f"  {pid}: {ex}"); continue
        present = _lsum(mass[g] * sub[g] for g in psub) / tot
        if diag is not None:
            diag["checked"].append((pid, round(present, 2), round(cov, 2), nres))
        if present >= so["min_coverage"] and cov >= so["min_residue_coverage"] and nres < so["max_residues"]:
            if res is None:
                res = (R.entry_info([pid]).get(pid) or {}).get("res")
            if not all_passing:
                return pid, res, cov, s, psub, cmap
            passing.append((pid, res, cov, s, psub, cmap))
    return passing if all_passing else None


# ------------------------------------------------------------------------------------------------ AFDB tables
def af_table(st, key, kind):
    """AFDB dimer table normalised: acc_a, acc_b, model, iptm, ipsae, pdockq2, local (model file present)"""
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
    md = st.inputs.get(f"{key}_models")
    if md:
        d = st.frozen(f"{key}_models")
        have = {f.split(".")[0] for f in os.listdir(d)}
        if st.inputs.get("afdb_models_extra"):          # models fetched later (the AFDB entries a new selection needs)
            have |= {f.split(".")[0] for f in os.listdir(st.frozen("afdb_models_extra"))}
        out["local"] = out.model.isin(have)
    else:
        out["local"] = np.nan
    return out


def af_passes(st, r, annotated=False):
    """AFDB quality gate (one for both cells): AFDB flag (max ipSAE >= ipsae_min and max pDockQ2 >= pdockq2_min) and
    ipTM >= iptm_min; an annotated dimer (PDB / UniProt state 2) only needs ipTM >= iptm_min. A pair whose model file is
    not available (af_table `local` False: inputs.<table>_models + afdb_models_extra) does not pass."""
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


# ------------------------------------------------------------------------------------------------ curated machines
def machine_families(spec_rows, cp, gene_of_acc, genes):
    """{family: (stoich, [genes])} of one machine (ingredient_steps._machine_families + a `family` name on 're:' rows:
    every gene the regex matches is pooled into that family, e.g. the human histone H2A genes); 'cpx:<id>' rows take
    subunits and stoichiometry (0 or missing -> 1) from Complex Portal"""
    out = {}
    for r in spec_rows.itertuples(index=False):
        m = r.members
        if m.startswith("cpx:"):
            row = cp[cp["#Complex ac"] == m[4:]].iloc[0]
            for tok in row["Identifiers (and stoichiometry) of molecules in complex"].split("|"):
                mm = re.match(r"([A-Z0-9]+)(?:-\w+)?\((\d+)\)", tok)
                if mm and gene_of_acc.get(mm.group(1)) and gene_of_acc[mm.group(1)] not in out:
                    g = gene_of_acc[mm.group(1)]
                    out[g] = (max(1, int(mm.group(2))), [g])
        elif m.startswith("re:"):
            pat = re.compile(m[3:])
            for g in genes:
                if pat.match(g):
                    f = r.family if r.family else (re.sub(r.family_sub, "", g) if r.family_sub else g)
                    if f in out:
                        if g not in out[f][1]:
                            out[f][1].append(g)
                    else:
                        out[f] = (int(r.stoich), [g])
        else:
            gs = m.split("|")
            if r.only_if_present == "yes":
                gs = [g for g in gs if g in genes]
                if not gs:
                    continue
            out[r.family or gs[0]] = (int(r.stoich), gs)
    return out


def _machine_units(st, m, SUB, cp):
    fams = machine_families(SUB[SUB.machine == m.machine], cp, dict(zip(st.df.uniprot, st.df.gene)), list(st.free))
    return [(f, float(s), [g for g in gs if g in st.free]) for f, (s, gs) in fams.items() if any(g in st.free for g in gs)]


def _split_family(st, units, n):
    """sub {gene: stoich}: each family's n x stoich split over its paralogs by their free pool (equal split if empty)"""
    sub = {}
    for f, s, gs in units:
        tot = _lsum(st.free.get(g, 0.0) for g in gs)
        for g in gs:
            share = st.free.get(g, 0.0) / tot if tot > 0 else 1.0 / len(gs)
            if share > 0:
                sub[g] = sub.get(g, 0.0) + s * share
    return sub


def _machine_weights(st, m, sub):
    cw = m.comp_weights
    if not cw:
        return st.mass_weighted(sub)
    if cw.startswith("from_subunits:"):
        keep = tuple(cw[len("from_subunits:"):].split(","))
        acc = {k: 0.0 for k in keep}
        for g in sub:
            for k in keep:
                acc[k] += st.inv0.get(g, 0.0) * st.w.get(g, {}).get(k, 0.0)
        z = _lsum(acc.values())
        return {k: round(v / z, 4) for k, v in acc.items()} if z > 0 else {k: 1.0 / len(keep) for k in keep}
    return json.loads(cw)


def _machines(st, geometry):
    M = read_curated(st.data["curated_machines"])
    SUB = read_curated(st.data["curated_machine_subunits"])
    for c in ("family", "family_sub", "only_if_present"):
        if c not in SUB.columns:
            SUB[c] = ""
    cp = pd.read_csv(st.frozen("complex_portal"), sep="\t")
    for m in M.itertuples(index=False):
        rule = m.copies
        is_geo = rule.startswith(("hook:", "count:"))
        if is_geo != geometry:
            continue
        units = _machine_units(st, m, SUB, cp)
        excl_genes = []
        if rule.startswith("hook:"):
            n, why = float(st.hook(rule[5:])(st)), f"geometry count (hook {rule[5:]})"
        elif rule.startswith("count:"):
            n, why = float(rule[6:]), "geometry count (cell data)"
        elif rule in ("copies_rule", "trusted_min"):          # trusted_min: the name in the first unified tables
            r = st.copies_rule(units, m.machine)
            excl_genes = [g for u in units if u[0] in r["excluded"] for g in u[2]]
            n, why = r["n"], ("median rule" if st.o["copies_rule"].get("method", "median") == "median" else "trusted-minimum rule")
            if r["excluded"]:
                units = [u for u in units if u[0] not in r["excluded"]]
                why += f"; left out (> {st.o['copies_rule']['outlier_ratio']}x below): {r['excluded']}"
        else:
            raise ValueError(f"data.curated_machines {m.machine}: copies '{rule}' (unified: copies_rule | hook:<name> | count:<n>)")
        if n <= 0:
            st.ctx.say(f"machine {m.machine}: 0 copies ({why})"); continue
        sub = _split_family(st, units, n)
        for f, s, gs in units:                         # a family without any copies: its first gene (raised below)
            if gs and not any(g in sub for g in gs):
                sub[gs[0]] = s
        raise_ok = {g: "geometry_count" for g in sub} if is_geo else {g: r["raise_map"].get(g, "untrusted_subunit") for g in sub}
        pdb, src, cmap = m.pdb, f"curated:{m.machine}", ""
        if m.pdb == "auto":                            # structure by the PDB selection rule (B2) on the machine's subunits
            rep = {max(gs, key=lambda g: st.free.get(g, 0.0)): s for f, s, gs in units if gs}
            b = best_assembly(st, rep, st.acc, st.o["complex_portal"]["structure"], st.ctx.say)
            if b is not None:
                pdb, src, cmap = b[0], f"pdb:{b[0]}", json.dumps(b[5])
                why += f"; structure {b[0]} (PDB rule, residue coverage {b[2]:.2f})"
            else:
                pdb = ""
                why += "; no PDB entry passes the selection rule (structure: curated, TODO)"
        a = dict(ing_id=m.machine, cpx=m.machine if m.machine.startswith("CPX-") else "", kind="machine", label=m.label,
                 sub=sub, copies=n, struct_src=src,
                 pdb=pdb, membrane=getattr(m, "membrane", "") or "", rule="geometry_count" if is_geo else "copies_rule",
                 comp_weights=_machine_weights(st, m, sub), chain_map=cmap, note=why, excluded_genes=excl_genes)
        st.add(a, raise_ok=raise_ok, raise_reason=f"{m.machine}: {why}")
        st.ctx.say(f"machine {m.machine}: {n:,.0f} copies ({why}); {len(units)} subunit families")


def machines_geometry(st):
    _machines(st, geometry=True)


def machines(st):
    _machines(st, geometry=False)


# ------------------------------------------------------------------------------------------------ Complex Portal
RNA_TERMS = re.compile(r"URS[0-9A-F]+|CHEBI:13333[56]")
RNA_NAMES = re.compile(r"snoRNP|ribonucleoprotein|ribonuclease P|ribonuclease MRP|recognition particle|telomerase|snRNP|spliceosom", re.I)


def _cp_rows(st, cp):
    """Complex Portal rows with >= 2 protein types mapped to the cell (expanded participant list: sub-complexes
    expanded into their proteins; else column 5)"""
    rows = []
    cols = list(cp.columns)
    ie = cols.index("Expanded participant list") if "Expanded participant list" in cols else None
    il = cols.index("Ligand") if "Ligand" in cols else None
    for r in cp.itertuples(index=False):
        txt = str(r[ie]) if ie is not None else ""
        if not txt or txt in ("-", "nan"):
            txt = str(r[4])
        sub = {}
        for a, s in re.findall(r"([A-Z][A-Z0-9]{5,9})(?:-\w+)?\((\d+)\)", txt):
            g = st.gene_of.get(a)
            if g:
                sub[g] = sub.get(g, 0) + max(1, int(s))
        if len(sub) < 2:
            continue
        lig = str(r[il]) if il is not None else "-"
        rows.append(dict(cpx=r[0], name=r[1], sub=sub,
                         rna=bool(RNA_TERMS.search(str(r[4])) or RNA_NAMES.search(r[1]) or re.search(r"ribosomal subunit", r[1], re.I)),
                         ligand=lig not in ("-", "nan", "")))
    return rows


def _safe(fn, *a):
    """a structure hook call; an exception (e.g. an entry without usable beads) counts as a failed build"""
    try:
        return fn(*a)
    except Exception as ex:                                   # noqa: BLE001
        return None, {"fail": f"structure hook error: {type(ex).__name__}: {ex}"[:200]}


def _ing_id(cpx, name):
    return cpx.replace("-", "_") + "_" + re.sub(r"\W+", "_", name)[:32]


def complex_portal(st):
    o, so = st.o["complex_portal"], st.o["complex_portal"]["structure"]
    log = st.ctx.say
    cp = pd.read_csv(st.frozen("complex_portal"), sep="\t")
    shared = set(read_curated(st.data["shared_subunits"]).gene) if st.data.get("shared_subunits") else set()
    prefer, template = {}, {}
    if st.data.get("structure_overrides"):
        for r in read_curated(st.data["structure_overrides"]).itertuples(index=False):
            if r.kind == "prefer_pdb":
                prefer[r.complex_id] = r.value
            elif r.kind == "template_paralog":
                g, par = r.value.split(":")
                template.setdefault(r.complex_id, {})[g] = par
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
    pre = _prefetch_structures(st, rows, so, template, prefer) if (builder is None or so.get("builder") == "core_structures") else {}
    for r in rows:
        est = st.copies_rule(units(r["sub"]), r["cpx"], record=False)
        r["est"] = est["n"]
        r["mass_per_cell"] = est["n"] * _lsum(st.mass.get(g, 0) * s for g, s in r["sub"].items())
    rows.sort(key=lambda r: -r["mass_per_cell"])
    tried = []
    used = st.used_genes()
    acc_of = dict(st.acc)
    for r in rows:
        sub = r["sub"]
        rec = dict(complex_ac=r["cpx"], name=r["name"], n_types=len(sub), outcome="", struct_src="", pdb="", coverage=None,
                   copies=0.0, excluded="", capped_by="", untrusted_raised="")
        if (set(sub) & used) - shared:
            rec["outcome"] = "overlaps an earlier assembly"; tried.append(rec); continue
        if r["est"] <= 0 and not any(st.trusted.get(g) for g in sub):
            rec["outcome"] = "no trusted subunit"; tried.append(rec); continue
        why = st.compartments_ok(sub)
        if why:
            rec["outcome"] = why; tried.append(rec); continue
        # structure source (B2)
        struct, kind, psub, cmap, pid, res, cov, s_obj = None, "complex", None, {}, "", None, None, None
        pair = len(sub) == 2 and all(v == 1 for v in sub.values())
        if pair and not r["rna"] and not r["ligand"]:
            a_, b_ = (acc_of[g] for g in sub)
            m = het_ok.get(frozenset((a_, b_)))
            ag = agree.get(frozenset((a_, b_)))
            if m is not None and (ag is None or ag[0] == "agree"):
                struct, kind, psub = f"afdb_complex:{m.model}", "heterodimer", dict(sub)
            elif m is not None:
                rec["af_vs_pdb"] = ag[0]                 # disagree / no contact: the PDB rule decides
        if struct is None:
            acc_c = dict(acc_of)
            for g, par in template.get(r["cpx"], {}).items():
                acc_c[g] = acc_of[par]
            if r["cpx"] in pre:
                b = pre[r["cpx"]]
            else:
                st.struct_diag[r["cpx"]] = {}
                b = best_assembly(st, sub, acc_c, so, log, prefer=prefer.get(r["cpx"]), diag=st.struct_diag[r["cpx"]])
            if b is None:
                d = st.struct_diag.get(r["cpx"], {})
                rec["pdb_diag"] = json.dumps(d)
                why = ("no AFDB pair / PDB entry >= mass coverage" if not d.get("n_mass_ok") else
                       "no PDB entry passes the SIFTS residue-coverage pre-filter" if not d.get("n_residue_prefilter_ok") else
                       "PDB entries fail the residue coverage / size check" if any(len(x) == 4 for x in d.get("checked", [])) else
                       "PDB entries not local")
                rec["outcome"] = f"no structure ({why})"; tried.append(rec); continue
            pid, res, cov, s_obj, psub, cmap = b
            struct = f"pdb:{pid}"
        rec["uncovered"] = ";".join(g for g in sub if g not in psub)   # stay free for the later steps
        if len(psub) < 2:
            rec["outcome"] = "PDB entry covers one subunit type only (left to the homo-oligomer step)"; tried.append(rec); continue
        cr = st.copies_rule(units(psub), r["cpx"])
        rec.update(excluded=";".join(cr["excluded"]), capped_by=";".join(cr["capped_by"]),
                   untrusted_raised=";".join(cr["untrusted"]), raised_trusted=";".join(cr.get("raised_trusted") or []),
                   struct_src=struct, pdb=pid, coverage=cov)
        if cr["excluded"]:
            psub = {g: k for g, k in psub.items() if g not in cr["excluded"]}
            cmap = {c: g for c, g in cmap.items() if g in psub}
        n = cr["n"]
        if n < float(o["min_copies"]):
            rec["outcome"] = f"< {o['min_copies']} copy ({cr['why'] or 'limiting ' + str(cr['limiting'])})"; tried.append(rec); continue
        excl = list(cr["excluded"])
        ing_id = _ing_id(r["cpx"], r["name"]) if o["ing_id"] == "cpx_name" else r["cpx"]
        tm = any(st.ntm.get(g, 0) > 0 for g in psub)
        nnt, info = 0, {}
        if builder is not None and kind == "complex" and (tm and o["require_orientable_tm"] or r["rna"]):
            built, info = _safe(builder.complex, ing_id, r["name"], pid.upper(), s_obj, psub, acc_of, r["rna"], tm and o["require_orientable_tm"])
            if built is None and tm:                    # unorientable: the next entry passing the selection rule
                alts = best_assembly(st, sub, acc_c, so, log, prefer=prefer.get(r["cpx"]), all_passing=True)
                for pid2, res2, cov2, s2, psub2, cmap2 in alts:
                    if pid2 == pid:
                        continue
                    b2, info2 = _safe(builder.complex, ing_id, r["name"], pid2.upper(), s2, psub2, acc_of, r["rna"], True)
                    if b2 is not None:
                        cr2 = st.copies_rule(units(psub2), r["cpx"])
                        psub2 = {g: k for g, k in psub2.items() if g not in cr2["excluded"]}
                        if cr2["n"] >= float(o["min_copies"]) and len(psub2) >= 2:
                            built, info, pid, res, cov, psub, n, cr, excl = b2, info2, pid2, res2, cov2, psub2, cr2["n"], cr2, list(cr2["excluded"])
                            cmap = {c: g for c, g in cmap2.items() if g in psub}
                            struct = f"pdb:{pid}"; rec.update(struct_src=struct, pdb=pid, coverage=cov)
                            break
            if built is None:
                rec["outcome"] = f"membrane orientation failed ({info.get('fail')})"; tried.append(rec); continue
            nnt = built[1]
        a = dict(ing_id=ing_id, cpx=r["cpx"], kind=kind, label=r["name"], sub={g: float(k) for g, k in psub.items()},
                 copies=n, struct_src=struct, pdb=pid, resolution=res, coverage=cov, chain_map=json.dumps(cmap) if cmap else "",
                 rna=r["rna"], extra_mass_da=nnt * float(o["nucleotide_mass_da"]), rule="copies_rule",
                 membrane="TM" if tm else "", memb_score=info.get("score"), excluded_genes=excl)
        st.add(a, raise_ok={g: cr["raise_map"].get(g, "untrusted_subunit") for g in psub if g in cr["raise_map"]},
               raise_reason=f"{r['cpx']}: raised to the complex count")
        used |= set(psub)
        rec.update(outcome="added", copies=n)
        tried.append(rec)
    if hasattr(st._rcsb, "save"):
        st._rcsb.save()
    T = pd.DataFrame(tried)
    st.write_csv(T, "complexes_tried.csv")
    log(f"Complex Portal: {int((T.outcome == 'added').sum())} added; " +
        str(T.outcome.str.replace(r" \(.*|\[.*", "", regex=True).value_counts().head(8).to_dict()))


_PF = None


def _pf_one(args):
    cpx, sub, acc_c, prefer = args
    st, so = _PF
    ent = getattr(st._rcsb, "ent", {})
    before = set(ent)
    diag = {}
    try:
        b = best_assembly(st, sub, acc_c, so, lambda *a: None, prefer=prefer, diag=diag)
    except Exception as ex:                                   # noqa: BLE001
        return cpx, ("error", str(ex)), {}, diag
    new = {k: ent[k] for k in set(ent) - before}
    if b is None:
        return cpx, None, new, diag
    pid, res, cov, _s, psub, cmap = b
    return cpx, (pid, res, cov, None, psub, cmap), new, diag


def _prefetch_structures(st, rows, so, template, prefer):
    """structure choice of every Complex Portal row in parallel (it depends on the subunits only, not on the pools; no
    structure hook): {cpx: best_assembly result without the gemmi structure} (workers = params.workers)"""
    import multiprocessing as mp
    global _PF
    nw = int(st.params.get("workers", 1))
    if nw <= 1:
        return {}
    pdb_index(st)
    if so.get("residue_prefilter") == "sifts":
        sifts_spans(st)                                   # loaded once, before the workers fork
    acc_of = dict(st.acc)
    jobs = []
    for r in rows:
        acc_c = dict(acc_of)
        for g, par in template.get(r["cpx"], {}).items():
            acc_c[g] = acc_of[par]
        jobs.append((r["cpx"], r["sub"], {g: acc_c[g] for g in r["sub"]}, prefer.get(r["cpx"])))
    _PF = (st, so)
    out = {}
    with mp.get_context("fork").Pool(nw) as pool:
        for cpx, b, ent, diag in pool.imap_unordered(_pf_one, jobs, chunksize=4):
            if isinstance(b, tuple) and b and b[0] == "error":
                raise RuntimeError(f"structure choice of {cpx} failed: {b[1]}")
            out[cpx] = b
            st.struct_diag[cpx] = diag
            if hasattr(st._rcsb, "ent"):
                st._rcsb.ent.update(ent)
    _PF = None
    st.ctx.say(f"structure choice prefetched for {len(out)} Complex Portal rows ({nw} workers)")
    return out


# ------------------------------------------------------------------------------------------------ free pool caps (A7)
def free_pool_cap(st):
    """data.free_pool_caps (target = assembly id or Complex Portal id, gene_regex, max_frac, reason): the free pool of each
    matching subunit is capped at max_frac x the copies of that subunit in the target assembly (ledger 'drop');
    data.free_pool_cap_exceptions (gene, reason) are left alone; a target that was not built caps nothing (logged)"""
    if not st.data.get("free_pool_caps"):
        return
    C = read_curated(st.data["free_pool_caps"])
    ex = set(read_curated(st.data["free_pool_cap_exceptions"]).gene) if st.data.get("free_pool_cap_exceptions") else set()
    shared = set(read_curated(st.data["shared_subunits"]).gene) if st.data.get("shared_subunits") else set()
    for r in C.itertuples(index=False):
        tgt = [a for a in st.asm.values() if a["ing_id"] == r.target or a.get("cpx") == r.target]
        if not tgt:
            st.ctx.say(f"free_pool_cap {r.target}: assembly not built; nothing capped"); continue
        a = tgt[0]
        pat = re.compile(r.gene_regex) if r.gene_regex else None
        f = float(r.max_frac)
        tot_pg = 0.0
        for g, s in a["sub"].items():
            if g in ex or g in shared or (pat is not None and not pat.match(g)):
                continue
            cap = f * a["copies"] * s
            if st.free[g] > cap:
                d = st.free[g] - cap
                st.drop(g, d, f"free_pool_cap:{r.target}", f"free pool capped at {f:g} x {a['copies'] * s:,.0f} copies in {a['ing_id']}: {r.reason}")
                tot_pg += pg(d, st.mass[g])
        st.ctx.say(f"free_pool_cap {r.target} ({a['ing_id']}, max {f:g}): dropped {tot_pg:.4f} pg")


# ------------------------------------------------------------------------------------------------ homo-oligomers
def _pdb_consensus_states(st, genes):
    """Jurkat rule (steps.pdb_homo_oligomers): single-UniProt local PDB entries (SIFTS, chain coverage >= min), first
    max_entries ids, polymer chain counts of assembly1; state = most common count (support >= min_support_frac, states
    > large_state need >= large_state_min_support entries). Returns gene -> (state, best-resolution entry of that state)"""
    from concurrent.futures import ProcessPoolExecutor
    from . import steps as S
    h = st.o["homo_oligomers"]["pdb_consensus"]
    A = st.frozen("pdb_assemblies")
    local = {f.split("-")[0] for f in os.listdir(A) if f.endswith("-assembly1.cif.gz")}
    sifts = pd.read_csv(st.frozen("sifts"), sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY", "SP_BEG", "SP_END"])
    sifts = sifts[sifts.PDB.isin(local)]
    ent = sifts.groupby("PDB").SP_PRIMARY.agg(lambda s: set(s))
    homo = ent[ent.map(len) == 1].map(lambda s: next(iter(s)))
    L = pd.read_csv(st.frozen("uniprot_reviewed"), sep="\t", usecols=["Entry", "Length"]).set_index("Entry").Length
    sifts["span"] = pd.to_numeric(sifts.SP_END, errors="coerce") - pd.to_numeric(sifts.SP_BEG, errors="coerce") + 1
    cov = sifts.groupby(["PDB", "CHAIN", "SP_PRIMARY"]).span.sum().groupby(level=[0, 2]).max().reset_index()
    cov["frac"] = cov.span / cov.SP_PRIMARY.map(L)
    good = set(cov.loc[cov.frac >= h["min_chain_coverage"], "PDB"])
    homo = homo[homo.index.isin(good)]
    by_acc = homo.groupby(homo).apply(lambda s: sorted(s.index)[:int(h["max_entries"])]).to_dict()
    jobs = {g: by_acc[st.acc[g]] for g in genes if st.acc.get(g) in by_acc}
    allp = sorted({p for v in jobs.values() for p in v})
    with ProcessPoolExecutor(int(st.params.get("workers", 8)), initializer=S._init, initargs=(A, int(h["min_chain_residues"]))) as ex:
        nc = dict(zip(allp, ex.map(S._n_chains, allp, chunksize=50)))
    R = pdb_index(st) if st.o["complex_portal"]["structure"]["source"] != "rcsb" else None
    out = {}
    for g, pids in jobs.items():
        counts = [nc[p] for p in pids if nc[p] >= 1]
        if not counts:
            continue
        state, support = collections.Counter(counts).most_common(1)[0]
        if state < 2 or support / len(counts) < h["min_support_frac"]:
            continue
        if state > h["large_state"] and support < h["large_state_min_support"]:
            continue
        cands = [p for p in pids if nc[p] == state]
        res = {p: ((R.res.get(p) if R is not None else None) or 99.0) for p in cands}
        out[g] = (state, min(cands, key=lambda p: (res[p], p)), f"{support}/{len(pids)}")
    return out


def _uniprot_states(st, genes):
    """yeast rule (ingredient_steps.pdb_homo_oligomers): data.homo_oligomer_audit first, else UniProt oligomer_n > 1 with
    the RCSB best-resolution single-entity entry of n instances; data.legacy_oligomers keep their library entry"""
    R = RcsbCache(st.frozen("rcsb_cache")) if st.inputs.get("rcsb_cache") else None
    audit = {}
    if st.data.get("homo_oligomer_audit"):
        A = read_curated(st.data["homo_oligomer_audit"])
        audit = {g: (int(n), p) for g, n, p in zip(A.gene, A.chains, A.pdb)}
    legacy = set(read_curated(st.data["legacy_oligomers"]).gene) if st.data.get("legacy_oligomers") else set()
    olig = dict(zip(st.df.gene, st.df.oligomer_n))
    out = {}
    for g in genes:
        if g in audit:
            n, pid = audit[g]
            out[g] = (n, pid, "audit")
        elif g in legacy:
            out[g] = (int(olig.get(g, 1)), f"curated:{g}_oligo", "legacy oligomer (library entry)")
        elif int(olig.get(g, 1)) > 1:
            n = int(olig[g])
            try:
                pid = R.get(f"homo:{st.acc[g]}:{n}") if R is not None else None
            except KeyError:                             # not queried when the frozen cache was made
                pid = None
                st.homo_cache_miss = getattr(st, "homo_cache_miss", 0) + 1
            if pid:
                out[g] = (n, pid, "UniProt subunit + RCSB")
            elif n == 2:
                out[g] = (2, None, "UniProt subunit (no PDB entry)")
    return out


def homo_oligomers(st):
    o = st.o["homo_oligomers"]
    log = st.ctx.say
    from .. import secms as S2
    builder = st.hook(o["builder"]) if o.get("builder") else None
    inasm = st.in_assemblies()
    excl = re.compile(st.data["homo_oligomer_exclude_regex"]) if st.data.get("homo_oligomer_exclude_regex") else None
    cand = [g for g in st.free if st.free[g] >= o["min_free_copies"]
            and inasm.get(g, 0.0) < o["max_frac_in_assemblies"] * st.inv0.get(g, 0.0) + 1e-9
            and not (excl and excl.match(g)) and isinstance(st.acc.get(g), str) and st.acc.get(g)]
    states = (_pdb_consensus_states if o["state_source"] == "pdb_consensus" else _uniprot_states)(st, cand)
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
    rows = []
    for g in sorted(cand, key=lambda x: -st.free[x]):
        acc = st.acc[g]
        stt = states.get(g)
        state, pid, why = (stt[0], stt[1], stt[2]) if stt else (None, None, "")
        d = af.get(acc)
        ag = agree.get(frozenset((acc,)))              # homodimer rows: acc_a == acc_b
        if d is not None and ag is not None and ag[0] != "agree":
            if ag[0] == "disagree" and (state is None or state == 2):
                state, pid, why = 2, ag[1], why or "AF/PDB interfaces disagree: PDB dimer"
            d = None                                   # B2: the AF homodimer is not used (disagree / no PDB contact)
        src, n_ch = None, None
        if state is not None and state >= 3:
            src, n_ch = (pid if str(pid).startswith("curated:") else f"pdb:{pid}"), state
        elif state == 2 or state is None:
            if d is not None and af_passes(st, d, annotated=state == 2):
                src, n_ch = f"afdb_complex:{d.model}", 2
            elif state == 2 and pid:
                src, n_ch = (pid if str(pid).startswith("curated:") else f"pdb:{pid}"), 2
        row = dict(gene=g, uniprot=acc, free=st.free[g], state_evidence=why, pdb_state=state, struct_src=src or "",
                   n_chains=n_ch, af_model=d.model if d is not None else "", af_iptm=d.iptm if d is not None else None,
                   af_ipsae=d.ipsae if d is not None else None, share=None, decision="monomer")
        if src is None:
            rows.append(row); continue
        tm = st.ntm.get(g, 0) > 0
        if builder is not None and tm:
            lib_id = f"{g}_oligo"
            if src.startswith("afdb_complex:"):
                built, info = _safe(builder.af_homodimer, lib_id, d.model, acc, tm)
            elif src.startswith("pdb:"):
                built, info = _safe(builder.pdb_homo, lib_id, src[4:], n_ch, tm, None)
            else:
                built, info = 0, {}
            if built is None:
                row["decision"] = f"membrane orientation failed ({info.get('fail')})"; rows.append(row); continue
        # SEC-MS share
        from_af = src.startswith("afdb_complex:")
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
        kind = "homo_oligomer"
        ing_id = f"{g}__homo{n_ch}"
        st.add(dict(ing_id=ing_id, kind=kind, label=f"{g} homo-{n_ch}-mer", sub={g: float(n_ch)}, copies=n_olig,
                    struct_src=src, pdb=src[4:] if src.startswith("pdb:") else "", chain_map="", rule="secms_share",
                    membrane="TM" if tm else ""))
        st.homo_state[g] = n_ch
        st.oligo_map[ing_id] = (ing_id, n_ch)
        row["decision"] = f"{'AF' if from_af else 'PDB'} {n_ch}-mer"
        rows.append(row)
    T = pd.DataFrame(rows)
    st.write_csv(T, "oligomers.csv")
    log("homo-oligomers: " + str(T.decision.str.replace(r"\(.*", "", regex=True).value_counts().to_dict()))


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
    o = st.o["heterodimers"]
    log = st.ctx.say
    builder = st.hook(o["builder"]) if o.get("builder") else None
    H = af_table(st, "afdb_heterodimers", "hetero")
    H = H[H.acc_a != H.acc_b]
    IA = {}
    if st.inputs.get("intact_pairs"):
        ia = pd.read_csv(st.frozen("intact_pairs"), sep="\t")
        IA = {frozenset((a, b)): (p, d) for a, b, p, d in zip(ia.acc_a, ia.acc_b, ia.n_publications, ia.direct)}
    PAR = set()
    if st.inputs.get("paralog_pairs"):
        par = pd.read_csv(st.frozen("paralog_pairs"))
        PAR = {frozenset((a, b)) for a, b in zip(par.gene1_uniprot, par.gene2_uniprot)}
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
    MONO = read_curated(st.data["monomeric_families"]) if st.data.get("monomeric_families") else pd.DataFrame(columns=["gene", "family"])
    mono = dict(zip(MONO.gene, MONO.family))
    in_asm = collections.defaultdict(set)
    for a in st.asm.values():
        for g in a["sub"]:
            in_asm[g].add(a["ing_id"])
    olig_n = dict(zip(st.df.gene, st.df.oligomer_n))
    ev = o.get("evidence") or {}
    sec = st.view.pair_r() if st.view is not None else (lambda a, b: np.nan)
    string = _string_scores(st, ev, set(H.acc_a) | set(H.acc_b))
    agree = interface_agreement(st)
    pf = o["paralog_filter"]
    rows, ok = [], []
    seen = set()
    for r in H.sort_values("ipsae", ascending=False).itertuples():
        a, b = r.acc_a, r.acc_b
        k = frozenset((a, b))
        if k in seen:
            continue
        seen.add(k)
        ga, gb = st.gene_of.get(a), st.gene_of.get(b)
        if ga is None or gb is None:
            continue
        fa, fb = st.free.get(ga, 0.0), st.free.get(gb, 0.0)
        pubs, direct = IA.get(k, (0, False))
        cpx = k in CP
        why = None
        if not af_passes(st, r): why = "AFDB quality gate"
        elif min(fa, fb) < o["min_pool"]: why = "partner not in the free pool"
        elif not cpx and (max(st.homo_state.get(ga, 1), int(olig_n.get(ga, 1))) > 2 or
                          max(st.homo_state.get(gb, 1), int(olig_n.get(gb, 1))) > 2):
            why = "partner is a larger homo-oligomer"
        elif in_asm[ga] & in_asm[gb]: why = "both are subunits of one assembly"
        elif (ga in HIST or gb in HIST) and frozenset((HIST.get(ga, ga), HIST.get(gb, gb))) not in HPAIRS:
            why = "non-native histone-fold pair"
        elif ga in mono and gb in mono and mono[ga] == mono[gb]:
            why = f"{mono[ga]} pair"
        elif pf["needs_evidence"] and not (cpx or pubs > 0 or direct) and (k in PAR or _k3(SEQ.get(a, ""), SEQ.get(b, "")) >= pf["k3"]):
            why = "paralogue pair without interaction evidence"
        sr, ss = sec(a, b), string(a, b)
        if why is None and ev and not ((ev.get("sec_r_min") is not None and sr == sr and sr >= ev["sec_r_min"]) or
                                       (ev.get("string_min") is not None and ss >= ev["string_min"])):
            why = "no SEC co-elution / STRING evidence"
        if why is None:
            why = st.compartments_ok([ga, gb])
        ag = agree.get(k)
        src = f"afdb_complex:{r.model}"
        if why is None and ag is not None and ag[0] == "disagree":
            src = f"pdb:{ag[1]}"                       # B2: AF and PDB interfaces disagree -> the PDB entry
        elif why is None and ag is not None and ag[0] == "no_contact":
            why = "no contact between the partners in the PDB assembly"
        rows.append(dict(model=r.model, a=ga, b=gb, acc_a=a, acc_b=b, ipTM=r.iptm, ipSAE=r.ipsae, pDockQ2=r.pdockq2,
                         publications=pubs, complex_portal=cpx, sec_r=sr, string=ss, af_local=r.local,
                         decision=why or "accepted", struct_src=src, copies=0.0))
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
        frac = bf["complex_portal_or_intact"] if (r["complex_portal"] or r["publications"] > 0) else bf["other"]
        n = frac * min(offer(r["a"], r["b"]), offer(r["b"], r["a"]))
        n = min(n, st.free[r["a"]], st.free[r["b"]])
        if n < o["min_copies"]:
            r["decision"] = "< min copies after allocation"; continue
        tm = st.ntm.get(r["a"], 0) > 0 or st.ntm.get(r["b"], 0) > 0
        lib_id = re.sub(r"\W+", "_", f"{r['a']}-{r['b']}").replace("-", "_") + "_het"
        if builder is not None and tm:
            if r["struct_src"].startswith("pdb:"):
                built, info = _safe(builder.complex, lib_id, r["a"] + "-" + r["b"], r["struct_src"][4:], None,
                                    {r["a"]: 1, r["b"]: 1}, st.acc, False, True)
            else:
                built, info = _safe(builder.heterodimer, lib_id, r["model"], r["acc_a"], r["acc_b"], tm)
            if built is None:
                r["decision"] = f"membrane orientation failed ({info.get('fail')})"; continue
        st.add(dict(ing_id=lib_id, kind="heterodimer", label=f"{r['a']}-{r['b']} heterodimer", sub={r["a"]: 1.0, r["b"]: 1.0},
                    copies=n, struct_src=r["struct_src"], pdb=r["struct_src"][4:] if r["struct_src"].startswith("pdb:") else "",
                    chain_map="", rule="proportional", membrane="TM" if tm else ""))
        r["copies"] = n
        n_add += 1
    T = pd.DataFrame(rows)
    st.write_csv(T, "heterodimers.csv")
    log(f"heterodimers: {n_add} accepted; " + str(T.decision.str.replace(r" \(.*|\[.*", "", regex=True).value_counts().head(10).to_dict()))


# ------------------------------------------------------------------------------------------------ finish + gate (A9)
def ingredient_table(st):
    """one row per assembly + one per free monomer (copies > 0), in the ingredient layout (+ struct_src, stoich)"""
    rows = []
    for a in st.asm.values():
        gs = list(a["sub"])
        rows.append(dict(ing_id=a["ing_id"], label=a.get("label", ""), kind=a["kind"], genes=";".join(gs),
                         stoich=";".join(f"{a['sub'][g]:.12g}" for g in gs), n_subunit_types=len(gs),
                         copies_per_cell=a["copies"], comp_weights=json.dumps(a["comp_weights"]), mass_da=a["mass_da"],
                         pdb=a.get("pdb", "") or "", membrane=a.get("membrane", "") or "", oligomer_n=1, uniprot="",
                         n_tm=int(a.get("n_tm", 0)), struct_src=a["struct_src"], chain_map=a.get("chain_map", "") or "",
                         cpx=a.get("cpx", ""), step=a.get("step", ""), rule=a.get("rule", ""),
                         subunits=json.dumps(a["sub"])))     # {gene: stoich}: unambiguous (yeast names like 'HHT1; HHT2')
    for r in st.df.itertuples():
        c = st.free.get(r.gene, 0.0)
        if c <= 0:
            continue
        rows.append(dict(ing_id=r.gene, label=r.name, kind="monomer", genes=r.gene, stoich="1", n_subunit_types=1,
                         copies_per_cell=c, comp_weights=json.dumps(st.w[r.gene]), mass_da=float(r.mass_da), pdb="",
                         membrane="", oligomer_n=r.oligomer_n, uniprot=r.uniprot, n_tm=int(st.ntm.get(r.gene, 0)),
                         struct_src=f"afdb_monomer:{r.uniprot}", chain_map="", cpx="", step="", rule="",
                         subunits=json.dumps({r.gene: 1.0})))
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
         "free_pool_cap": free_pool_cap, "homo_oligomers": homo_oligomers, "heterodimers": heterodimers}
CORE_ORDER = ["machines_geometry", "machines", "complex_portal", "free_pool_cap", "homo_oligomers", "heterodimers"]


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
    (schema.PACK_TABLE). Float copies (stochastic rounding at pack request time); struct_src per row as assembly wrote it
    (afdb_monomer:<acc> | afdb_complex:<model> | pdb:<id> | curated:<id>), stoich per gene; kind monomer -> 'protein'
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
        struct_src=I.struct_src, uniprot=I.uniprot.fillna("").astype(str),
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
