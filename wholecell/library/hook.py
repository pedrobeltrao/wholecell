"""Core structure hook `core_structures` (registry kind assembly_hook): the structure builder the assembly steps call
(complex_portal.structure.builder, afdb_heterodimers.builder, pdb_homo_oligomers.builder,
curated_machines.legacy_oligomers_require_library), implemented by the unified builder (wholecell/library/unified.py)
instead of the vendored yeast engine (plugins/yeast/assembly.py `yeast_structures`, kept for reproducing v9).

Same method signatures and return values as `yeast_structures`, so a preset switches by naming it:
    complex(ing_id, cname, pid, structure, psub, acc_of, keep_rna, tm) -> ((n_beads, n_nt, n_rna), info) | (None, info)
    heterodimer(lib_id, model_id, acc_a, acc_b, tm)                    -> (n_beads, info) | (None, info)
    pdb_homo(lib_id, pid, n, tm, only_acc=None)                         -> (n_beads, info) | (None, info)
    af_homodimer(lib_id, model_id, acc, tm)                             -> (n_beads, info) | (None, info)
    has_entry(lib_id), fetch_assembly(pid) -> path, save_cache()        (writes the packed entries)
Rules (unified_v1): full-length AF models with cleaved peptides removed and the core + blob disorder rule per chain (no
pLDDT trimming); PDB assemblies: SIFTS chain -> UniProt map, the complex's own RNA kept (yeast engine rule); a membrane
assembly that cannot be oriented returns None when `tm` is true (rejected), else it is built unoriented. The chain map
is the entry's SIFTS author chains; symmetry copies of the assembly file ('A-2') follow their author chain (match_copies:
the whole assembly1 particle is checked, as the assembly's chain table counts it).

Config: inventory.params.assembly_steps.structures:
    {features: <UniProt REST table>, afdb_dimer_dirs: [<dir>, ...], pdb_dir: <assembly cache>, sifts: <SIFTS table>,
     out: <prefix of the packed library, default build:inventory/assembly/structures>}
    (afdb_tar / afdb_tar_index are rejected: TM grafting was removed 2026-12-04; a membrane species whose structure cannot
    be oriented falls to the next candidate in the assembly steps)
(values: frozen-input names, 'name/relative path', 'build:...' or paths, resolved by the step's `frozen`).
"""
from __future__ import annotations

import os
import re

from wholecell.registry import register

from . import unified as U

RIBO_SUBUNIT_RNA = [(re.compile(r"large ribosomal subunit", re.I), re.compile(r"\b(21S|25S|28S|5\.8S|5S)\b.*rRNA|large", re.I)),
                    (re.compile(r"small ribosomal subunit", re.I), re.compile(r"\b(15S|18S)\b.*rRNA|small", re.I))]


def rna_chain_belongs(cname, desc, n_rna_entities):
    """is an RNA entity with this description part of the complex named cname? (yeast engine assemblies.py rule; 28S
    added for human large subunits)"""
    for cpat, rpat in RIBO_SUBUNIT_RNA:
        if cpat.search(cname):
            return bool(rpat.search(desc))
    u = re.search(r"\bU(\d+)\b", cname)
    if u and re.search(r"\bU\d+\b", desc):
        return re.search(rf"\bU{u.group(1)}\b", desc) is not None
    if U.RNA_SKIP.search(desc):
        return False
    return bool(U.RNA_KEEP.search(desc)) or n_rna_entities == 1


class CoreStructures:
    def __init__(self, st):
        import pandas as pd
        self.st = st
        c = (st.params.get("structures") or {}) if hasattr(st, "params") else {}
        R = (lambda v: st.frozen_value(v)) if hasattr(st, "frozen_value") else (lambda v: _resolve(st, v))
        old = sorted(k for k in ("afdb_tar", "afdb_tar_index") if k in c)
        if old:
            raise ValueError(f"core_structures: structures.{old} are not used any more (TM grafting removed 2026-12-04); "
                             f"remove them from the config")
        self.feats_path = R(c["features"])
        self.dirs = [R(d) for d in c.get("afdb_dimer_dirs", [])]
        self.pdb_dir = R(c["pdb_dir"]) if c.get("pdb_dir") else None
        self.pdb_dirs = [self.pdb_dir] * (self.pdb_dir is not None) + [R(d) for d in c.get("pdb_dirs_extra", [])]   # + fetched
        self.sifts_path = R(c["sifts"]) if c.get("sifts") else None
        self.out = R(c.get("out", "build:inventory/assembly/structures"))
        self.P = dict(U.PRESET); self.P.update(c.get("params") or {})
        self.lib = U.PackedLib()
        self.info = {}
        self._feats = {}
        self._sifts = None
        self._pd = pd

    # -------------------------------------------------- inputs
    def feats(self, accs):
        miss = [a for a in accs if a and a not in self._feats]
        if miss:
            self._feats.update(U.load_features(self.feats_path, miss))
            for a in miss:
                self._feats.setdefault(a, None)
        return {a: self._feats.get(a) for a in accs if a}

    def sifts(self, pid):
        if self._sifts is None:
            self._sifts = self._pd.read_csv(self.sifts_path, sep="\t", comment="#",
                                            usecols=["PDB", "CHAIN", "SP_PRIMARY", "RES_BEG", "RES_END", "SP_BEG"], dtype=str)
        return self._sifts[self._sifts.PDB == str(pid).lower()]

    def fetch_assembly(self, pid):
        for d in self.pdb_dirs:
            for n in (f"{pid}-assembly1.cif.gz", f"{str(pid).upper()}-assembly1.cif.gz", f"{str(pid).lower()}-assembly1.cif.gz"):
                p = os.path.join(d, n)
                if os.path.exists(p):
                    return p
        raise FileNotFoundError(f"core_structures: {pid}-assembly1.cif.gz not in {self.pdb_dir} (offline; freeze it first)")

    def _keep(self, e, info, ident, tm, retry):
        if e is None and not tm and info.get("status") == "orient_failed":
            e, info = retry()
            info["note"] = "membrane orientation failed; built unoriented (tm not required)"
        if e is None:
            return None, dict(info.get("orient") or {}, fail=(info.get("orient") or {}).get("fail", info.get("status")))
        e["meta"]["id"] = ident
        self.lib.add(e)
        o = info.get("orient") or {}
        return e, dict(o, score=o.get("score"))

    # -------------------------------------------------- hook API
    def complex(self, ing_id, cname, pid, structure, psub, acc_of, keep_rna, tm):
        from .chains import entity_descriptions
        path = self.fetch_assembly(pid)
        keep_acc = {acc_of[g] for g in psub if acc_of.get(g)}
        sf = self.sifts(pid)
        cmap = {c: a for c, a in zip(sf.CHAIN, sf.SP_PRIMARY) if a in keep_acc}
        keep_nuc = ()
        if keep_rna:
            import gemmi
            desc = entity_descriptions(path)
            st = gemmi.read_structure(path); st.setup_entities()
            n_rna = sum(1 for e in st.entities if e.polymer_type == gemmi.PolymerType.Rna)
            na = {ch.name for ch in st[0] for r in ch if (gemmi.find_tabulated_residue(r.name) or None) is not None
                  and gemmi.find_tabulated_residue(r.name).is_nucleic_acid()}
            keep_nuc = tuple(c for c in na if rna_chain_belongs(cname, desc.get(c, ""), n_rna))
        F = self.feats(sorted(keep_acc))
        def go(orient="auto"):
            return U.build_pdb_assembly(path, pid, cmap, F, sf, P=self.P, ident=ing_id, keep_nucleic=keep_nuc, orient=orient,
                                        match_copies=True)
        e, info = go()
        e, info = self._keep(e, info, ing_id, tm, lambda: go("none"))
        if e is None:
            return None, info
        kind = e["arrays"]["kind"]
        return (len(kind), int((kind == 1).sum()), len(keep_nuc)), info

    def _af(self, lib_id, model_id, accs, tm):
        from .unified_stage import model_path
        p = model_path(self.dirs, model_id)
        if p is None:
            return None, dict(fail=f"AF model {model_id} not found in {self.dirs}")
        F = self.feats(sorted(set(accs)))
        e, info = U.build_af_complex(p, accs, F, P=self.P, ident=lib_id, model_id=model_id)
        if e is None and not tm and info.get("status") == "orient_failed":
            P2 = dict(self.P)
            e, info = U.build_af_complex(p, accs, {a: dict(f or {}, tm=[], barrel=False) for a, f in F.items()}, P=P2,
                                         ident=lib_id, model_id=model_id)
        e, info = self._keep(e, info, lib_id, True, None)
        return (None, info) if e is None else (int(e["meta"]["n_explicit"]), info)

    def heterodimer(self, lib_id, model_id, acc_a, acc_b, tm):
        return self._af(lib_id, model_id, [acc_a, acc_b], tm)

    def af_homodimer(self, lib_id, model_id, acc, tm):
        return self._af(lib_id, model_id, [acc, acc], tm)

    def pdb_homo(self, lib_id, pid, n, tm, only_acc=None):
        path = self.fetch_assembly(pid)
        sf = self.sifts(pid)
        cmap = {c: a for c, a in zip(sf.CHAIN, sf.SP_PRIMARY) if (only_acc is None or a == only_acc)}
        F = self.feats(sorted(set(cmap.values())))
        def go(orient="auto"):
            return U.build_pdb_assembly(path, pid, cmap, F, sf, P=self.P, ident=lib_id, orient=orient, match_copies=True)
        e, info = go()
        e, info = self._keep(e, info, lib_id, tm, lambda: go("none"))
        return (None, info) if e is None else (int(e["meta"]["n_explicit"]), info)

    def has_entry(self, lib_id):
        return lib_id in self.lib

    def save_cache(self):
        d = os.path.dirname(self.out)
        if d:
            os.makedirs(d, exist_ok=True)
        if len(self.lib):
            self.lib.write(self.out)


def _resolve(st, v):
    """a config value for the hook: the step's frozen resolver when it has one (frozen-input names, 'name/rel'),
    'build:<rel>' -> the build directory, else the path as given"""
    if isinstance(v, str) and v.startswith("build:") and hasattr(st, "ctx"):
        return os.path.join(st.ctx.bdir, v.split(":", 1)[1])
    if hasattr(st, "ctx") and isinstance(v, str):
        fi = st.ctx.cfg.get("frozen_inputs") or {}
        head, _, rest = v.partition("/")
        if head in fi:
            return os.path.join(st.ctx.frozen(head), rest) if rest else st.ctx.frozen(head)
    return v


register("assembly_hook", "core_structures")(CoreStructures)
