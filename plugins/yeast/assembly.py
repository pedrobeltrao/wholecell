"""Yeast plugin parts of the core assembly step list (wholecell/inventory/assembly, preset legacy_x5; unification A4).

Registered here (kind `assembly_step`: a step the preset lists by name; kind `assembly_hook`: a function a core step
calls through an option value):

  assembly_step  yeast_barrel_monomers   outer-membrane beta-barrel monomers as oriented membrane entries (A9)
  assembly_step  yeast_preribosomes      pre-ribosome stages 90S / pre-60S x3 / pre-40S (engine pipeline/preribosomes.py)
  assembly_step  yeast_drop_free_rproteins  the free ribosomal-protein pool above the ribosome count is not packed
  assembly_step  yeast_er_ribosomes      80S on Ssh1 / Sec61 translocons (engine pipeline/er_ribosomes.py)
  assembly_step  yeast_mitoribosomes     74S mitoribosomes on the inner membrane (engine pipeline/mitoribosomes.py)
  assembly_step  yeast_supercomplexes    respiratory supercomplex III2IV2 (engine pipeline/supercomplexes.py)
  assembly_step  yeast_arp23             Arp2/3 as one 7-subunit complex (engine pipeline/actin_patches.add_arp23)
  assembly_step  yeast_f_actin           F-actin reservation (cables + patches) before the heterodimers
  assembly_hook  yeast_nucleosome_count  nucleosomes on the chromosome arms (chromatin map) + nucleosomal rDNA
  assembly_hook  yeast_npc_count         nuclear pores per cell (engine inventory.N_NPC, areal density x NE area)
  assembly_hook  yeast_structures        structure builder: beads, membrane orientation, library entry (engine
                                         assemblies.build_complex / build_pdb_homo / build_af_dimer, heterodimers.build)
  inventory_builder yeast.x5_ingredients the assembly ingredient table in the core pack-table layout (A9)

These steps are genuinely yeast biology (or the yeast structure-library builder, whose bead model and membrane
orientation belong to the structures stage) and call the vendored engine modules (plugins/yeast/engine, never edited)
until they move (unification A9 / structures stage). The engine modules read their paths from YC_* variables at import:
engine_env() sets them from params.assembly_steps.engine {root, work, lib, pdb, code, inputs} before the first import.
"""
from __future__ import annotations

import json
import os
import sys

from wholecell.registry import register

_ENV = None


def engine_env(E: dict):
    """point the vendored engine at a layout (must run before any engine module is imported; idempotent)"""
    global _ENV
    if _ENV is not None:
        if _ENV != E:
            raise RuntimeError(f"yeast engine already configured with {_ENV}; cannot switch to {E} in one process")
        return
    if os.environ.get("PYTHONHASHSEED") != "0":
        raise RuntimeError("the yeast engine steps need PYTHONHASHSEED=0 (set iteration order of the reference build)")
    for k in ("root", "work", "lib", "pdb", "code"):
        if not E.get(k):
            raise RuntimeError(f"inventory.params.assembly_steps.engine.{k} is required by the yeast plugin steps")
    os.environ.update(YC_ROOT=E["root"], YC_WORK=E["work"], YC_LIB=E["lib"], YC_PDB=E["pdb"], YC_SEED=str(int(E.get("seed", 0))),
                      YC_NPROC=str(E.get("nproc", 3)), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if E.get("inputs"):
        os.environ["YC_INPUTS"] = E["inputs"]
    os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(E["work"], "numba_cache"))   # never next to the vendored code
    p = os.path.join(E["code"], "pipeline")
    if p not in sys.path:
        sys.path.insert(0, p)
    _ENV = dict(E)


def resolve_layout(E: dict, bdir: str) -> dict:
    """engine layout values "build:<rel>" -> <bdir>/<rel> (config/cells/yeast.yaml: the build's engine/ folder)"""
    return {k: (os.path.join(bdir, v.split(":", 1)[1]) if isinstance(v, str) and v.startswith("build:") else v)
            for k, v in (E or {}).items()}


def _env(st):
    engine_env(resolve_layout(st.params.get("engine") or {}, st.ctx.bdir))


def _log(st):
    return lambda *a: st.ctx.say(" ".join(str(x) for x in a))


# ------------------------------------------------------------------ plugin steps (ingredient table in, out)
def barrel_monomers(st):
    """origin: yeast scripts/s1_inventory.py:main @ e3b7448 (first lines): log the absent / ribosome-density inventory
    numbers and rebuild the AlphaFold monomers of the outer-membrane beta-barrels (MDM10, MDM34, SAM50, TOM40) as
    oriented membrane entries over their soluble library entries (engine assemblies.build_barrel_monomers; writes
    <engine lib>/<gene>.npz, read by the pack). Found missing in the A9 stage check (L2: 4 entries)."""
    _env(st)
    import assemblies as A
    import inventory as inv
    say = _log(st)
    say("not in this cell (genotype, mating type, meiosis, glucose repression, G1; copies set to zero):",
        st.df.attrs.get("not_in_this_cell"))
    if not inv.RIBO_SCALE:                      # filled by inventory.build(); the protein table step ran it in another process
        inv.build()
    rs = inv.RIBO_SCALE
    say(f"ribosomes from the cryo-ET density: {rs['ribosomes']:,.0f} (PaxDb {rs['before']:,.0f}; ribosomal proteins x "
        f"{rs['factor']:.3f}); protein total {rs['protein_pg']:.2f} pg")
    A.build_barrel_monomers(st.df, log=say)


def preribosomes(st):
    _env(st)
    import preribosomes as prb
    st.ing, _ = prb.assign(st.ing, st.df, log=_log(st))


def drop_free_rproteins(st):
    """origin: yeast scripts/s1_inventory.py:main @ e3b7448 (the excess free r-protein pool, MS noise above the
    ribosome count, is not packed)"""
    ing = st.ing
    st.ing = ing[~((ing.kind == "protein") & ing.ing_id.str.match(r"^RP[LS]\d"))].reset_index(drop=True)


def er_ribosomes(st):
    _env(st)
    import er_ribosomes as er
    st.ing, _ = er.assign(st.ing, st.df, log=_log(st))


def mitoribosomes(st):
    _env(st)
    import mitoribosomes as mr
    st.ing, _ = mr.assign(st.ing, st.df, log=_log(st))


def supercomplexes(st):
    _env(st)
    import supercomplexes as sc
    st.ing = sc.add(st.ing, st.df, log=_log(st))


def arp23(st):
    _env(st)
    import actin_patches as ap
    st.ing = ap.add_arp23(st.ing, st.df, log=_log(st))


def f_actin(st):
    """origin: yeast scripts/s1_inventory.py:main @ e3b7448. F-actin (cables + patches) is reserved before the
    heterodimer step, which then pairs only monomeric actin; writes f_actin.json"""
    _env(st)
    import actin_patches as ap
    import cytoskeleton as cs
    df, ing2 = st.df, st.ing
    total = float(df.set_index("gene").loc["ACT1", "copies_per_cell"])
    r = (ing2.ing_id == "ACT1") & (ing2.kind == "protein"); free = float(ing2.loc[r, "copies_per_cell"].sum())
    want = {"cables": cs.CABLE_FRACTION * total, "patches": ap.PATCH_FRACTION * total}
    f = min(1.0, free / sum(want.values())); res = {k: v * f for k, v in want.items()}
    ing2.loc[r, "copies_per_cell"] = free - sum(res.values())
    st.write_json(dict(res, total_act1=total), "f_actin.json", indent=1)
    st.ctx.say(f"F-actin reserved: cables {res['cables']:.0f}, patches {res['patches']:.0f} of {total:.0f} ACT1; "
               f"monomer pool {free - sum(res.values()):.0f}")


# ------------------------------------------------------------------ hooks
def nucleosome_count(st):
    """nucleosomes on the chromosome arms (measured dyads, nucleosome_map.arm_count) + the nucleosomal rDNA"""
    _env(st)
    import nucleosome_map
    import rdna
    return nucleosome_map.arm_count() + rdna.nucleosomes_in_rdna()


def npc_count(st):
    _env(st)
    import inventory as inv
    return inv.N_NPC


class Structures:
    """structure builder hook: build the library entry (beads, own RNA, membrane orientation); returns what the
    vendored builders return ((n_beads, n_nt, n_rna) / n_beads, info) or (None, info) when a membrane assembly
    cannot be oriented"""

    def __init__(self, st):
        _env(st)
        import assemblies as A
        import heterodimers as H
        self.A, self.H = A, H

    def complex(self, ing_id, cname, pid, structure, psub, acc_of, keep_rna, tm):
        return self.A.build_complex(ing_id, cname, pid, structure, psub, acc_of, keep_rna, tm)

    def heterodimer(self, lib_id, model_id, acc_a, acc_b, tm):
        return self.H.build(lib_id, model_id, acc_a, acc_b, tm)

    def pdb_homo(self, lib_id, pid, n, tm, only_acc=None):
        return self.A.build_pdb_homo(lib_id, pid, n, tm, only_acc=only_acc)

    def af_homodimer(self, lib_id, model_id, acc, tm):
        return self.A.build_af_dimer(lib_id, model_id, acc, tm)

    def has_entry(self, lib_id):
        return os.path.exists(os.path.join(os.environ["YC_LIB"], f"{lib_id}.npz"))

    def fetch_assembly(self, pid):
        import extend_complexes as xc
        return xc.fetch_assembly(pid)

    def save_cache(self):
        self.A.save_cache()


for _n, _f in (("yeast_barrel_monomers", barrel_monomers), ("yeast_preribosomes", preribosomes), ("yeast_drop_free_rproteins", drop_free_rproteins),
               ("yeast_er_ribosomes", er_ribosomes), ("yeast_mitoribosomes", mitoribosomes),
               ("yeast_supercomplexes", supercomplexes), ("yeast_arp23", arp23), ("yeast_f_actin", f_actin)):
    register("assembly_step", _n)(_f)
f_actin.outputs = ["f_actin.json"]
register("assembly_hook", "yeast_nucleosome_count")(nucleosome_count)
register("assembly_hook", "yeast_npc_count")(npc_count)
register("assembly_hook", "yeast_structures")(Structures)


# ------------------------------------------------------------------ pack table (inventory_builder)
def x5_ingredients(ctx):
    """the assembly ingredient table (assembly/ingredients.csv: one row per packed species, fractional copies) in the
    core pack-table layout (schema.PACK_TABLE), row order kept. The yeast pack reads the ingredient table itself
    (pre-placed context: wc3d.expected_totals); this table is what the canonical tables, the suite and the export read.
    copies stay fractional (the yeast method); struct_src = the PDB entry or afdb_monomer:<UniProt>."""
    import numpy as np
    import pandas as pd
    from wholecell.inventory import schema
    I = pd.read_csv(ctx.need("assembly/ingredients.csv"))
    ntm = pd.to_numeric(I.get("n_tm"), errors="coerce").fillna(0).astype(int) if "n_tm" in I.columns else pd.Series(0, I.index)
    memb = I["membrane"].fillna("").astype(str) if "membrane" in I.columns else pd.Series("", I.index)
    pdb = I["pdb"].fillna("").astype(str) if "pdb" in I.columns else pd.Series("", I.index)
    uni = I["uniprot"].fillna("").astype(str) if "uniprot" in I.columns else pd.Series("", I.index)
    out = pd.DataFrame(dict(
        ing_id=I.ing_id, kind=I.kind, genes=I.genes.fillna(I.ing_id).astype(str),
        stoich=I.get("n_subunit_types", pd.Series("", I.index)).fillna("").astype(str),
        copies=I.copies_per_cell.astype(float), mass_da=I.mass_da.astype(float), comp_weights=I.comp_weights.astype(str),
        transmembrane=(ntm > 0) | (memb != ""), n_tm=ntm,
        struct_src=np.where(pdb != "", "pdb:" + pdb, "afdb_monomer:" + uni), uniprot=uni,
        signal_frac=0.0, mito_om_frac=0.0))
    out["mass_pg"] = out.copies * out.mass_da / schema.AVOGADRO * 1e12
    ctx.say(f"yeast.x5_ingredients: {len(out)} species, {out.copies.sum():,.0f} copies, {out.mass_pg.sum():.4f} pg")
    return out[schema.PACK_TABLE]


x5_ingredients.PREV = ["assembly/ingredients.csv"]
register("inventory_builder", "yeast.x5_ingredients")(x5_ingredients)


# ------------------------------------------------------------------ unified preset (pools: unified; next build 2026-12-03)
# The same yeast biology on the unified state (wholecell/inventory/assembly/unified.py): per-gene free pool, assemblies
# with per-gene stoichiometry, every copy edit a ledger row. The engine modules are used for their structure info only
# (library entries + info JSON, as the legacy steps); copies follow the unified rules.
def _u_info(st, mod, fn, *args):
    """the engine module's library info (built by the engine when missing; read from the engine library otherwise)"""
    _env(st)
    import importlib
    m = importlib.import_module(mod)
    return getattr(m, fn)(*args)


def u_preribosomes(st):
    """pre-ribosome stages as cell-specific curated machines (decision 2026-12-03): subunits = the protein chains of
    each stage structure (engine preribosomes.build: 90S 5WLC, pre-60S 7R7A / 6YLH / 5T62, pre-40S 6FAI), r-proteins
    included; copies = the copies rule over the assembly FACTORS (r-proteins are 10-100x more abundant and would set the
    particle count; as the engine, the count comes from the factors); run before the 80S machine, which then takes the
    r-proteins left (no r-protein equivalents taken off the 80S: per-gene balance)"""
    import re as _re
    _env(st)
    import preribosomes as prb
    rprot = _re.compile(r"^(RP[LS]\d+[AB]?|RPP[012][AB]|RPP0|ASC1)$")    # fixed r-protein pattern (RPP1 = RNase P/MRP)
    info = prb.build(st.df, log=_log(st))
    for lid, label, pid, cw in prb.STAGES:
        sub = {g: float(k) for g, k in info[lid]["sub"].items() if g in st.free}
        r = st.copies_rule([(g, k, [g]) for g, k in sub.items() if not rprot.match(g)], lid)
        if r["excluded"]:
            sub = {g: k for g, k in sub.items() if g not in r["excluded"]}
        n = r["n"]
        if n < 1:
            st.ctx.say(f"  {lid}: < 1 copy ({r['why'] or r['limiting']})"); continue
        st.add(dict(ing_id=lid, kind="machine", label=label, sub=sub, copies=n, struct_src=f"curated:{lid}", pdb=pid,
                    comp_weights=dict(cw), chain_map="", rule="copies_rule", extra_mass_da=330.0 * info[lid]["n_nt"],
                    excluded_genes=list(r["excluded"])),
               raise_ok=dict({g: "median_rule" for g in sub if rprot.match(g)},
                             **{g: r["raise_map"][g] for g in sub if g in r["raise_map"]}))
        st.ctx.say(f"  {lid} ({pid}): {n:,.0f} particles; left out {r['excluded']}; raised: trusted "
                   f"{len(r.get('raised_trusted') or [])}, untrusted {len(r['untrusted'])}")


def u_er_ribosomes(st):
    """80S docked on Ssh1 / Sec61 translocons (engine er_ribosomes: library entries ribosome_80S_Ssh1 / _Sec61): n =
    BOUND_FRACTION x free alpha subunit, all types together <= MAX_ER_FRACTION x 80S; beta subunit optional (its
    stoichiometry = the share that has one); the 80S copies move into the docked assemblies (ledger release/consume);
    80S comp_weights: ER / outer nuclear membrane share up to the measured density, as the engine"""
    _env(st)
    import er_ribosomes as er
    import inventory as inv
    from wc3d import ER_ON_NE
    info = er.build(dict(zip(st.df.gene, st.df.uniprot)), log=_log(st))
    R = er.RIBO
    if R not in st.asm:
        st.ctx.say("ER ribosomes: no ribosome_80S"); return
    n_ribo = st.asm[R]["copies"]
    left = er.MAX_ER_FRACTION * n_ribo
    want = {lid: er.BOUND_FRACTION * st.free.get(er.TYPES[lid][0], 0.0) for lid in er.TYPES if lid in info}
    f = min(1.0, left / max(sum(want.values()), 1e-9))
    shared_g = "SSS1"                                  # gamma subunit of both translocon types: never beyond its free pool
    f = min(f, st.free.get(shared_g, 0.0) / max(sum(want.values()), 1e-9))
    n_docked = 0.0
    for lid in ("ribosome_80S_Ssh1", "ribosome_80S_Sec61"):
        if lid not in info:
            continue
        a, b, c = er.TYPES[lid]
        n = want[lid] * f
        if n < 1:
            continue
        nb = min(n, st.free.get(c, 0.0))
        sub = dict(st.asm[R]["sub"])
        for g, k in ((a, 1.0), (b, 1.0), (c, nb / n)):
            sub[g] = sub.get(g, 0.0) + k
        st.transfer([R], [n], dict(ing_id=lid, kind="machine", label=f"80S ribosome on the {a} translocon (ER)", sub=sub,
                                   copies=n, struct_src=f"curated:{lid}", pdb="2WW9", comp_weights={"ER": 1.0},
                                   membrane="TM", chain_map="", rule="er_ribosomes", n_tm=int(info[lid]["n_tm"] > 0) * 11),
                    extra_raise_ok={g for g in (a, b) if not st.trusted.get(g)})
        n_docked += n
        st.ctx.say(f"  {lid}: {n:,.0f} copies ({c} on {nb / n:.0%})")
    area = inv.geometry()["areas_um2"]
    left_ = st.asm[R]["copies"]
    near = {"ER": max(0.0, er.ER_RIBO_DENSITY * area["ER"] / 2 - (1 - ER_ON_NE) * n_docked),
            "nuclear_envelope": max(0.0, er.ER_RIBO_DENSITY * area["nuclear_envelope"] / 2 - ER_ON_NE * n_docked)}
    cw = {"cytosol": 1.0 - sum(near.values()) / left_, **{k: v / left_ for k, v in near.items()}}
    st.asm[R]["comp_weights"] = {k: round(v, 4) for k, v in cw.items()}
    st.ctx.say(f"ER-bound ribosomes: {n_docked:,.0f} ({n_docked / n_ribo:.1%} of {n_ribo:,.0f})")


def _by_cpx(st, cpx):
    for a in st.asm.values():
        if a.get("cpx") == cpx:
            return a["ing_id"]
    return None


def u_mitoribosomes(st):
    """MEMBRANE_FRACTION x min(LSU, SSU) monosomes on the inner membrane (engine mitoribosomes, 9HM0), from the Complex
    Portal subunit assemblies CPX-1602 / CPX-1603"""
    _env(st)
    import mitoribosomes as mr
    mr.build(dict(zip(st.df.gene, st.df.uniprot)), log=_log(st))
    L, S = _by_cpx(st, "CPX-1602"), _by_cpx(st, "CPX-1603")
    if not L or not S:
        st.ctx.say(f"  mitoribosomes: subunit assemblies not built (LSU {L}, SSU {S}); skipped"); return
    n = mr.MEMBRANE_FRACTION * min(st.asm[L]["copies"], st.asm[S]["copies"])
    sub = dict(st.asm[L]["sub"])
    for g, k in st.asm[S]["sub"].items():
        sub[g] = sub.get(g, 0.0) + k
    st.transfer([L, S], [n, n], dict(ing_id=mr.LIB_ID, kind="machine", label="74S mitoribosome on the inner membrane",
                                     sub=sub, copies=n, struct_src=f"curated:{mr.LIB_ID}", pdb=mr.PDB,
                                     comp_weights={"mito_IM": 1.0}, membrane="TM", chain_map="", rule="mitoribosomes", n_tm=1))
    st.ctx.say(f"mitoribosomes: {n:,.0f} membrane-bound 74S")


def u_supercomplexes(st):
    """III2IV2 (6HU9) = min(III2, IV / 2) of the Complex Portal complexes III (CPX-567) and IV (CPX-1721); orientation by
    the structure hook (a failure leaves them apart)"""
    _env(st)
    import supercomplexes as sc
    III, IV = _by_cpx(st, "CPX-567"), _by_cpx(st, "CPX-1721")
    if not III or not IV:
        st.ctx.say(f"supercomplexes: complex III or IV not built ({III}, {IV})"); return
    genes = sorted(set(st.asm[III]["sub"]) | set(st.asm[IV]["sub"]))
    b = st.o["complex_portal"]["structure"].get("builder")
    if b == "yeast_structures" or not b:                # legacy engine builder (kept for comparison)
        import gemmi
        import assemblies as asm
        import extend_complexes as xc
        s = gemmi.read_structure(xc.fetch_assembly(sc.PDB)); s.setup_entities()
        res, info = asm.build_complex(sc.SC_ID, "III2IV2 supercomplex", sc.PDB, s, genes, dict(zip(st.df.gene, st.df.uniprot)), False, tm=True)
    else:                                               # unified structure builder decides orientability (next build)
        try:
            res, info = st.hook(b).complex(sc.SC_ID, "III2IV2 supercomplex", sc.PDB, None, {g: 1 for g in genes},
                                           dict(zip(st.df.gene, st.df.uniprot)), False, True)
        except Exception as ex:                         # noqa: BLE001
            res, info = None, {"fail": str(ex)[:200]}
    if res is None:
        st.ctx.say(f"supercomplexes: orientation failed {info}"); return
    n = min(st.asm[III]["copies"], st.asm[IV]["copies"] / 2)
    sub = dict(st.asm[III]["sub"])
    for g, k in st.asm[IV]["sub"].items():
        sub[g] = sub.get(g, 0.0) + 2 * k
    st.transfer([III, IV], [n, 2 * n], dict(ing_id=sc.SC_ID, kind="complex", label="Respiratory supercomplex III2IV2",
                                            sub=sub, copies=n, struct_src=f"pdb:{sc.PDB}", pdb=sc.PDB,
                                            comp_weights={"mito_IM": 1.0}, membrane="TM", chain_map="", rule="supercomplexes"))
    st.ctx.say(f"supercomplexes: {n:,.0f} III2IV2")


def u_arp23(st):
    """Arp2/3 (8UXW template, engine actin_patches) as a curated machine: trusted-minimum rule on the free pool; skipped
    when a subunit is already in an assembly (e.g. a Complex Portal Arp2/3 complex)"""
    _env(st)
    import actin_patches as ap                          # gene list / template only (shapes: the structure stage)
    genes = [g for g in ap.ARP23_GENES if g in st.free]
    used = st.used_genes() & set(genes)
    if used:
        st.ctx.say(f"Arp2/3: subunits {sorted(used)} already assembled; not added"); return
    r = st.copies_rule([(g, 1.0, [g]) for g in genes], ap.ARP23)
    sub = {g: 1.0 for g in genes if g not in r["excluded"]}
    if r["n"] < 1:
        return
    excl = list(r["excluded"])
    st.add(dict(ing_id=ap.ARP23, kind="machine", label="Arp2/3 complex", sub=sub, copies=r["n"], struct_src=f"curated:{ap.ARP23}",
                pdb="8UXW", comp_weights={"cytosol": 1.0}, chain_map=json.dumps({v: k for k, v in ap.ARP23_GENES.items() if k in sub}),
                rule="copies_rule", excluded_genes=excl), raise_ok={g: r["raise_map"][g] for g in sub if g in r["raise_map"]})
    st.ctx.say(f"Arp2/3 complex: {r['n']:,.0f} copies (left out {r['excluded']})")


def u_f_actin(st):
    """F-actin (cables + patches) reserved from the free ACT1 pool for the pre-placed builders (ledger 'reserve');
    writes f_actin.json as the legacy step"""
    _env(st)
    import actin_patches as ap
    import cytoskeleton as cs
    total = st.inv0["ACT1"]
    free = st.free["ACT1"]
    want = {"cables": cs.CABLE_FRACTION * total, "patches": ap.PATCH_FRACTION * total}
    f = min(1.0, free / sum(want.values()))
    res = {k: v * f for k, v in want.items()}
    for k, v in res.items():
        st.reserve("ACT1", v, f"f_actin_{k}", f"F-actin {k}: {v:,.0f} subunits placed by the pre-placed builders", "F_actin")
    st.write_json(dict(res, total_act1=total), "f_actin.json", indent=1)
    st.ctx.say(f"F-actin reserved: cables {res['cables']:,.0f}, patches {res['patches']:,.0f} of {total:,.0f} ACT1")


for _n, _f in (("yeast_u_preribosomes", u_preribosomes), ("yeast_u_er_ribosomes", u_er_ribosomes),
               ("yeast_u_mitoribosomes", u_mitoribosomes), ("yeast_u_supercomplexes", u_supercomplexes),
               ("yeast_u_arp23", u_arp23), ("yeast_u_f_actin", u_f_actin)):
    register("assembly_step", _n)(_f)
u_f_actin.outputs = ["f_actin.json"]
def x5_ingredients_labelled(ctx):
    """yeast.x5_ingredients with correct structure-source labels (next build, plan B4; v9 keeps yeast.x5_ingredients):
    AFDB heterodimers ('<a>_<b>_het', assembly/heterodimers.csv accepted rows) -> kind afdb_heterodimer, struct_src
    afdb_complex:<model>, stoich 1;1; homo-oligomers ('<gene>__homo', assembly/oligomers.csv) -> kind afdb_homodimer
    (struct_src afdb_complex:<model>, stoich 2) or oligomer (pdb:<id>, stoich n) by the decision recorded there;
    the inventory's 'afdb_monomer:' label is kept for monomers only. Copies, masses and row order unchanged."""
    import re
    import pandas as pd
    out = x5_ingredients(ctx)
    H = pd.read_csv(ctx.need("assembly/heterodimers.csv"))
    H = H[H.decision == "accepted"]
    het = {re.sub(r"\W+", "_", f"{a}-{b}").replace("-", "_") + "_het": m for a, b, m in zip(H.a, H.b, H.model)}
    Ol = pd.read_csv(ctx.need("assembly/oligomers.csv"), keep_default_na=False)
    import json as _json
    omap = _json.load(open(ctx.need("assembly/oligo_map.json")))   # gene -> [library id, chains]
    homo = {}
    for r in Ol.itertuples():
        m = re.match(r"AF dimer (AF-\d+)", str(r.decision)); p = re.match(r"PDB (\w+)(?: \((\d+)-mer\))?", str(r.decision))
        if m:
            homo[f"{r.ing_id}__homo"] = ("afdb_homodimer", f"afdb_complex:{m.group(1)}", "2")
        elif p:
            n = p.group(2) or (str(int(omap[r.ing_id][1])) if r.ing_id in omap else "")
            homo[f"{r.ing_id}__homo"] = ("oligomer", f"pdb:{p.group(1)}", n)
    k_het = out.ing_id.isin(het)
    out.loc[k_het, "struct_src"] = "afdb_complex:" + out.loc[k_het, "ing_id"].map(het)
    out.loc[k_het, "kind"] = "afdb_heterodimer"
    out.loc[k_het, "stoich"] = "1;1"
    for i, (kind, src, n) in homo.items():
        sel = out.ing_id == i
        if sel.any():
            out.loc[sel, "kind"] = kind; out.loc[sel, "struct_src"] = src
            if n:
                out.loc[sel, "stoich"] = n
    ctx.say(f"yeast.x5_ingredients_labelled: {int(k_het.sum())} heterodimers -> afdb_complex, "
            f"{int(out.ing_id.isin(homo).sum())} homo-oligomers relabelled")
    return out


x5_ingredients_labelled.PREV = ["assembly/ingredients.csv", "assembly/heterodimers.csv", "assembly/oligomers.csv",
                                "assembly/oligo_map.json"]
register("inventory_builder", "yeast.x5_ingredients_labelled")(x5_ingredients_labelled)
