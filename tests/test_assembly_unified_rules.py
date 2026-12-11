"""Unified assembly preset unified_v1, rules of the 2026-12-03 simplification (one small synthetic case per rule):

  1  no free-pool cap step                       5  compartment check on machines too
  2a every subunit expressed                     6  labels from the source (PDB title, Complex Portal name + lacking)
  2b median of >= 2 measured subunits, 4x rule   7  chains that are not built are named (assembly row + ledger)
  2c measured = rule-prefix definition only      8  library contract: struct_src / struct_id / chain_map (accessions) /
  3  stoichiometry = PDB chains / GCD;              keep_nucleic (JSON)
     homo-oligomers: own chains, mixed rejected  10 mass-balance gate
  4  listed machines through the PDB builder (paralog families pooled, left-out chains removed)

    PYTHONHASHSEED=0 python tests/test_assembly_unified_rules.py
"""
import json
import os
import sys
import tempfile
import types

os.environ.setdefault("PYTHONHASHSEED", "0")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wholecell.inventory import assembly as AS  # noqa: E402
from wholecell.inventory.assembly import unified as U  # noqa: E402

METHODS = ("_row", "raise_", "drop", "reserve", "add", "copies_rule", "mass_weighted", "in_assemblies", "release",
           "used_genes", "comp_class", "compartments_ok", "not_expressed")


def _state(genes, o=None):
    """genes: {gene: (free, measured, expressed, mass_da, acc, comp)}"""
    o = o or AS.options({"preset": "unified_v1"})
    st = types.SimpleNamespace(o=o, step="t", rule_rows=[], ledger=[], asm={}, data={}, ntm={}, signal={}, inputs={}, params={},
                               ctx=types.SimpleNamespace(say=lambda *a: None))
    st.free = {g: float(v[0]) for g, v in genes.items()}
    st.trusted = {g: bool(v[1]) for g, v in genes.items()}
    st.expressed = {g: bool(v[2]) for g, v in genes.items()}
    st.mass = {g: float(v[3]) for g, v in genes.items()}
    st.acc = {g: v[4] for g, v in genes.items()}
    st.gene_of = {a: g for g, a in st.acc.items()}
    st.w = {g: {v[5] if len(v) > 5 else "cytosol": 1.0} for g, v in genes.items()}
    st.inv0 = dict(st.free)
    st.trust_reason = {g: "" for g in genes}
    for m in METHODS:
        setattr(st, m, types.MethodType(getattr(U.UnifiedState, m), st))
    return st


def _chain(name, acc, n_res=100, xyz=(0, 0, 0), kind="protein", desc="", poly_len=None):
    return dict(chain=name, kind=kind, acc=acc, n_res=n_res, poly_len=poly_len if poly_len is not None else n_res, desc=desc,
                xyz=np.asarray(xyz, float))


def _entry(st, pid, chains, title="TEST ENTRY"):
    st.__dict__.setdefault("_ptab", {})[pid] = dict(pid=pid, title=title, n_res=sum(c["poly_len"] for c in chains),
                                                    chains=chains)


def test_1_no_free_pool_cap():
    o = AS.options({"preset": "unified_v1"})
    assert "free_pool_cap" not in o["steps"] and "free_pool_cap" not in U.STEPS
    try:
        AS.options({"preset": "unified_v1", "overrides": {"steps": ["machines", "free_pool_cap"]}})
        raise AssertionError("free_pool_cap must be an unknown step")
    except AS.AssemblyConfigError:
        pass


def test_2a_every_subunit_expressed():
    # GPR88-like case (review B1): a zero / off subunit is never raised; the complex is not built
    st = _state({"A": (1000, True, True, 5e4, "P1"), "B": (900, True, True, 5e4, "P2"), "Z": (0, False, False, 5e4, "P3")})
    r = st.copies_rule([(g, 1.0, [g]) for g in "ABZ"], "x")
    assert r["n"] == 0 and "not expressed" in r["why"], r
    assert st.not_expressed(["A", "Z"]) == ["Z"]


def test_2b_median_of_measured():
    st = _state({"A": (1000, True, True, 5e4, "P1"), "B": (900, True, True, 5e4, "P2"), "C": (100, True, True, 5e3, "P3"),
                 "D": (5, False, True, 1e4, "P4"), "CD247": (10, True, True, 1e4, "P5")})
    units = [(g, 1.0, [g]) for g in "ABCD"]
    r = st.copies_rule(units, "x")                     # median(A 1000, B 900, C 100) = 900; C 9x below: left out
    assert r["n"] == 900.0 and r["excluded"] == ["C"] and r["untrusted"] == ["D"]
    assert r["raise_map"] == {"A": "median_rule", "B": "median_rule", "D": "untrusted_subunit"}
    r = st.copies_rule([("A", 1.0, ["A"]), ("D", 1.0, ["D"])], "y")        # one measured type: heteromer not built
    assert r["n"] == 0 and "measured" in r["why"]
    r = st.copies_rule([("A", 1.0, ["A"])], "homo")                          # homomeric machine: one measured type is fine
    assert r["n"] == 1000.0
    r = st.copies_rule([(g, 1.0, [g]) for g in ("A", "B", "CD247")], "tcr")  # required subunit: raised, never left out
    assert r["excluded"] == [] and r["raise_map"]["CD247"] == "required_subunit"
    r = st.copies_rule([(g, 1.0, [g]) for g in "ABC"], "rated", rated={"A", "B"})   # C not rated: raised, not left out
    assert r["n"] == 900.0 and r["excluded"] == [] and r["raise_map"]["C"] == "median_rule"


def test_2d_two_measured_types_limiting_partner():
    # rev. v6 (Pedro 2026-12-03): with 2 measured types copies = the smaller one, nothing left out (LAT1-4F2: SLC7A5 101k
    # vs SLC3A2 866k builds at SLC7A5 copies); the 4x rule needs >= 3 measured types
    st = _state({"SLC3A2": (866e3, True, True, 7e4, "P1"), "SLC7A5": (101e3, True, True, 5e4, "P2"),
                 "U": (10, False, True, 1e4, "P3")})
    r = st.copies_rule([(g, 1.0, [g]) for g in ("SLC3A2", "SLC7A5")], "lat1")
    assert r["n"] == 101e3 and r["excluded"] == [] and r["raise_map"] == {"SLC3A2": "median_rule", "SLC7A5": "median_rule"}
    r = st.copies_rule([(g, 1.0, [g]) for g in ("SLC3A2", "SLC7A5", "U")], "lat1+u")    # an unmeasured third: raised
    assert r["n"] == 101e3 and r["excluded"] == [] and r["raise_map"]["U"] == "untrusted_subunit"
    st2 = _state({"A": (1000, True, True, 5e4, "PA")})
    assert st2.copies_rule([("A", 2.0, ["A"])], "homo")["n"] == 500.0                     # single type: unchanged


def test_2f_remaining_pool_no_skip_rule():
    # rev. v7 (Pedro 2026-12-03): no skip rule; a later complex is built from the copies still free. CapZ-like case:
    # a small complex (dynactin) takes some CAPZB, the abundant capping protein is built from what is left
    st = _state({"CAPZA1": (1.5e6, True, True, 3e4, "P1"), "CAPZB": (1.4e6, True, True, 3e4, "P2"),
                 "DCTN1": (7e4, True, True, 1.4e5, "P3"), "DCTN2": (8e4, True, True, 4.4e4, "P4")})
    r = st.copies_rule([(g, 1.0, [g]) for g in ("DCTN1", "DCTN2", "CAPZB")], "dynactin")     # 3 measured: median 8e4
    st.add(dict(ing_id="DYN", kind="complex", sub={"DCTN1": 1.0, "DCTN2": 1.0, "CAPZB": 1.0}, copies=r["n"],
                struct_src="pdb", comp_weights={"cytosol": 1.0}), raise_ok=r["raise_map"])
    r2 = st.copies_rule([(g, 1.0, [g]) for g in ("CAPZA1", "CAPZB")], "capz")                 # pair: the smaller leftover
    assert abs(r2["n"] - (1.4e6 - 8e4)) < 1e-6 and r2["excluded"] == []
    # rev. v8 (Pedro 2026-12-04): leftovers make an assembly smaller, never incomplete. The 4x test reads the inventory
    # copies: a used-up measured subunit is not "left out" (SCF-FBH1 without CUL1 in v7); the assembly is not built
    st.free["CAPZB"] = 0.0
    assert st.copies_rule([(g, 1.0, [g]) for g in ("CAPZA1", "CAPZB")], "capz2")["n"] == 0.0
    st.free.update(DCTN1=7e4, DCTN2=8e4)
    r3 = st.copies_rule([(g, 1.0, [g]) for g in ("DCTN1", "DCTN2", "CAPZB")], "dyn2")
    assert r3["excluded"] == [] and r3["n"] == 0.0 and r3["limited_by"] == "CAPZB" and "used up" in r3["why"]
    # partly used: the copies drop to what is left (plus the measurement's own raise allowance), no raise beyond it
    st.free["CAPZB"] = 3e4
    r4 = st.copies_rule([(g, 1.0, [g]) for g in ("DCTN1", "DCTN2", "CAPZB")], "dyn3")
    assert r4["n"] == 3e4 and r4["excluded"] == []
    # a measurement outlier (inventory 4x below the median) is still left out, also on a used pool
    s2 = _state({"A": (1e5, True, True, 5e4, "PA"), "B": (1e5, True, True, 5e4, "PB"), "C": (1e5, True, True, 5e4, "PC"),
                 "O": (1e3, True, True, 5e4, "PO")})
    s2.free["A"] = 6e4
    r5 = s2.copies_rule([(g, 1.0, [g]) for g in "ABCO"], "o")
    assert r5["excluded"] == ["O"] and r5["n"] == 6e4 and r5["limited_by"] == "A"
    # an untouched pool behaves as before (median, measured units below it raised)
    s3 = _state({"A": (1000, True, True, 5e4, "PA"), "B": (900, True, True, 5e4, "PB"), "C": (800, True, True, 5e4, "PC")})
    r6 = s3.copies_rule([(g, 1.0, [g]) for g in "ABC"], "fresh")
    assert r6["n"] == 900.0 and r6["limited_by"] is None and r6["raise_map"]["C"] == "median_rule"
    import inspect
    assert "overlaps an earlier assembly" not in inspect.getsource(U.complex_portal)


def test_2c_measured_by_rule_prefix():
    o = AS.options({"preset": "unified_v1"})
    assert "under_detected" not in AS.NEEDS_UNIFIED[2] and "measured_sources" not in o["trust"]
    with tempfile.TemporaryDirectory() as d:
        ct = os.path.join(d, "copies.tsv")
        pd.DataFrame(dict(gene=["M", "I", "Z", "X", "MT"], source=["geiger", "imputed_rna", "zero_off", "x", "geiger"],
                          rule_ids=["source.a", "impute.rna_loglog", "impute.rna_off", "absent.jurkat_zero_genes",
                                    "source.a"])).to_csv(ct, sep="\t", index=False)
        st = types.SimpleNamespace(o=o, inv0={"M": 10.0, "I": 5.0, "Z": 0.0, "X": 3.0, "MT": 7.0},
                                   frozen=lambda k: ct, inputs={}, acc={})
        st.free = dict(st.inv0)
        tr, why, ex = U.trust_flags(st)
    assert tr == {"M": True, "I": False, "Z": False, "X": False, "MT": True}      # no encoded_in input: like any other
    assert ex == {"M": True, "I": True, "Z": False, "X": False, "MT": True}


def test_2e_mitochondrially_encoded_unmeasured():
    # rev. v6: genome of origin from UniProt 'Encoded in' (inputs.encoded_in), no hand list: unmeasured and expressed,
    # also at 0 copies (yeast ATP8, not in PaxDb), so raised to the complex count and never left out
    o = AS.options({"preset": "unified_v1"})
    assert o["trust"]["unmeasured_encoded_in"] == ["Mitochondrion"]
    with tempfile.TemporaryDirectory() as d:
        ct, en = os.path.join(d, "copies.tsv"), os.path.join(d, "enc.tsv")
        pd.DataFrame(dict(gene=["N", "COX1", "ATP8"], source=["paxdb", "paxdb", "not_in_paxdb"],
                          rule_ids=["source.a", "source.a", "missing.zero"])).to_csv(ct, sep="\t", index=False)
        pd.DataFrame({"Entry": ["P00401", "P00856", "Q0"], "Encoded in": ["Mitochondrion", "Mitochondrion", ""]}).to_csv(
            en, sep="\t", index=False)
        st = types.SimpleNamespace(o=o, inv0={"N": 1e4, "COX1": 600.0, "ATP8": 0.0}, inputs={"encoded_in": "x"},
                                   acc={"N": "Q0", "COX1": "P00401", "ATP8": "P00856"},
                                   frozen=lambda k: en if k == "encoded_in" else ct)
        st.free = dict(st.inv0)
        tr, why, ex = U.trust_flags(st)
    assert tr == {"N": True, "COX1": False, "ATP8": False} and ex == {"N": True, "COX1": True, "ATP8": True}
    s2 = _state({"A": (1e4, True, True, 5e4, "PA"), "B": (9e3, True, True, 5e4, "PB"), "C": (8e3, True, True, 5e4, "PC"),
                 "COX1": (600, False, True, 5e4, "P00401"), "ATP8": (0, False, True, 8e3, "P00856")})
    r = s2.copies_rule([(g, 1.0, [g]) for g in ("A", "B", "C", "COX1", "ATP8")], "cplx")
    assert r["n"] == 9e3 and r["excluded"] == [] and r["raise_map"]["ATP8"] == "untrusted_subunit"


def test_3_stoichiometry_gcd_and_homo_chains():
    st = _state({"A": (1000, True, True, 5e4, "PA"), "B": (1000, True, True, 5e4, "PB")})
    # an EJC-like crystal: 3 copies of A:B, copy k at x = 100 k; the GCD (3) gives 1:1 and the chains of one copy
    ch = [_chain(f"A{k}", "PA", xyz=(100 * k, 0, 0)) for k in range(3)] + \
         [_chain(f"B{k}", "PB", xyz=(100 * k + 3, 0, 0)) for k in range(3)] + \
         [_chain("R0", "", kind="rna", n_res=20, xyz=(1, 0, 0), desc="U6 snRNA"),
          _chain("R1", "", kind="rna", n_res=20, xyz=(101, 0, 0), desc="U6 snRNA"),
          _chain("T0", "", kind="rna", n_res=70, xyz=(2, 0, 0), desc="tRNA-Phe"),
          _chain("D0", "", kind="dna", n_res=40, xyz=(2, 0, 0), desc="DNA")]
    _entry(st, "1abc", ch)
    sp = U.pdb_species(st, "1abc", {"A": 1, "B": 1}, divide=True)
    assert sp["divisor"] == 3 and sp["stoich"] == {"A": 1.0, "B": 1.0}
    assert sp["chain_map"] == {"A0": "PA", "B0": "PB"} and sp["keep_nucleic"] == ["R0"] and sp["n_nt"] == 20
    sp = U.pdb_species(st, "1abc", {"A": 1, "B": 1}, divide=False)                # a listed machine: the whole assembly
    assert sp["stoich"] == {"A": 3.0, "B": 3.0} and sorted(sp["keep_nucleic"]) == ["R0", "R1"]
    # homo-oligomers: own chains only; an entry with another protein (antibody) is no evidence
    _entry(st, "2hom", [_chain("A", "PA"), _chain("B", "PA"), _chain("C", "PA", n_res=10)])
    _entry(st, "3fab", [_chain("A", "PA"), _chain("H", "", poly_len=220), _chain("L", "", poly_len=210)])
    assert U.homo_entry(st, "2hom", "PA", 30) == (["A", "B"], False)
    own, mixed = U.homo_entry(st, "3fab", "PA", 30)
    assert own == ["A"] and mixed is True


def test_3c_machine_keep_nucleic_dna():
    # 2026-12-04: DNA is kept only when the machine list names its chains (keep_nucleic column; nucleosome I,J); a listed
    # chain that is not a nucleic-acid chain of the file is an error
    st = _state({"H3": (1000, True, True, 1.5e4, "P3"), "H4": (1000, True, True, 1.1e4, "P4")})
    ch = [_chain(c, a) for c, a in (("A", "P3"), ("B", "P4"), ("E", "P3"), ("F", "P4"))] + \
         [_chain("I", "", kind="dna", n_res=147, desc="DNA (147-MER)"), _chain("J", "", kind="dna", n_res=147, desc="DNA (147-MER)")]
    _entry(st, "8nuc", ch)
    sp = U.pdb_species(st, "8nuc", None, divide=False)
    assert sp["keep_nucleic"] == [] and sp["n_nt"] == 0                   # no list: DNA never kept
    sp = U.pdb_species(st, "8nuc", None, divide=False, keep=["I", "J"])
    assert sp["keep_nucleic"] == ["I", "J"] and sp["n_nt"] == 294
    try:
        U.pdb_species(st, "8nuc", None, divide=False, keep=["A"])
        raise AssertionError("a protein chain in keep_nucleic must fail")
    except ValueError:
        pass
    a, out = U.pdb_machine(st, "NUC", "8nuc", 500.0, geometry=True, keep_nucleic=["I", "J"])
    assert a is not None and a["keep_nucleic"] == ["I", "J"], out
    assert a["mass_da"] == 2 * 1.5e4 + 2 * 1.1e4 + 294 * U.NT_MASS_DA


def test_3b_tm_residue_coverage_selects_entry():
    # rev. v8 (Pedro 2026-12-04): an entry with TM proteins is used only if >= 50% of their TRANSMEM residues are resolved;
    # otherwise the next candidate, as the mass-coverage rule (here the best-resolution entry resolves only the soluble part)
    st = _state({"T": (1000, True, True, 5e4, "PT"), "S": (1000, True, True, 5e4, "PS")})
    st.params, st.inputs = {}, {}
    st._tmseg = {"PT": [(101, 120), (201, 220)]}                        # 40 TM residues
    sol = np.arange(1, 100)                                             # soluble part only
    _entry(st, "1sol", [dict(_chain("A", "PT", n_res=99), resnum=sol), dict(_chain("B", "PS", n_res=400), resnum=np.arange(1, 401))])
    _entry(st, "2mem", [dict(_chain("A", "PT", n_res=300), resnum=np.arange(1, 301)),
                        dict(_chain("B", "PS", n_res=400), resnum=np.arange(1, 401))])
    st._rcsb = types.SimpleNamespace(entries_with=lambda a: ["1sol", "2mem"],
                                     entry_info=lambda ids: {i: dict(uniprot=["PT", "PS"], res={"1sol": 1.5, "2mem": 3.0}[i]) for i in ids})
    st._seg, st._cmap, st._spans = {}, {}, {}
    so = dict(st.o["complex_portal"]["structure"], min_residue_coverage=0.0)
    assert U.pdb_species(st, "1sol", {"T": 1, "S": 1})["tm_cov"] == 0.0
    b = U.best_assembly(st, {"T": 1, "S": 1}, so, lambda *a: None, diag={})
    assert b["pid"] == "2mem" and b["tm_cov"] == 1.0
    st._tmseg = {}                                                      # no TM proteins: the rule does not apply
    assert U.best_assembly(st, {"T": 1, "S": 1}, so, lambda *a: None)["pid"] == "1sol"


def test_3d_homo_oligomer_orientation_fallback():
    # 2026-12-04 (no TM grafting): a membrane homo-oligomer whose entry cannot be oriented falls to the next candidate
    # (other entries of the state, then other observed states: the gap-junction 12-mer -> the connexon 6-mer), else monomer
    st = _state({"GJB2": (6000, True, True, 2.6e4, "P29033"), "PIEZO1": (300, True, True, 2.9e5, "Q92508")})
    st.ntm = {"GJB2": 4, "PIEZO1": 38}
    st.in_assemblies = lambda: {}
    st.view, st.homo_state, st.oligo_map, out = None, {}, {}, {}
    st.write_csv = lambda T, name: out.__setitem__(name, T)
    st.write_tsv = lambda T, name: None
    st.homo_evidence = []
    states = {"GJB2": (12, "5er7", "6/8", ["A", "B"], [(12, "5era", "6/8", ["A"]), (6, "3iz1", "2/8", ["A", "B", "C"])]),
              "PIEZO1": (3, "8yez", "2/2", ["A", "B", "C"], [(3, "8zu8", "2/2", ["A", "B", "C"])])}
    calls = []

    class Hook:
        def pdb_homo(self, lib_id, pid, n, tm, only_acc=None):
            calls.append(pid)
            return (500, {}) if pid == "3iz1" else (None, {"fail": "no convincing membrane slab"})
    keep = (U._pdb_consensus_states, U.af_table, U.interface_agreement)
    U._pdb_consensus_states = lambda st_, genes: {g: states[g] for g in genes if g in states}
    U.af_table = lambda st_, key, kind: pd.DataFrame(columns=["acc_a", "acc_b", "model", "iptm", "ipsae"])
    U.interface_agreement = lambda st_: {}
    st.hook = lambda name: Hook()
    st.o = json.loads(json.dumps(st.o))
    st.o["homo_oligomers"].update(builder="core_structures")
    st.o["homo_oligomers"]["share"] = dict(st.o["homo_oligomers"]["share"], source="constant", value=0.5)
    st.add = lambda a, **kw: st.asm.__setitem__(a["ing_id"], a) or a
    try:
        U.homo_oligomers(st)
    finally:
        U._pdb_consensus_states, U.af_table, U.interface_agreement = keep
    T = out["oligomers.csv"].set_index("gene")
    assert calls == ["5er7", "5era", "3iz1", "8yez", "8zu8"]
    assert T.decision["GJB2"] == "PDB 6-mer" and T.struct_id["GJB2"] == "3iz1/1" and "not orientable: 5er7;5era" in T.state_evidence["GJB2"]
    assert st.asm["GJB2__homo6"]["chain_map"] == {"A": "P29033", "B": "P29033", "C": "P29033"}
    assert T.decision["PIEZO1"].startswith("membrane orientation failed") and "tried 8yez;8zu8" in T.decision["PIEZO1"]


def test_4_machine_from_pdb_list():
    st = _state({"RPL1A": (600, True, True, 2e4, "Q1"), "RPL1B": (400, True, True, 2e4, "Q2"),
                 "RPL2": (1000, True, True, 3e4, "Q3"), "RPL3": (100, True, True, 3e4, "Q4"),
                 "RPL4": (1100, True, True, 3e4, "Q5")})
    st.data = {"paralog_families": os.path.join(tempfile.mkdtemp(), "fam.tsv")}
    open(st.data["paralog_families"], "w").write("family\tregex\tfamily_sub\treason\n\t^RPL\\d+[AB]$\t[AB]$\ttest\n")
    _entry(st, "9rib", [_chain("L1", "Q1"), _chain("L2", "Q3"), _chain("L3", "Q4"), _chain("L4", "Q5"),
                        _chain("X", "Q9", n_res=50), _chain("rRNA", "", kind="rna", n_res=3000, desc="25S rRNA")],
           title="THE RIBOSOME")
    a, out = U.pdb_machine(st, "RIBO", "9rib", "copies_rule")
    assert a is not None, out
    assert a["copies"] == 1000.0 and a["label"] == "THE RIBOSOME"            # median(RPL1 1000, RPL2, RPL3, RPL4) = 1000
    assert abs(a["sub"]["RPL1A"] - 0.6) < 1e-12 and abs(a["sub"]["RPL1B"] - 0.4) < 1e-12   # family split by free pool
    assert "RPL3" not in a["sub"] and "L3" not in a["chain_map"]             # left out (10x below): its chain is not built
    assert a["chain_map"] == {"L1": "Q1", "L2": "Q3", "L4": "Q5"} and a["keep_nucleic"] == ["rRNA"]
    assert a["struct_src"] == "pdb" and a["struct_id"] == "9rib/1"
    assert a["mass_da"] == 2e4 + 3e4 + 3e4 + 3000 * U.NT_MASS_DA


def test_4b_listed_machine_used_up_subunit():
    # rev. v8c (Pedro 2026-12-04): a listed machine is always built. Its copy rule runs on the remaining pool; a measured
    # subunit used up by earlier assemblies (Pol II took all POLR2E) counts as unmeasured: no vote, raised; a partly used
    # one votes with what is left; the 4x test compares inventory copies with this median
    st = _state({"A": (2e4, True, True, 5e4, "PA"), "B": (1.7e4, True, True, 5e4, "PB"), "C": (1.5e4, True, True, 5e4, "PC"),
                 "E": (5.5e4, True, True, 2.5e4, "PE"), "H": (1.3e5, True, True, 2e4, "PH"), "O": (2e3, True, True, 5e4, "PO")})
    st.free.update(E=0.0, H=8e4)                        # E used up, H partly used by an earlier machine
    _entry(st, "7pol", [_chain(x, "P" + x) for x in "ABCEHO"], title="POL I")
    a, out = U.pdb_machine(st, "POL1", "7pol", "copies_rule")
    assert a is not None and a["copies"] == 17000.0, out      # median(A 20k, B 17k, C 15k, H 80k left, O 2k) = 17k; E no vote
    assert "O" not in a["sub"] and "E" in a["sub"]                 # O: inventory 2k > 4x below 17k -> left out
    rz = {x["gene"]: x["rule_id"] for x in st.ledger if x["kind"] == "raise"}
    assert rz == {"E": "untrusted_subunit:used_by_earlier", "C": "median_rule"}, rz
    assert st.free["E"] == 0.0 and abs(st.free["H"] - 6.3e4) < 1e-6
    # Complex Portal-style assemblies keep the strict leftover rule
    s2 = _state({"A": (2e4, True, True, 5e4, "PA"), "B": (1.7e4, True, True, 5e4, "PB"), "C": (1.5e4, True, True, 5e4, "PC"),
                 "E": (5.5e4, True, True, 2.5e4, "PE")})
    s2.free["E"] = 0.0
    r = s2.copies_rule([(g, 1.0, [g]) for g in "ABCE"], "cpx")
    assert r["n"] == 0.0 and r["limited_by"] == "E" and "used up" in r["why"]


def test_5_compartment_check_on_machines():
    st = _state({"A": (1000, True, True, 5e4, "PA", "cytosol"), "B": (1000, True, True, 5e4, "PB", "mitochondrion")})
    _entry(st, "4mix", [_chain("A", "PA"), _chain("B", "PB")])
    a, out = U.pdb_machine(st, "MIX", "4mix", "copies_rule")
    assert a is None and "incompatible compartments" in out


def test_6_7_8_labels_dropped_chains_contract():
    st = _state({"A": (1000, True, True, 5e4, "PA"), "B": (1000, True, True, 5e4, "PB")})
    _entry(st, "5drp", [_chain("A", "PA"), _chain("B", "PB"), _chain("C", "PB", n_res=0), _chain("N", "", desc="Nanobody")],
           title="SOURCE TITLE")
    a, out = U.pdb_machine(st, "M", "5drp", "copies_rule")
    assert a["label"] == "SOURCE TITLE"
    assert {d["chain"] for d in a["dropped_chains"]} == {"C", "N"}
    assert any(x["kind"] == "exclude" and x["rule_id"] == "chain_not_built" and x["gene"] == "B" for x in st.ledger)
    assert a["sub"] == {"A": 1.0, "B": 1.0}                                  # the unbuilt chain C does not count
    st.df = pd.DataFrame(dict(gene=["A", "B"], name=["A", "B"], uniprot=["PA", "PB"], mass_da=[5e4, 5e4], oligomer_n=[1, 1]))
    st.free["A"] = 5.0
    I = U.ingredient_table(st)
    r = I[I.ing_id == "M"].iloc[0]
    assert r.struct_src == "pdb" and r.struct_id == "5drp/1" and r.accs == "PA;PB"
    assert json.loads(r.chain_map) == {"A": "PA", "B": "PB"} and r.keep_nucleic == ""
    m = I[I.ing_id == "A"].iloc[0]
    assert m.struct_src == "afdb_monomer" and m.struct_id == "PA"
    assert set(I.struct_src) <= {"pdb", "afdb_complex", "afdb_monomer"}


def test_10_gate():
    st = _state({"A": (1000, True, True, 5e4, "PA"), "B": (500, True, True, 5e4, "PB"), "D": (5, False, True, 1e4, "PD")})
    r = st.copies_rule([(g, 1.0, [g]) for g in "ABD"], "x")
    st.add(dict(ing_id="X", kind="complex", sub={"A": 1.0, "B": 1.0, "D": 1.0}, copies=r["n"], struct_src="pdb",
                comp_weights={"cytosol": 1.0}), raise_ok=r["raise_map"])
    st.df = pd.DataFrame(dict(gene=list("ABD")))
    L, B, bad = U.gate(st)
    assert len(bad) == 0 and abs(B.set_index("gene").raised["D"] - (500 - 5)) < 1e-9


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn(); print(name, "ok")
