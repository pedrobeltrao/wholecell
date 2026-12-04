"""Unified structure builder tests (preset unified_v1; seconds, synthetic models, no AFDB / PDB inputs).

    PYTHONHASHSEED=0 python tests/test_library_unified.py        (or pytest tests/test_library_unified.py)

  test_features_parse        SIGNAL / TRANSIT / PROPEP with and without trailing qualifiers; uncertain ends skipped
  test_disorder_rule         rolling rule: short low-confidence loops stay core, long segments are disordered, TM forced core
  test_monomer_core_blobs    signal peptide removed before anything else; > 50 disordered residues -> core + one blob of
                             1.5 x the segment volume; adaptive tree; explicit + coarse = mature length
  test_monomer_full          <= 50 disordered residues -> the whole mature model explicit
  test_membrane_monomer      a single-pass TM monomer: helix on z, cytoplasmic side +z from TOPO_DOM, soluble block out
                             of the slab; frame_R maps the model's TM residues onto the entry
  test_tm_cleaved            a TRANSMEM segment inside a cleaved GPI propeptide is dropped (soluble entry)
  test_packed_roundtrip      PackedLib write / load_packed / pack trees layout
  test_hook_and_mode         core_structures assembly hook registered; library.mode unified dispatches
  test_seq_map               AF model sequence != UniProt: UniProt numbering through a pairwise alignment (insertion
                             takes the preceding number; a different protein is not mapped)
  test_pdb_missing_blobs     PDB chain (SIFTS segment with an offset, an expression tag outside it, an internal gap):
                             residues of the mature UniProt sequence not observed = one 1.5x blob per segment, anchored
                             like AF blobs (terminal: adjacent residue; internal: midpoint of the flanks); tag and signal
                             peptide make no blob; mass = mature mass; missing_blobs off = observed residues only;
                             observed residues inside a cleaved peptide are kept (no cleavage of deposited residues);
                             no_blob ranges: their unobserved residues get no blob (n_unbuilt)
  test_frames_and_composites library.unified.frames: an entry moved exactly onto reference residues keyed by (accession,
                             copy, residue) (copy rank tells two chains of one protein apart; a mismatched reference is
                             refused); composites: base entry + reference beads carried into its frame, base beads first
  test_no_graft_no_rescue    no TM grafting / slab rescue in unified_v1; two parallel TM layers (gap junction) are not
                             one slab (rejected), one layer is
  test_access_packed         wholecell.library.access: packed library of a build (manifest of packed references, species
                             ledger names, np.load-style entries, folder-style load_named) and per-file builds unchanged
"""
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from wholecell.library import unified as U  # noqa: E402


def _pdb(xyz_nm, plddt, seq):
    three = {v: k for k, v in U.THREE.items() if k != "MSE"}
    lines = []
    for i, ((x, y, z), b, a) in enumerate(zip(np.asarray(xyz_nm) * 10.0, plddt, seq), 1):
        lines.append(f"ATOM  {i:5d}  CA  {three[a]} A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{b:6.2f}           C")
    return "\n".join(lines) + "\nEND\n"


def _ball(n, r, seed):
    rng = np.random.default_rng(seed)
    p = rng.normal(size=(n, 3)); p /= np.linalg.norm(p, axis=1, keepdims=True)
    return p * r * rng.uniform(0, 1, (n, 1)) ** (1 / 3)


def _chain_walk(start, n, seed, step=0.38):
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(n, 3)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    return start + np.cumsum(d * step, axis=0)


def test_features_parse():
    assert U.parse_cleaved("SIGNAL 1..18", "", "PROPEP 19..24; /id=\"x\"") == [("SIGNAL", 1, 18), ("PROPEP", 19, 24)]
    assert U.parse_cleaved("SIGNAL ?..20; /evidence=\"x\"") == []
    assert U.parse_cleaved("", "TRANSIT 1..32; /note=\"Mitochondrion\"") == [("TRANSIT", 1, 32)]
    assert U.parse_ranges("TRANSMEM 10..30; /note=\"Helical\"; TRANSMEM 40..60", "TRANSMEM") == [(10, 30, "Helical"), (40, 60, "")]


def test_disorder_rule():
    p = np.r_[np.full(40, 90.0), np.full(5, 20.0), np.full(40, 90.0), np.full(60, 25.0)]
    m = U.disorder_mask(p)
    assert not m[:85].any(), "a 5-residue low-confidence loop stays in the core"
    assert m[90:].all() and m.sum() >= 55
    tm = np.zeros(len(p), bool); tm[100:120] = True
    m2 = U.disorder_mask(p, force_core=tm)
    assert not m2[100:120].any()
    assert U.disorder_mask(np.full(30, 20.0)).all()


def _monomer(n_sig=20, n_core=80, n_dis=70, seed=0, tm=None, topo=None, propep=None):
    core = _ball(n_sig + n_core, 1.6, seed)
    dis = _chain_walk(core[-1], n_dis, seed + 1)
    xyz = np.r_[core, dis]
    pl = np.r_[np.full(n_sig + n_core, 92.0), np.full(n_dis, 25.0)]
    seq = ("MKL" * 200)[:len(xyz)]
    cl = f"SIGNAL 1..{n_sig}" if n_sig else ""
    f = dict(length=len(xyz), seq=seq, cleaved=U.parse_cleaved(cl, "", propep or ""), tm=tm or [], topo=topo or [], barrel=False)
    return _pdb(xyz, pl, seq), f


def test_monomer_core_blobs():
    txt, f = _monomer()
    e, info = U.build_monomer("PTEST1", txt, "m.pdb", f)
    m, a = e["meta"], e["arrays"]
    assert m["cls"] == "core_blobs" and m["n_cut"] == 20 and m["cut"] == "SIGNAL:1-20"
    assert m["n_explicit"] + m["n_coarse"] == 150 and m["n_blobs"] == 1
    assert a["resnum"].min() == 21, "the signal peptide is removed"
    n = int(a["blob_n"][0])
    want = U.rad(1.5 * n * 0.110 * 1.21)
    assert abs(float(a["blob_r"][0]) - want) < 1e-4
    assert len(a["st_r"]) == m["n_core_spheres"] + 1
    assert m["tree_per"] in (30, 15, 8, 5)


def test_monomer_full():
    txt, f = _monomer(n_dis=30)
    e, _ = U.build_monomer("PTEST2", txt, "m.pdb", f)
    assert e["meta"]["cls"] == "full" and e["meta"]["n_explicit"] == 110 and e["meta"]["n_blobs"] == 0


def test_membrane_monomer():
    # N-terminal cytoplasmic ball (1-60), TM helix 61-81 along an arbitrary axis, lumenal ball (82-160)
    ax = np.array([0.3, 0.8, 0.5]); ax /= np.linalg.norm(ax)
    helix = np.array([ax * 0.15 * i for i in range(21)])
    cyt = _ball(60, 1.5, 3) + helix[0] - ax * 2.0
    lum = _ball(79, 1.6, 4) + helix[-1] + ax * 2.2
    xyz = np.r_[cyt, helix, lum]
    seq = ("ALV" * 100)[:len(xyz)]
    f = dict(length=len(xyz), seq=seq, cleaved=[], tm=[(61, 81, "Helical")],
             topo=[(1, 60, "Cytoplasmic"), (82, 160, "Lumenal")], barrel=False)
    e, info = U.build_monomer("PTEST3", _pdb(xyz, np.full(len(xyz), 90.0), seq), "m.pdb", f)
    a, m = e["arrays"], e["meta"]
    assert m["membrane"] == "TM"
    rn, z = a["resnum"], a["beads"][:, 2]
    assert z[rn <= 60].mean() > 2.0 and z[rn >= 82].mean() < -2.0
    tmm = (rn >= 61) & (rn <= 81)
    assert abs(z[tmm].mean()) < 0.5
    assert (np.abs(z[~tmm]) >= 2.3 - 1e-6).all(), "soluble blocks of a 1-pass protein are out of the slab"
    x = xyz[60:81] @ a["frame_R"].T.astype(float) + a["frame_t"].astype(float)
    assert np.abs(x - a["beads"][tmm]).max() < 1e-3


def test_tm_cleaved():
    txt, f = _monomer(n_sig=20, n_core=100, n_dis=0, propep="PROPEP 100..120")
    f["tm"] = [(98, 118, "Helical")]
    e, _ = U.build_monomer("PTEST4", txt, "m.pdb", f)
    assert e["meta"]["membrane"] == "" and e["meta"]["n_cut"] == 41


def test_packed_roundtrip():
    lib = U.PackedLib()
    for i, kw in enumerate([dict(), dict(n_dis=30)]):
        txt, f = _monomer(seed=i, **kw)
        e, _ = U.build_monomer(f"P{i}", txt, "m.pdb", f)
        lib.add(e)
    with tempfile.TemporaryDirectory() as d:
        lib.write(os.path.join(d, "lib"))
        lib.write_pack_trees(d)
        ids, get = U.load_packed(os.path.join(d, "lib"))
        assert ids == ["P0", "P1"]
        for i in ids:
            for k in U.ARRAY_KEYS:
                assert np.array_equal(get(i)[k], lib.E[i]["arrays"][k]), (i, k)
        z = np.load(os.path.join(d, "pack_trees_adaptive.npz"))
        assert list(z["ids"]) == ids and z["off"][-1] == len(z["R"])
        U.materialise(os.path.join(d, "lib"), os.path.join(d, "npz"), ids=["P1"])
        assert os.listdir(os.path.join(d, "npz")) == ["P1.npz"]


def test_hook_and_mode():
    from wholecell import registry
    from wholecell.library import hook  # noqa: F401
    assert "core_structures" in registry.names("assembly_hook")
    from wholecell.library import stage
    try:
        stage.run({"library": {"mode": "nope"}}, "/nonexistent")
    except ValueError as e:
        assert "'unified'" in str(e)


def test_seq_map():
    rng = np.random.default_rng(3)
    u = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 200))
    model = u[:50] + "GGGG" + u[50:180]                   # 4-residue insertion, 20 C-terminal residues missing
    rn, st = U.map_to_uniprot(model, u)
    assert rn is not None and st["identity"] == 1.0
    assert list(rn[:50]) == list(range(1, 51)) and list(rn[50:54]) == [50] * 4 and list(rn[54:]) == list(range(51, 181))
    other = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 200))
    assert U.map_to_uniprot(other, u)[0] is None


def test_access_packed():
    import pandas as pd
    from wholecell.library import access
    lib = U.PackedLib()
    for i, kw in enumerate([dict(), dict(n_dis=30)]):
        txt, f = _monomer(seed=i, **kw)
        e, _ = U.build_monomer(f"P{i}", txt, "m.pdb", f)
        lib.add(e)
    with tempfile.TemporaryDirectory() as b:
        out = os.path.join(b, "library", "packed")
        os.makedirs(out)
        lib.write(os.path.join(out, "library"))
        pd.DataFrame(dict(ing_id=["GENE0", "GENE1", "GONE"], entry=["P0", "P1", "PX"], status=["built", "built", "no_model"])
                     ).to_csv(os.path.join(out, "species_ledger.tsv"), sep="\t", index=False)
        M = access.manifest(b)                            # no manifest yet: the packed library itself
        assert set(M) == {"GENE0", "GENE1", "P0", "P1"}, M
        z = access.load(M["GENE1"])
        assert "membrane" not in z.files and "st_c" in z.files and str(z["src"]) == "afdb_monomer:P1"
        for k in U.ARRAY_KEYS:
            assert np.array_equal(z[k], lib.E["P1"]["arrays"][k]), k
        assert access.write_manifest(b) == 4
        assert access.manifest(b) == M                    # read back from library_manifest.tsv
        d = access.lib_dir(b)
        assert d.startswith("packed:") and access.load_named(d, "GENE0")["beads"].shape == lib.E["P0"]["arrays"]["beads"].shape
        assert access.load_named(d, "GONE") is None
        # per-file layout (v10 / v9 builds): paths of npz files, np.load
        b2 = os.path.join(b, "old"); os.makedirs(os.path.join(b2, "library", "lib"))
        f = os.path.join(b2, "library", "lib", "X.npz"); np.savez(f, beads=np.zeros((2, 3)), st_c=np.zeros((1, 3)), st_r=np.ones(1))
        pd.DataFrame(dict(species=["X", "Y"], path=[f, os.path.join(b2, "Y.json")], md5=["", ""])).to_csv(
            os.path.join(b2, "library", "library_manifest.tsv"), sep="\t", index=False)
        assert access.manifest(b2) == {"X": f} and access.lib_dir(b2) is None
        assert access.load(f)["st_r"].shape == (1,)


def test_pdb_missing_blobs():
    import gemmi
    import pandas as pd
    rng = np.random.default_rng(5)
    useq = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 100))
    seqres = "GSH" + useq[50:80]                          # tag + UniProt 51-80; SEQRES 15-19 (UniProt 62-66) unobserved
    three = {v: k for k, v in U.THREE.items() if k != "MSE"}
    lines = [f"SEQRES {i // 13 + 1:3d} A {len(seqres):4d}  " + " ".join(three[a] for a in seqres[i:i + 13])
             for i in range(0, len(seqres), 13)]
    xyz = np.cumsum(rng.normal(size=(len(seqres), 3)) * 0.22, 0)
    k = 1
    for j, a in enumerate(seqres, 1):
        if 15 <= j <= 19:
            continue
        x, y, z = xyz[j - 1] * 10                         # author numbering 101.. (not UniProt)
        lines.append(f"ATOM  {k:5d}  CA  {three[a]} A{j + 100:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C"); k += 1
    st = gemmi.read_pdb_string("\n".join(lines) + "\nEND\n"); st.setup_entities(); st.assign_label_seq_id(True)
    sf = pd.DataFrame(dict(PDB=["9zzz"], CHAIN=["A"], SP_PRIMARY=["PX"], RES_BEG=["4"], RES_END=["33"], SP_BEG=["51"]))
    chs, _ = U.chains_from_pdb(st, U.sifts_segments(sf, "9zzz"), {"A": "PX"})
    assert list(chs[0].resnum) == list(range(51, 62)) + list(range(67, 81)), "SIFTS offset; tag residues dropped"
    f = dict(length=100, seq=useq, cleaved=[("SIGNAL", 1, 20)], tm=[], topo=[], barrel=False)
    e, _ = U.assemble([U.prepare_chain(chs[0], f, af=False)], "pdb:9zzz")
    a, m = e["arrays"], e["meta"]
    assert m["n_blobs"] == 3 and m["n_missing"] == 55 and m["n_explicit"] == 25
    assert list(a["blob_a"]) == [21, 62, 81] and list(a["blob_b"]) == [50, 66, 100] and list(a["blob_n"]) == [30, 5, 20]
    assert np.allclose(a["blob_r"], [U.rad(1.5 * n * 0.110 * 1.21) for n in (30, 5, 20)], atol=1e-5)
    assert abs(m["mass_kda"] - U.res_mass(useq[20:]) / 1e3) < 1e-3, "built mass = mature UniProt mass"
    bx, rn = a["beads"].astype(float), a["resnum"]
    cen = bx.mean(0)
    for c, r, anc in zip(a["blob_c"].astype(float), a["blob_r"],
                         [bx[rn == 51][0], 0.5 * (bx[rn == 61][0] + bx[rn == 67][0]), bx[rn == 80][0]]):
        u = (anc - cen) / np.linalg.norm(anc - cen)       # AF rule: one radius beyond the anchor, away from the centroid
        assert np.abs(c - (anc + u * r)).max() < 1e-3
    assert len(a["st_r"]) == m["n_core_spheres"] + 3
    P = dict(U.PRESET, missing_blobs=False)
    e0, _ = U.assemble([U.prepare_chain(chs[0], f, P, af=False)], "pdb:9zzz", P=P)
    assert e0["meta"]["n_blobs"] == 0 and e0["meta"]["cls"] == "full" and e0["meta"]["n_res"] == 25
    # observed residues of a deposited chain are never cleaved (CASP1 CARD filament: PROPEP 1-119 observed); the
    # cleaved range only stays out of the missing-residue blobs
    f2 = dict(f, cleaved=[("SIGNAL", 1, 20), ("PROPEP", 21, 55)])
    e2, _ = U.assemble([U.prepare_chain(chs[0], f2, af=False)], "pdb:9zzz")
    m2, a2 = e2["meta"], e2["arrays"]
    assert m2["n_explicit"] == 25 and m2["n_cut"] == 0 and list(a2["resnum"][:5]) == [51, 52, 53, 54, 55]
    assert list(a2["blob_a"]) == [62, 81] and list(a2["blob_b"]) == [66, 100], "no blob for the cleaved 21-50"
    assert abs(m2["mass_kda"] - U.res_mass(useq[50:]) / 1e3) < 1e-3
    f3 = dict(f, cleaved=[("PROPEP", 1, 100)])            # all observed: the chain is kept whole (no 'no_residues')
    assert U.assemble([U.prepare_chain(chs[0], f3, af=False)], "pdb:9zzz")[0]["meta"]["n_explicit"] == 25
    # no_blobs (library.unified.no_blobs, 2026-12-04: FG segments the yeast FG mesh threads): unobserved residues of the
    # ranges are not built; observed residues in them stay explicit; the other blobs are unchanged
    e4, _ = U.assemble([U.prepare_chain(chs[0], f, af=False, no_blob=[(1, 55), (90, 200)])], "pdb:9zzz")
    a4, m4 = e4["arrays"], e4["meta"]
    assert m4["n_explicit"] == 25 and list(a4["blob_a"]) == [62, 81] and list(a4["blob_b"]) == [66, 89], (a4["blob_a"], a4["blob_b"])
    assert m4["n_unbuilt"] == 30 + 11 and m4["n_missing"] == 55 - 41


def test_frames_and_composites():
    # library.unified.frames / composites (2026-12-04): exact superposition on reference residues keyed by (accession,
    # copy, residue); two chains of one accession are told apart by their copy rank
    rng = np.random.default_rng(11)
    n = 120
    X = _ball(2 * n, 3.0, 3)
    arr = dict(beads=X.astype(np.float32), kind=np.zeros(2 * n, np.int8), chain=np.r_[np.zeros(n), np.ones(n)].astype(np.int16),
               resnum=np.r_[np.arange(1, n + 1), np.arange(1, n + 1)].astype(np.int32), plddt=-np.ones(2 * n, np.float32),
               tm=np.zeros(2 * n, bool), st_c=X[:8].astype(np.float32), st_r=np.ones(8, np.float32),
               blob_c=X[:2].astype(np.float32) + 1, blob_r=np.ones(2, np.float32), blob_n=np.array([5, 5], np.int32),
               blob_chain=np.zeros(2, np.int16), blob_a=np.zeros(2, np.int32), blob_b=np.zeros(2, np.int32),
               coarse_xyz=np.zeros((0, 3), np.float32), coarse_resnum=np.zeros(0, np.int32),
               frame_R=np.eye(3, dtype=np.float32), frame_t=np.zeros(3, np.float32))
    e = dict(arrays=arr, meta=dict(id="NUC", accs="PH3;PH3", membrane="", n_chain=2, n_res=2 * n, mass_kda=26.4))
    from scipy.spatial.transform import Rotation
    Rr = Rotation.from_rotvec([0.3, -1.1, 0.7]).as_matrix(); tr = np.array([5.0, -2.0, 1.0])
    Y = X @ Rr.T + tr
    k = rng.permutation(2 * n)[:150]                       # a subset of the residues, any order
    z = dict(ref_acc=np.array(["PH3"] * 150), ref_copy=(k >= n).astype(np.int64), ref_resnum=arr["resnum"][k],
             ref_xyz=Y[k].astype(np.float32), ref_structure=np.array("TEST"))
    zf = type("Z", (), dict(files=list(z), __getitem__=lambda self, q: z[q], __contains__=lambda self, q: q in z))()
    f, info = U.framed_entry(e, zf, "ref.npz")
    assert info["rms_nm"] < 1e-4 and info["shared"] == 150
    assert np.abs(f["arrays"]["beads"] - Y).max() < 1e-4 and np.abs(f["arrays"]["blob_c"] - ((X[:2] + 1) @ Rr.T + tr)).max() < 1e-4
    assert np.abs(X @ f["arrays"]["frame_R"].T + f["arrays"]["frame_t"] - Y).max() < 1e-4, "source -> entry frame follows"
    z2 = dict(z, ref_copy=1 - z["ref_copy"])               # copies swapped: another structure -> refused
    zs = type("Z", (), dict(files=list(z2), __getitem__=lambda self, q: z2[q], __contains__=lambda self, q: q in z2))()
    try:
        U.framed_entry(e, zs, "swapped.npz"); raise AssertionError("copy-swapped reference must be refused")
    except ValueError:
        pass
    # composite: added beads given in the reference frame land on the base entry, after its beads
    add = _ball(40, 1.5, 4) + np.array([0.0, 0.0, 6.0])
    z3 = dict(z, add_xyz=(add @ Rr.T + tr).astype(np.float32), add_kind=np.zeros(40, np.int8))
    zc = type("Z", (), dict(files=list(z3), __getitem__=lambda self, q: z3[q], __contains__=lambda self, q: q in z3))()
    c, info = U.composite_entry(e, zc, "NUC_X", "add.npz")
    a = c["arrays"]
    assert c["meta"]["id"] == "NUC_X" and len(a["beads"]) == 2 * n + 40 and np.abs(a["beads"][:2 * n] - X).max() < 1e-6
    assert np.abs(a["beads"][2 * n:] - add).max() < 1e-4 and len(a["st_r"]) == 8 + 2 and info["n_added"] == 40
    assert c["meta"]["accs"] == "PH3;PH3;" and int(a["chain"][-1]) == 2


def test_no_graft_no_rescue():
    import inspect
    assert not {"tm_graft", "slab_rescue"} & set(U.PRESET), "TM grafting and the slab rescue are not unified_v1 rules"
    assert "af_model" not in inspect.signature(U.build_pdb_assembly).parameters
    assert "rescue" not in inspect.signature(U.orient_slab).parameters
    assert not hasattr(U, "graft_missing_tm") and not hasattr(U, "af_chain_reader")
    # two membranes (gap junction: two hemichannels 8 nm apart): at most half the TM residues fit one slab -> rejected
    rng = np.random.default_rng(7)
    n = 400
    xy = rng.uniform(-4, 4, (n, 2))                      # ~8 nm wide layers
    z = np.r_[rng.normal(0, 0.5, n // 2), rng.normal(8.0, 0.5, n // 2)]
    xyz = np.c_[xy, z]
    tm = np.ones(n, bool)
    o, info = U.orient_slab(xyz, tm, np.zeros(n, bool), np.zeros(n, bool))
    assert o is None and info["fail"] == "no convincing membrane slab" and info["frac_tm_in_slab"] <= 0.6, info
    o, info = U.orient_slab(xyz[: n // 2], tm[: n // 2], np.zeros(n // 2, bool), np.zeros(n // 2, bool))
    assert o is not None, "one hemichannel = one slab"


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_") and callable(v):
            v()
            print("ok", k)
