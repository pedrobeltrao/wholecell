"""Tests of the next-build pre-placement geometry derived from library entries and of the template consumption remap
(seconds; the library checks are skipped when the v5 test libraries are not on disk):

    python tests/test_preplaced_libframe.py        (or pytest tests/test_preplaced_libframe.py)

  kabsch         trimmed superposition recovers a rigid motion; quaternion round trip (w, x, y, z)
  fg_rule        FG anchors: lowest explicit residue per FG chain, residues = number - first FG residue, < 20 skipped,
                 direction towards the ring axis
  ribo_ref       a reference carried onto a moved copy of its own residues: channel and disome pose follow the motion
  consumed_as    preplaced.consumed_as books template consumption on species (copies per instance); without the map
                 (v10 / v9) the module json is used as is
  library_v5     (data) yeast NPC / ribosome and Jurkat NPC / RIBO80S of the v5 test libraries: NPC frame check, 128 FG
                 chains = the v9 anchors 0.61 nm away (frame shift of the PDB-built entry), yeast channel = the v9 cache
                 0.25 nm away, Jurkat channel = the v10 channel within 0.05 nm (both the 8YOO entry's frame); yeast Pol I /
                 Pol II elongation frames carried exactly onto the 4C3I / 1WCM entries
"""
import json
import os
import sys
import tempfile
import types

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import numpy as np  # noqa: E402

from wholecell.config import load_site  # noqa: E402

_SITE = load_site()                                # site data_root / results_root (config/site.yaml or WHOLECELL_SITE)
W = str(_SITE.get("data_root") or "<data_root>")
LIB5 = f"{W}/data/derived/next_build_2026-12-03/wiring_test/library_v5"
V9 = f"{_SITE.get('results_root') or '<results_root>'}/yeast/20261123-329246b-s0-v9/engine/lib"


def _rot(seed):
    from scipy.spatial.transform import Rotation
    return Rotation.random(random_state=seed).as_matrix()


def test_kabsch():
    from wholecell.preplaced import libframe as lf
    rng = np.random.default_rng(1)
    P = rng.normal(size=(200, 3)) * 10
    R, t = _rot(3), np.array([1.0, -2.0, 3.0])
    Q = P @ R.T + t
    Q[:20] += rng.normal(size=(20, 3)) * 5            # outliers: trimmed away
    R2, t2, med, kept = lf.trimmed(P, Q)
    assert np.allclose(R2, R, atol=1e-6) and np.allclose(t2, t, atol=1e-5) and med < 1e-6 and kept < 1.0
    assert np.allclose(lf.mat_of(lf.quat_of(R)), R)


def _entry(B, chain, resnum, kind=None):
    return dict(beads=np.asarray(B, np.float32), chain=np.asarray(chain, np.int16), resnum=np.asarray(resnum, np.int32),
                kind=np.zeros(len(B), np.int8) if kind is None else np.asarray(kind, np.int8))


def test_fg_rule():
    from wholecell.preplaced import libframe as lf
    B = [[30, 0, 5], [31, 0, 5], [0, -40, -3], [0, -41, -3], [10, 10, 0]]
    E = _entry(B, [0, 0, 1, 1, 2], [637, 638, 388 + 15, 404, 1])
    accs = np.array(["P14907", "P40477", "XXXX"], dtype=object)
    P, D, N, G = lf.fg_anchors(E, accs)
    assert list(G) == ["NSP1"] and N[0] == 636                     # NUP159: 403 - 388 = 15 < 20, skipped
    assert np.allclose(P[0], [30, 0, 5]) and np.allclose(D[0], [-1, 0, 0])


def test_ribo_ref():
    from wholecell.preplaced import libframe as lf
    rng = np.random.default_rng(2)
    X = rng.normal(size=(300, 3)) * 8
    acc = np.array(["P1"] * 150 + ["P2"] * 150); rn = np.r_[np.arange(1, 151), np.arange(1, 151)]
    ch = rng.normal(size=(29, 3))
    M0, t0 = _rot(5), np.array([20.0, 5.0, 1.0])
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "ref.npz")
        np.savez(f, channel=ch, disome_q=lf.quat_of(M0), disome_t=t0, ref_acc=acc, ref_resnum=rn, ref_xyz=X,
                 ref_structure=np.array("TEST"))
        R, t = _rot(7), np.array([3.0, 4.0, -5.0])
        E = _entry(X @ R.T + t, np.r_[np.zeros(150), np.ones(150)], rn)
        c2, M, td, fit = lf.ribosome_geometry(E, np.array(["P1", "P2"], dtype=object), f)
    assert fit["shared_residues"] == 300 and fit["median_dev_nm"] < 1e-5
    assert np.allclose(c2, ch @ R.T + t, atol=1e-4)
    y = rng.normal(size=(5, 3))                                    # a point of the trailing ribosome, reference frame
    assert np.allclose((M0 @ y.T).T + t0, (((M @ (y @ R.T + t).T).T + td) - t) @ R, atol=1e-4)


def test_consumed_as():
    from wholecell.preplaced import stage
    with tempfile.TemporaryDirectory() as d:
        j = os.path.join(d, "chromatin.json")
        json.dump(dict(consumed={"NUCLEOSOME": 10, "CPX-2387": 3, "CPX-5989": 2}, n_functional={}), open(j, "w"))
        assert stage.consumed_as({"preplaced": {}}, d, "chromatin", j) == j              # v10 / v9: unchanged
        cfg = {"preplaced": {"consumed_as": {"CPX-2387": {"CPX-7481": 1},
                                             "CPX-5989": {"SMC1A": 1, "SMC3": 1, "RAD21": 1, "STAG1": 1}}}}
        p = stage.consumed_as(cfg, d, "chromatin", j)
        J = json.load(open(p))
        assert p != j and J["consumed"] == {"NUCLEOSOME": 10, "CPX-7481": 3, "SMC1A": 2, "SMC3": 2, "RAD21": 2, "STAG1": 2}
        assert J["consumed_source"]["CPX-2387"] == 3 and J["consumed_as_of"] == j
        json.dump(dict(consumed={"LMNB1": 5}), open(j, "w"))
        assert stage.consumed_as(cfg, d, "lamina", j) == j                               # no template keys
        # paralog group: the SA chain over STAG1 / STAG2 in proportion to their pack-table copies; overdraw check
        json.dump(dict(consumed={"CPX-5989": 100}), open(j, "w"))
        cfg = {"preplaced": {"consumed_as": {"CPX-5989": {"SMC1A": 1, "STAG1|STAG2": 1}}}}
        avail = {"SMC1A": 1000, "STAG1": 20, "STAG2": 180}
        J = json.load(open(stage.consumed_as(cfg, d, "chromatin", j, avail)))
        assert J["consumed"] == {"SMC1A": 100, "STAG1": 10.0, "STAG2": 90.0}
        pt = os.path.join(d, "inventory", "pack_table.tsv")                            # avail from the pack table
        os.makedirs(os.path.dirname(pt))
        with open(pt, "w") as f:
            f.write("ing_id\tcopies\nSMC1A\t1000\nSTAG1\t20\nSTAG2\t180\n")
        p = stage.consumed_as(cfg, d, "chromatin", j)
        assert json.load(open(p))["consumed"]["STAG2"] == 90.0
        assert stage.check_consumed_as(cfg, [p], avail)["STAG1"] == (10.0, 20.0)
        cfg1 = {"preplaced": {"consumed_as": {"CPX-5989": {"SMC1A": 1, "STAG1": 1}}}}
        p1 = stage.consumed_as(cfg1, d, "chromatin", j, avail)
        try:
            stage.check_consumed_as(cfg1, [p1], avail)
            raise AssertionError("STAG1 overdraw (100 > 20) must fail")
        except RuntimeError as e:
            assert "STAG1: consumed 100 > available 20" in str(e)


def _lib(sp, s):
    from wholecell.library import access
    pre = f"{LIB5}/{sp}/library/packed/library"
    P = access.packed(pre)
    r = access.ref(pre, P.resolve(s))
    return access.load(r), access.chain_accs(r)


def test_library_v5():
    if not os.path.exists(f"{LIB5}/yeast/library/packed/library.npz") or not os.path.isdir(V9):
        print("library_v5: test libraries not on disk, skipped")
        return
    from scipy.spatial import cKDTree
    from wholecell.preplaced import libframe as lf
    E, A = _lib("yeast", "NPC")
    assert lf.npc_axis(E, A, ["P40477", "P40368", "Q02647"])["cyto_z"] > 10
    P, D, N, G = lf.fg_anchors(E, A)
    z = np.load(f"{V9}/NPC_fg_anchors.npz")
    assert len(P) == len(z["pos"]) == 128 and N.sum() == z["n"].sum()
    assert cKDTree(z["pos"]).query(P)[0].max() < 1.0
    E, A = _lib("yeast", "ribosome_80S")
    ch, M, t, fit = lf.ribosome_geometry(E, A, f"{REPO}/plugins/yeast/preplaced/data/ribosome_80S_reference.npz")
    assert fit["median_dev_nm"] < 1e-3 and np.abs(np.linalg.norm(ch - np.load(f"{V9}/ribosome_80S_mrna_channel.npy"), axis=1)).max() < 0.3
    for pol, ex in (("PolI", 1.2), ("PolII", 1.5)):           # |exit - axis point| of the v9 pol_frame runs (logs)
        E, A = _lib("yeast", pol)
        c, u, e, d, fit = lf.polymerase_frame(E, A, f"{REPO}/plugins/yeast/preplaced/data/{pol}_reference.npz")
        assert fit["median_dev_nm"] < 1e-3 and abs(np.linalg.norm(e - c) - ex) < 0.06
    E, A = _lib("jurkat", "NPC")
    assert lf.npc_axis(E, A, ["P49792", "P35658", "Q99567"])["cyto_z"] > 10
    E, A = _lib("jurkat", "RIBO80S")
    ch, M, t, fit = lf.ribosome_geometry(E, A, f"{REPO}/plugins/jurkat/preplaced/data/RIBO80S_reference.npz")
    assert fit["median_dev_nm"] < 1e-3 and np.median(cKDTree(E["beads"]).query(ch)[0]) < 1.0


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_") and isinstance(f, types.FunctionType):
            f()
            print(f"{k}: ok")
