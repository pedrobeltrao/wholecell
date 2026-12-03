"""Assembly -> library species table (wholecell/library/species_table.py) and the unified library stage's input hash /
complex-model manifests (unified_stage.input_hash, model_index). Plain Python, small hand-made inputs.

    python tests/test_library_species.py
"""
import gzip
import hashlib
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd  # noqa: E402

from wholecell.library import species_table as T  # noqa: E402
from wholecell.library import unified_stage as US  # noqa: E402


def _assembly(d, chain_map_by="acc", keep_nucleic=True):
    rows = [
        dict(ing_id="A", kind="monomer", genes="GA", stoich="1", subunits='{"GA": 1.0}', struct_src="afdb_monomer:P1", chain_map=""),
        dict(ing_id="GA_GB_het", kind="heterodimer", genes="GA;GB", stoich="1;1", subunits='{"GA": 1.0, "GB": 1.0}',
             struct_src="afdb_complex:AF-1", chain_map=""),
        dict(ing_id="CPX-1", kind="complex", genes="GA;GB", stoich="1;2", subunits='{"GA": 1.0, "GB": 2.0}', struct_src="pdb:1abc",
             chain_map=json.dumps({"A": "P1", "B": "P2", "C": "P2"} if chain_map_by == "acc" else {"A": "GA", "B": "GB", "C": "GB"})),
        dict(ing_id="Y_het", kind="complex", genes="TEF1; TEF2;EFB1", stoich="1;1", subunits='{"TEF1; TEF2": 1.0, "EFB1": 1.0}',
             struct_src="pdb:1f60", chain_map=json.dumps({"A": "TEF1; TEF2", "B": "EFB1"})),
    ]
    I = pd.DataFrame(rows)
    if keep_nucleic:
        I["keep_nucleic"] = ["", "", '["R"]', "[]"]
    I.to_csv(os.path.join(d, "ingredients.csv"), index=False)
    pd.DataFrame(dict(gene=["GA", "GB", "TEF1; TEF2", "EFB1"], uniprot=["P1", "P2", "P3", "P4"])).to_csv(
        os.path.join(d, "inventory_v0_complexed.tsv"), sep="\t", index=False)


def test_species_table():
    with tempfile.TemporaryDirectory() as d:
        _assembly(d)
        S = T.build(d, log=lambda *a: None).set_index("ing_id")
        assert list(S.columns) == T.ACC_COLS[1:]
        assert S.at["A", "accs"] == "P1" and S.at["A", "stoich"] == "1"
        assert S.at["GA_GB_het", "accs"] == "P1;P2"
        assert S.at["CPX-1", "chain_map"] == "A=P1,B=P2,C=P2" and S.at["CPX-1", "stoich"] == "1;2"
        assert S.at["CPX-1", "keep_nucleic"] == "R" and S.at["Y_het", "keep_nucleic"] == ""
        assert S.at["Y_het", "genes"] == "TEF1; TEF2;EFB1" and S.at["Y_het", "chain_map"] == "A=P3,B=P4"   # yeast names with '; '
        assert (S.orient == "auto").all()
        # transition: {chain: gene} chain maps give the same table
        _assembly(d, chain_map_by="gene")
        S2 = T.build(d, log=lambda *a: None).set_index("ing_id")
        assert S2.equals(S)
        # a subunit without an accession is an error, not a silent drop
        pd.DataFrame(dict(gene=["GA"], uniprot=["P1"])).to_csv(os.path.join(d, "inventory_v0_complexed.tsv"), sep="\t", index=False)
        try:
            T.build(d, log=lambda *a: None)
        except ValueError:
            pass
        else:
            raise AssertionError("missing accession accepted")
    print("  species table: accessions, chain maps (accession and gene forms), keep_nucleic, stoich OK")


def test_input_hash_and_model_index():
    with tempfile.TemporaryDirectory() as d:
        sp = os.path.join(d, "species.tsv")
        open(sp, "w").write("ing_id\tkind\nA\tmonomer\n")
        mdir = os.path.join(d, "models"); os.makedirs(mdir)
        for n in ("AF-1.cif.gz", "AF-2.cif.gz", "AF-3.cif.gz"):
            open(os.path.join(mdir, n), "wb").write(n.encode())
        man = os.path.join(d, "man.tsv.gz")
        with gzip.open(man, "wt") as fh:                  # AF-3 fetched later: not in the manifest
            fh.write("file\tmd5\tbytes\n" + "".join(f"{n}\t{hashlib.md5(n.encode()).hexdigest()}\t1\n" for n in ("AF-1.cif.gz", "AF-2.cif.gz")))
        cfg = {"frozen_inputs": {"models": {"path": mdir, "manifest": man}}, "_site": {"repo": d}}
        idx = US.model_index(cfg, d, ["models"])
        assert sorted(idx) == ["AF-1", "AF-2"], idx
        assert US._checked(idx["AF-1"][0], idx["AF-1"][1]) == hashlib.md5(b"AF-1.cif.gz").hexdigest()
        open(os.path.join(mdir, "AF-2.cif.gz"), "wb").write(b"changed")
        try:
            US._checked(idx["AF-2"][0], idx["AF-2"][1])
        except ValueError:
            pass
        else:
            raise AssertionError("md5 mismatch accepted")
        assert sorted(US.model_index({"_site": {"repo": d}}, d, [mdir])) == ["AF-1", "AF-2", "AF-3"]   # no manifest: listing
        uc = {"preset": "unified_v1", "afdb_complex_dirs": ["models"], "nproc": 4}
        h1 = US.input_hash(cfg, d, uc, {"blob_factor": 1.5}, sp)
        assert h1 == US.input_hash(cfg, d, dict(uc, nproc=32), {"blob_factor": 1.5}, sp)        # nproc never matters
        assert h1 != US.input_hash(cfg, d, uc, {"blob_factor": 2.0}, sp)                          # parameters do
        open(sp, "a").write("B\tmonomer\n")
        assert h1 != US.input_hash(cfg, d, uc, {"blob_factor": 1.5}, sp)                          # the species table does
    print("  model_index: manifest files only, md5 checked; input_hash: table / params / config, not nproc")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            print(name)
            fn()
    print("OK")
