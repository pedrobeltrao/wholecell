"""Library mode `unified` (preset unified_v1; next build, both cells): the structure library from the assembly stage's
species table, built by wholecell/library/unified.py and written PACKED into <bdir>/library/packed/:

    library.npz / library.tsv.gz      every entry (PackedLib: concatenated arrays + offsets; per-entry scalars)
    pack_trees_adaptive.npz, pack_meta.npz   packing trees (core tree + blobs) in the pack_shapes layout
    species_ledger.tsv                every species row: status (built | orient_failed | no_model | error), struct_src,
                                      library entry id, class, notes
    library_meta.json                 inputs (md5), preset, counts, timing
and <bdir>/library/library_manifest.tsv (species -> 'packed:<prefix>#<entry>' references; wholecell.library.access is the
reader of the pack, pre-placed, validation and export stages).

Config:
    library:
      mode: unified
      unified:
        preset: unified_v1             # wholecell.library.unified.PRESET (overrides: params: {...})
        species: <TSV>                 # assembly contract (one row per species; written by the unified assembly,
                                       # assembly/ingredients.csv = assemblies.tsv + monomer rows, rev. 2026-12-03):
                                       #   ing_id, kind, genes (';'), accs (';', UniProt per gene), stoich (';', per gene)
                                       #   struct_src  afdb_monomer | afdb_complex | pdb      (no curated entries)
                                       #   struct_id   afdb_monomer: <accession>; afdb_complex: <AFDB modelEntityId>;
                                       #               pdb: '<pdb id, lower case>/<assembly id>' (local <ID>-assembly<N>)
                                       #   chain_map   pdb: JSON {chain: UniProt accession}; keys = EXACT chain names of
                                       #               the assembly file, every protein chain to build is listed
                                       #               (symmetry copies 'A-2' listed explicitly; an unlisted chain is
                                       #               not built, also when 'A' is listed); '' for AF / monomer rows
                                       #   keep_nucleic pdb: JSON list of nucleic-acid chain names to build ('' = none)
                                       #   dropped_chains pdb: JSON list of {chain, acc, why} the assembly did not count
                                       #               (information only)
                                       # orient (optional column; pdb only: auto | none | ring_axis), default auto.
                                       # The assembly's stoich equals the chain counts of chain_map per accession.
        afdb_tar: <frozen input>       # AFDB v6 proteome tar
        afdb_tar_index: <json>         # accession -> (offset, size) of the F1 model (built once if missing)
        afdb_fragment_index: <json>    # accession -> fragment models (proteins > 2,700 residues; stitched; built once)
        features: <frozen input>       # UniProt REST table (wholecell.library.unified.load_features)
        afdb_complex_dirs: [<dir>, ...]  # AFDB complex models <modelEntityId>.cif.gz | .pdb (first hit wins)
        pdb_dir: <RCSB assembly cache> # <ID>-assembly<N>.cif.gz
        pdb_dirs_extra: [<dir>, ...]   # further assembly folders (files fetched later), searched after pdb_dir
        sifts: <pdb_chain_uniprot.tsv.gz>
        curated: <dir>                 # curated:<id> entries: <id>.npz in the library layout (copied in, beads only)
        nproc: 16

Monomers are keyed by accession (stable id across builds); assemblies by their struct_src identifier (AFDB model id,
<pdb>[_<assembly>]). A species row points at its entry (species_ledger.tsv `entry`).

CLI (test builds outside a build directory):
    python -m wholecell.library.unified_stage monomers --tar T --index I --features F --accs accs.tsv --out PREFIX
    python -m wholecell.library.unified_stage complexes --features F --rows rows.tsv --dirs D1,D2 --out PREFIX
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time

import numpy as np

from . import unified as U


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def _md5(path, big=2 << 30):
    if os.path.getsize(path) > big:
        return None
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def _limit_threads():
    try:
        from threadpoolctl import threadpool_limits
        threadpool_limits(1)
    except Exception:  # noqa: BLE001
        pass
    os.environ["OMP_NUM_THREADS"] = "1"


def _pool(n):
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    return ProcessPoolExecutor(n, mp_context=mp.get_context("fork"), initializer=_limit_threads)


# ------------------------------------------------------------------ workers (module level: fork pool)
_G = {}


def _mono(job):
    ident, acc = job
    try:
        fr = (_G.get("fidx") or {}).get(acc)
        if fr:                                            # AFDB fragment models (> 2,700 residues): stitched
            texts = [U.read_member(_G["tar"], off, size) for _, off, size in fr]
            e, info = U.build_monomer_stitched(acc, texts, _G["feats"].get(acc), P=_G["P"], ident=ident)
            if e is None:
                return ident, None, dict(status=info.get("status", "error"), note=json.dumps(info.get("orient", {}))[:300])
            return ident, e, dict(status="built", note=f"stitched {len(fr)} fragments")
        txt = U.read_f1(_G["tar"], _G["idx"], acc)
        if txt is None:                                   # fallback: sequence-length placeholder (ledger status fallback)
            e, info = U.build_placeholder(acc, _G["feats"].get(acc), P=_G["P"], ident=ident)
            if e is None:
                return ident, None, dict(status="no_model", note="no AFDB F1 model in the tar and no UniProt length")
            return ident, e, dict(status="fallback", note="no AFDB F1 model in the tar: placeholder")
        e, info = U.build_monomer(acc, txt, "m.cif.gz", _G["feats"].get(acc), P=_G["P"], ident=ident)
        if e is None:
            return ident, None, dict(status=info.get("status", "error"), note=json.dumps(info.get("orient", {}))[:300])
        return ident, e, dict(status="built", note="")
    except Exception as ex:  # noqa: BLE001 - recorded in the ledger
        return ident, None, dict(status="error", note=f"{type(ex).__name__}: {ex}"[:300])


def model_path(dirs, mid):
    for d in dirs:
        for ext in (".cif.gz", ".cif", ".pdb", ".pdb.gz"):
            p = os.path.join(d, mid + ext)
            if os.path.exists(p):
                return p
    return None


def _cplx(job):
    ident, mid, accs = job
    try:
        p = model_path(_G["dirs"], mid)
        if p is None:
            return ident, None, dict(status="no_model", note=f"model {mid} not found")
        if p.endswith(".cif.gz") or p.endswith(".cif"):
            from .chains import afdb_chain_accs
            ca = afdb_chain_accs(p)
            import gemmi
            names = [ch.name for ch in gemmi.read_structure(p)[0]]
            got = [ca.get(n, "") for n in names]
            if all(got) and sorted(got) == sorted(accs):
                accs = got                                # model's own chain order
        e, info = U.build_af_complex(p, accs, _G["feats"], P=_G["P"], ident=ident, model_id=mid)
        if e is None:
            return ident, None, dict(status=info.get("status", "error"), note=json.dumps(info.get("orient", info))[:300])
        return ident, e, dict(status="built", note="")
    except Exception as ex:  # noqa: BLE001
        return ident, None, dict(status="error", note=f"{type(ex).__name__}: {ex}"[:300])


def _pdb(job):
    ident, pdb, asm, chain_map, keep_nuc, orient = job
    try:
        p = None
        for d in [_G["pdb_dir"]] + list(_G.get("pdb_dirs_extra") or []):
            for n in (f"{pdb}-assembly{asm}.cif.gz", f"{pdb.upper()}-assembly{asm}.cif.gz", f"{pdb.lower()}-assembly{asm}.cif.gz"):
                if os.path.exists(os.path.join(d, n)):
                    p = os.path.join(d, n); break
            if p:
                break
        if p is None:
            return ident, None, dict(status="no_model", note=f"{pdb}-assembly{asm}.cif.gz not in the cache")
        af = U.af_chain_reader(_G["tar"], _G["idx"]) if _G.get("tar") and _G.get("idx") else None   # tm_graft
        e, info = U.build_pdb_assembly(p, pdb, chain_map, _G["feats"], _G["sifts"], P=_G["P"], ident=ident,
                                       keep_nucleic=keep_nuc, orient=orient, af_model=af)
        if e is None:
            return ident, None, dict(status=info.get("status", "error"), note=json.dumps(info.get("orient", info))[:300])
        return ident, e, dict(status="built", note="")
    except Exception as ex:  # noqa: BLE001
        return ident, None, dict(status="error", note=f"{type(ex).__name__}: {ex}"[:300])


def run_jobs(fn, jobs, nproc, lib, label):
    res = {}
    t = time.time()
    with _pool(nproc) as ex:
        for k, (ident, e, st) in enumerate(ex.map(fn, jobs, chunksize=4)):
            if e is not None:
                lib.add(e)
            res[ident] = st
            if (k + 1) % 1000 == 0:
                log(f"  {label}: {k + 1}/{len(jobs)} ({time.time() - t:.0f} s)")
    return res


# ------------------------------------------------------------------ drivers
def build_monomers(want, tar, idx, feats, P=U.PRESET, nproc=16, lib=None, fidx=None):
    """want: {entry id: accession}; fidx: tar_fragment_index (proteins with several AFDB fragment models, stitched);
    returns (PackedLib, {id: status})"""
    _G.update(tar=tar, idx=idx, feats=feats, P=P, fidx=fidx or {})
    lib = lib if lib is not None else U.PackedLib()   # an empty PackedLib is falsy (__len__)
    st = run_jobs(_mono, sorted(want.items()), nproc, lib, "monomers")
    return lib, st


def build_af_complexes(rows, dirs, feats, P=U.PRESET, nproc=16, lib=None):
    """rows: [(entry id, modelEntityId, [acc per chain])]"""
    _G.update(dirs=list(dirs), feats=feats, P=P)
    lib = lib if lib is not None else U.PackedLib()   # an empty PackedLib is falsy (__len__)
    return lib, run_jobs(_cplx, rows, nproc, lib, "AF complexes")


def build_pdb(rows, pdb_dir, sifts_df, feats, P=U.PRESET, nproc=16, lib=None, tar=None, idx=None, pdb_dirs_extra=()):
    """rows: [(entry id, pdb, assembly, {chain: acc}, keep_nucleic, orient)]; tar / idx: AFDB monomers for TM grafting;
    pdb_dirs_extra: further assembly-file folders searched after pdb_dir"""
    _G.update(pdb_dir=pdb_dir, sifts=sifts_df, feats=feats, P=P, pdb_dirs_extra=list(pdb_dirs_extra))
    if tar is not None:
        _G.update(tar=tar, idx=idx)
    lib = lib if lib is not None else U.PackedLib()   # an empty PackedLib is falsy (__len__)
    return lib, run_jobs(_pdb, rows, nproc, lib, "PDB assemblies")


def parse_chain_map(s):
    """'A=P12345,B=P67890' -> {'A': 'P12345', 'B': 'P67890'}"""
    out = {}
    for it in str(s or "").split(","):
        if "=" in it:
            c, a = it.split("=", 1)
            out[c.strip()] = a.strip()
    return out


def parse_struct_src(s):
    """struct_src -> (kind, ident, assembly)"""
    k, _, v = str(s).partition(":")
    if k == "pdb":
        pid, _, asm = v.partition("/")
        return k, pid, asm or "1"
    return k, v, ""


def entry_id(kind, ident, asm=""):
    if kind == "pdb":
        return f"{ident}" + (f"_{asm}" if asm and asm != "1" else "")
    return ident


def run(cfg, bdir, step=None, nproc=None, **kw):
    """library.mode unified: every species of the species table (assembly contract) -> packed library + ledger"""
    import pandas as pd
    from .build import _path
    lc = cfg["library"]; uc = lc.get("unified") or {}
    P = dict(U.PRESET); P.update(uc.get("params") or {})
    out = os.path.join(bdir, "library", "packed")
    if os.path.exists(os.path.join(out, "library_meta.json")):
        from . import access
        if not access.has_manifest(bdir):
            access.write_manifest(bdir)
        print("unified library exists, step skipped", flush=True)
        return
    os.makedirs(out, exist_ok=True)
    nproc = int(nproc or uc.get("nproc", 16))
    t0 = time.time()
    S = pd.read_csv(_path(cfg, bdir, uc["species"]), sep="\t", dtype=str, keep_default_na=False)
    tar = _path(cfg, bdir, uc["afdb_tar"])
    idxf = _path(cfg, bdir, uc["afdb_tar_index"])
    idx = U.tar_index(tar, idxf)
    accs = set()
    for r in S.itertuples():
        accs |= {a for a in str(r.accs).split(";") if a}
        k, v, _ = parse_struct_src(r.struct_src)
        if k == "afdb_monomer":
            accs.add(v)
    feats = U.load_features(_path(cfg, bdir, uc["features"]), accs)
    lib = U.PackedLib()
    status = {}
    mono = {}; cplx = []; pdbs = []; curated = []
    row_entry = {}
    sf = None
    if any(str(s).startswith("pdb:") for s in S.struct_src):
        sf = pd.read_csv(_path(cfg, bdir, uc["sifts"]), sep="\t", comment="#",
                         usecols=["PDB", "CHAIN", "SP_PRIMARY", "RES_BEG", "RES_END", "SP_BEG"], dtype=str)
        sf = sf[sf.PDB.isin({parse_struct_src(s)[1].lower() for s in S.struct_src if str(s).startswith("pdb:")})]
    pdb_maps = {}                                         # entry id -> chain map (one entry per (pdb, assembly, map))
    for r in S.to_dict("records"):
        k, v, asm = parse_struct_src(r["struct_src"])
        eid = entry_id(k, v, asm)
        if k == "pdb":
            cm = parse_chain_map(r.get("chain_map", ""))
            if not cm:                                    # homo-oligomers: every SIFTS chain of the row's accessions
                ra = {a for a in str(r.get("accs", "")).split(";") if a}
                s_ = sf[sf.PDB == v.lower()]
                cm = {c: a for c, a in zip(s_.CHAIN, s_.SP_PRIMARY) if a in ra}
                r["chain_map"] = ",".join(f"{c}={a}" for c, a in sorted(cm.items()))
            key = r["chain_map"] if cm else ""
            if eid in pdb_maps and pdb_maps[eid] != key:  # the same entry for another subunit set: its own entry id
                eid = f"{eid}_{hashlib.md5(key.encode()).hexdigest()[:6]}"
            pdb_maps.setdefault(eid, key)
        row_entry[r["ing_id"]] = (k, eid)
        if k == "afdb_monomer":
            mono[eid] = v
        elif k == "afdb_complex":
            ac = [a for a in r["accs"].split(";") if a]
            st_ = [int(float(x)) for x in r.get("stoich", "").split(";") if x not in ("",)] or [1] * len(ac)
            chain_accs = [a for a, n in zip(ac, st_) for _ in range(n)] if len(st_) == len(ac) else ac
            cplx.append((eid, v, chain_accs))
        elif k == "pdb":
            pdbs.append((eid, v, asm, parse_chain_map(r.get("chain_map", "")),
                         tuple(c for c in str(r.get("keep_nucleic", "")).split(",") if c), r.get("orient") or "auto"))
        elif k == "curated":
            curated.append((eid, v))
        else:
            status[eid] = dict(status="error", note=f"unknown struct_src '{r['struct_src']}'")
    log(f"unified library: {len(mono)} monomers, {len(cplx)} AF complexes, {len(pdbs)} PDB assemblies, {len(curated)} curated")
    fidx = U.tar_fragment_index(tar, _path(cfg, bdir, uc["afdb_fragment_index"])) if uc.get("afdb_fragment_index") else {}
    _, s1 = build_monomers(mono, tar, idx, feats, P, nproc, lib, fidx=fidx); status.update(s1)
    if cplx:
        dirs = [_path(cfg, bdir, d) for d in uc.get("afdb_complex_dirs", [])]
        _, s2 = build_af_complexes(sorted(set((a, b, tuple(c)) for a, b, c in cplx)), dirs, feats, P, nproc, lib)
        status.update(s2)
    if pdbs:
        dedup = {p[0]: p for p in pdbs}
        _, s3 = build_pdb(list(dedup.values()), _path(cfg, bdir, uc["pdb_dir"]), sf, feats, P, nproc, lib, tar=tar, idx=idx,
                          pdb_dirs_extra=[_path(cfg, bdir, d) for d in uc.get("pdb_dirs_extra", [])])
        status.update(s3)
    for eid, v in curated:
        f = os.path.join(_path(cfg, bdir, uc["curated"]), f"{v}.npz")
        if not os.path.exists(f):
            status[eid] = dict(status="no_model", note=f"curated {f} missing"); continue
        z = np.load(f)
        b = z["beads"].astype(np.float32)
        arr = {k: np.zeros((0, 3) if k in ("blob_c", "coarse_xyz") else 0, np.float32) for k in U.ARRAY_KEYS}
        arr.update(beads=b, kind=z["kind"].astype(np.int8) if "kind" in z.files else np.zeros(len(b), np.int8),
                   chain=np.zeros(len(b), np.int16), resnum=np.zeros(len(b), np.int32), plddt=-np.ones(len(b), np.float32),
                   tm=np.zeros(len(b), bool), st_c=z["st_c"].astype(np.float32), st_r=z["st_r"].astype(np.float32),
                   frame_R=np.eye(3, dtype=np.float32), frame_t=np.zeros(3, np.float32))
        lib.add(dict(arrays=arr, meta=dict(id=eid, src=f"curated:{v}", cls="curated", membrane=str(z["membrane"]) if "membrane" in z.files else "",
                                           n_explicit=len(b), n_res=len(b), n_spheres=len(z["st_r"]), status="ok")))
        status[eid] = dict(status="built", note=f"curated {f} md5 {_md5(f)}")
    lib.write(os.path.join(out, "library"))
    lib.write_pack_trees(out)
    rows = []
    for r in S.to_dict("records"):
        k, eid = row_entry[r["ing_id"]]
        s = status.get(eid, dict(status="missing", note=""))
        m = lib.E[eid]["meta"] if eid in lib else {}
        rows.append(dict(ing_id=r["ing_id"], kind=r.get("kind", ""), struct_src=r["struct_src"], entry=eid,
                         status=s["status"], cls=m.get("cls", ""), membrane=m.get("membrane", ""), note=s["note"]))
    L = pd.DataFrame(rows)
    L.to_csv(os.path.join(out, "species_ledger.tsv"), sep="\t", index=False)
    meta = dict(mode="unified", preset=uc.get("preset", "unified_v1"), params={k: (list(v) if isinstance(v, tuple) else v) for k, v in P.items()},
                inputs={k: dict(path=_path(cfg, bdir, uc[k]), md5=_md5(_path(cfg, bdir, uc[k])) if os.path.isfile(_path(cfg, bdir, uc[k])) else None)
                        for k in ("species", "afdb_tar", "features", "sifts") if uc.get(k)},
                entries=len(lib), status=L.status.value_counts().to_dict(), time_s=round(time.time() - t0, 1))
    json.dump(meta, open(os.path.join(out, "library_meta.json"), "w"), indent=1)
    from . import access                                 # the stage's declared output: references into the packed library
    n = access.write_manifest(bdir)
    log(f"unified library: {len(lib)} entries, {meta['status']}, {meta['time_s']} s; library_manifest.tsv {n} rows")


# ------------------------------------------------------------------ CLI
def main(argv):
    import argparse
    import pandas as pd
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["monomers", "complexes"])
    ap.add_argument("--tar"); ap.add_argument("--index"); ap.add_argument("--fragment-index"); ap.add_argument("--features", required=True)
    ap.add_argument("--accs", help="TSV id, acc (monomers)"); ap.add_argument("--rows", help="TSV id, model, accs (complexes)")
    ap.add_argument("--dirs", default=""); ap.add_argument("--out", required=True); ap.add_argument("--nproc", type=int, default=16)
    a = ap.parse_args(argv)
    t0 = time.time()
    if a.what == "monomers":
        A = pd.read_csv(a.accs, sep="\t", dtype=str)
        want = dict(zip(A["id"], A["acc"]))
        idx = U.tar_index(a.tar, a.index)
        fidx = U.tar_fragment_index(a.tar, a.fragment_index) if a.fragment_index else {}
        feats = U.load_features(a.features, set(want.values()))
        lib, st = build_monomers(want, a.tar, idx, feats, nproc=a.nproc, fidx=fidx)
    else:
        R = pd.read_csv(a.rows, sep="\t", dtype=str)
        accs = {x for s in R["accs"] for x in s.split(";")}
        feats = U.load_features(a.features, accs)
        lib, st = build_af_complexes([(i, m, s.split(";")) for i, m, s in zip(R["id"], R["model"], R["accs"])],
                                     a.dirs.split(","), feats, nproc=a.nproc)
    lib.write(a.out)
    lib.write_pack_trees(os.path.dirname(a.out) or ".", tag=os.path.basename(a.out))
    pd.DataFrame([dict(id=k, **v) for k, v in sorted(st.items())]).to_csv(a.out + "_status.tsv", sep="\t", index=False)
    import collections
    log(f"{a.what}: {len(lib)} entries; status {dict(collections.Counter(v['status'] for v in st.values()))}; {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(sys.argv[1:])
