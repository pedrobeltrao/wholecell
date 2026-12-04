"""Library mode `unified` (preset unified_v1; next build, both cells): the structure library from the assembly stage's
species table, built by wholecell/library/unified.py and written PACKED into <bdir>/library/packed/:

    library.npz / library.tsv.gz      every entry (PackedLib: concatenated arrays + offsets; per-entry scalars)
    pack_trees_adaptive.npz, pack_meta.npz   packing trees (core tree + blobs) in the pack_shapes layout
    species_ledger.tsv                every species row: status (built | fallback | orient_failed | no_model | no_chains |
                                      no_residues | error), struct_src, library entry id, class, notes
    library_meta.json                 inputs (md5), preset, counts, timing
and <bdir>/library/library_manifest.tsv (species -> 'packed:<prefix>#<entry>' references; wholecell.library.access is the
reader of the pack, pre-placed, validation and export stages).

Config:
    library:
      mode: unified
      unified:
        preset: unified_v1             # wholecell.library.unified.PRESET (overrides: params: {...})
        assembly: <dir>                # default {build}/inventory/assembly: the assembly output (ingredients.csv +
                                       # inventory_v0_complexed.tsv) -> <bdir>/library/species_unified.tsv
                                       # (wholecell/library/species_table.py; the assembly contract is documented there)
                                       # assembly contract (one row per species; written by the unified assembly,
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
        species: <TSV>                 # instead of `assembly` (test builds): a builder table written by species_table.py
        afdb_tar: <frozen input>       # AFDB v6 proteome tar (monomers only; PDB assemblies are built from the deposited
                                       # chains alone: no AF grafting, membrane entries by the ordinary orientation rule,
                                       # unorientable -> orient_failed)
        afdb_tar_index: <json>         # accession -> (offset, size) of the F1 model (built once if missing)
        afdb_fragment_index: <json>    # accession -> fragment models (proteins > 2,700 residues; stitched; built once)
        features: <frozen input>       # UniProt REST table (wholecell.library.unified.load_features)
        afdb_complex_dirs: [<dir>, ...]  # AFDB complex models <modelEntityId>.cif.gz | .pdb (first hit wins); a frozen
                                       # input name with a `manifest` contributes exactly the listed files, md5-checked
                                       # when read (model_index); every file read is ledgered (species_ledger input_md5)
        pdb_dir: <RCSB assembly cache> # <ID>-assembly<N>.cif.gz
        pdb_dirs_extra: [<dir>, ...]   # further assembly folders (files fetched later), searched after pdb_dir
        sifts: <pdb_chain_uniprot.tsv.gz>
        curated: <dir>                 # TRANSITION (until the assembly writes no curated rows): curated:<id> entries =
                                       # <id>.npz of an old library folder (copied in, beads only)
        templates: [<id>, ...]         # pre-placed templates that are not assembly species (no copies; e.g. Jurkat
                                       # MT_TUBA1B-TUBB4B, F_ACTB): rows kind template, struct_src curated:<id>
                                       # (composite:<base> when listed in composites)
        no_blobs: {<species>: {<accession>: [[first, last], ...]}}
                                       # PDB entries: unobserved residues of these UniProt ranges get no blob (residues
                                       # another pre-placed structure represents; yeast NPC: the FG segments the FG mesh
                                       # threads, so their excluded volume is counted once). Entry meta n_unbuilt.
        frames: {<species>: <reference npz>}
                                       # the entry is moved rigidly into the frame of the reference file (C-alphas of the
                                       # same structure keyed by (accession, copy, residue); exact superposition,
                                       # unified.fit_reference; e.g. the nucleosome into the 1KX5 frame of the frozen
                                       # chromatin). Entry meta frame_ref (rms, shared residues).
        composites: {<template>: {base: <species>, add: <reference npz>}}
                                       # template entry = the base species' entry + the reference file's add_xyz beads
                                       # carried into the base frame by the same superposition (base beads first; e.g.
                                       # yeast ribosome_80S_RAC = ribosome_80S + the RAC beads; unified.composite_entry)
        nproc: 16

Reuse: library_meta.json records input_hash (input_hash(): species table content, builder parameters, resolved config,
frozen-input checksums / manifests); an existing library is reused only for the same hash, otherwise the stage fails
(write-once outputs: new build id).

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


MODEL_EXT = (".cif.gz", ".cif", ".pdb", ".pdb.gz")


def model_path(dirs, mid):
    """first file <dir>/<mid><ext> of the folders (no manifest: the listing decides)"""
    for d in dirs:
        for ext in MODEL_EXT:
            p = os.path.join(d, mid + ext)
            if os.path.exists(p):
                return p
    return None


def model_index(cfg, bdir, names):
    """{model id: (path, md5)} of the AFDB complex-model folders `names` (frozen input names or paths), first folder
    wins. A frozen input with a `manifest` (file, md5 [, bytes]) contributes exactly the files listed there (files
    fetched later into the same folder are not read until the manifest is updated: frozen inputs); a folder without a
    manifest contributes its listing (md5 None: computed when the file is read and written to the ledger)."""
    from .build import _path
    from .stage import read_manifest
    fi = cfg.get("frozen_inputs") or {}
    out = {}
    for n in names:
        d = _path(cfg, bdir, n)
        man = (fi.get(n) or {}).get("manifest") if isinstance(n, str) else None
        if man:
            rows = [(r["file"], r["md5"]) for r in read_manifest(man)]
        else:
            rows = [(f, None) for f in sorted(os.listdir(d)) if f.endswith(MODEL_EXT)] if os.path.isdir(d) else []
        for f, m in rows:
            mid = next((f[:-len(e)] for e in MODEL_EXT if f.endswith(e)), None)
            if mid is not None and mid not in out:
                out[mid] = (os.path.join(d, f), m)
    return out


def _checked(path, md5):
    """md5 of a file read by the builder; raises if it differs from the manifest's"""
    m = _md5(path)
    if md5 and m != md5:
        raise ValueError(f"{os.path.basename(path)}: md5 {m} differs from the manifest ({md5})")
    return m


def _cplx(job):
    ident, mid, accs = job
    try:
        if _G.get("models") is not None:
            p, m5 = _G["models"].get(mid, (None, None))
        else:
            p, m5 = model_path(_G["dirs"], mid), None
        if p is None:
            return ident, None, dict(status="no_model", note=f"model {mid} not found")
        m5 = _checked(p, m5)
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
            return ident, None, dict(status=info.get("status", "error"), note=json.dumps(info.get("orient", info))[:300], input_md5=m5)
        return ident, e, dict(status="built", note="", input_md5=m5)
    except Exception as ex:  # noqa: BLE001
        return ident, None, dict(status="error", note=f"{type(ex).__name__}: {ex}"[:300])


def _pdb(job):
    ident, pdb, asm, chain_map, match_copies, keep_nuc, orient = job[:7]
    no_blobs = job[7] if len(job) > 7 else None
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
        m5 = _md5(p)                                      # shared append-only caches: the md5 of what was read is ledgered
        e, info = U.build_pdb_assembly(p, pdb, chain_map, _G["feats"], _G["sifts"], P=_G["P"], ident=ident,
                                       keep_nucleic=keep_nuc, orient=orient, match_copies=match_copies, no_blobs=no_blobs)
        if e is None:
            return ident, None, dict(status=info.get("status", "error"), note=json.dumps(info.get("orient", info))[:300], input_md5=m5)
        return ident, e, dict(status="built", note="", input_md5=m5)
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


def build_af_complexes(rows, dirs, feats, P=U.PRESET, nproc=16, lib=None, models=None):
    """rows: [(entry id, modelEntityId, [acc per chain])]; models: model_index() (else the folders' listing)"""
    _G.update(dirs=list(dirs), feats=feats, P=P, models=models)
    lib = lib if lib is not None else U.PackedLib()   # an empty PackedLib is falsy (__len__)
    return lib, run_jobs(_cplx, rows, nproc, lib, "AF complexes")


def build_pdb(rows, pdb_dir, sifts_df, feats, P=U.PRESET, nproc=16, lib=None, pdb_dirs_extra=()):
    """rows: [(entry id, pdb, assembly, {chain: acc}, match_copies, keep_nucleic, orient[, no_blobs {acc: [(a, b)]}])];
    pdb_dirs_extra: further assembly-file folders searched after pdb_dir"""
    _G.update(pdb_dir=pdb_dir, sifts=sifts_df, feats=feats, P=P, pdb_dirs_extra=list(pdb_dirs_extra))
    lib = lib if lib is not None else U.PackedLib()   # an empty PackedLib is falsy (__len__)
    return lib, run_jobs(_pdb, rows, nproc, lib, "PDB assemblies")


def apply_frames(cfg, bdir, uc, lib, row_entry, status):
    """library.unified.frames / composites (docstring) on the built entries, in place; ledger notes. A species of frames
    that was not built is left alone (its status says why); a composite whose base was not built is status no_model."""
    from .build import _path
    for sp, f in sorted((uc.get("frames") or {}).items()):
        eid = row_entry.get(sp, (None, None))[1]
        if eid is None or eid not in lib:
            continue
        z = np.load(_path(cfg, bdir, f), allow_pickle=False)
        e, info = U.framed_entry(lib.E[eid], z, os.path.basename(f))
        lib.add(e)
        status[eid] = dict(status[eid], note=(status[eid].get("note", "") + f"; frame {os.path.basename(f)} rms {info['rms_nm']} nm "
                                              f"on {info['shared']} residues").lstrip("; "))
        log(f"frame {sp} ({eid}) -> {info['ref_structure']} frame of {os.path.basename(f)}: {info['shared']} residues, rms {info['rms_nm']} nm")
    for t, c in sorted((uc.get("composites") or {}).items()):
        if t not in row_entry:
            continue
        beid = row_entry.get(c["base"], (None, None))[1]
        if beid is None or beid not in lib:
            status[t] = dict(status="no_model", note=f"composite base {c['base']} not built"); continue
        z = np.load(_path(cfg, bdir, c["add"]), allow_pickle=False)
        e, info = U.composite_entry(lib.E[beid], z, t, os.path.basename(c["add"]))
        lib.add(e)
        status[t] = dict(status="built", note=f"composite {c['base']} + {info['n_added']} beads of {os.path.basename(c['add'])} "
                                              f"(rms {info['rms_nm']} nm on {info['shared']} residues)", input_md5=_md5(_path(cfg, bdir, c["add"])))
        log(f"composite {t} = {c['base']} ({beid}, {info['n_base']} beads) + {info['n_added']} beads: rms {info['rms_nm']} nm on "
            f"{info['shared']} residues; added beads within 0.5 nm of the base: {info['added_within_0p5nm']}")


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


def input_hash(cfg, bdir, uc, P, sp_file):
    """sha256 of what the library is built from: the species table (content), the builder parameters, the
    library.unified config with its paths resolved (nproc excluded: it never changes results) and the checksums /
    manifests of the frozen inputs it names. Reuse of an existing library requires the same hash."""
    from .build import _path
    fi = cfg.get("frozen_inputs") or {}
    names = [v for k, v in uc.items() if isinstance(v, str)] + [x for v in uc.values() if isinstance(v, list) for x in v]
    frozen = {n: {k: fi[n].get(k) for k in ("path", "md5", "sha256", "manifest")} for n in sorted(set(names)) if n in fi}
    for n, f in frozen.items():
        if f.get("manifest") and os.path.isfile(f["manifest"]):
            f["manifest_md5"] = _md5(f["manifest"])
    refs = {k: _md5(_path(cfg, bdir, v)) for k, v in sorted((uc.get("frames") or {}).items())}
    refs.update({k: _md5(_path(cfg, bdir, v["add"])) for k, v in sorted((uc.get("composites") or {}).items())})
    doc = dict(species_md5=_md5(sp_file), refs=refs, params={k: (list(v) if isinstance(v, tuple) else v) for k, v in P.items()},
               config={k: (_path(cfg, bdir, v) if isinstance(v, str) and k not in ("preset",) else v)
                       for k, v in uc.items() if k != "nproc"}, frozen=frozen)
    return hashlib.sha256(json.dumps(doc, sort_keys=True, default=str).encode()).hexdigest()


def run(cfg, bdir, step=None, nproc=None, **kw):
    """library.mode unified: every species of the species table (assembly contract) -> packed library + ledger"""
    import pandas as pd
    from .build import _path
    lc = cfg["library"]; uc = lc.get("unified") or {}
    P = dict(U.PRESET); P.update(uc.get("params") or {})
    out = os.path.join(bdir, "library", "packed")
    # species table: this build's assembly output (species_table.py) or, for test builds, an explicit table
    sp_file = _path(cfg, bdir, uc["species"]) if uc.get("species") else os.path.join(bdir, "library", "species_unified.tsv")
    if not uc.get("species"):
        from . import species_table
        species_table.write(cfg, bdir, sp_file, log=log)
    key = input_hash(cfg, bdir, uc, P, sp_file)
    if os.path.exists(os.path.join(out, "library_meta.json")):
        old = json.load(open(os.path.join(out, "library_meta.json"))).get("input_hash")
        if old != key:                                   # reuse only for the same inputs (write-once outputs otherwise)
            raise RuntimeError(f"{out} was built from other inputs (input_hash {old} != {key}); use a new build id")
        from . import access
        if not access.has_manifest(bdir):
            access.write_manifest(bdir)
        print(f"unified library exists for the same inputs (input_hash {key[:12]}), step skipped", flush=True)
        return
    os.makedirs(out, exist_ok=True)
    nproc = int(nproc or uc.get("nproc", 16))
    t0 = time.time()
    S = pd.read_csv(sp_file, sep="\t", dtype=str, keep_default_na=False)
    comp = uc.get("composites") or {}
    tpl = [t for t in (uc.get("templates") or []) if t not in set(S.ing_id)]
    if tpl:                                              # pre-placed templates (no copies): curated entries of the same folder
        S = pd.concat([S, pd.DataFrame(dict(ing_id=tpl, kind="template", struct_src=[
            f"composite:{comp[t]['base']}" if t in comp else f"curated:{t}" for t in tpl]))], ignore_index=True).fillna("")
        log(f"{len(tpl)} pre-placed templates (library.unified.templates, copied from library.unified.curated)")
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
        eid = r["ing_id"] if k == "composite" else entry_id(k, v, asm)
        if k == "pdb":
            cm = parse_chain_map(r.get("chain_map", ""))   # contract: every chain to build listed (exact names)
            if not cm:                                    # TRANSITION (assembly outputs before rev. 2026-12-03): every SIFTS
                ra = {a for a in str(r.get("accs", "")).split(";") if a}   # chain of the row's accessions, copies follow
                s_ = sf[sf.PDB == v.lower()]
                cm = {c: a for c, a in zip(s_.CHAIN, s_.SP_PRIMARY) if a in ra}
                r["chain_map"] = "*" + ",".join(f"{c}={a}" for c, a in sorted(cm.items()))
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
            nb = {a: [tuple(x) for x in v] for a, v in ((uc.get("no_blobs") or {}).get(r["ing_id"]) or {}).items()}
            pdbs.append((eid, v, asm, parse_chain_map(r.get("chain_map", "").lstrip("*")), r.get("chain_map", "").startswith("*"),
                         tuple(c for c in str(r.get("keep_nucleic", "")).split(",") if c), r.get("orient") or "auto", nb))
        elif k == "curated":
            curated.append((eid, v))
        elif k == "composite":
            pass                                          # built from its base entry after the builds (composites)
        else:
            status[eid] = dict(status="error", note=f"unknown struct_src '{r['struct_src']}'")
    log(f"unified library: {len(mono)} monomers, {len(cplx)} AF complexes, {len(pdbs)} PDB assemblies, {len(curated)} curated")
    fidx = U.tar_fragment_index(tar, _path(cfg, bdir, uc["afdb_fragment_index"])) if uc.get("afdb_fragment_index") else {}
    _, s1 = build_monomers(mono, tar, idx, feats, P, nproc, lib, fidx=fidx); status.update(s1)
    if cplx:
        names = uc.get("afdb_complex_dirs", [])
        models = model_index(cfg, bdir, names)
        log(f"AFDB complex models: {len(models)} files in {len(names)} folders (manifests: "
            f"{sum(1 for n in names if ((cfg.get('frozen_inputs') or {}).get(n) or {}).get('manifest'))})")
        _, s2 = build_af_complexes(sorted(set((a, b, tuple(c)) for a, b, c in cplx)), [], feats, P, nproc, lib, models=models)
        status.update(s2)
    if pdbs:
        dedup = {}
        for p in pdbs:                                    # one entry per id: species sharing it must agree on no_blobs
            if p[0] in dedup and dedup[p[0]][7] != p[7]:
                raise ValueError(f"library.unified.no_blobs: species of entry {p[0]} disagree")
            dedup[p[0]] = p
        _, s3 = build_pdb(list(dedup.values()), _path(cfg, bdir, uc["pdb_dir"]), sf, feats, P, nproc, lib,
                          pdb_dirs_extra=[_path(cfg, bdir, d) for d in uc.get("pdb_dirs_extra", [])])
        status.update(s3)
    for eid, v in curated:                              # transition: curated entries copied from an old library folder
        f = os.path.join(_path(cfg, bdir, uc["curated"]), f"{v}.npz") if uc.get("curated") else "(library.unified.curated not set)"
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
        status[eid] = dict(status="built", note=f"curated {f}", input_md5=_md5(f))
    apply_frames(cfg, bdir, uc, lib, row_entry, status)
    lib.write(os.path.join(out, "library"))
    lib.write_pack_trees(out)
    rows = []
    for r in S.to_dict("records"):
        k, eid = row_entry[r["ing_id"]]
        s = status.get(eid, dict(status="missing", note=""))
        m = lib.E[eid]["meta"] if eid in lib else {}
        rows.append(dict(ing_id=r["ing_id"], kind=r.get("kind", ""), struct_src=r["struct_src"], entry=eid,
                         status=s["status"], cls=m.get("cls", ""), membrane=m.get("membrane", ""), note=s["note"],
                         input_md5=s.get("input_md5") or ""))
    L = pd.DataFrame(rows)
    L.to_csv(os.path.join(out, "species_ledger.tsv"), sep="\t", index=False)
    meta = dict(mode="unified", preset=uc.get("preset", "unified_v1"), input_hash=key, species_table=sp_file, params={k: (list(v) if isinstance(v, tuple) else v) for k, v in P.items()},
                inputs={k: dict(path=_path(cfg, bdir, uc[k]),
                              md5=((cfg.get("frozen_inputs") or {}).get(uc[k]) or {}).get("md5")    # declared (checked by the frozen stage)
                              or (_md5(_path(cfg, bdir, uc[k])) if os.path.isfile(_path(cfg, bdir, uc[k])) else None))
                        for k in ("afdb_tar", "features", "sifts") if uc.get(k)} | {"species": dict(path=sp_file, md5=_md5(sp_file))},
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
