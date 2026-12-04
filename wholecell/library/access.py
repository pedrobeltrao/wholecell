"""One reader for the structure library of a build, whatever its layout (plan part C, next build 2026-12-03).

Two layouts:
  per-file   (library.mode frozen | build; v10 / v9 and older): <bdir>/library/library_manifest.tsv (species, path, ...)
             -> one npz per species (beads, kind, st_c, st_r, membrane, ...)
  packed     (library.mode unified, preset unified_v1): <bdir>/library/packed/library.npz + library.tsv.gz (one entry per
             structure: concatenated arrays + offsets; per-entry scalars) and species_ledger.tsv (ing_id -> entry)

Stages ask for a {species: reference} map (`manifest(bdir)`) and open a reference with `load(ref)`; a reference is a
file path (per-file layout: `load` = np.load) or 'packed:<prefix>#<entry id>' (packed layout: a read-only mapping with
the per-file npz keys: beads, kind, chain, resnum, tm, st_c, st_r, ... plus 'src' and, for membrane entries,
'membrane'; `.files` lists the keys, so code written for np.load works unchanged). A build with a library_manifest.tsv
keeps the per-file layout (old builds read exactly as before); a build with only library/packed/ uses the packed one.

`load_named(lib_dir, name)` is the same for the folder-style readers of the validation / export stages: lib_dir is a
folder (<name>.npz files, as before) or 'packed:<prefix>' (the name is an ing_id of the species ledger or an entry id).

The packed arrays are read once per process and kept (forked workers share them); entries are views into them.
"""
from __future__ import annotations

import os

import numpy as np

PREFIX = "packed:"
_CACHE = {}


def packed_prefix(bdir):
    """<bdir>/library/packed/library if this build has a packed (unified) library, else None"""
    p = os.path.join(bdir, "library", "packed", "library")
    return p if os.path.exists(p + ".npz") else None


def has_manifest(bdir):
    return os.path.exists(os.path.join(bdir, "library", "library_manifest.tsv"))


class _Packed:
    """arrays of one packed library (lazy per array key) + the entry table + the species ledger"""

    def __init__(self, prefix):
        import pandas as pd
        from .unified import ARRAY_KEYS
        self.prefix = prefix
        self.z = np.load(prefix + ".npz", allow_pickle=False)
        self.ids = [str(i) for i in self.z["ids"]]
        self.pos = {i: k for k, i in enumerate(self.ids)}
        self.keys = [k for k in ARRAY_KEYS if k in self.z.files]
        self._arr = {}
        M = pd.read_csv(prefix + ".tsv.gz", sep="\t", keep_default_na=False, dtype=str)
        self.src = dict(zip(M["id"], M["src"]))
        self.memb = dict(zip(M["id"], M["membrane"]))
        self.accs = dict(zip(M["id"], M["accs"])) if "accs" in M.columns else {}
        led = os.path.join(os.path.dirname(prefix), "species_ledger.tsv")
        self.entry_of = {}
        if os.path.exists(led):
            L = pd.read_csv(led, sep="\t", keep_default_na=False, dtype=str)
            L = L[L.entry.isin(self.pos)]
            self.entry_of = dict(zip(L.ing_id, L.entry))

    def arr(self, k):
        if k not in self._arr:
            self._arr[k] = (self.z[k], self.z[k + "__off"])
        return self._arr[k]

    def resolve(self, name):
        """entry id of a species name (ing_id of the ledger, else an entry id), or None"""
        e = self.entry_of.get(name)
        if e is not None:
            return e
        return name if name in self.pos else None


def packed(prefix):
    if prefix not in _CACHE:
        _CACHE[prefix] = _Packed(prefix)
    return _CACHE[prefix]


class Entry:
    """one packed entry with the per-file npz interface (mapping + .files; usable as a context manager)"""

    def __init__(self, P, eid):
        self.P, self.eid, self.k = P, eid, P.pos[eid]
        self.files = list(P.keys) + ["src"] + (["membrane"] if P.memb.get(eid) else [])

    def __getitem__(self, key):
        if key == "src":
            return np.array(self.P.src.get(self.eid, ""))
        if key == "membrane":
            m = self.P.memb.get(self.eid)
            if not m:
                raise KeyError("membrane")
            return np.array(m)
        if key not in self.P.keys:
            raise KeyError(key)
        v, o = self.P.arr(key)
        return v[o[self.k]:o[self.k + 1]]

    def __contains__(self, key):
        return key in self.files

    def get(self, key, default=None):
        return self[key] if key in self.files else default

    def keys(self):
        return list(self.files)

    def close(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def ref(prefix, eid):
    return f"{PREFIX}{prefix}#{eid}"


def is_packed(r):
    return isinstance(r, str) and r.startswith(PREFIX)


def load(r):
    """np.load of a per-file reference, or the packed Entry of a 'packed:<prefix>#<entry>' reference"""
    if is_packed(r):
        prefix, _, eid = r[len(PREFIX):].rpartition("#")
        return Entry(packed(prefix), eid)
    return np.load(r)


def chain_accs(r):
    """UniProt accession of every chain index of a packed entry (the entry table's `accs`, ';'-separated in chain
    order; '' for nucleic-acid chains and for entries without chain accessions, e.g. curated copies); None for a
    per-file reference (per-file npz entries carry no chain accessions)"""
    if not is_packed(r):
        return None
    prefix, _, eid = r[len(PREFIX):].rpartition("#")
    a = packed(prefix).accs.get(eid, "")
    return np.array(a.split(";") if a else [], dtype=object)


def manifest(bdir, npz_only=True):
    """{species: reference} of the build's library: library_manifest.tsv when present (npz files and packed
    references; every row unless npz_only), else the packed library itself (packed_manifest)"""
    import pandas as pd
    if has_manifest(bdir):
        L = pd.read_csv(os.path.join(bdir, "library", "library_manifest.tsv"), sep="\t")
        if npz_only:
            L = L[L.path.str.endswith(".npz") | L.path.str.startswith(PREFIX)]
        return dict(zip(L.species, L.path))
    return packed_manifest(bdir)


def packed_manifest(bdir):
    """{species: packed reference}: every built species row of the species ledger, plus each entry id as a name of its
    own when no species uses that name"""
    prefix = packed_prefix(bdir)
    if prefix is None:
        raise FileNotFoundError(f"{bdir}/library: neither library_manifest.tsv nor packed/library.npz")
    P = packed(prefix)
    out = {s: ref(prefix, e) for s, e in P.entry_of.items()}
    for e in P.ids:
        out.setdefault(e, ref(prefix, e))
    return out


def write_manifest(bdir):
    """<bdir>/library/library_manifest.tsv (species, path = packed reference, md5 = entry signature, origin) of a
    packed library: the library stage's declared output (workflow), read back by manifest()"""
    P = packed(packed_prefix(bdir))
    rows = sorted(packed_manifest(bdir).items())
    sig = {}
    import pandas as pd
    M = pd.read_csv(P.prefix + ".tsv.gz", sep="\t", keep_default_na=False, dtype=str)
    sig = dict(zip(M["id"], M["sig"]))
    out = os.path.join(bdir, "library", "library_manifest.tsv")
    tmp = out + f".tmp{os.getpid()}"
    with open(tmp, "w") as f:
        f.write("species\tpath\tmd5\torigin\n")
        for s, r in rows:
            e = r.rpartition("#")[2]
            f.write(f"{s}\t{r}\t{sig.get(e, '')}\tunified\n")
    os.replace(tmp, out)
    return len(rows)


def lib_dir(bdir):
    """folder-style library location for load_named: 'packed:<prefix>' for a build with a packed library and no
    per-file folder (library/lib), else None"""
    if packed_prefix(bdir) and not os.path.isdir(os.path.join(bdir, "library", "lib")):
        return PREFIX + packed_prefix(bdir)
    return None


def load_named(lib_dir_, name):
    """library entry `name` of a folder (np.load(<dir>/<name>.npz)) or of 'packed:<prefix>'; None when missing"""
    if is_packed(lib_dir_):
        P = packed(lib_dir_[len(PREFIX):])
        e = P.resolve(name)
        return Entry(P, e) if e is not None else None
    f = os.path.join(lib_dir_, f"{name}.npz")
    return np.load(f) if os.path.exists(f) else None


def entry_masses(bdir):
    """{species (ing_id of the species ledger) and entry id: mass_kda} of the packed library of a build ({} for a
    per-file library or entries without a mass)"""
    import pandas as pd
    pre = packed_prefix(bdir)
    if pre is None:
        return {}
    M = pd.read_csv(pre + ".tsv.gz", sep="\t", keep_default_na=False, dtype=str)
    m = {}
    for i, x in zip(M["id"], M["mass_kda"]):
        if x not in ("", "nan"):
            m[i] = float(x)
        else:                                             # curated copies without a mass: 110 Da per amino-acid bead,
            k = load(ref(pre, i))["kind"]                 # 330 Da per nucleotide bead (the builder's constants)
            m[i] = (110.0 * int((k == 0).sum()) + 330.0 * int((k != 0).sum())) / 1e3
    led = os.path.join(os.path.dirname(pre), "species_ledger.tsv")
    if os.path.exists(led):
        L = pd.read_csv(led, sep="\t", keep_default_na=False, dtype=str)
        m.update({s: m[e] for s, e in zip(L.ing_id, L.entry) if e in m})
    return m
