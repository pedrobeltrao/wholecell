"""Compare two build folders by CONTENT, ignoring what legitimately differs between two builds of the same cell.

    python scripts/ci_compare_builds.py <build A> <build B> [--out result.json] [--strict]

Used by scripts/ci_testcell.sh for (1) determinism: the same commit built with 8 and 4 workers must be identical, and
(2) refactor checks: a commit that should not change outputs is compared with the previous CI build.
Exit code 0 = identical content, 1 = differences (listed in the json), 2 = usage error. Known run-to-run variable files
(STOCHASTIC) that differ are listed in their own section ("stochastic") and do not count as differences.

What is ignored, and why (every rule is listed here, nothing else is normalised):
  - folders/files that describe the run, not the cell: logs/, _code/, .snakemake/, _smk/, snakemake.log, launch.log,
    BUILD_STAMP.json, and the checksum lists MANIFEST.tsv / MANIFEST.sha256 (they hash the files compared here);
  - the build id, build folder and code commit wherever they appear in text (replaced by placeholders);
  - wall-clock fields: JSON keys in TIME_KEYS, TSV columns in TIME_COLUMNS, the last column of pack/pack_log.tsv
    (whose rows are also sorted: they are written in worker completion order);
  - in non-strict mode only, export/web/encode_check.json max_shard_mb may differ by up to 0.001 MB because it is
    rounded to 0.001 MB and records the largest encoded shard; all other fields remain exact;
  - YCT2 tiles (docs/reference/tile_format_v2.md): header word 15 = build_tag (bytes 60-63 of each tile), and in
    tiles/index.json the build_tag and the per-tile offset / gzip size / crc32 that follow from it;
  - renamed stages (A0c, "prepass" -> "preplaced"): a build made before a rename is compared with a newer one through
    the alias map wholecell.build.LEGACY_NAMES. File paths are matched in the old names (preplaced/... = prepass/...,
    pack/preplaced_pos.npy = pack/prepass_pos.npy, ...), and in text content (JSON, TSV, string arrays) each new name
    of the map is replaced by its old name before comparing (so a config key or path `preplaced` = `prepass`). The
    result lists the paths matched this way ("aliased").
  - links: a link is compared by the content it points to. A dangling absolute link into the build's own former
    folder (a moved or deposited build: older yeast builds link engine/root/cell_meshes.npz -> <build>/_code/...) is
    resolved against the build's current folder; one that still cannot be resolved is compared by its target text.
Not with --strict (the rules of the script before 2026-11-30; links are still resolved):
  - numba caches (numba_cache/: compiled per machine and Python version) and every *.log file;
  - .gz files are compared by their decompressed content (the gzip header holds the compression time), then as JSON
    or text when the inner name says so (YCT2 tiles: build_tag zeroed as above);
  - JSON: keys in TIME_KEYS_MORE or matching TIME_KEY_RE (dates, runtimes, timing_s blocks, host, build ids), whole-string
    date / timestamp values, the build's former folders (BUILD_STAMP.json / launch.log build_dir, real path) as
    build identity; NaN equals NaN;
  - .npz: a string array named `sig` whose elements are all "<id>:<integer>" (file signatures with a modification
    time, e.g. yc3d/pack_trees_15.npz) is compared by the ids only;
  - STOCHASTIC: the yeast GPU Brownian-dynamics diffusion validation (float atomicAdd / cp.add.at summation order
    changes between runs; docs/REBUILD.md section 6): reported under "stochastic", not as differences.
"""
import argparse
import fnmatch
import json
import math
import os
import re
import sys
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from wholecell.build import LEGACY_NAMES, legacy_rel  # noqa: E402

ALIAS_TEXT = sorted(LEGACY_NAMES.items(), key=lambda kv: len(kv[0]), reverse=True)   # longest first

SKIP_DIRS = {"logs", "_code", ".snakemake", "_smk"}
SKIP_FILES = {"exit.status", "snakemake.log", "launch.log", "BUILD_STAMP.json", "MANIFEST.tsv", "MANIFEST.sha256"}
TIME_KEYS = {"seconds", "finished", "started", "wall_s", "elapsed_s", "stamp_sha256", "created", "build_tag"}
TIME_COLUMNS = {"s", "seconds", "wall_s", "elapsed_s"}
YCT2_TAG_BYTES = slice(60, 64)          # header word 15 (u32 little endian) = first 4 bytes of sha256(build_id)
INDEX_VOLATILE_COLS = (4, 5, 12)        # tiles rows: off, gz_bytes, crc32
# not with --strict
SKIP_DIRS_MORE = {"numba_cache"}
TIME_KEYS_MORE = {"date", "timestamp", "timing_s", "timings", "runtime_s", "time_s", "t0", "host", "hostname",
                  "build_id"}                                        # build_id: also the yeast engine's own (<date>-<time>-...)
TIME_KEY_RE = re.compile(r"^(.*_)?(wall|elapsed|runtime|timing)(_s|_sec|_seconds)?$|^(started|finished|created|generated)_at$")
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}([ T]\d{2}:\d{2}(:\d{2}(\.\d+)?)?(Z|[+-]\d{2}:?\d{2})?)?$")
SIG_RE = re.compile(r"^[^:]+:\d+$")
STOCHASTIC = {                          # canonical path pattern -> why (fnmatch; * also matches /)
    "engine/work/sweeps/*_mf.json": "yeast GPU BD crowding sweep (float atomicAdd order)",
    "engine/work/sweeps_multi/*": "yeast GPU BD pooled sweeps (float atomicAdd order)",
    "engine/work/validation/diffusion_benchmark.json": "yeast diffusion benchmark from the BD sweeps",
    "engine/work/validation/diffusion_benchmark.tsv": "yeast diffusion benchmark from the BD sweeps",
}


def stochastic(rel):
    return next((why for pat, why in STOCHASTIC.items() if fnmatch.fnmatch(rel, pat)), None)


def former_dirs(bdir):
    """folders this build was made in (BUILD_STAMP.json and launch.log build_dir), if not its current one"""
    out = set()
    stamp = os.path.join(bdir, "BUILD_STAMP.json")
    if os.path.exists(stamp):
        out.add(json.load(open(stamp)).get("build_dir") or "")
    launch = os.path.join(bdir, "launch.log")
    if os.path.exists(launch):
        out |= {ln.split(":", 1)[1].strip() for ln in open(launch, errors="replace") if ln.startswith("build_dir:")}
    here = {os.path.abspath(bdir), os.path.realpath(bdir)}
    return sorted((x.rstrip("/") for x in out if x and x.rstrip("/") not in here), key=len, reverse=True)


def build_identity(bdir, strict=False):
    """(string, placeholder) pairs that name this particular build: folder, id, commit (full and short); without strict
    also the real path and the folders it was built in (all folders -> one placeholder)"""
    out = [(os.path.abspath(bdir), "<BUILD_DIR>"), (os.path.basename(os.path.abspath(bdir)), "<BUILD_ID>")]
    if not strict:
        out += [(os.path.realpath(bdir), "<BUILD_DIR>")] + [(d, "<BUILD_DIR>") for d in former_dirs(bdir)]
    stamp = os.path.join(bdir, "BUILD_STAMP.json")
    if os.path.exists(stamp):
        s = json.load(open(stamp))
        out += [(s.get("commit", ""), "<COMMIT>"), (s.get("commit7", ""), "<COMMIT7>")]
    return sorted({x for x in out if x[0]}, key=lambda x: len(x[0]), reverse=True)   # longest first: folder before id


def list_files(bdir, strict=False):
    skip_dirs = SKIP_DIRS if strict else SKIP_DIRS | SKIP_DIRS_MORE
    files = []
    for root, dirs, names in os.walk(bdir):
        dirs[:] = sorted(d for d in dirs if d not in skip_dirs)
        for n in sorted(names):
            if n not in SKIP_FILES and (strict or not n.endswith(".log")):
                files.append(os.path.relpath(os.path.join(root, n), bdir))
    return files


def resolve(bdir, rel, former):
    """path to read for <bdir>/<rel>, following links; an absolute link target inside one of the build's former folders
    (or naming the build id as a folder) is moved to the current folder. None: a link that cannot be resolved"""
    p = os.path.join(bdir, rel)
    if os.path.exists(p):
        return p
    bid = os.sep + os.path.basename(os.path.abspath(bdir)) + os.sep
    for _ in range(40):                                              # link chains; no loops
        if not os.path.islink(p):
            return None
        t = os.readlink(p)
        t = t if os.path.isabs(t) else os.path.join(os.path.dirname(p), t)
        for f in former:
            if t == f or t.startswith(f + os.sep):
                t = os.path.abspath(bdir) + t[len(f):]
                break
        else:
            if bid in t:
                t = os.path.join(os.path.abspath(bdir), t.split(bid, 1)[1])
        if os.path.exists(t):
            return t
        p = t
    return None


def norm_text(text, ident):
    for s, ph in ident:
        text = text.replace(s, ph)
    for new, old in ALIAS_TEXT:                                      # renamed stages: new name -> old name
        text = text.replace(new, old)
    return text


def time_key(k, strict):
    return k in TIME_KEYS or (not strict and (k in TIME_KEYS_MORE or bool(TIME_KEY_RE.match(k))))


def drop_time_keys(obj, strict=True):
    if isinstance(obj, dict):
        return {k: drop_time_keys(v, strict) for k, v in obj.items() if not time_key(k, strict)}
    if isinstance(obj, list):
        return [drop_time_keys(v, strict) for v in obj]
    if not strict and isinstance(obj, float) and math.isnan(obj):
        return "NaN"                                                 # nan != nan
    if not strict and isinstance(obj, str) and DATE_RE.match(obj):
        return "<DATE>"
    return obj


def norm_json(path, ident, strict=True, text=None):
    obj = drop_time_keys(json.loads(norm_text(open(path).read() if text is None else text, ident)), strict)
    if os.path.basename(path) == "index.json" and isinstance(obj, dict) and obj.get("format") == "YCT2":
        obj["tiles"] = [[0 if i in INDEX_VOLATILE_COLS else v for i, v in enumerate(r)] for r in obj.get("tiles", [])]
    return obj


def equal_json(a, b, strict=False, key=None):
    """Compare normalized JSON, allowing only the rounded non-strict shard-size diagnostic."""
    if (not strict and key == "max_shard_mb" and isinstance(a, (int, float)) and not isinstance(a, bool)
            and isinstance(b, (int, float)) and not isinstance(b, bool)):
        return abs(a - b) <= 0.001000000001
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(equal_json(a[k], b[k], strict, k) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(equal_json(x, y, strict) for x, y in zip(a, b))
    return a == b


def norm_tsv(path, ident, text=None):
    rows = [ln.split("\t") for ln in norm_text(open(path).read() if text is None else text, ident).splitlines()]
    if path.endswith(os.path.join("pack", "pack_log.tsv")):          # no header; last column = seconds;
        return sorted(r[:-1] for r in rows)                          # rows are in worker completion order
    if not rows:
        return rows
    keep = [i for i, c in enumerate(rows[0]) if c not in TIME_COLUMNS]
    return [[r[i] for i in keep if i < len(r)] for r in rows]


def yct2_members(path):
    """decompressed gzip members of a YCT2 shard with the build_tag zeroed"""
    data, out = open(path, "rb").read(), []
    while data:
        d = zlib.decompressobj(31)
        raw = bytearray(d.decompress(data))
        if raw[:4] == b"YCT2":
            raw[YCT2_TAG_BYTES] = b"\0\0\0\0"
        out.append(bytes(raw))
        data = d.unused_data
    return out


def _sig(x):
    """file signatures "<id>:<mtime>" -> ids (only if every element has that form)"""
    flat = [str(s) for s in x.ravel()]
    if flat and all(SIG_RE.match(s) for s in flat):
        return np.array([s.rsplit(":", 1)[0] for s in flat]).reshape(x.shape)
    return x


def same_npz(pa, pb, ida, idb, strict=True):
    a, b = np.load(pa, allow_pickle=False), np.load(pb, allow_pickle=False)
    if sorted(a.files) != sorted(b.files):
        return False, f"keys differ: {sorted(set(a.files) ^ set(b.files))}"
    bad = []
    for k in a.files:
        x, y = a[k], b[k]
        if x.dtype.kind == "U" and y.dtype.kind == "U":
            x = np.vectorize(lambda s: norm_text(s, ida))(x) if x.size else x
            y = np.vectorize(lambda s: norm_text(s, idb))(y) if y.size else y
            if not strict and k == "sig":
                x, y = _sig(x), _sig(y)
        if x.shape != y.shape or not np.array_equal(x, y):
            bad.append(k)
    return (not bad), (f"arrays differ: {bad}" if bad else "")


TEXT_EXT = (".tsv", ".txt", ".yaml", ".csv")


def same_gz(pa, pb, inner, ida, idb):
    """gzip files by decompressed content (YCT2 build_tag zeroed), then as JSON / text by the inner extension"""
    da, db = yct2_members(pa), yct2_members(pb)
    if da == db:
        return True, "gzip content"
    ta, tb = b"".join(da).decode(errors="replace"), b"".join(db).decode(errors="replace")
    if inner == ".json":
        return equal_json(norm_json(pa[:-3], ida, False, ta), norm_json(pb[:-3], idb, False, tb), False), "gzip json content"
    if inner in TEXT_EXT:
        return norm_tsv(pa[:-3], ida, ta) == norm_tsv(pb[:-3], idb, tb), "gzip text content"
    return False, "gzip content differs"


def compare_file(rel, a, b, ida, idb, rel_b=None, strict=False, fa=(), fb=()):
    pa, pb = resolve(a, rel, fa), resolve(b, rel_b or rel, fb)
    if pa is None or pb is None:                                     # unresolvable links: compare the link text
        la = norm_text(os.readlink(os.path.join(a, rel)), ida) if pa is None else None
        lb = norm_text(os.readlink(os.path.join(b, rel_b or rel)), idb) if pb is None else None
        return la == lb, "dangling link" + ("" if la == lb else f" ({la} vs {lb})")
    if open(pa, "rb").read() == open(pb, "rb").read():
        return True, ""
    ext = os.path.splitext(rel)[1]
    try:
        if ext == ".json":
            return equal_json(norm_json(pa, ida, strict), norm_json(pb, idb, strict), strict), "json content"
        if ext in TEXT_EXT:
            return norm_tsv(pa, ida) == norm_tsv(pb, idb), "text content"
        if ext == ".npz":
            return same_npz(pa, pb, ida, idb, strict)
        if ext == ".parquet":
            import pandas as pd
            return pd.read_parquet(pa).equals(pd.read_parquet(pb)), "parquet content"
        if ext == ".bin" and open(pa, "rb").read(2) == b"\x1f\x8b":
            return yct2_members(pa) == yct2_members(pb), "YCT2 tiles"
        if ext == ".gz" and rel.endswith("index.json.gz"):
            return True, "gzip copy of index.json (compared there)"
        if ext == ".gz" and not strict:
            return same_gz(pa, pb, os.path.splitext(rel[:-3])[1], ida, idb)
    except Exception as exc:                                         # unreadable: report, never pass silently
        return False, f"could not compare ({type(exc).__name__}: {exc})"
    return False, "bytes differ"


def compare(a, b, strict=False):
    ida, idb = build_identity(a, strict), build_identity(b, strict)
    fda, fdb = former_dirs(a), former_dirs(b)
    ma = {legacy_rel(r): r for r in list_files(a, strict)}          # canonical (old) name -> path in that build
    mb = {legacy_rel(r): r for r in list_files(b, strict)}
    fa, fb = set(ma), set(mb)
    res = {"a": os.path.abspath(a), "b": os.path.abspath(b), "strict": strict,
           "only_in_a": sorted(ma[k] for k in fa - fb), "only_in_b": sorted(mb[k] for k in fb - fa),
           "differ": {}, "stochastic": {}, "n_compared": 0, "aliased": {}}
    for k in sorted(fa & fb):
        ra, rb = ma[k], mb[k]
        if ra != rb:
            res["aliased"][ra] = rb
        ok, why = compare_file(ra, a, b, ida, idb, rb, strict, fda, fdb)
        res["n_compared"] += 1
        if not ok:
            key = ra if ra == rb else f"{ra} ~ {rb}"
            known = None if strict else stochastic(k.replace(os.sep, "/"))
            if known:
                res["stochastic"][key] = f"{why}; known run-to-run variation: {known}"
            else:
                res["differ"][key] = why
    res["identical"] = not (res["only_in_a"] or res["only_in_b"] or res["differ"])
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("a"); ap.add_argument("b"); ap.add_argument("--out")
    ap.add_argument("--strict", action="store_true",
                    help="the rules before 2026-11-30: no gzip / numba / log / extra JSON / npz sig rules, no stochastic section")
    args = ap.parse_args(argv)
    for d in (args.a, args.b):
        if not os.path.isdir(d):
            print(f"not a build folder: {d}", file=sys.stderr)
            return 2
    res = compare(args.a, args.b, args.strict)
    if args.out:
        json.dump(res, open(args.out, "w"), indent=1)
    print(f"{'IDENTICAL' if res['identical'] else 'DIFFERENT'}: {res['n_compared']} files compared, "
          f"{len(res['differ'])} differ, {len(res['only_in_a'])} only in A, {len(res['only_in_b'])} only in B"
          + (f"; {len(res['aliased'])} matched through renamed-stage aliases (wholecell.build.LEGACY_NAMES)"
             if res["aliased"] else "")
          + (f"; {len(res['stochastic'])} known run-to-run variable files differ (not counted)" if res["stochastic"] else ""))
    for rel, why in list(res["differ"].items())[:20]:
        print(f"  differ: {rel} ({why})")
    if res["stochastic"]:
        print(f"known run-to-run variation (yeast GPU BD diffusion validation; docs/REBUILD.md section 6), "
              f"{len(res['stochastic'])} files:")
        for rel in list(res["stochastic"])[:10]:
            print(f"  stochastic: {rel}")
    for rel in (res["only_in_a"] + res["only_in_b"])[:20]:
        print(f"  missing on one side: {rel}")
    return 0 if res["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
