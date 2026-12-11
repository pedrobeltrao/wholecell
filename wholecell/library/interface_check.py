"""AF-vs-PDB interface agreement (next build, B2 check; PLANNING_NOTES 2026-12-02 PLAN update: "where AF and PDB both
exist, compare interfaces and use PDB or flag when they disagree").

For an AlphaFold DB complex model of a pair (homodimer a+a or heterodimer a+b) and experimental structures of the same
pair (SIFTS: entries with chains of a and b, or >= 2 chains of a; RCSB biological assembly 1):

  interface residues  residues with any heavy atom within 5 A of a heavy atom of the partner chain, as (side, UniProt
                      residue number); PDB residues numbered through SIFTS (label_seq -> UniProt), AF numbering = UniProt
  comparable set      AF interface residues are counted only where the PDB chain observed that residue (unmodelled PDB
                      residues are not evidence against AF)
  jaccard             |I_af & I_pdb| / |I_af | I_pdb|; homodimers: the better of the two side assignments
  fnat                fraction of the PDB residue-residue contacts (5 A) also in the AF model (DockQ's fnat)
  per entry           the PDB chain pair (chain of a, chain of b) with the most contacts = the entry's main interface
                      (jaccard_main); jaccard_any = best over every contacting pair of the entry (reported only)
  per pair            the best-covered entries (<= max_entries) with a contacting pair; the reported entry is the one with
                      the highest jaccard_main
  RULE                agree = jaccard_main >= 0.3 (AGREE_MIN_JACCARD)
DockQ itself is not installed offline; fnat is its contact component.
"""
from __future__ import annotations

import os

import numpy as np

CUTOFF_A = 5.0
AGREE_MIN_JACCARD = 0.3


def _heavy(res):
    return [a for a in res if a.element.name != "H"]


def af_chains(path):
    """AF model -> [(chain name, {resnum: (n,3) heavy atom coords A})] in model order"""
    import gemmi
    st = gemmi.read_structure(path); st.remove_hydrogens()
    out = []
    for ch in st[0]:
        d = {}
        for res in ch:
            at = _heavy(res)
            if at:
                d[res.seqid.num] = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in at])
        out.append((ch.name, d))
    return out


def pdb_chains(path, seg, accs):
    """RCSB assembly -> {chain name: (acc, {UniProt resnum: heavy atoms})} for chains SIFTS maps to an acc in accs"""
    import gemmi
    st = gemmi.read_structure(path); st.remove_hydrogens(); st.setup_entities()
    out = {}
    for ch in st[0]:
        segs = [s for s in seg.get(ch.name.split("-")[0], []) if s[2] in accs]
        if not segs:
            continue
        d = {}; acc = None
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_amino_acid() or res.label_seq is None:
                continue
            for b, e, sp, spb in segs:
                if b <= res.label_seq <= e:
                    at = _heavy(res)
                    if at:
                        d[spb + res.label_seq - b] = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in at]); acc = sp
                    break
        if d:
            out[ch.name] = (acc, d)
    return out


def contacts(da, db, cutoff=CUTOFF_A):
    """residue-residue contacts {(ra, rb)} between two {resnum: atoms} chains"""
    from scipy.spatial import cKDTree
    if not da or not db:
        return set()
    ra = np.concatenate([[k] * len(v) for k, v in da.items()]); xa = np.concatenate(list(da.values()))
    rb = np.concatenate([[k] * len(v) for k, v in db.items()]); xb = np.concatenate(list(db.values()))
    # quick reject: bounding boxes
    if (xa.min(0) - cutoff > xb.max(0)).any() or (xb.min(0) - cutoff > xa.max(0)).any():
        return set()
    t = cKDTree(xb)
    out = set()
    for i, nb in enumerate(t.query_ball_point(xa, cutoff)):
        for j in nb:
            out.add((int(ra[i]), int(rb[j])))
    return out


def _iface(C):
    return {("a", i) for i, _ in C} | {("b", j) for _, j in C}


def compare(C_af, C_pdb, obs_a, obs_b, homo):
    """(jaccard, fnat) of an AF contact set vs a PDB contact set; AF restricted to residues observed in the PDB chains"""
    best = (0.0, 0.0)
    variants = [C_af] + ([{(j, i) for i, j in C_af}] if homo else [])
    Ip = _iface(C_pdb)
    for C in variants:
        Cf = {(i, j) for i, j in C if i in obs_a and j in obs_b}
        Ia = _iface(Cf)
        u = Ia | Ip
        jac = len(Ia & Ip) / len(u) if u else 0.0
        fnat = len(Cf & C_pdb) / len(C_pdb) if C_pdb else 0.0
        if (jac, fnat) > best:
            best = (jac, fnat)
    return best


def check_pair(af_path, acc_a, acc_b, pdb_paths, sifts_df, max_entries=3, min_contacts=5):
    """compare one AF dimer model with up to max_entries PDB entries (pdb_paths: [(pdb id, assembly file)], best covered
    first). Returns a result dict (see module doc) or None when no entry has a contacting chain pair."""
    from .unified import sifts_segments
    homo = acc_a == acc_b
    A = af_chains(af_path)
    if len(A) < 2:
        return dict(status="af_model_not_dimer")
    C_af = contacts(A[0][1], A[1][1])
    best = None
    tried = []
    for pid, path in pdb_paths[:max_entries]:
        seg = sifts_segments(sifts_df, pid)
        try:
            ch = pdb_chains(path, seg, {acc_a, acc_b})
        except Exception as e:  # noqa: BLE001
            tried.append(f"{pid}:read_error:{type(e).__name__}"); continue
        ca = [c for c, (a, _) in ch.items() if a == acc_a]
        cb = [c for c, (a, _) in ch.items() if a == acc_b]
        pairs = [(x, y) for x in ca for y in cb if x != y]
        if homo:
            pairs = [(x, y) for i, x in enumerate(ca) for y in ca[i + 1:]]
        scored = []
        for x, y in pairs[:400]:
            C = contacts(ch[x][1], ch[y][1])
            if len(C) >= min_contacts:
                scored.append((len(C), x, y, C))
        if not scored:
            tried.append(f"{pid}:no_contact"); continue
        scored.sort(key=lambda t: -t[0])
        n, x, y, C = scored[0]
        jm, fm = compare(C_af, C, set(ch[x][1]), set(ch[y][1]), homo)
        ja = max(compare(C_af, Cc, set(ch[xx][1]), set(ch[yy][1]), homo)[0] for _, xx, yy, Cc in scored)
        r = dict(pdb=pid, chains=f"{x}+{y}", n_contacts_pdb=n, n_contacts_af=len(C_af), n_pairs_contacting=len(scored),
                 jaccard_main=round(jm, 3), fnat_main=round(fm, 3), jaccard_any=round(ja, 3))
        tried.append(f"{pid}:J{jm:.2f}")
        if best is None or jm > best["jaccard_main"]:
            best = r
    if best is None:
        return dict(status="no_contacting_pdb_pair", tried=";".join(tried))
    best.update(status="compared", tried=";".join(tried), agree=bool(best["jaccard_main"] >= AGREE_MIN_JACCARD))
    return best


def find_assembly(pid, dirs):
    for d in dirs:
        for n in (f"{pid.upper()}-assembly1.cif.gz", f"{pid.lower()}-assembly1.cif.gz"):
            p = os.path.join(d, n)
            if os.path.exists(p):
                return p
    return None


# ------------------------------------------------------------------ table driver
_G = {}


def _job(r):
    from .unified_stage import model_path
    af = model_path(_G["af_dirs"], r["model"])
    base = dict(cell=r["cell"], acc_a=r["acc_a"], acc_b=r["acc_b"], kind=r["kind"], af_model=r["model"])
    if af is None:
        return dict(base, status="no_af_model")
    pp = [(p, find_assembly(p, _G["pdb_dirs"])) for p in str(r["pdbs"]).split(";")]
    pp = [(p, f) for p, f in pp if f]
    if not pp:
        return dict(base, status="no_pdb_file")
    try:
        res = check_pair(af, r["acc_a"], r["acc_b"], pp, _G["sifts"], max_entries=_G["max_entries"])
    except Exception as e:  # noqa: BLE001
        res = dict(status=f"error:{type(e).__name__}:{e}"[:200])
    return dict(base, **res)


def run_table(cands, af_dirs, pdb_dirs, sifts_path, nproc=8, max_entries=3, log=print):
    """cands: DataFrame cell, model, kind, acc_a, acc_b, pdbs (';', best covered first) -> DataFrame of results"""
    import pandas as pd
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    S = pd.read_csv(sifts_path, sep="\t", comment="#", usecols=["PDB", "CHAIN", "SP_PRIMARY", "RES_BEG", "RES_END", "SP_BEG"],
                    dtype=str)
    want = {p for s in cands.pdbs for p in str(s).split(";")[:max_entries]}
    _G.update(af_dirs=af_dirs, pdb_dirs=pdb_dirs, sifts=S[S.PDB.isin(want)], max_entries=max_entries)
    rows = cands.to_dict("records")
    out = []
    with ProcessPoolExecutor(nproc, mp_context=mp.get_context("fork")) as ex:
        for k, r in enumerate(ex.map(_job, rows, chunksize=2)):
            out.append(r)
            if (k + 1) % 200 == 0:
                log(f"  interface check {k + 1}/{len(rows)}")
    return pd.DataFrame(out)
