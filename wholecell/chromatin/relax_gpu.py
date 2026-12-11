# new in wholecell (next build, 2026-12-07): copy of the chromatin review prototype round 3 module
# (data/derived/chromatin_review_2026-12-05/prototype_r3/relax_gpu.py); changes for the release: no absolute library path
# (nucleosome_geometry takes the entry file), optional parallel host-side system build (BUILD_WORKERS, same result), and a
# subprocess bridge (params["python"]: the GPU env interpreter) so that callers in the core env (no cupy) can relax.
"""GPU port of the round-2 post-placement chromatin relaxation (chromatin review, round 3, 2026-12-06).

Same model as prototype_r2/relax.py (energy, exclusion, field, move set); only the scheduling of moves differs.

Model
  bodies      rigid tail-free nucleosome cores (13-sphere puck: centre + 12 at 2.6 nm, radius 3 nm) carrying their entry/exit
              DNA frames (state-dependent unwrapping fixed) and the last bead of the incoming linker; linker DNA = 3-bp
              segments (bead radius 1 nm, material frame).
  elasticity  every joint: E = LP b^2/2L + C (tw - sb*2pi/10.5)^2/2L (kT; LP 50 nm, C 75 nm, L = 0.34 sb nm).
  attraction  U = -EPS f(d) w(psi_i) w(psi_j), nucleosome pairs |i-j| >= 2; f = 1 (d <= 7 nm), cos^2 taper to 0 at 9 nm;
              w = clip((|cos psi| - cos 40deg)/(1 - cos 40deg), 0, 1).
  hard        same spheres / exclusion rules as the grower vs the chain, fixed obstacles and the allowed-region field.
  moves       crankshaft: hinge a uniform over hinges, span m ~ U{1..MSPAN}, rotate elements a..b-1 about the axis through
              joint points A (end of a-1) and B (end of b-1) by theta ~ U(-1,1) min(THMAX, DMAX/r_max). Metropolis, 1 kT.

Parallel scheduling (exactly equivalent to serial MC with the same proposal law)
  Proposals are a counter-based stream: proposal i of seed s draws (hinge, span, angle fraction, Metropolis u) from
  splitmix64(s, i, k). A batch takes the first K proposals of a queue (deferred ones first, in order, then new ones).
  Each proposal marks, by atomicMin of its queue position, the cells of a coarse grid (6 nm) covered by up to 8 boxes
  around consecutive groups of the sphere centres of elements a-1 .. b (block plus its two joint neighbours), each box
  grown by a margin m = 5.5 nm if the block holds a nucleosome, else 2.7 nm. A proposal that owns all its cells
  conflicts with no earlier queued proposal; all such proposals run concurrently (one warp each), the others stay at the
  head of the queue. For two concurrent proposals the boxes are disjoint, so every pair of their spheres is more than
  m1 + m2 apart (Chebyshev) before the moves and more than m1 + m2 - 1.6 nm after (each sphere moves <= DMAX = 0.8 nm):
  >= 9.4 nm between two nucleosome blocks (attraction range 9 nm, core-core exclusion 5.8 nm), >= 6.6 nm between a
  nucleosome block and a bead block (core-bead exclusion 3.8 nm), >= 3.8 nm between two bead blocks (bead-bead 1.8 nm).
  The joint elements a-1, b of one proposal can never be moved by another (their boxes would share cells). Hence the
  concurrent moves commute and each batch equals the serial execution of the queue order; a deferred proposal commutes
  with every later executed one (no shared cells). Tested: different queue lengths (different sets of concurrent moves,
  4.6k vs 10.1k batches) give bit-identical trajectories (test_exactness.py). Detailed balance therefore holds move by
  move as in the CPU code (symmetric proposal: r_max is invariant under rotation about the axis; reverse = -theta).
No strand passage: as in the CPU code, no material point moves more than DMAX = 0.8 nm per move, while non-adjacent DNA axes
  are >= 1.65 nm apart (beads 2 x 1 nm - 0.2 tolerance, spacing <= 1.02 nm) and the hard check is applied to the final
  positions of every move; concurrent moves are farther apart than any interaction range. The explicit crossing check
  (measure_r3.segment_check) finds no non-adjacent axis pair < 1.6 nm after relaxation.
Reproducibility: counter-based proposal stream; conflict resolution by atomicMin (order-independent); attraction sums in
  sorted nucleosome-cell order; energy bookkeeping in 2^-32 fixed point; chain-sphere cell lists are slot lists whose
  order varies but only enter boolean overlap tests. A seed reproduces the run bit for bit (on the same GPU model).
Precision: float64 for poses, rotations, energies; float32 (coordinates centred on the box) for neighbour distances in
  the overlap test (rounding ~1e-4 nm against a 0.2 nm contact tolerance).
Batching: relax_many() puts several independent regions into one GPU system (each translated into its own tile; no
  interaction across tiles), which fills the GPU: 1 region = ~970 concurrent moves per batch, 12 x 10 Mb = ~10,200.
  Throughput (RTX 4090, Jurkat 10 Mb regions): 0.076 s per Mb-sweep alone, 0.0221 s per Mb-sweep at 12 regions.
Memory: start-only sorted cell list of fixed spheres (6.5 nm cells) + chain-sphere slot lists over the cells within 2 cells
  of the chain + 6 nm owner grid, obstacles kept within KEEP_NM of the chain: ~1.6-1.9 GB per 10 Mb region (12 regions
  peak 22.4 GB on the 24 GB card; use <= ~100 Mb per batch).
Interfaces: relax_hook (wholecell.chromatin.relax contract), relax_batch_hook (several regions), relax_many / relax_chain
  (prototype drivers), relax (array interface). PROTOCOL = calibrated parameters (eps 5 kT, 600 sweeps).
"""
import os, sys, time, math
import numpy as np

RISE, OMEGA = 0.34, 2 * np.pi / 10.5
R_SPH, RING_R, N_RING, R_BEAD, TOL, EXCL = 3.0, 2.6, 12, 1.0, 0.2, 5.0
RDEF = dict(EPS=0.0, D0=7.0, D1=9.0, PSI_C=40.0, LP=50.0, CTW=75.0, MSPAN=40, DMAX=0.8, THMAX=0.3, SWEEPS=100,
            R_CORE_CLEAR=6.0, R_BEAD_CLEAR=1.0,
            BATCH=65536, CG=6.0, MARGIN=5.5, MARGIN_BEAD=2.7, GH=6.5, QFAC=3, QMIN=2048, CAP=0, DIL=2, BOX_MARGIN=200.0, KEEP_NM=0.0, COMPACT_EVERY=8, COMPACT_THR=12, GN_EVERY=1,
            BUILD_WORKERS=1)       # BUILD_WORKERS: host processes for the per-region system build (fork; result unchanged)
# round-3 protocol (calibrated on the Jurkat mixed stretch; see the report): eps 5 kT at a fixed sweep count
PROTOCOL = dict(RDEF, EPS=5.0, SWEEPS=600, BOX_MARGIN=40.0, KEEP_NM=80.0, GN_EVERY=4, QFAC=2)


# =============================================================== geometry helpers (numpy; identical to dnachain2)
def nucleosome_geometry(path):
    """local frame of the 1KX5 library entry: per-bp DNA frames (FP point, FT tangent, FU bp vector), disc normal, core spheres"""
    z = np.load(path); b = z["beads"].astype(np.float64); k = z["kind"]
    c0 = b.mean(0); d = b[k == 1]
    nrm = np.linalg.eigh(np.cov(d.T))[1][:, 0]
    na = np.linalg.eigh(np.cov((b - c0).T))[1][:, 0]
    if nrm @ na < 0: nrm = -nrm
    n = len(d) // 2; I, J = d[:n], d[n:][::-1]
    ax = 0.5 * (I + J)
    a_in = ax[3] - ax[0]; a_in /= np.linalg.norm(a_in)
    t_out = ax[-1] - ax[-4]; t_out /= np.linalg.norm(t_out)
    def perp(v, t):
        v = v - t * (v @ t); return v / np.linalg.norm(v)
    u_in = perp(I[0] - J[0], a_in); u_out = perp(I[-1] - J[-1], t_out)
    e1 = np.cross(nrm, [1.0, 0, 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(nrm, e1)
    ang = np.arange(N_RING) * 2 * np.pi / N_RING
    sph = np.vstack([np.zeros(3), RING_R * (np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2)])
    nb_ = len(ax); FT = np.zeros((nb_, 3)); FU = np.zeros((nb_, 3))
    for j in range(nb_):
        a0, a1 = max(j - 2, 0), min(j + 2, nb_ - 1)
        t = ax[a1] - ax[a0]; t /= np.linalg.norm(t); FT[j] = t; FU[j] = perp(I[j] - J[j], t)
    FT[0] = a_in; FU[0] = u_in; FT[-1] = t_out; FU[-1] = u_out
    return dict(FP=ax - c0, FT=FT, FU=FU, c0=c0, nrm=nrm, sph=sph)


def puck_spheres(P, nrm):
    a = np.where(np.abs(nrm[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = np.cross(nrm, a); e1 /= np.linalg.norm(e1, axis=1, keepdims=True); e2 = np.cross(nrm, e1)
    ang = np.arange(N_RING) * 2 * np.pi / N_RING
    ring = RING_R * (np.cos(ang)[None, :, None] * e1[:, None] + np.sin(ang)[None, :, None] * e2[:, None])
    C = np.concatenate([P[:, None], P[:, None] + ring], 1).reshape(-1, 3)
    kinds = np.tile(np.r_[0, np.full(N_RING, 2)], len(P)).astype(np.int8)
    return np.ascontiguousarray(C), kinds


def quats_to_mats(q):
    q = np.asarray(q, np.float64); w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    R = np.empty((len(q), 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w); R[:, 2, 1] = 2 * (y * z + x * w); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def mats_to_quats(R):
    """vectorised version of dnachain2.mat_to_quat (w,x,y,z; w >= 0)"""
    R = np.asarray(R, np.float64); n = len(R); q = np.zeros((n, 4))
    tr = R[:, 0, 0] + R[:, 1, 1] + R[:, 2, 2]
    c1 = tr > 0; c2 = ~c1 & (R[:, 0, 0] > R[:, 1, 1]) & (R[:, 0, 0] > R[:, 2, 2]); c3 = ~c1 & ~c2 & (R[:, 1, 1] > R[:, 2, 2]); c4 = ~c1 & ~c2 & ~c3
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.sqrt(np.maximum(tr + 1.0, 0)) * 2
        q[c1] = np.c_[0.25 * s, (R[:, 2, 1] - R[:, 1, 2]) / s, (R[:, 0, 2] - R[:, 2, 0]) / s, (R[:, 1, 0] - R[:, 0, 1]) / s][c1]
        s = np.sqrt(np.maximum(1.0 + R[:, 0, 0] - R[:, 1, 1] - R[:, 2, 2], 0)) * 2
        q[c2] = np.c_[(R[:, 2, 1] - R[:, 1, 2]) / s, 0.25 * s, (R[:, 0, 1] + R[:, 1, 0]) / s, (R[:, 0, 2] + R[:, 2, 0]) / s][c2]
        s = np.sqrt(np.maximum(1.0 + R[:, 1, 1] - R[:, 0, 0] - R[:, 2, 2], 0)) * 2
        q[c3] = np.c_[(R[:, 0, 2] - R[:, 2, 0]) / s, (R[:, 0, 1] + R[:, 1, 0]) / s, 0.25 * s, (R[:, 1, 2] + R[:, 2, 1]) / s][c3]
        s = np.sqrt(np.maximum(1.0 + R[:, 2, 2] - R[:, 0, 0] - R[:, 1, 1], 0)) * 2
        q[c4] = np.c_[(R[:, 1, 0] - R[:, 0, 1]) / s, (R[:, 0, 2] + R[:, 2, 0]) / s, (R[:, 1, 2] + R[:, 2, 1]) / s, 0.25 * s][c4]
    q[q[:, 0] < 0] *= -1
    return q


# =============================================================== host-side system build (port of relax.build_and_relax)
def build_system(chain, geom, obstacles_pos, obstacles_nrm, box_lo, box_hi, obs_beads=None, fixed=None, keep_nm=None):
    """chain: dict pos (N,3), Rm (N,3,3) or quat (N,4), level (N-1), unwrap_out/unwrap_in (N-1), beads (nb,3), beads_t, beads_u,
    beads_sb (nb), boff (N). Spheres in chain order (chain first), then fixed spheres (dangling beads, obstacle cores, obstacle
    beads). fixed: (N,) bool nucleosomes that never move (no crankshaft block may contain them; chain ends never move anyway).
    keep_nm: drop obstacles farther than keep_nm from every chain nucleosome / bead (memory; must exceed the largest
    displacement during relaxation, measured <= 58 nm over 3200 sweeps; the run reports the max displacement)."""
    pos = np.array(chain["pos"], np.float64)
    Rm = np.array(chain["Rm"], np.float64) if "Rm" in chain else quats_to_mats(chain["quat"])
    N = len(pos); level = np.asarray(chain["level"]); uo_l = np.asarray(chain["unwrap_out"]); ui_l = np.asarray(chain["unwrap_in"])
    beads = np.array(chain["beads"], np.float64); BT = np.array(chain["beads_t"], np.float64); BU = np.array(chain["beads_u"], np.float64)
    bsb = np.asarray(chain["beads_sb"], np.int64); boff = np.asarray(chain["boff"], np.int64)
    nb_ = len(beads); bend = np.r_[boff[1:], nb_]
    phys = np.zeros(N, bool); phys[:N - 1] = level < 3
    u_in = np.zeros(N, np.int64); u_out = np.zeros(N, np.int64)
    u_out[:N - 1] = np.where(phys[:N - 1], uo_l, 0); u_in[1:] = np.where(phys[:N - 1], ui_l, 0)
    sph = geom["sph"]
    Psl, Rsl, Ksl, Osl, SAl, SBl = [], [], [], [], [], []
    etype, eidx, run_id, es0, es1, eL, eOm, elink = [], [], [], [], [], [], [], []
    att_bead = -np.ones(N, np.int64)
    contour = {}
    for k in range(N - 1):
        if phys[k] and bend[k] > boff[k]:
            sb = bsb[boff[k]:bend[k]]; cs = np.cumsum(sb); tot = cs[-1]
            contour[k] = (RISE * cs, RISE * (tot - cs))
    ns = 0; run = 0
    # vectorised pieces per nucleosome (13 spheres)
    Csph = np.einsum("nij,sj->nsi", Rm, sph) + pos[:, None, :]
    for k in range(N):
        if k > 0 and not (phys[k - 1] and (k - 1) in contour): run += 1
        s0 = ns
        Psl.append(Csph[k]); Rsl.append(np.full(13, R_SPH)); Ksl.append(np.r_[0, np.full(12, 2)]); Osl.append(np.full(13, k))
        SAl.append(np.zeros(13)); SBl.append(np.zeros(13)); ns += 13
        if k > 0 and (k - 1) in contour:
            lb = bend[k - 1] - 1; att_bead[k] = lb
            Psl.append(beads[lb][None]); Rsl.append([R_BEAD]); Ksl.append([1]); Osl.append([k - 1]); SAl.append([contour[k - 1][0][-1]]); SBl.append([0.0]); ns += 1
            eL.append(RISE * bsb[lb]); eOm.append(bsb[lb] * OMEGA)
        else:
            eL.append(1.0); eOm.append(0.0)
        etype.append(0); eidx.append(k); run_id.append(run); es0.append(s0); es1.append(ns); elink.append(k - 1 if att_bead[k] >= 0 else -1)
        if k < N - 1 and k in contour:
            sA, sB = contour[k]; q = np.arange(boff[k], bend[k] - 1); nq = len(q)
            if nq:
                Psl.append(beads[q]); Rsl.append(np.full(nq, R_BEAD)); Ksl.append(np.ones(nq)); Osl.append(np.full(nq, k)); SAl.append(sA[:nq]); SBl.append(sB[:nq])
                etype += [1] * nq; eidx += q.tolist(); run_id += [run] * nq; es0 += list(range(ns, ns + nq)); es1 += list(range(ns + 1, ns + nq + 1))
                elink += [k] * nq; eL += (RISE * bsb[q]).tolist(); eOm += (bsb[q] * OMEGA).tolist(); ns += nq
    n_chain = ns
    for k in range(N - 1):
        if not phys[k] and bend[k] > boff[k]:
            q = np.arange(boff[k], bend[k]); nq = len(q)
            Psl.append(beads[q]); Rsl.append(np.full(nq, R_BEAD)); Ksl.append(np.ones(nq)); Osl.append(np.full(nq, -1)); SAl.append(np.zeros(nq)); SBl.append(np.zeros(nq))
    P = np.concatenate([np.asarray(x, np.float64).reshape(-1, 3) for x in Psl]); Rd = np.concatenate([np.asarray(x, np.float64) for x in Rsl])
    Kd = np.concatenate([np.asarray(x) for x in Ksl]).astype(np.int32); Od = np.concatenate([np.asarray(x) for x in Osl]).astype(np.int32)
    SA = np.concatenate([np.asarray(x, np.float64) for x in SAl]); SB = np.concatenate([np.asarray(x, np.float64) for x in SBl])
    n_obs_sph = 0
    near = None
    if keep_nm:
        from scipy.spatial import cKDTree
        near = cKDTree(np.vstack([pos, beads]) if len(beads) else pos)
    if obstacles_pos is not None and len(obstacles_pos):
        op = np.asarray(obstacles_pos, np.float64); keep = np.all((op > box_lo - 10) & (op < box_hi + 10), 1)
        if near is not None and keep.any():
            ik = np.flatnonzero(keep); keep[ik[~np.isfinite(near.query(op[ik], distance_upper_bound=keep_nm)[0])]] = False
        Co, ko = puck_spheres(op[keep], np.asarray(obstacles_nrm, np.float64)[keep]); n_obs_sph = len(Co)
        P = np.concatenate([P, Co]); Rd = np.r_[Rd, np.full(len(Co), R_SPH)]; Kd = np.r_[Kd, ko.astype(np.int32)]; Od = np.r_[Od, -np.ones(len(Co), np.int32)]
        SA = np.r_[SA, np.zeros(len(Co))]; SB = np.r_[SB, np.zeros(len(Co))]
    if obs_beads is not None and len(obs_beads):
        ob = np.asarray(obs_beads, np.float64); keep = np.all((ob > box_lo - 10) & (ob < box_hi + 10), 1)
        if near is not None and keep.any():
            ik = np.flatnonzero(keep); keep[ik[~np.isfinite(near.query(ob[ik], distance_upper_bound=keep_nm)[0])]] = False
        ob = ob[keep]; n_ob = len(ob); n_obs_sph += n_ob
        P = np.concatenate([P, ob]); Rd = np.r_[Rd, np.full(n_ob, R_BEAD)]; Kd = np.r_[Kd, np.ones(n_ob, np.int32)]; Od = np.r_[Od, -np.ones(n_ob, np.int32)]
        SA = np.r_[SA, np.zeros(n_ob)]; SB = np.r_[SB, np.zeros(n_ob)]
    fx = np.zeros(len(etype), np.int32)
    if fixed is not None:
        fz = np.asarray(fixed, bool); et_ = np.asarray(etype); ei_ = np.asarray(eidx)
        fx[(et_ == 0) & fz[np.clip(ei_, 0, N - 1)]] = 1
    I32 = lambda x: np.ascontiguousarray(np.asarray(x), np.int32)
    return dict(N=N, pos=pos, Rm=Rm, P=np.ascontiguousarray(P), Rd=Rd, Kd=I32(Kd), Od=I32(Od), SA=SA, SB=SB, n_chain=n_chain, n_obs_sph=n_obs_sph,
                etype=I32(etype), eidx=I32(eidx), run_id=I32(run_id), es0=I32(es0), es1=I32(es1), eL=np.asarray(eL, np.float64), eOm=np.asarray(eOm, np.float64),
                elink=np.asarray(elink), att_bead=I32(att_bead), u_in=I32(u_in), u_out=I32(u_out), BT=BT, BU=BU, beads=beads, level=level,
                fixel=fx, n_obs_kept=int(n_obs_sph))


def combine(systems, boxes, gap=150.0):
    """several independent regions in one system: region k is translated by toff[k] so that the region boxes are tiled along
    x with a gap (no interaction across regions: all interaction ranges < 10 nm); indices are offset so that nucleosome and
    link numbers of different regions differ by >= 2 (skip rules and the |i-j| >= 2 attraction rule never pair regions)."""
    if len(systems) == 1:            # one region: world coordinates (no translation), box as given
        toff = [np.zeros(3)]; blo, bhi = np.asarray(boxes[0][0], float), np.asarray(boxes[0][1], float)
    else:
        toff = []; cur = 0.0; yhi = max(b[1][1] - b[0][1] for b in boxes); zhi = max(b[1][2] - b[0][2] for b in boxes)
        for lo, hi in boxes:
            toff.append(np.array([cur - lo[0], -lo[1], -lo[2]])); cur += (hi[0] - lo[0]) + gap
        blo, bhi = np.zeros(3), np.array([cur, yhi, zhi])
    C = {k: [] for k in ("P", "Rd", "Kd", "Od", "SA", "SB", "etype", "eidx", "run_id", "es0", "es1", "eL", "eOm", "elink", "att_bead", "u_in", "u_out",
                         "BT", "BU", "beads", "level", "pos", "Rm", "fixel", "sreg", "Pfix", "Rfix", "Kfix", "SAfix", "SBfix")}
    noff = boff_ = soff = roff = 0; reg = []
    for k, (S, T) in enumerate(zip(systems, toff)):
        nc = S["n_chain"]; N = S["N"]; nb = len(S["beads"])
        C["P"].append(S["P"][:nc] + T); C["Rd"].append(S["Rd"][:nc]); C["Kd"].append(S["Kd"][:nc]); C["SA"].append(S["SA"][:nc]); C["SB"].append(S["SB"][:nc])
        C["Od"].append(np.where(S["Od"][:nc] >= 0, S["Od"][:nc] + noff, -1))
        C["Pfix"].append(S["P"][nc:] + T); C["Rfix"].append(S["Rd"][nc:]); C["Kfix"].append(S["Kd"][nc:]); C["SAfix"].append(S["SA"][nc:]); C["SBfix"].append(S["SB"][nc:])
        et = S["etype"]
        C["etype"].append(et); C["eidx"].append(np.where(et == 0, S["eidx"] + noff, S["eidx"] + boff_)); C["run_id"].append(S["run_id"] + roff)
        C["es0"].append(S["es0"] + soff); C["es1"].append(S["es1"] + soff); C["eL"].append(S["eL"]); C["eOm"].append(S["eOm"])
        C["elink"].append(np.where(S["elink"] >= 0, S["elink"] + noff, -1)); C["att_bead"].append(np.r_[np.where(S["att_bead"] >= 0, S["att_bead"] + boff_, -1), -1, -1])
        C["u_in"].append(S["u_in"]); C["u_out"].append(S["u_out"]); C["BT"].append(S["BT"]); C["BU"].append(S["BU"]); C["beads"].append(S["beads"] + T)
        C["level"].append(np.r_[S["level"], 9, 9, 9]); C["pos"].append(S["pos"] + T); C["Rm"].append(S["Rm"])
        C["pos"].append(np.full((2, 3), 1e9)); C["Rm"].append(np.tile(np.eye(3), (2, 1, 1)))        # 2 dummy nucleosomes between regions
        C["u_in"].append(np.zeros(2, np.int32)); C["u_out"].append(np.zeros(2, np.int32))
        C["fixel"].append(S["fixel"]); C["sreg"].append(np.full(nc, k, np.int32))
        reg.append(dict(n0=noff, N=N, b0=boff_, nb=nb, s0=soff, nc=nc, e0=sum(len(x) for x in C["etype"][:-1]), M=len(et), T=T, n_obs=S["n_obs_kept"]))
        noff += N + 2; boff_ += nb; soff += nc; roff = int(S["run_id"].max()) + roff + 2
    I32 = lambda x: np.ascontiguousarray(np.concatenate(x), np.int32)
    F64 = lambda x: np.ascontiguousarray(np.concatenate(x), np.float64)
    out = dict(N=noff, n_chain=soff, P=np.vstack(C["P"] + C["Pfix"]), Rd=F64(C["Rd"] + C["Rfix"]), Kd=I32(C["Kd"] + C["Kfix"]),
               Od=I32(C["Od"] + [-np.ones(len(x), np.int32) for x in C["Pfix"]]), SA=F64(C["SA"] + C["SAfix"]), SB=F64(C["SB"] + C["SBfix"]),
               etype=I32(C["etype"]), eidx=I32(C["eidx"]), run_id=I32(C["run_id"]), es0=I32(C["es0"]), es1=I32(C["es1"]), eL=F64(C["eL"]), eOm=F64(C["eOm"]),
               elink=np.concatenate(C["elink"]), att_bead=I32(C["att_bead"]), u_in=I32(C["u_in"]), u_out=I32(C["u_out"]), BT=np.vstack(C["BT"]), BU=np.vstack(C["BU"]),
               beads=np.vstack(C["beads"]), level=np.concatenate(C["level"]), pos=np.vstack(C["pos"]), Rm=np.concatenate(C["Rm"]), fixel=I32(C["fixel"]),
               sreg=I32(C["sreg"]), toff=np.array(toff), regions=reg, n_obs_kept=sum(r["n_obs"] for r in reg))
    return out, blo, bhi


# =============================================================== CUDA kernels
_SRC = r"""
#define R_SPH 3.0f
#define TOL 0.2f
#define EXCL 5.0
#define PI_D 3.14159265358979323846
#define BIGI 2147483647
#define FULL 0xffffffffu

struct Grid { const int* cs; const int* ce; const int* idx; };          // sorted cell list (nucleosome centres)
struct XGrid { const int* cs; const int* skey; const int* idx; int n; };  // sorted cell list, start only (fixed spheres)
struct SGrid { const int* cnt; const int* slots; int cap; const int* cmap; };   // slot cell list with tombstones (chain spheres); cmap: cell -> compact id (-1: unmapped)

// counter-based proposal stream: proposal i of seed s uses splitmix64(s, i, k), k = 0..3 (hinge, span, angle, Metropolis)
__device__ __forceinline__ unsigned long long smix(unsigned long long z) {
    z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31);
}
__device__ __forceinline__ unsigned long long rnd(unsigned long long seed, long long i, int k) { return smix(smix(seed) ^ smix((unsigned long long)i * 4ULL + k)); }
__device__ __forceinline__ double u01(unsigned long long r) { return (double)(r >> 11) * (1.0 / 9007199254740992.0); }
#define FXP 4294967296.0     /* fixed-point scale for order-independent (deterministic) energy accumulation */

__device__ __forceinline__ int clampi(int v, int lo, int hi) { return v < lo ? lo : (v > hi ? hi : v); }

__device__ double clearance(double x, double y, double z, const double* flo, double fh, const unsigned char* fok, const float* fcl, int nx, int ny, int nz) {
    double fx = (x - flo[0]) / fh - 0.5, fy = (y - flo[1]) / fh - 0.5, fz = (z - flo[2]) / fh - 0.5;
    if (fx < 0 || fy < 0 || fz < 0 || fx >= nx - 1 || fy >= ny - 1 || fz >= nz - 1) return -1.0;
    int i = (int)fx, j = (int)fy, k = (int)fz;
    double tx = fx - i, ty = fy - j, tz = fz - k;
    if (fok[((long long)(int)(fx + 0.5) * ny + (int)(fy + 0.5)) * nz + (int)(fz + 0.5)] == 0) return -1.0;
    #define FC(a,b,c) ((double)fcl[((long long)(a) * ny + (b)) * nz + (c)])
    double c00 = FC(i, j, k) * (1 - tx) + FC(i + 1, j, k) * tx;
    double c01 = FC(i, j, k + 1) * (1 - tx) + FC(i + 1, j, k + 1) * tx;
    double c10 = FC(i, j + 1, k) * (1 - tx) + FC(i + 1, j + 1, k) * tx;
    double c11 = FC(i, j + 1, k + 1) * (1 - tx) + FC(i + 1, j + 1, k + 1) * tx;
    double c0 = c00 * (1 - ty) + c10 * ty, c1 = c01 * (1 - ty) + c11 * ty;
    return c0 * (1 - tz) + c1 * tz;
}

__device__ __forceinline__ bool skip_rule(int kA, int oA, double aA, double bA, int kB, int oB, double aB, double bB) {
    if (oA < 0 || oB < 0) return false;
    if (kA == 1 && kB == 1) {
        if (oA == oB && fabs(aA - aB) < 3.5) return true;
        if (oB == oA + 1 && bA < EXCL && aB < EXCL) return true;
        if (oA == oB + 1 && bB < EXCL && aA < EXCL) return true;
        return false;
    }
    if (kA == 1 && kB != 1) return (oB == oA && aA < EXCL) || (oB == oA + 1 && bA < EXCL);
    if (kB == 1 && kA != 1) return (oA == oB && aB < EXCL) || (oA == oB + 1 && bB < EXCL);
    return oA == oB;
}

// excluded-volume test of a sphere (centred float coords x,y,z, radius r) against the chain (dynamic grid; entries in [s0,s1)
// = the moved block and entries >= lim skipped) and the fixed spheres (static grid). Same rule as the grower: overlap if
// |d| < r + R - TOL and the pair is not exempt (skip_rule).
__device__ bool hit(float x, float y, float z, float r, int k, int o, double a, double b, int s0, int s1, int lim,
                    const float* Pf, const float* Rf, const int* Kd, const int* Od, const double* SA, const double* SB,
                    SGrid gd, XGrid gs, const float* glo, float gh, const int* dims) {
    float Rq = r + R_SPH;
    int i0 = clampi((int)floorf((x - Rq - glo[0]) / gh), 0, dims[0] - 1), i1 = clampi((int)floorf((x + Rq - glo[0]) / gh), 0, dims[0] - 1);
    int j0 = clampi((int)floorf((y - Rq - glo[1]) / gh), 0, dims[1] - 1), j1 = clampi((int)floorf((y + Rq - glo[1]) / gh), 0, dims[1] - 1);
    int k0 = clampi((int)floorf((z - Rq - glo[2]) / gh), 0, dims[2] - 1), k1 = clampi((int)floorf((z + Rq - glo[2]) / gh), 0, dims[2] - 1);
    for (int i = i0; i <= i1; i++) for (int j = j0; j <= j1; j++) for (int kk = k0; kk <= k1; kk++) {
        int c = (i * dims[1] + j) * dims[2] + kk;
        int m = gd.cmap[c];
        int n = m < 0 ? 0 : min(gd.cnt[m], gd.cap); const int* sl = gd.slots + (long long)(m < 0 ? 0 : m) * gd.cap;
        for (int q = 0; q < n; q++) {
            int e = sl[q];
            if (e < 0 || (e >= s0 && e < s1) || e >= lim) continue;
            float dx = Pf[3 * e] - x, dy = Pf[3 * e + 1] - y, dz = Pf[3 * e + 2] - z;
            float lm = Rf[e] + r - TOL;
            if (dx * dx + dy * dy + dz * dz < lm * lm)
                if (!skip_rule(k, o, a, b, Kd[e], Od[e], SA[e], SB[e])) return true;
        }
        int st = gs.cs[c]; if (st < 0) continue;
        for (int q = st; q < gs.n && gs.skey[q] == c; q++) {
            int e = gs.idx[q];
            float dx = Pf[3 * e] - x, dy = Pf[3 * e + 1] - y, dz = Pf[3 * e + 2] - z;
            float lm = Rf[e] + r - TOL;
            if (dx * dx + dy * dy + dz * dz < lm * lm)
                if (!skip_rule(k, o, a, b, Kd[e], Od[e], SA[e], SB[e])) return true;
        }
    }
    return false;
}

__device__ __forceinline__ void cross3(const double* a, const double* b, double* o) {
    o[0] = a[1] * b[2] - a[2] * b[1]; o[1] = a[2] * b[0] - a[0] * b[2]; o[2] = a[0] * b[1] - a[1] * b[0];
}
__device__ __forceinline__ void rodrigues(const double* v, const double* k, double ang, double* out) {
    double c = cos(ang), s = sin(ang);
    double kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
    double cx = k[1] * v[2] - k[2] * v[1], cy = k[2] * v[0] - k[0] * v[2], cz = k[0] * v[1] - k[1] * v[0];
    out[0] = v[0] * c + cx * s + k[0] * kv * (1 - c);
    out[1] = v[1] * c + cy * s + k[1] * kv * (1 - c);
    out[2] = v[2] * c + cz * s + k[2] * kv * (1 - c);
}

__device__ double joint_E(const double* t0, const double* u0, const double* t1, const double* u1, double L, double Om, double LP, double CT) {
    double c = t0[0] * t1[0] + t0[1] * t1[1] + t0[2] * t1[2];
    c = fmin(fmax(c, -1.0), 1.0); double beta = acos(c);
    double ax[3], up[3], cr[3];
    cross3(t0, t1, ax); double n = sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
    if (n > 1e-10) { ax[0] /= n; ax[1] /= n; ax[2] /= n; rodrigues(u0, ax, beta, up); }
    else { up[0] = u0[0]; up[1] = u0[1]; up[2] = u0[2]; }
    cross3(up, u1, cr);
    double tw = atan2(cr[0] * t1[0] + cr[1] * t1[1] + cr[2] * t1[2], up[0] * u1[0] + up[1] * u1[1] + up[2] * u1[2]);
    double d = fmod(tw - Om + PI_D, 2 * PI_D); if (d < 0) d += 2 * PI_D; d -= PI_D;
    return LP * beta * beta / (2 * L) + CT * d * d / (2 * L);
}

__device__ __forceinline__ double pair_U(const double* xi, const double* ni, const double* xj, const double* nj, double D0, double D1, double cpc) {
    double dx = xj[0] - xi[0], dy = xj[1] - xi[1], dz = xj[2] - xi[2];
    double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 >= D1 * D1) return 0.0;
    double d = sqrt(d2);
    if (d < 1e-6) return 0.0;
    double f = 1.0; if (d > D0) { double cc = cos(0.5 * PI_D * (d - D0) / (D1 - D0)); f = cc * cc; }
    double c1 = fabs(dx * ni[0] + dy * ni[1] + dz * ni[2]) / d, c2 = fabs(dx * nj[0] + dy * nj[1] + dz * nj[2]) / d;
    double w1 = (c1 - cpc) / (1 - cpc), w2 = (c2 - cpc) / (1 - cpc);
    if (w1 <= 0 || w2 <= 0) return 0.0;
    return -f * w1 * w2;
}

// attraction of nucleosome n (world centre xn, normal nn) with other nucleosomes m (|m-n| >= 2, m not in [lo,hi]); nucleosome-
// centre grid gn (centred coordinates, cell >= D1); summation order = sorted cell order (deterministic)
__device__ double attr(int n, const double* xn, const double* nn, int lo, int hi, const double* NPOS, const double* NNRM,
                       Grid gn, const double* cen, const float* nlo_, float nh, const int* nd, double D0, double D1, double cpc, float pad) {
    // pad: largest centre displacement since the nucleosome grid was built (stale cells); the sum is accumulated in 2^-40
    // fixed point, so it does not depend on the visiting order (deterministic for any rebuild schedule)
    float x = (float)(xn[0] - cen[0]), y = (float)(xn[1] - cen[1]), z = (float)(xn[2] - cen[2]); float Rq = (float)D1 + 0.01f + pad;
    int i0 = clampi((int)floorf((x - Rq - nlo_[0]) / nh), 0, nd[0] - 1), i1 = clampi((int)floorf((x + Rq - nlo_[0]) / nh), 0, nd[0] - 1);
    int j0 = clampi((int)floorf((y - Rq - nlo_[1]) / nh), 0, nd[1] - 1), j1 = clampi((int)floorf((y + Rq - nlo_[1]) / nh), 0, nd[1] - 1);
    int k0 = clampi((int)floorf((z - Rq - nlo_[2]) / nh), 0, nd[2] - 1), k1 = clampi((int)floorf((z + Rq - nlo_[2]) / nh), 0, nd[2] - 1);
    long long U = 0;
    for (int i = i0; i <= i1; i++) for (int j = j0; j <= j1; j++) for (int kk = k0; kk <= k1; kk++) {
        int c = (i * nd[1] + j) * nd[2] + kk;
        int st = gn.cs[c]; if (st < 0) continue;
        int en = gn.ce[c];
        for (int q = st; q < en; q++) {
            int m = gn.idx[q];
            if (abs(m - n) < 2 || (m >= lo && m <= hi)) continue;
            U += llrint(pair_U(xn, nn, NPOS + 3 * m, NNRM + 3 * m, D0, D1, cpc) * 1099511627776.0);
        }
    }
    return (double)U / 1099511627776.0;
}

__device__ __forceinline__ void rotv(const double* Q, const double* v, double* o) {
    o[0] = Q[0] * v[0] + Q[1] * v[1] + Q[2] * v[2]; o[1] = Q[3] * v[0] + Q[4] * v[1] + Q[5] * v[2]; o[2] = Q[6] * v[0] + Q[7] * v[1] + Q[8] * v[2];
}

__device__ void frame_of(int e, int which_in, const int* etype, const int* eidx, const double* NRM, const double* BT, const double* BU,
                         const double* FT, const double* FU, const int* u_in, const int* u_out, int NB, double* t, double* u) {
    if (etype[e] == 1) { int q = eidx[e]; for (int i = 0; i < 3; i++) { t[i] = BT[3 * q + i]; u[i] = BU[3 * q + i]; } }
    else {
        int n = eidx[e]; int j = which_in ? u_in[n] : NB - u_out[n];
        const double* R = NRM + 9 * n;
        for (int i = 0; i < 3; i++) {
            t[i] = R[3 * i] * FT[3 * j] + R[3 * i + 1] * FT[3 * j + 1] + R[3 * i + 2] * FT[3 * j + 2];
            u[i] = R[3 * i] * FU[3 * j] + R[3 * i + 1] * FU[3 * j + 1] + R[3 * i + 2] * FU[3 * j + 2];
        }
    }
}

__device__ void pivot(int e, const int* etype, const int* eidx, const double* NPOS, const double* NRM, const double* P, const int* es0,
                      const double* FP, const int* u_out, int NB, double* out) {
    if (etype[e] == 1) { int s = es0[e]; for (int i = 0; i < 3; i++) out[i] = P[3 * s + i]; }
    else {
        int n = eidx[e], j = NB - u_out[n]; const double* R = NRM + 9 * n;
        for (int i = 0; i < 3; i++) out[i] = R[3 * i] * FP[3 * j] + R[3 * i + 1] * FP[3 * j + 1] + R[3 * i + 2] * FP[3 * j + 2] + NPOS[3 * n + i];
    }
}

__device__ __forceinline__ double wsum(double v) { for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(FULL, v, o); return v; }
__device__ __forceinline__ double wmax(double v) { for (int o = 16; o > 0; o >>= 1) v = fmax(v, __shfl_xor_sync(FULL, v, o)); return v; }
__device__ __forceinline__ int wmin_i(int v) { for (int o = 16; o > 0; o >>= 1) v = min(v, __shfl_xor_sync(FULL, v, o)); return v; }
__device__ __forceinline__ int wmax_i(int v) { for (int o = 16; o > 0; o >>= 1) v = max(v, __shfl_xor_sync(FULL, v, o)); return v; }

// ---------------------------------------------------------------- 1. proposals: block, grouped bounding boxes, mark coarse cells
// sphere range of elements a-1 .. b (block + its two joint neighbours) cut into <= NG consecutive groups; each group's box
// (sphere centres) grown by the proposal margin (MN if the block holds a nucleosome, else MB) marks coarse cells (atomicMin)
extern "C" __global__ void prop_box(int Q, const long long* qi, unsigned long long seed, const int* hinge, int nh, int MSPAN,
                                    int M, const int* run_id, const int* fixcum, const int* etype, const int* es0, const int* es1,
                                    const float* Pf, const float* clo, float cg, const int* cdims, float MN, float MB, int maxsph, int NG, int CH,
                                    int* pa, int* pb, int* box, int* ngr, int* owner, unsigned long long* cnt) {
    int p = blockIdx.x * blockDim.x + threadIdx.x; if (p >= Q) return;
    long long id = qi[p];
    int a = hinge[(rnd(seed, id, 0) >> 11) % (unsigned long long)nh];
    int b = a + 1 + (int)((rnd(seed, id, 1) >> 11) % (unsigned long long)MSPAN);
    if (b > M - 1) b = M - 1;
    pa[p] = a; ngr[p] = 0;
    if (b <= a || run_id[b] != run_id[a - 1] || run_id[b - 1] != run_id[a - 1] || es1[b - 1] - es0[a] > maxsph || fixcum[b] != fixcum[a]) {
        pb[p] = -1; atomicAdd(cnt + 4, 1ULL); return;          // degenerate proposal: consumed, counted
    }
    pb[p] = b;
    float mg = MB;
    for (int e = a; e < b; e++) if (etype[e] == 0) { mg = MN; break; }
    int S0 = es0[a - 1], S1 = es1[b];
    int ch = (S1 - S0 + NG - 1) / NG; if (ch < CH) ch = CH;
    int ng = 0;
    for (int c0 = S0; c0 < S1; c0 += ch) {
        int c1 = min(c0 + ch, S1);
        float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f};
        for (int s = c0; s < c1; s++) for (int i = 0; i < 3; i++) { float v = Pf[3 * s + i]; lo[i] = fminf(lo[i], v); hi[i] = fmaxf(hi[i], v); }
        int* bx = box + (p * NG + ng) * 6;
        for (int i = 0; i < 3; i++) {
            bx[i] = clampi((int)floorf((lo[i] - mg - clo[i]) / cg), 0, cdims[i] - 1);
            bx[3 + i] = clampi((int)floorf((hi[i] + mg - clo[i]) / cg), 0, cdims[i] - 1);
        }
        for (int i = bx[0]; i <= bx[3]; i++) for (int j = bx[1]; j <= bx[4]; j++) for (int k = bx[2]; k <= bx[5]; k++)
            atomicMin(owner + ((long long)i * cdims[1] + j) * cdims[2] + k, p);
        ng++;
    }
    ngr[p] = ng;
}

extern "C" __global__ void prop_check(int Q, const int* pb, const int* box, const int* ngr, const int* owner, const int* cdims, int NG, int* okf, unsigned char* keep) {
    int p = blockIdx.x * blockDim.x + threadIdx.x; if (p >= Q) return;
    okf[p] = 0; keep[p] = 0;
    if (pb[p] < 0) return;
    for (int g = 0; g < ngr[p]; g++) {
        const int* bx = box + (p * NG + g) * 6;
        for (int i = bx[0]; i <= bx[3]; i++) for (int j = bx[1]; j <= bx[4]; j++) for (int k = bx[2]; k <= bx[5]; k++)
            if (owner[((long long)i * cdims[1] + j) * cdims[2] + k] != p) { keep[p] = 1; return; }
    }
    okf[p] = 1;
}

extern "C" __global__ void prop_reset(int Q, const int* pb, const int* box, const int* ngr, int* owner, const int* cdims, int NG) {
    int p = blockIdx.x * blockDim.x + threadIdx.x; if (p >= Q) return;
    if (pb[p] < 0) return;
    for (int g = 0; g < ngr[p]; g++) {
        const int* bx = box + (p * NG + g) * 6;
        for (int i = bx[0]; i <= bx[3]; i++) for (int j = bx[1]; j <= bx[4]; j++) for (int k = bx[2]; k <= bx[5]; k++)
            owner[((long long)i * cdims[1] + j) * cdims[2] + k] = BIGI;
    }
}

// ---------------------------------------------------------------- 2. execute the free proposals: one warp per move
extern "C" __global__ void execute(int nok, const int* okidx, const long long* qi, unsigned long long seed, const int* pa, const int* pb,
        unsigned long long* cnt, int* slot_of, int* scnt, int* slots, int cap, const int* cmap, int* overflow, int* fail, int failmax,
        const int* etype, const int* eidx, const int* es0, const int* es1, const double* eL, const double* eOm,
        const int* att_bead, double* NPOS, double* NRM, double* NNRM, double* BT, double* BU, double* EJ,
        double* P, float* Pf, const double* Rd, const float* Rf, const int* Kd, const int* Od, const double* SA, const double* SB, const double* cen,
        const int* gs_cs, const int* gs_ce, const int* gs_idx, int gs_n,
        const float* glo, float gh, const int* dims,
        const int* gn_cs, const int* gn_ce, const int* gn_idx, const float* nlo_, float nh, const int* nd,
        const int* sreg, const double* toff, const int* fhas, const long long* fbase, const int* fdims, const double* flo, const double* fh,
        const unsigned char* fok, const float* fcl, double rcc, double rbc,
        const double* FP, const double* FT, const double* FU, const int* u_in, const int* u_out, int NB,
        double EPS, double D0, double D1, double cpc, double LP, double CT, double DMAX, double THMAX, float gnpad) {
    int w = (blockIdx.x * blockDim.x + threadIdx.x) >> 5, lane = threadIdx.x & 31;
    if (w >= nok) return;                       // warp-uniform
    int p = okidx[w];
    SGrid gd = {scnt, slots, cap, cmap}; XGrid gs = {gs_cs, gs_ce, gs_idx, gs_n}; Grid gn = {gn_cs, gn_ce, gn_idx};
    int a = pa[p], b = pb[p];
    double pxi = 2.0 * u01(rnd(seed, qi[p], 2)) - 1.0, pu = u01(rnd(seed, qi[p], 3));
    double A[3], B[3], kx[3], tmp[3], tmp2[3], Qm[9], to[3], uo[3], ti[3], ui[3], pn[3];
    pivot(a - 1, etype, eidx, NPOS, NRM, P, es0, FP, u_out, NB, A);
    pivot(b - 1, etype, eidx, NPOS, NRM, P, es0, FP, u_out, NB, B);
    for (int i = 0; i < 3; i++) kx[i] = B[i] - A[i];
    double kn = sqrt(kx[0] * kx[0] + kx[1] * kx[1] + kx[2] * kx[2]);
    if (kn < 0.5) { if (lane == 0) atomicAdd(cnt + 4, 1ULL); return; }
    for (int i = 0; i < 3; i++) kx[i] /= kn;
    int s0 = es0[a], s1 = es1[b - 1];
    double rmax = 0.0;
    for (int s = s0 + lane; s < s1; s += 32) {
        for (int i = 0; i < 3; i++) tmp[i] = P[3 * s + i] - A[i];
        double pr = tmp[0] * kx[0] + tmp[1] * kx[1] + tmp[2] * kx[2];
        double r2 = tmp[0] * tmp[0] + tmp[1] * tmp[1] + tmp[2] * tmp[2] - pr * pr;
        double rr = sqrt(fmax(r2, 0.0)) + Rd[s];
        if (rr > rmax) rmax = rr;
    }
    rmax = wmax(rmax);
    double thm = THMAX;
    if (rmax > 1e-9 && DMAX / rmax < thm) thm = DMAX / rmax;
    double th = pxi * thm;
    double c = cos(th), sn = sin(th), C1 = 1 - c;
    Qm[0] = c + kx[0] * kx[0] * C1; Qm[1] = kx[0] * kx[1] * C1 - kx[2] * sn; Qm[2] = kx[0] * kx[2] * C1 + kx[1] * sn;
    Qm[3] = kx[1] * kx[0] * C1 + kx[2] * sn; Qm[4] = c + kx[1] * kx[1] * C1; Qm[5] = kx[1] * kx[2] * C1 - kx[0] * sn;
    Qm[6] = kx[2] * kx[0] * C1 - kx[1] * sn; Qm[7] = kx[2] * kx[1] * C1 + kx[0] * sn; Qm[8] = c + kx[2] * kx[2] * C1;
    // allowed-region field (core centres and linker beads)
    bool bad = false;
    for (int s = s0 + lane; s < s1; s += 32) {
        int kd = Kd[s]; if (kd == 2) continue;
        for (int i = 0; i < 3; i++) tmp[i] = P[3 * s + i] - A[i];
        rotv(Qm, tmp, pn);
        int rg = sreg[s]; if (!fhas[rg]) continue;
        const int* fd = fdims + 3 * rg;
        double cl = clearance(pn[0] + A[0] - toff[3 * rg], pn[1] + A[1] - toff[3 * rg + 1], pn[2] + A[2] - toff[3 * rg + 2], flo + 3 * rg, fh[rg],
                              fok + fbase[rg], fcl + fbase[rg], fd[0], fd[1], fd[2]);
        if ((kd == 0 && cl < rcc) || (kd == 1 && cl < rbc)) { bad = true; break; }
    }
    if (__any_sync(FULL, bad)) { if (lane == 0) atomicAdd(cnt + 2, 1ULL); return; }
    // elastic energy of the two joints (all lanes, identical)
    frame_of(a - 1, 0, etype, eidx, NRM, BT, BU, FT, FU, u_in, u_out, NB, to, uo);
    frame_of(a, 1, etype, eidx, NRM, BT, BU, FT, FU, u_in, u_out, NB, ti, ui);
    rotv(Qm, ti, tmp); rotv(Qm, ui, tmp2);
    double Ea = joint_E(to, uo, tmp, tmp2, eL[a], eOm[a], LP, CT);
    frame_of(b - 1, 0, etype, eidx, NRM, BT, BU, FT, FU, u_in, u_out, NB, to, uo);
    frame_of(b, 1, etype, eidx, NRM, BT, BU, FT, FU, u_in, u_out, NB, ti, ui);
    rotv(Qm, to, tmp); rotv(Qm, uo, tmp2);
    double Eb = joint_E(tmp, tmp2, ti, ui, eL[b], eOm[b], LP, CT);
    double dE = Ea - EJ[a] + Eb - EJ[b];
    if (dE > 30.0) { if (lane == 0) atomicAdd(cnt + 3, 1ULL); return; }
    // excluded volume at the new positions
    for (int base = s0; base < s1; base += 32) {
        int s = base + lane; bool h = false;
        if (s < s1) {
            for (int i = 0; i < 3; i++) tmp[i] = P[3 * s + i] - A[i];
            rotv(Qm, tmp, pn);
            h = hit((float)(pn[0] + A[0] - cen[0]), (float)(pn[1] + A[1] - cen[1]), (float)(pn[2] + A[2] - cen[2]), Rf[s], Kd[s], Od[s], SA[s], SB[s],
                    s0, s1, BIGI, Pf, Rf, Kd, Od, SA, SB, gd, gs, glo, gh, dims);
        }
        if (__any_sync(FULL, h)) { if (lane == 0) atomicAdd(cnt + 1, 1ULL); return; }
    }
    // attraction of the moved nucleosomes with the rest
    double dU = 0.0;
    if (EPS != 0.0) {
        int nlo = BIGI, nhi = -1;
        for (int e = a + lane; e < b; e += 32) if (etype[e] == 0) { int n = eidx[e]; nlo = min(nlo, n); nhi = max(nhi, n); }
        nlo = wmin_i(nlo); nhi = wmax_i(nhi);
        double xn[3], nn[3], du = 0.0;
        for (int e = a + lane; e < b; e += 32) {
            if (etype[e] != 0) continue;
            int n = eidx[e];
            for (int i = 0; i < 3; i++) { xn[i] = NPOS[3 * n + i]; nn[i] = NNRM[3 * n + i]; }
            double Uo = attr(n, xn, nn, nlo, nhi, NPOS, NNRM, gn, cen, nlo_, nh, nd, D0, D1, cpc, gnpad);
            for (int i = 0; i < 3; i++) tmp[i] = NPOS[3 * n + i] - A[i];
            rotv(Qm, tmp, xn); xn[0] += A[0]; xn[1] += A[1]; xn[2] += A[2];
            rotv(Qm, NNRM + 3 * n, nn);
            double Un = attr(n, xn, nn, nlo, nhi, NPOS, NNRM, gn, cen, nlo_, nh, nd, D0, D1, cpc, gnpad);
            du += Un - Uo;
        }
        dU = __shfl_sync(FULL, EPS * wsum(du), 0);      // lane 0 value to every lane (warp-uniform decision)
    }
    double dtot = dE + dU;
    if (!(dtot <= 0 || pu < exp(-dtot))) { if (lane == 0) atomicAdd(cnt + 3, 1ULL); return; }
    // accept
    for (int s = s0 + lane; s < s1; s += 32) {
        for (int i = 0; i < 3; i++) tmp[i] = P[3 * s + i] - A[i];
        rotv(Qm, tmp, pn);
        for (int i = 0; i < 3; i++) { double v = pn[i] + A[i]; P[3 * s + i] = v; Pf[3 * s + i] = (float)(v - cen[i]); }
        // cell list update: tombstone the old slot, append to the new cell (overflow -> host rebuilds before the next batch)
        int ci = clampi((int)floorf((Pf[3 * s] - glo[0]) / gh), 0, dims[0] - 1), cj = clampi((int)floorf((Pf[3 * s + 1] - glo[1]) / gh), 0, dims[1] - 1);
        int ck = clampi((int)floorf((Pf[3 * s + 2] - glo[2]) / gh), 0, dims[2] - 1);
        int m = cmap[(ci * dims[1] + cj) * dims[2] + ck], old = slot_of[s];
        if (old < 0 || old / cap != m) {
            if (old >= 0) slots[old] = -1;
            slot_of[s] = -1;
            if (m < 0) atomicMax(overflow, 2);                      // left the mapped region: full rebuild
            else {
                int q = atomicAdd(scnt + m, 1);
                if (q < cap) { slots[(long long)m * cap + q] = s; slot_of[s] = m * cap + q; }
                else { int f = atomicAdd(overflow + 1, 1); if (f < failmax) fail[f] = s; atomicMax(overflow, f < failmax ? 1 : 2); }
            }
        }
    }
    for (int e = a + lane; e < b; e += 32) {
        if (etype[e] == 0) {
            int n = eidx[e];
            for (int i = 0; i < 3; i++) tmp[i] = NPOS[3 * n + i] - A[i];
            rotv(Qm, tmp, pn);
            for (int i = 0; i < 3; i++) NPOS[3 * n + i] = pn[i] + A[i];
            double Rn[9]; double* R = NRM + 9 * n;
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) Rn[3 * i + j] = Qm[3 * i] * R[j] + Qm[3 * i + 1] * R[3 + j] + Qm[3 * i + 2] * R[6 + j];
            for (int i = 0; i < 9; i++) R[i] = Rn[i];
            rotv(Qm, NNRM + 3 * n, tmp); for (int i = 0; i < 3; i++) NNRM[3 * n + i] = tmp[i];
            int ab = att_bead[n];
            if (ab >= 0) {
                rotv(Qm, BT + 3 * ab, tmp); rotv(Qm, BU + 3 * ab, tmp2);
                for (int i = 0; i < 3; i++) { BT[3 * ab + i] = tmp[i]; BU[3 * ab + i] = tmp2[i]; }
            }
        } else {
            int q = eidx[e];
            rotv(Qm, BT + 3 * q, tmp); rotv(Qm, BU + 3 * q, tmp2);
            for (int i = 0; i < 3; i++) { BT[3 * q + i] = tmp[i]; BU[3 * q + i] = tmp2[i]; }
        }
    }
    if (lane == 0) {
        EJ[a] = Ea; EJ[b] = Eb; atomicAdd(cnt, 1ULL);
        atomicAdd(cnt + 5, (unsigned long long)(long long)llrint(dE * FXP)); atomicAdd(cnt + 6, (unsigned long long)(long long)llrint(dU * FXP));
    }
}

// ---------------------------------------------------------------- cell lists (sorted by cell; stable sort -> deterministic order)
extern "C" __global__ void cell_keys(int n, int off, const float* Pf, const float* glo, float gh, const int* dims, int* key) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    int e = t + off;
    int i = clampi((int)floorf((Pf[3 * e] - glo[0]) / gh), 0, dims[0] - 1);
    int j = clampi((int)floorf((Pf[3 * e + 1] - glo[1]) / gh), 0, dims[1] - 1);
    int k = clampi((int)floorf((Pf[3 * e + 2] - glo[2]) / gh), 0, dims[2] - 1);
    key[t] = (i * dims[1] + j) * dims[2] + k;
}
extern "C" __global__ void nuc_keys(int n, const double* NPOS, const double* cen, const float* glo, float gh, const int* dims, int* key) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    int i = clampi((int)floorf(((float)(NPOS[3 * t] - cen[0]) - glo[0]) / gh), 0, dims[0] - 1);
    int j = clampi((int)floorf(((float)(NPOS[3 * t + 1] - cen[1]) - glo[1]) / gh), 0, dims[1] - 1);
    int k = clampi((int)floorf(((float)(NPOS[3 * t + 2] - cen[2]) - glo[2]) / gh), 0, dims[2] - 1);
    key[t] = (i * dims[1] + j) * dims[2] + k;
}
extern "C" __global__ void cell_clear(int n, const int* skey, int* cs) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    cs[skey[t]] = -1;
}
extern "C" __global__ void cell_fill(int n, const int* skey, int* cs, int* ce) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    int k = skey[t];
    if (t == 0 || skey[t - 1] != k) cs[k] = t;
    if (t == n - 1 || skey[t + 1] != k) ce[k] = t + 1;
}

extern "C" __global__ void dilate_mark(int n, const int* key, const int* dims, int R, unsigned char* mask) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    int c = key[t], k = c % dims[2], j = (c / dims[2]) % dims[1], i = c / (dims[1] * dims[2]);
    for (int a = max(i - R, 0); a <= min(i + R, dims[0] - 1); a++) for (int b = max(j - R, 0); b <= min(j + R, dims[1] - 1); b++)
        for (int d = max(k - R, 0); d <= min(k + R, dims[2] - 1); d++) mask[((long long)a * dims[1] + b) * dims[2] + d] = 1;
}
extern "C" __global__ void run_first(int n, const int* skey, const int* cmap, int* firstc) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    if (t == 0 || skey[t - 1] != skey[t]) firstc[cmap[skey[t]]] = t;
}
extern "C" __global__ void cell_start(int n, const int* skey, int* cs) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    if (t == 0 || skey[t - 1] != skey[t]) cs[skey[t]] = t;
}
extern "C" __global__ void slot_fill(int n, const int* skey, const int* sidx, const int* cs, const int* cmap, int* scnt, int* slots, int* slot_of, int cap, int* overflow) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= n) return;
    int k = skey[t], m = cmap[k], r = t - cs[m], e = sidx[t];
    if (r < cap) { slots[(long long)m * cap + r] = e; slot_of[e] = m * cap + r; } else { slot_of[e] = -1; atomicMax(overflow, 2); }
    if (t == n - 1 || skey[t + 1] != k) scnt[m] = min(r + 1, cap);
}
// compact full cells (remove tombstones), then insert the spheres that failed to enter them
extern "C" __global__ void slot_compact(int nm, int* scnt, int* slots, int* slot_of, int cap, int thr) {
    int m = blockIdx.x * blockDim.x + threadIdx.x; if (m >= nm) return;
    if (scnt[m] < thr) return;
    int w = 0; int* sl = slots + (long long)m * cap;
    for (int q = 0; q < cap; q++) { int e = sl[q]; if (e >= 0) { sl[w] = e; slot_of[e] = m * cap + w; w++; } }
    for (int q = w; q < cap; q++) sl[q] = -1;
    scnt[m] = w;
}
extern "C" __global__ void slot_insert(int nf, const int* fail, const float* Pf, const float* glo, float gh, const int* dims, const int* cmap,
                                       int* scnt, int* slots, int* slot_of, int cap, int* overflow) {
    int t = blockIdx.x * blockDim.x + threadIdx.x; if (t >= nf) return;
    int s = fail[t];
    int ci = clampi((int)floorf((Pf[3 * s] - glo[0]) / gh), 0, dims[0] - 1), cj = clampi((int)floorf((Pf[3 * s + 1] - glo[1]) / gh), 0, dims[1] - 1);
    int ck = clampi((int)floorf((Pf[3 * s + 2] - glo[2]) / gh), 0, dims[2] - 1);
    int m = cmap[(ci * dims[1] + cj) * dims[2] + ck];
    int q = atomicAdd(scnt + m, 1);
    if (q < cap) { slots[(long long)m * cap + q] = s; slot_of[s] = m * cap + q; } else atomicMax(overflow, 2);
}

// ---------------------------------------------------------------- full energies and overlap count (diagnostics)
extern "C" __global__ void joint_all(int M, const int* etype, const int* eidx, const int* run_id, const double* eL, const double* eOm,
        const double* NRM, const double* BT, const double* BU, const double* FT, const double* FU, const int* u_in, const int* u_out, int NB,
        double LP, double CT, double* EJ) {
    int e = blockIdx.x * blockDim.x + threadIdx.x; if (e >= M) return;
    if (e == 0 || run_id[e] != run_id[e - 1]) { EJ[e] = 0.0; return; }
    double to[3], uo[3], ti[3], ui[3];
    frame_of(e - 1, 0, etype, eidx, NRM, BT, BU, FT, FU, u_in, u_out, NB, to, uo);
    frame_of(e, 1, etype, eidx, NRM, BT, BU, FT, FU, u_in, u_out, NB, ti, ui);
    EJ[e] = joint_E(to, uo, ti, ui, eL[e], eOm[e], LP, CT);
}
extern "C" __global__ void attr_all(int N, const double* NPOS, const double* NNRM, const int* gn_cs, const int* gn_ce, const int* gn_idx,
        const double* cen, const float* nlo_, float nh, const int* nd, double D0, double D1, double cpc, double* U) {
    int n = blockIdx.x * blockDim.x + threadIdx.x; if (n >= N) return;
    Grid gn = {gn_cs, gn_ce, gn_idx};
    U[n] = attr(n, NPOS + 3 * n, NNRM + 3 * n, -1, -1, NPOS, NNRM, gn, cen, nlo_, nh, nd, D0, D1, cpc, 0.0f);
}
extern "C" __global__ void overlap_all(int nch, const float* Pf, const float* Rf, const int* Kd, const int* Od, const double* SA, const double* SB,
        const int* scnt, const int* slots, int cap, const int* cmap, const int* gs_cs, const int* gs_ce, const int* gs_idx, int gs_n,
        const float* glo, float gh, const int* dims, int* flag) {
    int e = blockIdx.x * blockDim.x + threadIdx.x; if (e >= nch) return;
    SGrid gd = {scnt, slots, cap, cmap}; XGrid gs = {gs_cs, gs_ce, gs_idx, gs_n};
    flag[e] = hit(Pf[3 * e], Pf[3 * e + 1], Pf[3 * e + 2], Rf[e], Kd[e], Od[e], SA[e], SB[e], -1, -1, e, Pf, Rf, Kd, Od, SA, SB, gd, gs, glo, gh, dims) ? 1 : 0;
}
"""


class _CellGrid:
    """dense sorted cell list over a box (centred float coordinates), rebuilt by a stable sort of cell keys"""

    def __init__(self, G, lo_c, hi_c, h, n, dense=True):
        cp = G.cp; self.G = G; self.h = np.float32(h); self.n = n
        dims = (np.ceil((hi_c - lo_c) / h).astype(np.int64) + 1); self.dims_h = dims; self.ncell = int(np.prod(dims))
        self.lo = cp.asarray(lo_c.astype(np.float32)); self.dims = cp.asarray(dims.astype(np.int32))
        if dense: self.cs = cp.full(self.ncell, -1, np.int32); self.ce = cp.zeros(self.ncell, np.int32)
        self.key = cp.zeros(max(n, 1), np.int32); self.skey = None; self.idx = cp.zeros(1, np.int32)

    def fill(self, key, offset=0):
        cp = self.G.cp; n = self.n
        if self.skey is not None: self.G._launch("cell_clear", n, (np.int32(n), self.skey, self.cs))
        o = cp.argsort(key[:n]); self.skey = key[:n][o]; self.idx = (o + offset).astype(np.int32)
        self.G._launch("cell_fill", n, (np.int32(n), self.skey, self.cs, self.ce))


class GPURelax:
    """one relaxation system on the GPU; run(n_moves) advances it by exactly n_moves serial-equivalent proposals"""

    def __init__(self, sysd, geom, fields, params, seed, box_lo, box_hi):
        import cupy as cp
        self.cp = cp; self.p = p = dict(RDEF); p.update(params or {})
        self.mod = cp.RawModule(code=_SRC, options=("-std=c++14",))
        self.K = {n: self.mod.get_function(n) for n in ("prop_box", "prop_check", "prop_reset", "execute", "cell_keys", "nuc_keys", "cell_clear", "cell_fill",
                                                     "dilate_mark", "run_first", "cell_start", "slot_fill", "slot_compact", "slot_insert", "joint_all", "attr_all", "overlap_all")}
        S = sysd; self.S = S; self.seed = np.uint64(seed)
        D = lambda x: cp.asarray(np.ascontiguousarray(x))
        self.N, self.M, self.n_chain = S["N"], len(S["etype"]), S["n_chain"]; self.ns = len(S["P"])
        cen = 0.5 * (np.asarray(box_lo) + np.asarray(box_hi)); self.cen_h = cen; self.cen = D(cen)
        self.P = D(S["P"].ravel()); self.Pf = D((S["P"] - cen).astype(np.float32).ravel())
        self.Rd = D(S["Rd"]); self.Rf = D(S["Rd"].astype(np.float32)); self.Kd = D(S["Kd"]); self.Od = D(S["Od"]); self.SA = D(S["SA"]); self.SB = D(S["SB"])
        for k in ("etype", "eidx", "run_id", "es0", "es1", "eL", "eOm", "att_bead", "u_in", "u_out"): setattr(self, k, D(S[k]))
        self.NPOS = D(S["pos"].ravel()); self.NRM = D(S["Rm"].reshape(-1)); self.BT = D(S["BT"].ravel()); self.BU = D(S["BU"].ravel())
        self.NNRM = D((S["Rm"] @ geom["nrm"]).ravel())
        self.FP = D(geom["FP"].ravel()); self.FT = D(geom["FT"].ravel()); self.FU = D(geom["FU"].ravel()); self.NB = np.int32(len(geom["FP"]) - 1)
        # per-region allowed-region fields (region k: spheres with sreg == k, world coordinates = stored - toff[k])
        nreg = len(fields); self.sreg = D(S.get("sreg", np.zeros(self.n_chain, np.int32))); self.toff = D(np.asarray(S.get("toff", np.zeros((1, 3))), np.float64).ravel())
        fh_, fl_, fd_, fb_, has_, oks, cls = [], [], [], [], [], [], []; base = 0
        for fld in fields:
            if fld is None:
                has_.append(0); fh_.append(1.0); fl_.append(np.zeros(3)); fd_.append([2, 2, 2]); fb_.append(base); continue
            flo, fh, fok, fcl = fld
            has_.append(1); fh_.append(float(fh)); fl_.append(np.asarray(flo, np.float64)); fd_.append(list(np.asarray(fok).shape)); fb_.append(base)
            oks.append(np.asarray(fok, np.uint8).ravel()); cls.append(np.asarray(fcl, np.float32).ravel()); base += oks[-1].size
        self.fhas = D(np.array(has_, np.int32)); self.fhv = D(np.array(fh_, np.float64)); self.flo = D(np.array(fl_, np.float64).ravel())
        self.fdims = D(np.array(fd_, np.int32).ravel()); self.fbase = D(np.array(fb_, np.int64))
        self.fok = D(np.concatenate(oks) if oks else np.zeros(1, np.uint8)); self.fcl = D(np.concatenate(cls) if cls else np.zeros(1, np.float32))
        self.fixcum = D(np.r_[0, np.cumsum(S.get("fixel", np.zeros(self.M, np.int32)))].astype(np.int32))
        lo_c = np.asarray(box_lo) - cen; hi_c = np.asarray(box_hi) - cen
        # fixed spheres: sorted cell list (static); chain spheres: slot cell list updated in place; nucleosome centres: sorted, per batch
        nf = self.ns - self.n_chain
        self.gs = _CellGrid(self, lo_c, hi_c, p["GH"], nf, dense=False)
        self.gs.cs = cp.full(self.gs.ncell, -1, np.int32); self.gs.ce = self.gs.cs; self.gs_n = np.int32(nf)
        if nf > 0:
            self._launch("cell_keys", nf, (np.int32(nf), np.int32(self.n_chain), self.Pf, self.gs.lo, self.gs.h, self.gs.dims, self.gs.key))
            o = cp.argsort(self.gs.key); self.gs.skey = self.gs.key[o]; self.gs.idx = (o + self.n_chain).astype(np.int32); del o
            self._launch("cell_start", nf, (np.int32(nf), self.gs.skey, self.gs.cs))
        else:
            self.gs.skey = cp.zeros(1, np.int32)
        self.gd = _CellGrid(self, lo_c, hi_c, p["GH"], self.n_chain, dense=False)      # keys / sorting at slot rebuilds (no dense lists)
        self._launch("cell_keys", self.n_chain, (np.int32(self.n_chain), np.int32(0), self.Pf, self.gd.lo, self.gd.h, self.gd.dims, self.gd.key))
        occ = int(cp.unique(self.gd.key, return_counts=True)[1].max())
        self.cap = int(p.get("CAP", 0)) or int(max(32, occ + 16))
        self.slot_of = cp.full(self.n_chain, -1, np.int32); self.overflow = cp.zeros(2, np.int32); self.failmax = 1 << 16
        self.fail = cp.zeros(self.failmax, np.int32); self.n_slot_rebuilds = 0; self.n_slot_compactions = 0
        self.gn = _CellGrid(self, lo_c, hi_c, max(p["D1"], 9.0), self.N)
        self._slot_rebuild(); self._nuc_rebuild()
        # coarse conflict grid
        cg = p["CG"]; self.cg = np.float32(cg)
        cd = (np.ceil((hi_c - lo_c) / cg).astype(np.int64) + 1); self.cdims = D(cd.astype(np.int32)); self.ncc = int(np.prod(cd)); self.clo = D(lo_c.astype(np.float32))
        self.owner = cp.full(self.ncc, 2147483647, np.int32)
        rid = S["run_id"]; e = np.arange(1, self.M - 1); hinge = e[rid[1:-1] == rid[:-2]]
        self.hinge = D(hinge.astype(np.int32)); self.nh = len(hinge)
        self.next_id = 0; self.q = cp.zeros(0, np.int64)
        self.EJ = cp.zeros(self.M, np.float64)
        self.cpc = np.float64(np.cos(np.radians(p["PSI_C"])))
        self._joint_all(self.EJ); self.EJ0 = self.EJ.get()
        self.E_el0 = float(self.EJ.sum()); self.E_at0 = self.attraction_total()
        self.cntd = cp.zeros(8, np.uint64)     # accepted, rej_overlap, rej_field, rej_energy, degenerate, dE (fixed point), dU (fixed point)
        self.moves_done = 0; self.n_batches = 0; self.gpu_time = 0.0; self.Kq = int(p["BATCH"])
        self.trace = [[0, self.E_el0, self.E_at0, 0, 0, 0]]

    def _launch(self, name, n, args, tpb=128):
        if n > 0: self.K[name](((n + tpb - 1) // tpb,), (tpb,), args)

    def counters(self):
        c = self.cntd.get().view(np.int64)
        return c[:5].copy(), self.E_el0 + c[5] / 2.0 ** 32, self.E_at0 + c[6] / 2.0 ** 32

    def _slot_rebuild(self):
        """full rebuild of the chain-sphere slot lists over the cells within DIL cells of any chain sphere"""
        cp = self.cp; g = self.gd; n = self.n_chain
        self._launch("cell_keys", n, (np.int32(n), np.int32(0), self.Pf, g.lo, g.h, g.dims, g.key))
        o = cp.argsort(g.key); g.skey = g.key[o]; g.idx = o.astype(np.int32); del o
        mask = cp.zeros(g.ncell, np.uint8)
        self._launch("dilate_mark", n, (np.int32(n), g.key, g.dims, np.int32(self.p["DIL"]), mask))
        self.cmap = None; self.scnt = None; self.slots = None
        cm = cp.cumsum(mask, dtype=np.int32); self.nmap = int(cm[-1])
        cp.ElementwiseKernel("uint8 m", "int32 c", "c = m ? c - 1 : -1", "cmap_fin")(mask, cm); self.cmap = cm; del mask
        firstc = cp.zeros(self.nmap, np.int32)
        self._launch("run_first", n, (np.int32(n), g.skey, self.cmap, firstc))
        self.scnt = cp.zeros(self.nmap, np.int32); self.slots = cp.full(self.nmap * self.cap, -1, np.int32); self.slot_of[:] = -1
        self.overflow[:] = 0
        self._launch("slot_fill", n, (np.int32(n), g.skey, g.idx, firstc, self.cmap, self.scnt, self.slots, self.slot_of, np.int32(self.cap), self.overflow)); del firstc
        if int(self.overflow.get()[0]):
            raise RuntimeError("cell capacity exceeded at rebuild; raise CAP")
        self.n_slot_rebuilds += 1

    def _slot_repair(self):
        ov = self.overflow.get()
        if ov[0] == 1:
            nf = int(min(ov[1], self.failmax)); g = self.gd
            self._launch("slot_compact", self.nmap, (np.int32(self.nmap), self.scnt, self.slots, self.slot_of, np.int32(self.cap), np.int32(self.cap)))
            self.overflow[:] = 0
            self._launch("slot_insert", nf, (np.int32(nf), self.fail, self.Pf, g.lo, g.h, g.dims, self.cmap, self.scnt, self.slots, self.slot_of, np.int32(self.cap), self.overflow))
            self.n_slot_compactions += 1
            ov = self.overflow.get()
        if ov[0] >= 2:
            self._slot_rebuild()

    def _nuc_rebuild(self):
        g = self.gn; self._launch("nuc_keys", self.N, (np.int32(self.N), self.NPOS, self.cen, g.lo, g.h, g.dims, g.key)); g.fill(g.key)

    def _joint_all(self, EJ):
        p = self.p
        self._launch("joint_all", self.M, (np.int32(self.M), self.etype, self.eidx, self.run_id, self.eL, self.eOm, self.NRM, self.BT, self.BU, self.FT, self.FU,
                                           self.u_in, self.u_out, self.NB, np.float64(p["LP"]), np.float64(p["CTW"]), EJ))

    def attraction_total(self):
        cp = self.cp; p = self.p; U = cp.zeros(self.N, np.float64); g = self.gn
        self._launch("attr_all", self.N, (np.int32(self.N), self.NPOS, self.NNRM, g.cs, g.ce, g.idx, self.cen, g.lo, g.h, g.dims,
                                          np.float64(p["D0"]), np.float64(p["D1"]), self.cpc, U))
        return float(0.5 * p["EPS"] * U.sum())

    def energies_recomputed(self):
        self._nuc_rebuild(); EJ = self.cp.zeros(self.M, np.float64); self._joint_all(EJ)
        return float(EJ.sum()), self.attraction_total()

    def count_overlaps(self):
        cp = self.cp; self._slot_rebuild(); fl = cp.zeros(self.n_chain, np.int32); gd, gs = self.gd, self.gs
        self._launch("overlap_all", self.n_chain, (np.int32(self.n_chain), self.Pf, self.Rf, self.Kd, self.Od, self.SA, self.SB, self.scnt, self.slots, np.int32(self.cap), self.cmap,
                                                   gs.cs, gs.skey, gs.idx, self.gs_n, gd.lo, gd.h, gd.dims, fl))
        return int(fl.sum())

    def run(self, n_moves, n_report=50):
        """advance by exactly n_moves proposals of the serial stream (the queue is drained at the end)"""
        cp = self.cp; p = self.p; NG = 8
        Kmax = int(p["BATCH"]); maxsph = np.int32(4096)
        issued = 0; done0 = self.moves_done
        per = max(n_moves // n_report, 1); nxt = per
        pa = cp.zeros(Kmax, np.int32); pb = cp.zeros(Kmax, np.int32); box = cp.zeros(6 * NG * Kmax, np.int32); ngr = cp.zeros(Kmax, np.int32)
        okf = cp.zeros(Kmax, np.int32); keep = cp.zeros(Kmax, np.uint8)
        gd, gs, gn = self.gd, self.gs, self.gn
        ex_const = (self.etype, self.eidx, self.es0, self.es1, self.eL, self.eOm, self.att_bead, self.NPOS, self.NRM, self.NNRM, self.BT, self.BU, self.EJ,
                    self.P, self.Pf, self.Rd, self.Rf, self.Kd, self.Od, self.SA, self.SB, self.cen,
                    gs.cs, gs.skey, gs.idx, self.gs_n, gd.lo, gd.h, gd.dims)
        ex_tail = (self.sreg, self.toff, self.fhas, self.fbase, self.fdims, self.flo, self.fhv, self.fok, self.fcl, np.float64(p["R_CORE_CLEAR"]), np.float64(p["R_BEAD_CLEAR"]),
                   self.FP, self.FT, self.FU, self.u_in, self.u_out, self.NB,
                   np.float64(p["EPS"]), np.float64(p["D0"]), np.float64(p["D1"]), self.cpc, np.float64(p["LP"]), np.float64(p["CTW"]),
                   np.float64(p["DMAX"]), np.float64(p["THMAX"]))
        gne = int(p["GN_EVERY"]); self._nuc_rebuild(); since = 0
        t0 = time.time()
        while True:
            nq = len(self.q)
            nnew = min(max(self.Kq - nq, 0), n_moves - issued)
            if nnew > 0:
                self.q = cp.concatenate([self.q, cp.arange(self.next_id, self.next_id + nnew, dtype=np.int64)]); self.next_id += nnew; issued += nnew
            Q = len(self.q)
            if Q == 0: break
            q = self.q
            self._launch("prop_box", Q, (np.int32(Q), q, self.seed, self.hinge, np.int32(self.nh), np.int32(p["MSPAN"]), np.int32(self.M), self.run_id, self.fixcum, self.etype,
                                         self.es0, self.es1, self.Pf, self.clo, self.cg, self.cdims, np.float32(p["MARGIN"]), np.float32(p["MARGIN_BEAD"]), maxsph,
                                         np.int32(NG), np.int32(12), pa, pb, box, ngr, self.owner, self.cntd))
            self._launch("prop_check", Q, (np.int32(Q), pb, box, ngr, self.owner, self.cdims, np.int32(NG), okf, keep))
            okidx = cp.flatnonzero(okf[:Q]).astype(np.int32); nok = len(okidx)
            self._launch("execute", nok * 32, (np.int32(nok), okidx, q, self.seed, pa, pb, self.cntd, self.slot_of, self.scnt, self.slots, np.int32(self.cap), self.cmap, self.overflow, self.fail, np.int32(self.failmax))
                         + ex_const + (gn.cs, gn.ce, gn.idx, gn.lo, gn.h, gn.dims) + ex_tail + (np.float32(since * p["DMAX"] + 1e-3),), tpb=128)
            self._launch("prop_reset", Q, (np.int32(Q), pb, box, ngr, self.owner, self.cdims, np.int32(NG)))
            self.q = q[keep[:Q].view(bool)]
            self.moves_done += Q - len(self.q); self.n_batches += 1
            self.Kq = int(min(Kmax, max(p["QMIN"], p["QFAC"] * nok)))
            if nok > 0:
                since += 1
                if since >= gne: self._nuc_rebuild(); since = 0
                self._slot_repair()
                if self.n_batches % int(p["COMPACT_EVERY"]) == 0:      # drop tombstones (shorter cell scans); order-independent
                    self._launch("slot_compact", self.nmap, (np.int32(self.nmap), self.scnt, self.slots, self.slot_of, np.int32(self.cap), np.int32(p["COMPACT_THR"])))
            if self.moves_done - done0 >= nxt:
                c, Ee, Ea = self.counters(); self.trace.append([self.moves_done, Ee, Ea, int(c[0]), int(c[1]), int(c[3])]); nxt += per
        cp.cuda.Stream.null.synchronize()
        self.gpu_time += time.time() - t0
        return self.moves_done - done0

    @property
    def cnt(self): return self.counters()[0]
    @property
    def E_el(self): return self.counters()[1]
    @property
    def E_at(self): return self.counters()[2]

    def overlap_flags(self):
        cp = self.cp; self._slot_rebuild(); fl = cp.zeros(self.n_chain, np.int32); gd, gs = self.gd, self.gs
        self._launch("overlap_all", self.n_chain, (np.int32(self.n_chain), self.Pf, self.Rf, self.Kd, self.Od, self.SA, self.SB, self.scnt, self.slots, np.int32(self.cap), self.cmap,
                                                   gs.cs, gs.skey, gs.idx, self.gs_n, gd.lo, gd.h, gd.dims, fl))
        return fl.get()

    def attraction_per_nuc(self):
        cp = self.cp; p = self.p; U = cp.zeros(self.N, np.float64); g = self.gn; self._nuc_rebuild()
        self._launch("attr_all", self.N, (np.int32(self.N), self.NPOS, self.NNRM, g.cs, g.ce, g.idx, self.cen, g.lo, g.h, g.dims,
                                          np.float64(p["D0"]), np.float64(p["D1"]), self.cpc, U))
        return 0.5 * p["EPS"] * U.get()

    def state(self, r=None):
        """chain (all regions, or region r in its own world coordinates) in the grower's format (pos, Rm, quat, beads, beads_t, beads_u)"""
        S = self.S; P = self.P.get().reshape(-1, 3)
        pos = self.NPOS.get().reshape(-1, 3); Rm = self.NRM.get().reshape(-1, 3, 3)
        BT = self.BT.get().reshape(-1, 3); BU = self.BU.get().reshape(-1, 3)
        beads = S["beads"].copy(); et = S["etype"]; ei = S["eidx"]
        seg = et == 1; beads[ei[seg]] = P[S["es0"][seg]]
        nuc = np.flatnonzero(et == 0); ab = S["att_bead"][ei[nuc]]; m = ab >= 0
        beads[ab[m]] = P[S["es1"][nuc[m]] - 1]
        if r is None and "regions" in S and len(S["regions"]) == 1: r = 0
        if r is None:
            return dict(pos=pos, Rm=Rm, quat=mats_to_quats(Rm), beads=beads, beads_t=BT, beads_u=BU)
        g = S["regions"][r]; n = slice(g["n0"], g["n0"] + g["N"]); b = slice(g["b0"], g["b0"] + g["nb"]); T = g["T"]
        return dict(pos=pos[n] - T, Rm=Rm[n], quat=mats_to_quats(Rm[n]), beads=beads[b] - T, beads_t=BT[b], beads_u=BU[b])


def box_of(pos, guide=None, margin=200.0):
    g = pos if guide is None else np.vstack([guide, pos])
    return g.min(0) - margin, g.max(0) + margin


_BUILD = {}


def _build_one(i):
    t, geom, p = _BUILD["tasks"][i], _BUILD["geom"], _BUILD["p"]
    ch = t["chain"]; pos = np.asarray(ch["pos"], np.float64)
    lo, hi = box_of(pos, t.get("guide"), p["BOX_MARGIN"])
    return build_system(ch, geom, t.get("obs_pos"), t.get("obs_nrm"), lo, hi, t.get("obs_beads"), t.get("fixed"), p.get("KEEP_NM") or None), (lo, hi)


def _prepare(tasks, geom, p):
    t0 = time.time()
    _BUILD.update(tasks=tasks, geom=geom, p=p)
    nw = min(int(p.get("BUILD_WORKERS", 1) or 1), len(tasks))
    try:
        if nw > 1:              # fork: workers read the tasks from the module global (no pickling of the inputs)
            import multiprocessing as mp
            with mp.get_context("fork").Pool(nw) as pool:
                built = pool.map(_build_one, range(len(tasks)), chunksize=1)
        else:
            built = [_build_one(i) for i in range(len(tasks))]
    finally:
        _BUILD.clear()
    systems = [b[0] for b in built]; boxes = [b[1] for b in built]; fields = [t.get("field") for t in tasks]
    S, blo, bhi = combine(systems, boxes)
    return S, blo, bhi, fields, time.time() - t0


def relax_many(tasks, geom, params=None, seed=1, n_report=50, snapshots=None, snapshot_cb=None):
    """Relax several independent regions in one GPU system (fills the GPU; regions must not depend on each other's results,
    e.g. non-adjacent regions of the placement schedule). tasks: list of dicts chain (grower output), obs_pos, obs_nrm,
    obs_beads, field (or None), guide, fixed. Returns [(out, diag)] in task order."""
    p = dict(RDEF); p.update(params or {})
    t_all = time.time()
    S, blo, bhi, fields, t_build = _prepare(tasks, geom, p)
    G = GPURelax(S, geom, fields, p, seed, blo, bhi)
    R = S["regions"]
    fl0 = G.overlap_flags()
    nh = G.nh; total = int(p["SWEEPS"] * nh)
    snap = {int(round(s_ * nh)): s_ for s_ in (snapshots or []) if 0 < s_ <= p["SWEEPS"]}
    prev = 0
    for mk in sorted(set(snap) | {total}):
        G.run(mk - prev, n_report=max(1, n_report * (mk - prev) // max(total, 1))); prev = mk
        if snapshot_cb is not None and mk in snap:
            if p.get("SNAP_PER_REGION"): snapshot_cb(snap[mk], G, _diag(G, p, S, None, None, None, t_build))
            else: snapshot_cb(snap[mk], G.state(), _diag(G, p, S, None, None, None, t_build))
    fl1 = G.overlap_flags()
    Eel_re, Eat_re = G.energies_recomputed()
    EJ = G.EJ.get(); Un = G.attraction_per_nuc()
    gd = _diag(G, p, S, int(fl0.sum()), int(fl1.sum()), (Eel_re, Eat_re), t_build)
    gd["wall_total_s"] = time.time() - t_all
    outs = []
    for r, (t, g) in enumerate(zip(tasks, R)):
        st = G.state(r); ch = t["chain"]
        out = dict(ch); out.update(st)
        for k in ("beads", "beads_t", "beads_u"): out[k] = out[k].astype(np.float32)
        disp = np.linalg.norm(st["pos"] - np.asarray(ch["pos"], np.float64), axis=1)
        sl = slice(g["s0"], g["s0"] + g["nc"])
        d = dict(impl="relax_gpu (chromatin review r3, GPU crankshaft MC)", region=r, n_regions=len(R), n=int(g["N"]), sweeps=float(p["SWEEPS"]),
                 eps=float(p["EPS"]), seed=int(seed), overlaps_before=int(fl0[sl].sum()), overlaps_after=int(fl1[sl].sum()),
                 E_elastic=float(EJ[g["e0"]:g["e0"] + g["M"]].sum()), E_attr=float(Un[g["n0"]:g["n0"] + g["N"]].sum()),
                 max_nuc_displacement_nm=float(disp.max()) if len(disp) else 0.0, obstacle_spheres_kept=int(g["n_obs"]),
                 batch_gpu_s=float(G.gpu_time), batch_wall_s=float(gd["wall_total_s"]), batch_moves=int(G.moves_done), batch_accepted=int(G.cnt[0]))
        if p.get("KEEP_NM") and d["max_nuc_displacement_nm"] > p["KEEP_NM"] - 15:
            d["warning"] = "displacement close to the obstacle keep radius (KEEP_NM)"
        outs.append((out, d))
    return outs, gd


def relax_chain(chain, geom, obstacles_pos, obstacles_nrm, field, params=None, seed=1, guide=None, snapshots=None, snapshot_cb=None, n_report=50,
                obs_beads=None, fixed=None):
    """One region (validation driver interface): returns (relaxed chain dict, run diagnostics)."""
    outs, gd = relax_many([dict(chain=chain, obs_pos=obstacles_pos, obs_nrm=obstacles_nrm, obs_beads=obs_beads, field=field, guide=guide, fixed=fixed)],
                          geom, params, seed, n_report, snapshots, snapshot_cb)
    out, d = outs[0]
    gd.update({k: v for k, v in d.items() if k in ("max_nuc_displacement_nm", "obstacle_spheres_kept", "impl")})
    return out, gd


def _diag(G, p, S, ov0, ov1, rec, t_build):
    EJ1 = G.EJ.get(); el = S["elink"]; lv = S["level"]
    lvj = np.where(el >= 0, lv[np.clip(el, 0, len(lv) - 1)], -1)
    ebl = {int(L): [float(G.EJ0[lvj == L].mean()), float(EJ1[lvj == L].mean()), int((lvj == L).sum())] for L in range(3) if (lvj == L).any()}
    c, Ee, Ea = G.counters()
    d = dict(params={k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in p.items()}, joint_E_by_level_before_after_n=ebl,
             runtime_s=G.gpu_time, build_s=t_build, n_moves=int(G.moves_done), n_hinges=int(G.nh), sweeps_done=G.moves_done / G.nh, n_batches=int(G.n_batches),
             accepted=int(c[0]), rej_overlap=int(c[1]), rej_field=int(c[2]), rej_energy=int(c[3]), degenerate=int(c[4]),
             E_elastic0=G.E_el0, E_elastic=Ee, E_attr0=G.E_at0, E_attr=Ea, n_chain_spheres=int(G.n_chain), n_fixed_spheres=int(G.ns - G.n_chain),
             grid_cells=int(G.gd.ncell), coarse_cells=int(G.ncc), cell_cap=int(G.cap), mapped_cells=int(G.nmap), slot_rebuilds=int(G.n_slot_rebuilds),
             slot_compactions=int(G.n_slot_compactions), n_regions=len(S.get("regions", [1])), trace=[list(map(float, t)) for t in G.trace])
    if ov0 is not None: d.update(overlaps_before=ov0, overlaps_after=ov1)
    if rec is not None: d.update(E_elastic_recomputed=rec[0], E_attr_recomputed=rec[1])
    try:
        import cupy as cp
        d["gpu_mem_pool_MB"] = cp.get_default_memory_pool().total_bytes() / 2 ** 20
    except Exception:
        pass
    return d


def relax_hook(res, geom, guide, obs_pos, obs_nrm, field, params=None, seed=1, obs_beads=None, fixed=None):
    """wholecell.chromatin.relax contract: relax(res, geom, guide, obs_pos, obs_nrm, field, params, seed, obs_beads, fixed) -> (out, diag).
    params may hold RDEF keys (EPS, SWEEPS, ...); defaults = the round-3 protocol (PROTOCOL)."""
    if (params or {}).get("python"):
        outs, gd = relax_batch_hook([dict(res=res, guide=guide, obs_pos=obs_pos, obs_nrm=obs_nrm, field=field, seed=seed, obs_beads=obs_beads,
                                          fixed=fixed)], geom, params)
        return outs[0]
    p = dict(PROTOCOL); p.update({k: v for k, v in (params or {}).items() if k in RDEF})
    if fixed is None and len(res["pos"]):
        fixed = np.zeros(len(res["pos"]), bool); fixed[0] = fixed[-1] = True
    outs, gd = relax_many([dict(chain=res, obs_pos=obs_pos, obs_nrm=obs_nrm, obs_beads=obs_beads, field=field, guide=guide, fixed=fixed)], geom, p, seed)
    out, d = outs[0]
    d.update(runtime_s=gd["runtime_s"], wall_s=gd["wall_total_s"], accepted=gd["accepted"], n_moves=gd["n_moves"])
    return out, d


def relax_batch_hook(items, geom, params=None):
    """batched form for drivers that can hand over several independent regions at once: items = list of dicts with the hook
    arguments (res, guide, obs_pos, obs_nrm, field, seed, obs_beads, fixed); one GPU system, one seed (items[0]['seed']).
    Returns ([(out, diag)] in item order, batch diag). params["python"] (an interpreter path other than this one): run the
    batch in that interpreter (the GPU env) through relax_subprocess; raises RelaxOOM when the GPU memory is exhausted."""
    py = (params or {}).get("python")
    if py and os.path.realpath(py) != os.path.realpath(sys.executable):
        return relax_subprocess(items, geom, params, py)
    p = dict(PROTOCOL); p.update({k: v for k, v in (params or {}).items() if k in RDEF})
    tasks = []
    for it in items:
        fx = it.get("fixed")
        if fx is None:
            fx = np.zeros(len(it["res"]["pos"]), bool); fx[0] = fx[-1] = True
        tasks.append(dict(chain=it["res"], obs_pos=it.get("obs_pos"), obs_nrm=it.get("obs_nrm"), obs_beads=it.get("obs_beads"), field=it.get("field"),
                          guide=it.get("guide"), fixed=fx))
    outs, gd = relax_many(tasks, geom, p, int(items[0].get("seed", 1)))
    return outs, gd


def relax(cores_pos, cores_quat, linker, chain_index, fixed_obstacles, boundary, params=None, seed=1, geom=None):
    """Array interface. cores_pos (N,3) nm, cores_quat (N,4) w,x,y,z; linker: beads, beads_t, beads_u, beads_sb, unwrap_out, unwrap_in;
    chain_index: boff, level (3 = chain break); fixed_obstacles (pos, normal[, beads]); boundary (lo, h, ok, clearance) or None.
    returns (pos, quat, linker_out, diagnostics)"""
    assert geom is not None, "geom: nucleosome_geometry(<library nucleosome entry>)"
    chain = dict(pos=np.asarray(cores_pos, np.float64), quat=np.asarray(cores_quat, np.float64), level=chain_index["level"], boff=chain_index["boff"],
                 unwrap_out=linker["unwrap_out"], unwrap_in=linker["unwrap_in"], beads=linker["beads"], beads_t=linker["beads_t"], beads_u=linker["beads_u"],
                 beads_sb=linker["beads_sb"])
    ob = fixed_obstacles[2] if len(fixed_obstacles) > 2 else None
    out, diag = relax_chain(chain, geom, fixed_obstacles[0], fixed_obstacles[1], boundary, params or PROTOCOL, seed, obs_beads=ob)
    return out["pos"], out["quat"], dict(beads=out["beads"], beads_t=out["beads_t"], beads_u=out["beads_u"]), diag


# =============================================================== subprocess bridge (core env without cupy -> GPU env)
class RelaxOOM(RuntimeError):
    """the GPU ran out of memory for this batch (the caller may split it)"""


def _enc(x):
    """numpy-version independent payload: arrays -> ("__nd__", dtype, shape, bytes); containers recursively"""
    if isinstance(x, np.ndarray):
        a = np.ascontiguousarray(x)
        return ("__nd__", a.dtype.str, a.shape, a.tobytes())
    if isinstance(x, dict):
        return {k: _enc(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return type(x)(_enc(v) for v in x)
    if isinstance(x, np.generic):
        return x.item()
    return x


def _dec(x):
    if isinstance(x, tuple) and len(x) == 4 and x[0] == "__nd__":
        return np.frombuffer(x[3], dtype=np.dtype(x[1])).reshape(x[2]).copy()
    if isinstance(x, dict):
        return {k: _dec(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return type(x)(_dec(v) for v in x)
    return x


def relax_subprocess(items, geom, params, python):
    """run relax_batch_hook(items, geom, params without "python") in another interpreter (this file as a script; numpy,
    scipy, cupy there). Payload through stdin / stdout (pickle of plain types); the child's log goes to stderr."""
    import pickle, subprocess
    prm = {k: v for k, v in (params or {}).items() if k != "python"}
    payload = pickle.dumps(_enc(dict(items=items, geom=geom, params=prm)), protocol=4)
    env = dict(os.environ); env.setdefault("PYTHONNOUSERSITE", "1")
    lock = os.environ.get("WHOLECELL_GPU_LOCK")         # one GPU job at a time across processes (flock on this file)
    fh = None
    if lock:
        import fcntl
        fh = open(lock, "a"); t0 = time.time(); fcntl.flock(fh, fcntl.LOCK_EX)
        if time.time() - t0 > 5:
            print(f"relax_gpu: waited {time.time() - t0:.0f}s for the GPU lock {lock}", file=sys.stderr, flush=True)
    try:
        r = subprocess.run([python, os.path.abspath(__file__), "--batch"], input=payload, stdout=subprocess.PIPE, stderr=None, env=env)
    finally:
        if fh is not None:
            fh.close()
    del payload
    if r.returncode == 75:
        raise RelaxOOM("relax_gpu subprocess: GPU out of memory")
    if r.returncode != 0:
        raise RuntimeError(f"relax_gpu subprocess failed (exit {r.returncode}; {python})")
    outs, gd = _dec(pickle.loads(r.stdout))
    gd["subprocess_python"] = python
    return [tuple(o) for o in outs], gd


def _main_batch():
    import pickle
    out_stream = sys.stdout.buffer; sys.stdout = sys.stderr
    z = _dec(pickle.loads(sys.stdin.buffer.read()))
    try:
        outs, gd = relax_batch_hook(z["items"], z["geom"], z["params"])
    except Exception as e:                       # cupy.cuda.memory.OutOfMemoryError (and the driver's own allocation errors)
        if "OutOfMemory" in type(e).__name__ or "out of memory" in str(e).lower():
            print(f"relax_gpu: GPU out of memory: {e}", file=sys.stderr, flush=True)
            sys.exit(75)
        raise
    gd = {k: v for k, v in gd.items() if k != "trace"}
    out_stream.write(pickle.dumps(_enc(([list(o) for o in outs], gd)), protocol=4)); out_stream.flush()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--batch"]:
        _main_batch()
