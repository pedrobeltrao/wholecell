# new in wholecell (next build, 2026-12-06): port of the DNA-constrained nucleosome placement prototype
# (data/derived/chromatin_review_2026-12-05/prototype_r2/dnachain2.py, round 2 = round 1 + per-nucleosome u0); one module
# for both cells (Jurkat chromatin v9 back-mapping jurkat/chromatin/s5v9_place.py, yeast plugins/yeast/preplaced/rabl_chromatin.py).
# Changes against the prototype (placement identical, checked by tests/test_chromatin_dnachain.py):
#   - the nucleosome geometry is computed from any library nucleosome entry with its DNA (beads + kind, strands I, J):
#     Jurkat 1KX5 (the frame of the v8 / v9 chromatin and of the next-build 8GUK entry), yeast 1ID3 (v9 frame);
#   - obstacle entries carry the owner OBST (was -1) and any radius (the grid search radius follows the largest radius);
#   - grow_chain can start from a FIXED first nucleosome (region junctions: the first nucleosome of a region is the last
#     one of the previous region, whose last link is inserted with owner -1 = "the link entering nucleosome 0").
"""DNA-constrained nucleosome chain growth (grow_chain) and the 1D sanitiser (sanitize_1d).

One function places the nucleosomes of both cells; it replaces the Jurkat clutch / random-quaternion walk (chromatin v8
s5_backmap.walk_units + anchors) and the yeast random-quaternion fibre walk (pack3d.fiber_walks). Everything a
nucleosome's pose depends on is the DNA:

  nucleosome geometry  a library nucleosome with its DNA (nucleosome_geometry): DNA axis point / travel tangent / base-pair
                       vector of every nucleosomal bp (bp 0 = entry ... NB = exit; strand I runs entry -> exit; 8GUK
                       labels the ends the other way round). Two states per nucleosome, by its base unwrapping u0:
                       closed (u0 = 0: the crystal stem, H1-bound) or open (u0 = U_OPEN = 10 bp at each end, H1-free:
                       entry / exit frames = the DNA-path frames at bp u0 and NB - u0).
  linker               B-DNA as a chain of 3-bp segments (rise 0.34 nm/bp, twist 360/10.5 deg/bp, right-handed), from
                       the exit bp of nucleosome i to the entry bp of i+1: n_link + 1 bp steps (+ unwrapped bp),
                       n_link = bp[i+1] - bp[i] - 147. Thermal noise per segment of s bp: bend (2 components)
                       ~ N(0, 0.34 s / LP), twist ~ N(0, 0.34 s / C). The rotational setting of nucleosome i+1 follows
                       from the linker length (NRL-dependent zig-zag); there is no other orientation rule.
  next nucleosome      the rigid transform that puts its entry bp frame (point, inward tangent, bp vector) on the end
                       frame of the linker.
  guidance             configurational-bias (Rosenbluth) choice among K candidate linkers; weight
                       exp(-|x - g_k|^2 / 2 SIG^2) towards the coarse-path point g_k (Jurkat: the 10 kb polymer Bezier
                       guide; yeast: the arm backbone), hard leash |x - g_k| < LEASH, optional exp(EPS_STACK n_stacked)
                       (default 0).
  long linkers         grown in chunks of <= CHUNK bp, each a Rosenbluth step with the guide interpolated along the DNA.
  excluded volume      tail-free core = 13 spheres of radius 3.0 nm in the disc plane (centre + 12 at 2.6 nm); linker DNA
                       beads of radius 1.0 nm every 3 bp. Core-core, linker-core (own flanking cores ignored within
                       EXCL nm of contour from the attachment point), linker-linker; against the chain and fixed obstacles.
  volume               allowed-region field (flo, fh, fok, fcl): centre clearance >= R_CORE_CLEAR, beads >= R_BEAD_CLEAR.
  dead ends            local unwrapping of the ends (u0 .. UMAX bp); fresh candidates, backtracking (1 .. 32 steps); after
                       BT_MAX backtracks escalation (LP/4, C/4, 2K, leash x 1.6) [level 2]; free placement near the
                       guide point [level 3: the link is not physical].
Outputs: pos, rotation matrices / quaternions (w, x, y, z; world = R @ (library beads - mean) + pos), per-link level and
unwrapping, linker bead centres (+ segment frames t, u and bp per segment, used by the relaxation hook).
"""
import numpy as np, numba as nb

OMEGA = 2 * np.pi / 10.5          # rad / bp (free B-DNA)
RISE = 0.34                       # nm / bp
SEG_BP = 3
R_SPH, RING_R, N_RING = 3.0, 2.6, 12
R_BEAD = 1.0
TOL = 0.2
U_OPEN = 10                       # bp unwrapped at each end of an open (H1-free) nucleosome (prototype round 2)
OBST = -(1 << 40)                 # owner of fixed obstacle entries (never equal to a nucleosome or link index)
EXCL = 5.0                        # nm of contour next to an attachment point not checked against that core (DNA leaves the core tangentially at the superhelix radius 4.2 nm; a straight linker clears the 3 nm core spheres + 1 nm bead after ~4 nm)


def load_geometry(path):
    """nucleosome_geometry of a library entry file (npz with beads, kind)"""
    z = np.load(path)
    return nucleosome_geometry(z["beads"], z["kind"])


def nucleosome_geometry(beads, kind):
    """local frame of a library nucleosome entry (beads - mean, the frame its quaternions refer to): per-bp DNA frames,
    entry / exit frames and the tail-free core spheres. DNA beads (kind 1): strand I (entry -> exit) then strand J."""
    b = np.asarray(beads, np.float64); k = np.asarray(kind)
    c0 = b.mean(0)
    d = b[k == 1]
    nrm = np.linalg.eigh(np.cov(d.T))[1][:, 0]
    na = np.linalg.eigh(np.cov((b - c0).T))[1][:, 0]
    if nrm @ na < 0: nrm = -nrm
    n = len(d) // 2; I, J = d[:n], d[n:][::-1]          # J reversed: J[i] pairs with I[i]
    ax = 0.5 * (I + J)
    e_in, e_out = ax[0] - c0, ax[-1] - c0
    a_in = ax[3] - ax[0]; a_in /= np.linalg.norm(a_in)               # inward travel direction at the entry bp
    t_out = ax[-1] - ax[-4]; t_out /= np.linalg.norm(t_out)          # outward travel direction at the exit bp
    def perp(v, t):
        v = v - t * (v @ t); return v / np.linalg.norm(v)
    u_in = perp(I[0] - J[0], a_in); u_out = perp(I[-1] - J[-1], t_out)
    # core spheres in the disc plane (normal = DNA PCA normal)
    e1 = np.cross(nrm, [1.0, 0, 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(nrm, e1)
    ang = np.arange(N_RING) * 2 * np.pi / N_RING
    sph = np.vstack([np.zeros(3), RING_R * (np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2)])
    dyad = (I[0] + J[0] + I[-1] + J[-1]) / 4 - c0; dyad -= nrm * (dyad @ nrm); dyad /= np.linalg.norm(dyad)
    # per-bp frames (bp 0 = entry ... 146 = exit): axis point, travel tangent, bp vector
    nb_ = len(ax)
    FT = np.zeros((nb_, 3)); FU = np.zeros((nb_, 3))
    for j in range(nb_):
        a0, a1 = max(j - 2, 0), min(j + 2, nb_ - 1)
        t = ax[a1] - ax[a0]; t /= np.linalg.norm(t); FT[j] = t; FU[j] = perp(I[j] - J[j], t)
    FT[0] = a_in; FU[0] = u_in; FT[-1] = t_out; FU[-1] = u_out
    return dict(FP=ax - c0, FT=FT, FU=FU, c0=c0, e_in=e_in, e_out=e_out, a_in=a_in, t_out=t_out, u_in=u_in, u_out=u_out, nrm=nrm, dyad=dyad, sph=sph,
                beads=b - c0, kind=k)


# ------------------------------------------------------------------ small numba helpers
@nb.njit(cache=True, fastmath=True)
def rodrigues(v, k, ang, out):
    """rotate v about unit axis k by ang"""
    c = np.cos(ang); s = np.sin(ang)
    kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2]
    cx = k[1] * v[2] - k[2] * v[1]; cy = k[2] * v[0] - k[0] * v[2]; cz = k[0] * v[1] - k[1] * v[0]
    out[0] = v[0] * c + cx * s + k[0] * kv * (1 - c)
    out[1] = v[1] * c + cy * s + k[1] * kv * (1 - c)
    out[2] = v[2] * c + cz * s + k[2] * kv * (1 - c)


@nb.njit(cache=True, fastmath=True)
def renorm_frame(t, u):
    n = np.sqrt(t[0] ** 2 + t[1] ** 2 + t[2] ** 2)
    for i in range(3): t[i] /= n
    d = t[0] * u[0] + t[1] * u[1] + t[2] * u[2]
    for i in range(3): u[i] -= d * t[i]
    n = np.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2)
    for i in range(3): u[i] /= n


@nb.njit(cache=True, fastmath=True)
def mat_to_quat(R, q):
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    if tr > 0:
        s = np.sqrt(tr + 1.0) * 2; q[0] = 0.25 * s; q[1] = (R[2, 1] - R[1, 2]) / s; q[2] = (R[0, 2] - R[2, 0]) / s; q[3] = (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = np.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2; q[0] = (R[2, 1] - R[1, 2]) / s; q[1] = 0.25 * s; q[2] = (R[0, 1] + R[1, 0]) / s; q[3] = (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = np.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2; q[0] = (R[0, 2] - R[2, 0]) / s; q[1] = (R[0, 1] + R[1, 0]) / s; q[2] = 0.25 * s; q[3] = (R[1, 2] + R[2, 1]) / s
    else:
        s = np.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2; q[0] = (R[1, 0] - R[0, 1]) / s; q[1] = (R[0, 2] + R[2, 0]) / s; q[2] = (R[1, 2] + R[2, 1]) / s; q[3] = 0.25 * s
    if q[0] < 0:
        for i in range(4): q[i] = -q[i]


@nb.njit(cache=True, fastmath=True)
def rand_rot(R):
    """uniform random rotation matrix"""
    u1 = np.random.random(); u2 = np.random.random(); u3 = np.random.random()
    w = np.sqrt(1 - u1) * np.sin(2 * np.pi * u2); x = np.sqrt(1 - u1) * np.cos(2 * np.pi * u2)
    y = np.sqrt(u1) * np.sin(2 * np.pi * u3); z = np.sqrt(u1) * np.cos(2 * np.pi * u3)
    R[0, 0] = 1 - 2 * (y * y + z * z); R[0, 1] = 2 * (x * y - z * w); R[0, 2] = 2 * (x * z + y * w)
    R[1, 0] = 2 * (x * y + z * w); R[1, 1] = 1 - 2 * (x * x + z * z); R[1, 2] = 2 * (y * z - x * w)
    R[2, 0] = 2 * (x * z - y * w); R[2, 1] = 2 * (y * z + x * w); R[2, 2] = 1 - 2 * (x * x + y * y)


# ------------------------------------------------------------------ allowed-region field
@nb.njit(cache=True, fastmath=True)
def clearance(x, y, z, flo, fh, fok, fcl):
    """allowed-region clearance (nm) at a point: -1 if outside the label mask (nearest voxel), else trilinear distance field"""
    fx = (x - flo[0]) / fh - 0.5; fy = (y - flo[1]) / fh - 0.5; fz = (z - flo[2]) / fh - 0.5
    nx, ny, nz = fcl.shape
    if fx < 0 or fy < 0 or fz < 0 or fx >= nx - 1 or fy >= ny - 1 or fz >= nz - 1:
        return -1.0
    i = int(fx); j = int(fy); k = int(fz)
    tx = fx - i; ty = fy - j; tz = fz - k
    if fok[int(fx + 0.5), int(fy + 0.5), int(fz + 0.5)] == 0:
        return -1.0
    c00 = fcl[i, j, k] * (1 - tx) + fcl[i + 1, j, k] * tx
    c01 = fcl[i, j, k + 1] * (1 - tx) + fcl[i + 1, j, k + 1] * tx
    c10 = fcl[i, j + 1, k] * (1 - tx) + fcl[i + 1, j + 1, k] * tx
    c11 = fcl[i, j + 1, k + 1] * (1 - tx) + fcl[i + 1, j + 1, k + 1] * tx
    c0 = c00 * (1 - ty) + c10 * ty; c1 = c01 * (1 - ty) + c11 * ty
    return c0 * (1 - tz) + c1 * tz


# ------------------------------------------------------------------ spatial hash with LIFO removal
# entry e: cen[e], rad[e], kind[e] (0 core centre sphere, 2 core ring sphere, 1 linker bead), own[e] (nucleosome index for
# cores, link index for beads; obstacles: -1), sA[e] contour from the link start, sB[e] contour to the link end (beads)
@nb.njit(cache=True)
def cell_of(x, y, z, glo, gh, dims):
    i = int((x - glo[0]) / gh); j = int((y - glo[1]) / gh); k = int((z - glo[2]) / gh)
    if i < 0: i = 0
    if j < 0: j = 0
    if k < 0: k = 0
    if i >= dims[0]: i = dims[0] - 1
    if j >= dims[1]: j = dims[1] - 1
    if k >= dims[2]: k = dims[2] - 1
    return (i * dims[1] + j) * dims[2] + k


@nb.njit(cache=True)
def g_add(G, x, y, z, r, kind, own, sA, sB):
    glo, gh, dims, head, nxt, cen, rad, knd, own_, sa, sb, cnt, rmx = G
    e = cnt[0]
    c = cell_of(x, y, z, glo, gh, dims)
    cen[e, 0] = x; cen[e, 1] = y; cen[e, 2] = z; rad[e] = r; knd[e] = kind; own_[e] = own; sa[e] = sA; sb[e] = sB
    if r > rmx[0]:
        rmx[0] = r
    nxt[e] = head[c]; head[c] = e; cnt[0] = e + 1


@nb.njit(cache=True)
def g_pop_to(G, n):
    """remove the most recent entries until cnt == n (LIFO)"""
    glo, gh, dims, head, nxt, cen, rad, knd, own_, sa, sb, cnt, rmx = G
    while cnt[0] > n:
        e = cnt[0] - 1
        c = cell_of(cen[e, 0], cen[e, 1], cen[e, 2], glo, gh, dims)
        head[c] = nxt[e]
        cnt[0] = e


@nb.njit(cache=True, fastmath=True)
def g_hit(G, x, y, z, r, mode, a_own, a_link, s_from, s_to):
    """hit code (0 none, 1 core a_own, 2 core a_own-1, 3 other core, 4 bead same link, 5 bead link a_link-1, 6 other bead) if a sphere (x,y,z,r) overlaps any grid entry, with exclusions.
    mode 1 (linker bead of link a_link, contour s_from from its start / s_to to its end): ignore core a_own (= link start
      nucleosome) if s_from < EXCL; ignore beads of the same link within 3 beads' contour (|sA - s_from| < 3.5); ignore beads
      of link a_link-1 with sB < EXCL when s_from < EXCL (both next to the shared nucleosome).
    mode 2 (core sphere of new nucleosome a_own, entered by link a_link): ignore beads of link a_link with sB < EXCL.
    """
    glo, gh, dims, head, nxt, cen, rad, knd, own_, sa, sb, cnt, rmx = G
    R = r + rmx[0]                    # largest entry radius in the grid (R_SPH unless larger obstacles were added)
    i0 = int((x - R - glo[0]) / gh); i1 = int((x + R - glo[0]) / gh)
    j0 = int((y - R - glo[1]) / gh); j1 = int((y + R - glo[1]) / gh)
    k0 = int((z - R - glo[2]) / gh); k1 = int((z + R - glo[2]) / gh)
    if i0 < 0: i0 = 0
    if j0 < 0: j0 = 0
    if k0 < 0: k0 = 0
    if i1 >= dims[0]: i1 = dims[0] - 1
    if j1 >= dims[1]: j1 = dims[1] - 1
    if k1 >= dims[2]: k1 = dims[2] - 1
    for i in range(i0, i1 + 1):
        for j in range(j0, j1 + 1):
            for k in range(k0, k1 + 1):
                e = head[(i * dims[1] + j) * dims[2] + k]
                while e >= 0:
                    dx = cen[e, 0] - x; dy = cen[e, 1] - y; dz = cen[e, 2] - z
                    lim = rad[e] + r - TOL
                    if dx * dx + dy * dy + dz * dz < lim * lim:
                        skip = False
                        if mode == 1:
                            if knd[e] != 1:
                                if own_[e] == a_own and s_from < EXCL:
                                    skip = True
                            else:
                                if own_[e] == a_link and abs(sa[e] - s_from) < 3.5:
                                    skip = True
                                elif own_[e] == a_link - 1 and sb[e] < EXCL and s_from < EXCL:
                                    skip = True
                        elif mode == 2:
                            if knd[e] == 1 and own_[e] == a_link and sb[e] < EXCL:
                                skip = True
                        if not skip:
                            if knd[e] != 1:
                                if own_[e] == a_own: return 1
                                if own_[e] == a_own - 1: return 2
                                return 3
                            if own_[e] == a_link: return 4
                            if own_[e] == a_link - 1: return 5
                            return 6
                    e = nxt[e]
    return 0


@nb.njit(cache=True, fastmath=True)
def n_stacked(G, x, y, z, nx_, ny_, nz_, pos, nrm, self_prev):
    """placed nucleosomes in tight stacking geometry with a candidate (d < 8 nm, theta < 25 deg, psi < 30 deg both)"""
    glo, gh, dims, head, nxt, cen, rad, knd, own_, sa, sb, cnt, rmx = G
    R = 8.0
    i0 = max(int((x - R - glo[0]) / gh), 0); i1 = min(int((x + R - glo[0]) / gh), dims[0] - 1)
    j0 = max(int((y - R - glo[1]) / gh), 0); j1 = min(int((y + R - glo[1]) / gh), dims[1] - 1)
    k0 = max(int((z - R - glo[2]) / gh), 0); k1 = min(int((z + R - glo[2]) / gh), dims[2] - 1)
    c25 = np.cos(np.radians(25.0)); c30 = np.cos(np.radians(30.0))
    ns = 0
    for i in range(i0, i1 + 1):
        for j in range(j0, j1 + 1):
            for k in range(k0, k1 + 1):
                e = head[(i * dims[1] + j) * dims[2] + k]
                while e >= 0:
                    if knd[e] == 0 and own_[e] >= 0:
                        o = own_[e]
                        dx = pos[o, 0] - x; dy = pos[o, 1] - y; dz = pos[o, 2] - z
                        d = np.sqrt(dx * dx + dy * dy + dz * dz)
                        if d < R and d > 1e-6:
                            ct = abs(nrm[o, 0] * nx_ + nrm[o, 1] * ny_ + nrm[o, 2] * nz_)
                            p1 = abs(dx * nx_ + dy * ny_ + dz * nz_) / d; p2 = abs(dx * nrm[o, 0] + dy * nrm[o, 1] + dz * nrm[o, 2]) / d
                            if ct > c25 and p1 > c30 and p2 > c30:
                                ns += 1
                    e = nxt[e]
    return ns


# ------------------------------------------------------------------ the chain grower
@nb.njit(cache=True)
def _core_ok(G, R, t, sph, rq_clear, flo, fh, fok, fcl, a_own, a_link):
    if clearance(t[0], t[1], t[2], flo, fh, fok, fcl) < rq_clear:
        return False
    for s in range(sph.shape[0]):
        x = R[0, 0] * sph[s, 0] + R[0, 1] * sph[s, 1] + R[0, 2] * sph[s, 2] + t[0]
        y = R[1, 0] * sph[s, 0] + R[1, 1] * sph[s, 1] + R[1, 2] * sph[s, 2] + t[1]
        z = R[2, 0] * sph[s, 0] + R[2, 1] * sph[s, 1] + R[2, 2] * sph[s, 2] + t[2]
        if g_hit(G, x, y, z, R_SPH, 2, a_own, a_link, 0.0, 1e9):
            return False
    return True


@nb.njit(cache=True)
def _insert_core(G, R, t, sph, own):
    for s in range(sph.shape[0]):
        x = R[0, 0] * sph[s, 0] + R[0, 1] * sph[s, 1] + R[0, 2] * sph[s, 2] + t[0]
        y = R[1, 0] * sph[s, 0] + R[1, 1] * sph[s, 1] + R[1, 2] * sph[s, 2] + t[1]
        z = R[2, 0] * sph[s, 0] + R[2, 1] * sph[s, 1] + R[2, 2] * sph[s, 2] + t[2]
        g_add(G, x, y, z, R_SPH, 0 if s == 0 else 2, own, 0.0, 0.0)


@nb.njit(cache=True, fastmath=True)
def _frame_at(Rk, pk, FP, FT, FU, j, p, t, u):
    for i in range(3):
        p[i] = Rk[i, 0] * FP[j, 0] + Rk[i, 1] * FP[j, 1] + Rk[i, 2] * FP[j, 2] + pk[i]
        t[i] = Rk[i, 0] * FT[j, 0] + Rk[i, 1] * FT[j, 1] + Rk[i, 2] * FT[j, 2]
        u[i] = Rk[i, 0] * FU[j, 0] + Rk[i, 1] * FU[j, 1] + Rk[i, 2] * FU[j, 2]


@nb.njit(cache=True)
def grow_chain(seed, linker_bp, u0, guide, G, flo, fh, fok, fcl, FP, FT, FU, nrm_l, sph,
               K, SIG, LEASH, LP, CTW, EPS_STACK, CHUNK, R_CORE_CLEAR, R_BEAD_CLEAR, BT_MAX, UMAX, BREATH, max_beads, max_steps,
               first_fixed, first_R, first_t):
    """grow one chain of N nucleosomes (linker_bp: N-1 signed linker lengths; guide: N coarse-path points).
    FP/FT/FU (147, 3): DNA axis point, travel tangent (entry -> exit) and bp vector of each nucleosomal bp (local frame).
    A link leaves nucleosome k at bp 146 - uo and enters k+1 at bp ui (uo = ui = 0: canonical 147 bp wrap; > 0: ends unwrapped).
    Per-link level: 0 canonical, 1 unwrapped ends (breathing; tried locally when all canonical candidates fail),
    2 escalated after BT_MAX backtracks (LP/4, C/4, 2K, unwrapping, leash x 1.6), 3 free placement (link not physical)."""
    np.random.seed(seed)
    N = guide.shape[0]
    NB = FP.shape[0] - 1
    pos = np.zeros((N, 3)); Rm = np.zeros((N, 3, 3)); nrm = np.zeros((N, 3))
    level = np.zeros(max(N - 1, 1), np.int8)
    uo_l = np.zeros(max(N - 1, 1), np.int64); ui_l = np.zeros(max(N - 1, 1), np.int64); link_uo = np.zeros(max(N - 1, 1), np.int64)
    # steps: link k (tot = linker_bp + 1 bp steps, >= 1) is split into chunks of <= CHUNK bp; unwrapped bp are added to the
    # first chunk (uo) and the last chunk (ui)
    nst = 0
    for k in range(N - 1):
        tot = max(linker_bp[k] + 1, 1)
        nst += (tot + CHUNK - 1) // CHUNK
    st_link = np.zeros(nst, np.int64); st_bp = np.zeros(nst, np.int64); st_end = np.zeros(nst, np.bool_); st_first = np.zeros(nst, np.bool_)
    st_done = np.zeros(nst, np.int64)
    s = 0
    for k in range(N - 1):
        tot = max(linker_bp[k] + 1, 1)
        nch = (tot + CHUNK - 1) // CHUNK
        done = 0
        for c in range(nch):
            b = (tot - done) // (nch - c)
            st_link[s] = k; st_bp[s] = b; st_end[s] = c == nch - 1; st_first[s] = c == 0; st_done[s] = done
            done += b; s += 1
    st_gcnt = np.zeros(nst + 1, np.int64); st_bcnt = np.zeros(nst + 1, np.int64)
    fr_p = np.zeros((nst + 1, 3)); fr_t = np.zeros((nst + 1, 3)); fr_u = np.zeros((nst + 1, 3))
    st_lev = np.zeros(nst, np.int8); st_uo = np.zeros(nst, np.int64); st_ui = np.zeros(nst, np.int64)
    beads = np.zeros((max_beads, 3), np.float32); bead_link = np.zeros(max_beads, np.int64)
    beads_t = np.zeros((max_beads, 3), np.float32); beads_u = np.zeros((max_beads, 3), np.float32); beads_sb = np.zeros(max_beads, np.int8)  # R2
    MAXSEG = (CHUNK + 2 * UMAX + 1) // SEG_BP + 3
    K2 = 2 * K
    cb = np.zeros((K2, MAXSEG, 3)); cbt = np.zeros((K2, MAXSEG, 3)); cbu = np.zeros((K2, MAXSEG, 3)); cnb = np.zeros(K2, np.int64); cnbp = np.zeros(K2, np.int64)
    cp = np.zeros((K2, 3)); ct = np.zeros((K2, 3)); cu = np.zeros((K2, 3)); cR = np.zeros((K2, 3, 3)); cx = np.zeros((K2, 3))
    cuo = np.zeros(K2, np.int64); cui = np.zeros(K2, np.int64)
    w = np.zeros(K2)
    tt = np.zeros(3); uu = np.zeros(3); tmp = np.zeros(3); ax = np.zeros(3); vv = np.zeros(3); pk = np.zeros(3)
    Fw = np.zeros((3, 3)); Fl = np.zeros((3, 3)); Rn = np.zeros((3, 3)); Rk = np.zeros((3, 3))
    nbt = 0; nfree = 0; nfb = np.zeros(4, np.int64); nsteps_tried = 0; rej = np.zeros(8, np.int64); hitc = np.zeros(7, np.int64); failk = np.zeros(max(N - 1, 1), np.int64)
    # ---- first nucleosome: free placement near guide[0]
    placed0 = False
    if first_fixed:                    # region junction: nucleosome 0 is given (no clash test: it is already placed)
        for i in range(3):
            tmp[i] = first_t[i]
            for j in range(3): Rn[i, j] = first_R[i, j]
        placed0 = True
    for tr in range(0 if first_fixed else 20000):
        rr = 2.0 + 40.0 * min(tr / 2000.0, 1.0)
        for i in range(3): tmp[i] = guide[0, i] + np.random.normal() * rr
        rand_rot(Rn)
        if _core_ok(G, Rn, tmp, sph, R_CORE_CLEAR, flo, fh, fok, fcl, 0, -1):
            placed0 = True
            break
    if not placed0:
        return pos, Rm, level, uo_l, ui_l, beads[:0], np.zeros(N, np.int64), np.zeros(22 + max(N - 1, 1), np.int64), beads_t[:0], beads_u[:0], beads_sb[:0]
    _insert_core(G, Rn, tmp, sph, 0)
    for i in range(3):
        pos[0, i] = tmp[i]
        for j in range(3): Rm[0, i, j] = Rn[i, j]
        nrm[0, i] = Rn[i, 0] * nrm_l[0] + Rn[i, 1] * nrm_l[1] + Rn[i, 2] * nrm_l[2]
    s = 0; hw = 0; hw_fb = 0; floor = 0; bt_since = 0; lev = 0; nb_ = 0
    while s < nst:
        nsteps_tried += 1
        if nsteps_tried > max_steps:
            break
        k = st_link[s]; isend = st_end[s]; first = st_first[s]
        st_gcnt[s] = G[11][0]; st_bcnt[s] = nb_
        for i in range(3):
            pk[i] = pos[k, i]
            for j in range(3): Rk[i, j] = Rm[k, i, j]
        nlink = linker_bp[k]
        totk = max(nlink + 1, 1)
        if isend:
            gx = guide[k + 1, 0]; gy = guide[k + 1, 1]; gz = guide[k + 1, 2]
        else:
            f = (st_done[s] + st_bp[s]) / totk
            gx = guide[k, 0] * (1 - f) + guide[k + 1, 0] * f; gy = guide[k, 1] * (1 - f) + guide[k + 1, 1] * f; gz = guide[k, 2] * (1 - f) + guide[k + 1, 2] * f
        nok = 0; wsum = 0.0; used_unwrap = False; used_flex = False; leash_used = False
        # phases: 0 canonical (lev 0, linker >= 0), 1 unwrapped ends (lev 0, local), 2 escalated (lev 2)
        for phase in range(3):
            if nok > 0 or lev >= 3: break
            if lev == 0 and phase == 2: break
            if phase == 0 and nlink < 0: continue
            if phase == 1 and not (first or isend): continue
            lp_ = LP; ct_ = CTW; Kc = K; leash = LEASH
            if lev >= 2:
                Kc = K2; leash = LEASH * 1.6
            if phase == 2:
                lp_ = LP / 4.0; ct_ = CTW / 4.0
            for c in range(Kc):
                # R2: base unwrapping of the nucleosome state (u0: 0 closed / H1-bound, U_OPEN open / H1-free)
                b_o = u0[k] if first else 0
                b_i = u0[k + 1] if isend else 0
                uo = b_o; ui = b_i
                if phase == 0 and BREATH > 0.0:          # optional thermal breathing of the ends (mean BREATH bp per end)
                    uo = b_o + min(int(np.random.exponential(BREATH)), UMAX - b_o) if first else 0
                    ui = b_i + min(int(np.random.exponential(BREATH)), UMAX - b_i) if isend else 0
                if phase >= 1:
                    for tr in range(50):
                        uo = b_o + np.random.randint(0, UMAX - b_o + 1) if first else 0
                        ui = b_i + np.random.randint(0, UMAX - b_i + 1) if isend else 0
                        if not (first and isend) or nlink + 1 + uo + ui >= 1:
                            break
                # bp of this chunk: a single-chunk link has nlink + 1 + uo + ui (may be < 1 for overlapping dyads)
                if first and isend:
                    nbp = nlink + 1 + uo + ui
                else:
                    nbp = st_bp[s] + uo + ui
                if nbp < 1:
                    continue
                tot_bp = (nlink + 1 + uo + ui) if (first and isend) else (totk + (uo if first else link_uo[k]) + ui)
                if first:
                    _frame_at(Rk, pk, FP, FT, FU, NB - uo, tmp, tt, uu)
                    done_bp = 0
                else:
                    for i in range(3):
                        tmp[i] = fr_p[s, i]; tt[i] = fr_t[s, i]; uu[i] = fr_u[s, i]
                    done_bp = st_done[s] + link_uo[k]
                nseg = (nbp + SEG_BP - 1) // SEG_BP
                if nseg > MAXSEG:
                    continue
                ok = True
                for g in range(nseg):
                    sb = SEG_BP if g < nseg - 1 else nbp - SEG_BP * (nseg - 1)
                    L = RISE * sb
                    b1 = np.random.normal() * np.sqrt(L / lp_); b2 = np.random.normal() * np.sqrt(L / lp_)
                    vv[0] = tt[1] * uu[2] - tt[2] * uu[1]; vv[1] = tt[2] * uu[0] - tt[0] * uu[2]; vv[2] = tt[0] * uu[1] - tt[1] * uu[0]
                    for i in range(3): ax[i] = b1 * uu[i] + b2 * vv[i]
                    an = np.sqrt(ax[0] ** 2 + ax[1] ** 2 + ax[2] ** 2)
                    if an > 1e-12:
                        for i in range(3): ax[i] /= an
                        rodrigues(tt, ax, an, vv); tt[0] = vv[0]; tt[1] = vv[1]; tt[2] = vv[2]
                        rodrigues(uu, ax, an, vv); uu[0] = vv[0]; uu[1] = vv[1]; uu[2] = vv[2]
                    tw = sb * OMEGA + np.random.normal() * np.sqrt(L / ct_)
                    rodrigues(uu, tt, tw, vv); uu[0] = vv[0]; uu[1] = vv[1]; uu[2] = vv[2]
                    renorm_frame(tt, uu)
                    for i in range(3): tmp[i] += L * tt[i]
                    done_bp += sb
                    sA = RISE * done_bp; sB = RISE * (tot_bp - done_bp)
                    if clearance(tmp[0], tmp[1], tmp[2], flo, fh, fok, fcl) < R_BEAD_CLEAR:
                        ok = False; rej[0] += 1; break
                    hc = g_hit(G, tmp[0], tmp[1], tmp[2], R_BEAD, 1, k, k, sA, sB)
                    if hc > 0:
                        ok = False; rej[1] += 1; hitc[hc] += 1; break
                    for h in range(g - 4):
                        dx = cb[nok, h, 0] - tmp[0]; dy = cb[nok, h, 1] - tmp[1]; dz = cb[nok, h, 2] - tmp[2]
                        if dx * dx + dy * dy + dz * dz < (2 * R_BEAD - TOL) ** 2:
                            ok = False; rej[2] += 1; break
                    if not ok: break
                    cb[nok, g, 0] = tmp[0]; cb[nok, g, 1] = tmp[1]; cb[nok, g, 2] = tmp[2]
                    for i in range(3):
                        cbt[nok, g, i] = tt[i]; cbu[nok, g, i] = uu[i]
                if not ok:
                    continue
                if isend:
                    vv[0] = tt[1] * uu[2] - tt[2] * uu[1]; vv[1] = tt[2] * uu[0] - tt[0] * uu[2]; vv[2] = tt[0] * uu[1] - tt[1] * uu[0]
                    for i in range(3):
                        Fw[i, 0] = tt[i]; Fw[i, 1] = uu[i]; Fw[i, 2] = vv[i]
                        Fl[i, 0] = FT[ui, i]; Fl[i, 1] = FU[ui, i]
                    Fl[0, 2] = FT[ui, 1] * FU[ui, 2] - FT[ui, 2] * FU[ui, 1]; Fl[1, 2] = FT[ui, 2] * FU[ui, 0] - FT[ui, 0] * FU[ui, 2]; Fl[2, 2] = FT[ui, 0] * FU[ui, 1] - FT[ui, 1] * FU[ui, 0]
                    for i in range(3):
                        for j in range(3):
                            Rn[i, j] = Fw[i, 0] * Fl[j, 0] + Fw[i, 1] * Fl[j, 1] + Fw[i, 2] * Fl[j, 2]
                    for i in range(3):
                        cx[nok, i] = tmp[i] - (Rn[i, 0] * FP[ui, 0] + Rn[i, 1] * FP[ui, 1] + Rn[i, 2] * FP[ui, 2])
                    dx = cx[nok, 0] - gx; dy = cx[nok, 1] - gy; dz = cx[nok, 2] - gz
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 > leash * leash:
                        rej[3] += 1
                        continue
                    for i in range(3): vv[i] = cx[nok, i]
                    if clearance(vv[0], vv[1], vv[2], flo, fh, fok, fcl) < R_CORE_CLEAR:
                        rej[4] += 1
                        continue
                    if not _core_ok(G, Rn, vv, sph, R_CORE_CLEAR, flo, fh, fok, fcl, k + 1, k):
                        rej[5] += 1
                        continue
                    bad = False
                    for g in range(nseg):
                        sbB = RISE * (tot_bp - (done_bp - nbp) - min((g + 1) * SEG_BP, nbp))
                        if sbB < EXCL: continue
                        for q in range(sph.shape[0]):
                            x = Rn[0, 0] * sph[q, 0] + Rn[0, 1] * sph[q, 1] + Rn[0, 2] * sph[q, 2] + vv[0]
                            y = Rn[1, 0] * sph[q, 0] + Rn[1, 1] * sph[q, 1] + Rn[1, 2] * sph[q, 2] + vv[1]
                            z = Rn[2, 0] * sph[q, 0] + Rn[2, 1] * sph[q, 1] + Rn[2, 2] * sph[q, 2] + vv[2]
                            dx = cb[nok, g, 0] - x; dy = cb[nok, g, 1] - y; dz = cb[nok, g, 2] - z
                            if dx * dx + dy * dy + dz * dz < (R_SPH + R_BEAD - TOL) ** 2:
                                bad = True; break
                        if bad: break
                    if bad:
                        rej[6] += 1
                        continue
                    ww = np.exp(-0.5 * d2 / (SIG * SIG))
                    if EPS_STACK != 0.0:
                        nx_ = Rn[0, 0] * nrm_l[0] + Rn[0, 1] * nrm_l[1] + Rn[0, 2] * nrm_l[2]
                        ny_ = Rn[1, 0] * nrm_l[0] + Rn[1, 1] * nrm_l[1] + Rn[1, 2] * nrm_l[2]
                        nz_ = Rn[2, 0] * nrm_l[0] + Rn[2, 1] * nrm_l[1] + Rn[2, 2] * nrm_l[2]
                        ww *= np.exp(EPS_STACK * n_stacked(G, vv[0], vv[1], vv[2], nx_, ny_, nz_, pos, nrm, k))
                    for i in range(3):
                        for j in range(3): cR[nok, i, j] = Rn[i, j]
                else:
                    dx = tmp[0] - gx; dy = tmp[1] - gy; dz = tmp[2] - gz
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 > leash * leash:
                        rej[7] += 1
                        continue
                    ww = np.exp(-0.5 * d2 / (SIG * SIG))
                for i in range(3):
                    cp[nok, i] = tmp[i]; ct[nok, i] = tt[i]; cu[nok, i] = uu[i]
                cnb[nok] = nseg; cnbp[nok] = nbp; cuo[nok] = uo; cui[nok] = ui
                w[nok] = ww + 1e-300; wsum += ww + 1e-300
                nok += 1
            if nok > 0 and phase == 1:
                used_unwrap = True
            if nok > 0 and phase == 2:
                used_flex = True
        if nok > 0 or lev >= 3:
            if nok > 0:
                r = np.random.random() * wsum; ch = 0
                acc = w[0]
                while acc < r and ch < nok - 1:
                    ch += 1; acc += w[ch]
                if lev >= 2:
                    if isend:
                        dx = cx[ch, 0] - gx; dy = cx[ch, 1] - gy; dz = cx[ch, 2] - gz
                    else:
                        dx = cp[ch, 0] - gx; dy = cp[ch, 1] - gy; dz = cp[ch, 2] - gz
                    leash_used = dx * dx + dy * dy + dz * dz > LEASH * LEASH
                nbp = cnbp[ch]
                tot_bp = (nlink + 1 + cuo[ch] + cui[ch]) if (first and isend) else (totk + (cuo[ch] if first else link_uo[k]) + cui[ch])
                done_bp = 0 if first else st_done[s] + link_uo[k]
                for g in range(cnb[ch]):
                    sb = SEG_BP if g < cnb[ch] - 1 else nbp - SEG_BP * (cnb[ch] - 1)
                    done_bp += sb
                    g_add(G, cb[ch, g, 0], cb[ch, g, 1], cb[ch, g, 2], R_BEAD, 1, k, RISE * done_bp, RISE * (tot_bp - done_bp))
                    if nb_ < max_beads:
                        beads[nb_, 0] = cb[ch, g, 0]; beads[nb_, 1] = cb[ch, g, 1]; beads[nb_, 2] = cb[ch, g, 2]; bead_link[nb_] = k
                        for i in range(3):
                            beads_t[nb_, i] = cbt[ch, g, i]; beads_u[nb_, i] = cbu[ch, g, i]
                        beads_sb[nb_] = sb
                        nb_ += 1
                for i in range(3):
                    fr_p[s + 1, i] = cp[ch, i]; fr_t[s + 1, i] = ct[ch, i]; fr_u[s + 1, i] = cu[ch, i]
                if first:
                    st_uo[s] = cuo[ch]; link_uo[k] = cuo[ch]
                if isend:
                    st_ui[s] = cui[ch]
                    for i in range(3):
                        for j in range(3): Rn[i, j] = cR[ch, i, j]
                        tmp[i] = cx[ch, i]
                    _insert_core(G, Rn, tmp, sph, k + 1)
                st_lev[s] = 2 if (lev >= 2 and (used_flex or leash_used)) else (1 if used_unwrap else 0)
            else:
                # free placement of nucleosome k+1 near its guide point (this link is not physical)
                okf = False
                for tr in range(20000):
                    rr = 5.0 + 60.0 * min(tr / 2000.0, 1.0)
                    for i in range(3): tmp[i] = guide[k + 1, i] + np.random.normal() * rr
                    rand_rot(Rn)
                    if _core_ok(G, Rn, tmp, sph, R_CORE_CLEAR, flo, fh, fok, fcl, k + 1, -2):
                        okf = True
                        break
                if not okf:
                    for i in range(3): tmp[i] = guide[k + 1, i]
                else:
                    _insert_core(G, Rn, tmp, sph, k + 1)
                st_lev[s] = 3
                while not st_end[s]:
                    s += 1
                    st_gcnt[s] = G[11][0]; st_bcnt[s] = nb_; st_lev[s] = 3
                isend = True
                nfree += 1
                floor = s + 1                     # never backtrack across a free placement
            if isend:
                for i in range(3):
                    pos[k + 1, i] = tmp[i]
                    for j in range(3): Rm[k + 1, i, j] = Rn[i, j]
                    nrm[k + 1, i] = Rn[i, 0] * nrm_l[0] + Rn[i, 1] * nrm_l[1] + Rn[i, 2] * nrm_l[2]
            nfb[st_lev[s]] += 1
            s += 1
            if s > hw:
                hw = s; bt_since = 0
            if lev > 0 and (s > hw_fb + 4 or lev == 3):
                lev = 0; bt_since = 0
        else:
            if lev == 0: failk[k] += 1
            nbt += 1; bt_since += 1
            # retry the same step with fresh candidates 3 times out of 4; then pop 1, 1, 2, 2, 4, ... up to 32 steps
            m = 0 if bt_since % 4 != 0 else min(1 << min(bt_since // 8, 5), s - floor)
            s -= m
            g_pop_to(G, st_gcnt[s]); nb_ = st_bcnt[s]
            if bt_since > BT_MAX and lev < 3:
                lev = 2 if lev == 0 else 3
                bt_since = 0; hw_fb = hw
    for q in range(s):
        kq = st_link[q]
        if st_lev[q] > level[kq]: level[kq] = st_lev[q]
        if st_first[q]: uo_l[kq] = st_uo[q]
        if st_end[q]: ui_l[kq] = st_ui[q]
    boff = np.zeros(N, np.int64)
    cntl = np.zeros(N, np.int64)
    for q in range(nb_): cntl[bead_link[q] + 1] += 1
    for q in range(1, N): boff[q] = boff[q - 1] + cntl[q]
    nplaced_links = 0
    for q in range(s):
        if st_end[q]: nplaced_links += 1
    return pos, Rm, level, uo_l, ui_l, beads[:nb_], boff, np.concatenate((np.array([nbt, nfree, nfb[0], nfb[1], nfb[2], nfb[3], nplaced_links], np.int64), rej, hitc, failk)), beads_t[:nb_], beads_u[:nb_], beads_sb[:nb_]


def new_grid(lo, hi, h, cap):
    lo = np.asarray(lo, np.float64); dims = np.ceil((np.asarray(hi) - lo) / h).astype(np.int64) + 1
    head = -np.ones(int(np.prod(dims)), np.int64)
    return (lo, float(h), dims, head, -np.ones(cap, np.int64), np.zeros((cap, 3)), np.zeros(cap), np.zeros(cap, np.int8),
            np.zeros(cap, np.int64), np.zeros(cap, np.float32), np.zeros(cap, np.float32), np.zeros(1, np.int64), np.full(1, R_SPH))


@nb.njit(cache=True)
def add_spheres(G, C, kinds):
    """fixed obstacle core spheres (radius R_SPH; kinds 0 centre / 2 ring)"""
    for o in range(C.shape[0]):
        g_add(G, C[o, 0], C[o, 1], C[o, 2], R_SPH, kinds[o], OBST, 0.0, 0.0)


@nb.njit(cache=True)
def add_obstacles(G, C, R, kind):
    """fixed obstacle spheres of any radius (kind 1 = DNA bead: checked like linker DNA, else like a core sphere)"""
    for o in range(C.shape[0]):
        g_add(G, C[o, 0], C[o, 1], C[o, 2], R[o], kind, OBST, 0.0, 0.0)


@nb.njit(cache=True)
def add_link_beads(G, P, sb, own, tot_bp):
    """the beads of one placed link (owner = its link index; sA / sB contour from its start / to its end), e.g. the last
    link of the previous region (own = -1) when a region starts from a fixed first nucleosome"""
    done = 0
    for g in range(P.shape[0]):
        done += sb[g]
        g_add(G, P[g, 0], P[g, 1], P[g, 2], R_BEAD, 1, own, RISE * done, RISE * (tot_bp - done))


@nb.njit(cache=True)
def insert_core(G, R, t, sph, own):
    _insert_core(G, R, t, sph, own)


def puck_spheres(P, nrm):
    """tail-free core spheres (centre + ring) of discs at P with unit normals nrm -> (13 N, 3), kinds"""
    a = np.where(np.abs(nrm[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = np.cross(nrm, a); e1 /= np.linalg.norm(e1, axis=1, keepdims=True); e2 = np.cross(nrm, e1)
    ang = np.arange(N_RING) * 2 * np.pi / N_RING
    ring = RING_R * (np.cos(ang)[None, :, None] * e1[:, None] + np.sin(ang)[None, :, None] * e2[:, None])
    C = np.concatenate([P[:, None], P[:, None] + ring], 1).reshape(-1, 3)
    kinds = np.tile(np.r_[0, np.full(N_RING, 2)], len(P)).astype(np.int8)
    return np.ascontiguousarray(C), kinds


def quat_to_mat(q):
    q = np.asarray(q, np.float64); w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    R = np.empty((len(q), 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w); R[:, 2, 1] = 2 * (y * z + x * w); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def mats_to_quats(Rm):
    q = np.zeros((len(Rm), 4)); tmp = np.zeros(4)
    for i in range(len(Rm)):
        mat_to_quat(np.ascontiguousarray(Rm[i]), tmp); q[i] = tmp
    return q


DEFAULTS = dict(K=24, SIG=25.0, LEASH=45.0, LP=50.0, CTW=75.0, EPS_STACK=0.0, CHUNK=60, R_CORE_CLEAR=6.0, R_BEAD_CLEAR=1.0, BT_MAX=60, UMAX=20, BREATH=0.0)
# the prototype round-2 parameter sets (run_r2.py): Jurkat leash = the v8 s5 leash; yeast leash = the v9 fibre radius
PARAMS = dict(jurkat=dict(K=48, LEASH=45.0, SIG=22.5), yeast=dict(K=48, LEASH=60.0, SIG=30.0))


def u0_two_state(h1_bound, u_open=U_OPEN):
    """per-nucleosome base unwrapping: 0 (closed, H1-bound) or u_open bp (open, H1-free)"""
    return np.where(np.asarray(h1_bound, bool), 0, int(u_open)).astype(np.int64)


def bead_capacity(linker_bp, umax):
    return int(np.sum((np.maximum(np.asarray(linker_bp), 0) + 1 + 2 * umax) / SEG_BP + 1)) + 1000


def run(seed, linker_bp, guide, field, obstacles_pos=(), obstacles_nrm=(), params=None, geom=None, margin=150.0, u0=None,
        obstacle_beads=None, obstacle_spheres=None, first=None, prev_link=None, box=None):
    """python driver: builds the grid (over `box` = (lo, hi), else the guide bbox + margin + leash), inserts the fixed
    obstacles and grows the chain.
      obstacles_pos / _nrm   other nucleosomes (tail-free cores): centre + rotation matrix (m,3,3) = the exact core of
                             placed chromatin, or centre + disc normal (m,3) (ring phase arbitrary: cores of another model)
      obstacle_beads         (m, 3) DNA beads of other chromatin (radius R_BEAD)
      obstacle_spheres       (C (m, 3), R (m,)) any other fixed spheres (membrane proteins, spindle, ...)
      first                  (R (3, 3), t (3,)): nucleosome 0 is fixed at this pose (region junction)
      prev_link              (beads (m, 3), bp per segment (m,), total bp) of the link entering a fixed nucleosome 0
    Returns a dict (pos, Rm, quat, level, unwrap_out / _in, beads, boff, beads_t / _u / _sb, u0, counters)."""
    p = dict(DEFAULTS); p.update(params or {})
    g = geom
    if g is None:
        raise ValueError("geom (nucleosome_geometry of the library nucleosome) is required")
    guide = np.ascontiguousarray(guide, np.float64)
    if box is None:
        lo = guide.min(0) - margin - p["LEASH"]; hi = guide.max(0) + margin + p["LEASH"]
    else:
        lo, hi = np.asarray(box[0], np.float64), np.asarray(box[1], np.float64)
    N = len(guide)
    nb_est = bead_capacity(linker_bp, p["UMAX"])
    nob = len(obstacles_pos)
    nbo = 0 if obstacle_beads is None else len(obstacle_beads)
    nsp = 0 if obstacle_spheres is None else len(obstacle_spheres[1])
    npl = 0 if prev_link is None else len(prev_link[0])
    cap = nob * 13 + N * 13 + nb_est + nbo + nsp + npl + 10000
    G = new_grid(lo, hi, 6.5, cap)
    if nob:
        on = np.asarray(obstacles_nrm, np.float64)
        if on.ndim == 3:            # rotation matrices: the exact tail-free cores of placed chromatin
            C = np.ascontiguousarray((np.einsum("nij,sj->nsi", on, g["sph"]) + np.asarray(obstacles_pos, np.float64)[:, None]).reshape(-1, 3))
            kinds = np.tile(np.r_[0, np.full(len(g["sph"]) - 1, 2)], len(on)).astype(np.int8)
        else:                       # disc normals only (cores of another model): ring phase arbitrary
            C, kinds = puck_spheres(np.asarray(obstacles_pos, np.float64), on)
        add_spheres(G, C, kinds)
    if nbo:
        P = np.ascontiguousarray(obstacle_beads, np.float64)
        add_obstacles(G, P, np.full(len(P), R_BEAD), 1)
    if nsp:
        add_obstacles(G, np.ascontiguousarray(obstacle_spheres[0], np.float64), np.ascontiguousarray(obstacle_spheres[1], np.float64), 3)
    if npl:
        add_link_beads(G, np.ascontiguousarray(prev_link[0], np.float64), np.ascontiguousarray(prev_link[1], np.int64), -1, int(prev_link[2]))
    if first is not None:
        fR = np.ascontiguousarray(first[0], np.float64); ft = np.ascontiguousarray(first[1], np.float64)
    else:
        fR = np.eye(3); ft = np.zeros(3)
    flo, fh, fok, fcl = field
    u0 = np.zeros(N, np.int64) if u0 is None else np.ascontiguousarray(u0, np.int64)
    out = grow_chain(seed, np.ascontiguousarray(linker_bp, np.int64), u0, guide, G,
                     np.asarray(flo, np.float64), float(fh), np.ascontiguousarray(fok, np.uint8), np.ascontiguousarray(fcl, np.float32),
                     g["FP"], g["FT"], g["FU"], g["nrm"], g["sph"],
                     int(p["K"]), float(p["SIG"]), float(p["LEASH"]), float(p["LP"]), float(p["CTW"]), float(p["EPS_STACK"]),
                     int(p["CHUNK"]), float(p["R_CORE_CLEAR"]), float(p["R_BEAD_CLEAR"]), int(p["BT_MAX"]), int(p["UMAX"]), float(p["BREATH"]),
                     nb_est, int(50 * N + 100000), first is not None, fR, ft)
    pos, Rm, level, uo, ui, beads, boff, cnt, bt, bu, bsb = out
    return dict(pos=pos, quat=mats_to_quats(Rm), Rm=Rm, level=level, unwrap_out=uo, unwrap_in=ui, beads=beads, boff=boff, beads_t=bt, beads_u=bu, beads_sb=bsb, u0=u0,
                counters=dict(backtracks=int(cnt[0]), free_placements=int(cnt[1]), steps_lev0=int(cnt[2]), steps_lev1=int(cnt[3]),
                              steps_lev2=int(cnt[4]), steps_lev3=int(cnt[5]), links_done=int(cnt[6]),
                              rejections=dict(zip(['bead_clear', 'bead_hit', 'bead_self', 'leash', 'core_clear', 'core_hit', 'own_beads_vs_core', 'chunk_leash'], cnt[7:15].tolist())), bead_hit_codes=cnt[15:22].tolist()), fail_per_link=cnt[22:], params=p)


def exit_points(pos, Rm, geom, unwrap_out):
    """world point of the exit bp (NB - unwrap_out) of nucleosomes 0..n-2 = the start of each link"""
    FP = geom["FP"]; NB = FP.shape[0] - 1
    j = NB - np.asarray(unwrap_out, np.int64)
    return np.einsum("nij,nj->ni", np.asarray(Rm)[:len(j)], FP[j]) + np.asarray(pos)[:len(j)]


def link_tot_bp(linker_bp, unwrap_out, unwrap_in):
    """bp steps of each link (exit bp of i to entry bp of i+1, unwrapped bp included)"""
    return np.asarray(linker_bp) + 1 + np.asarray(unwrap_out) + np.asarray(unwrap_in)


def sanitize_1d(bp, lmin=0, core=147):
    """minimal (least-squares) shift of 1D nucleosome positions so that every linker is >= lmin bp (isotonic regression of
    bp_i - i (core + lmin), pool-adjacent-violators). A no-op for maps without overlapping cores (Jurkat s4: min linker 38 bp);
    resolves the overlapping dyads of population nucleosome maps (yeast: 18 % of linkers < 0)."""
    x = np.asarray(bp, np.float64); sgn = 1.0
    if len(x) > 1 and x[-1] < x[0]: x = -x; sgn = -1.0
    y = x - np.arange(len(x)) * (core + lmin)
    # PAVA (non-decreasing)
    v = []; wts = []; cnt = []
    for yi in y:
        v.append(yi); wts.append(1.0); cnt.append(1)
        while len(v) > 1 and v[-2] > v[-1]:
            w2 = wts[-2] + wts[-1]; m = (v[-2] * wts[-2] + v[-1] * wts[-1]) / w2; c = cnt[-2] + cnt[-1]
            v.pop(); wts.pop(); cnt.pop(); v[-1] = m; wts[-1] = w2; cnt[-1] = c
    yf = np.repeat(v, cnt)
    xf = np.ceil(yf + np.arange(len(x)) * (core + lmin) - 1e-9)
    for i in range(1, len(xf)):                      # integer rounding safety
        xf[i] = max(xf[i], xf[i - 1] + core + lmin)
    return (sgn * xf).astype(np.int64)


# ------------------------------------------------------------------ linker histone: occupancy rule and placement
# One rule for both cells (chromatin v8 s4 H1 plan, generalised 2026-12-06): every nucleosome gets an occupancy weight by
# its chromatin state, the weights are scaled to the linker-histone copies of the cell's inventory (Jurkat: H1-0 .. H1-10;
# yeast: HHO1), and a nucleosome is H1-bound with probability min(1, w x budget / sum w). Bound = closed stem (u0 = 0)
# in the placement, and its linker histone is placed on its dyad (place_linker_histones): flag and placement agree.
H1_WEIGHTS = dict(active_promoter=0.3, gene_body=0.7, silent=1.0, euchromatin=0.8, other=0.95)
H1_DMIN, H1_DMAX = 4.0, 7.0       # nm from the nucleosome centre along the dyad (v8 place_h1: 6-9 nm, without linker DNA;
                                  # with real linkers 6-9 nm left 23 % of the H1s without a clear pose, 4-7 nm 4 %; test 2026-12-06)
H1_SKIP = 7.0                     # nm of each linker next to its nucleosome that the linker histone may touch (~20 bp: GH1 + CTD)
H1_TRIES = 400


def h1_weights(active_promoter, gene_body, silent, euchromatin):
    """per-nucleosome occupancy weight, first matching class in this order: active promoter (+-1 kb of the TSS of an
    expressed gene) 0.3, expressed gene body 0.7, silent / constitutive heterochromatin 1.0, other euchromatin (A) 0.8,
    the rest (B / repressed) 0.95 (Jurkat s4 weights)"""
    W = H1_WEIGHTS
    return np.where(active_promoter, W["active_promoter"], np.where(gene_body, W["gene_body"], np.where(
        silent, W["silent"], np.where(euchromatin, W["euchromatin"], W["other"])))).astype(np.float64)


def h1_probability(w, budget):
    """bound probability per nucleosome: min(1, w x budget / sum w)"""
    w = np.asarray(w, np.float64)
    return np.clip(w * float(budget) / w.sum(), 0.0, 1.0)


def h1_bound(p, rng):
    """the bound flag: one uniform draw per nucleosome (rng: numpy Generator)"""
    return rng.random(len(p)) < p


@nb.njit(cache=True)
def add_chain(G, pos, Rm, sph, nuc_id, B, bead_link, sA, sB):
    """placed chromatin into the grid: tail-free cores (owner = nucleosome id) and linker beads (owner = link id, contour
    sA / sB from the link start / to its end)"""
    for i in range(pos.shape[0]):
        _insert_core(G, Rm[i], pos[i], sph, nuc_id[i])
    for b in range(B.shape[0]):
        g_add(G, B[b, 0], B[b, 1], B[b, 2], R_BEAD, 1, bead_link[b], sA[b], sB[b])


@nb.njit(cache=True, fastmath=True)
def _h1_hits(G, P, R, own, skip, count):
    """hits of the spheres P (R) against the grid, ignoring the cores of nucleosome `own` and the beads of links own-1
    (sB < skip) and own (sA < skip): the DNA the linker histone binds. count: count all, else stop at the first"""
    glo, gh, dims, head, nxt, cen, rad, knd, own_, sa, sb, cnt, rmx = G
    n = 0
    for s in range(P.shape[0]):
        x = P[s, 0]; y = P[s, 1]; z = P[s, 2]; r = R[s]
        RR = r + rmx[0]
        i0 = max(int((x - RR - glo[0]) / gh), 0); i1 = min(int((x + RR - glo[0]) / gh), dims[0] - 1)
        j0 = max(int((y - RR - glo[1]) / gh), 0); j1 = min(int((y + RR - glo[1]) / gh), dims[1] - 1)
        k0 = max(int((z - RR - glo[2]) / gh), 0); k1 = min(int((z + RR - glo[2]) / gh), dims[2] - 1)
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                for k in range(k0, k1 + 1):
                    e = head[(i * dims[1] + j) * dims[2] + k]
                    while e >= 0:
                        dx = cen[e, 0] - x; dy = cen[e, 1] - y; dz = cen[e, 2] - z
                        lim = rad[e] + r - TOL
                        if dx * dx + dy * dy + dz * dz < lim * lim:
                            o = own_[e]
                            sk = False
                            if knd[e] == 1:
                                if (o == own - 1 and sb[e] < skip) or (o == own and sa[e] < skip):
                                    sk = True
                            elif knd[e] != 3 and o == own:
                                sk = True
                            if not sk:
                                n += 1
                                if not count:
                                    return n
                        e = nxt[e]
    return n


@nb.njit(cache=True)
def place_linker_histones(seed, idx, own_id, pos, Rm, dyad, htype, h_off, h_c, h_r, G, flo, fh, fok, fcl, tries, dmin, dmax, skip):
    """one linker histone (library type htype[i]: spheres h_c / h_r [h_off[t]:h_off[t+1]], centred) per nucleosome idx[i]
    (row of pos / Rm; own_id[i] = its id in the grid, link own_id - 1 enters it, link own_id leaves it):
    centre on the dyad axis dmin..dmax nm from the nucleosome centre, random orientation, no overlap with anything in
    the grid except its own core and the first `skip` nm of its two linkers; centre inside the allowed region. After
    `tries` failures the candidate with the fewest overlaps is kept (flag 1). Placed spheres are inserted (kind 3).
    Returns positions, rotation matrices, flag (0 clean, 1 least-overlap pose)."""
    np.random.seed(seed)
    n = idx.shape[0]
    hp = np.zeros((n, 3)); hR = np.zeros((n, 3, 3)); flag = np.zeros(n, np.int8)
    Rn = np.zeros((3, 3)); t = np.zeros(3); dw = np.zeros(3)
    bestR = np.zeros((3, 3)); bestt = np.zeros(3)
    for oi in range(n):
        i = idx[oi]; ty = htype[oi]; oid = own_id[oi]
        a0 = h_off[ty]; a1 = h_off[ty + 1]
        P = np.zeros((a1 - a0, 3)); Rr = h_r[a0:a1]
        for k in range(3):
            dw[k] = Rm[i, k, 0] * dyad[0] + Rm[i, k, 1] * dyad[1] + Rm[i, k, 2] * dyad[2]
        best = 1 << 30; ok = False
        for tr in range(tries):
            d = dmin + (dmax - dmin) * np.random.random()
            for k in range(3): t[k] = pos[i, k] + d * dw[k]
            rand_rot(Rn)
            if clearance(t[0], t[1], t[2], flo, fh, fok, fcl) < 0.0:
                continue
            for s in range(a1 - a0):
                for k in range(3):
                    P[s, k] = Rn[k, 0] * h_c[a0 + s, 0] + Rn[k, 1] * h_c[a0 + s, 1] + Rn[k, 2] * h_c[a0 + s, 2] + t[k]
            if _h1_hits(G, P, Rr, oid, skip, False) == 0:
                ok = True
                break
            hc = _h1_hits(G, P, Rr, oid, skip, True)
            if hc < best:
                best = hc
                for k in range(3):
                    bestt[k] = t[k]
                    for m in range(3): bestR[k, m] = Rn[k, m]
        if not ok:
            flag[oi] = 1
            if best == (1 << 30):                     # no candidate inside the allowed region: at 7.5 nm, as drawn
                for k in range(3): bestt[k] = pos[i, k] + 0.5 * (dmin + dmax) * dw[k]
                rand_rot(bestR)
            for k in range(3):
                t[k] = bestt[k]
                for m in range(3): Rn[k, m] = bestR[k, m]
            for s in range(a1 - a0):
                for k in range(3):
                    P[s, k] = Rn[k, 0] * h_c[a0 + s, 0] + Rn[k, 1] * h_c[a0 + s, 1] + Rn[k, 2] * h_c[a0 + s, 2] + t[k]
        for s in range(a1 - a0):
            g_add(G, P[s, 0], P[s, 1], P[s, 2], Rr[s], 3, OBST, 0.0, 0.0)
        for k in range(3):
            hp[oi, k] = t[k]
            for m in range(3): hR[oi, k, m] = Rn[k, m]
    return hp, hR, flag

