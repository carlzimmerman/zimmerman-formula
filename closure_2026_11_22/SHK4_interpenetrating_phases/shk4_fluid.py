#!/usr/bin/env python3
"""SHK4: interpenetrating held and hot phases (FROZEN_CRITERIA.md). Modified copy of SHK1's shk1_fluid.py
(closure_2026_11_22/SHK1_shock_heat_pays_switch): SHK1's helpers (VSH1 hydro_step, A2 step rule, E_W, set-up) are kept
verbatim; the held charge lives on its OWN shell set (GLR1's held shells: push from enclosed held charge by held-shell
ordering, gravity from everything, no pressure, no heat). Hot zones that switch leave the hot grid (two held half-shells
at the zone's edge nodes; free-expansion re-mesh; energy exact at each event). Step cap only (deterministic).

    python3 -I -B shk4_fluid.py ARM FOOTING LOGMB P K_TH NZ      ARM in base, main, mu, mp, ma
    python3 -I -B shk4_fluid.py ka                               KA-N, KA-S, KA-G (FROZEN_CRITERIA.md section 4)

Units G = a0 = M_b = 1. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time, signal, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTD = os.path.join(HERE, os.environ.get("SHK4_OUTD", "runs_S1"))
B = 0.3; GAM = 5.0 / 3.0; CQ = 2.0; CL = 0.3; CFL = 0.3; FOURPI = 4 * math.pi; SCLIP = 0.999999
ZGRID = os.environ.get("SHK4_ZGRID", "equal")
DTFAC = float(os.environ.get("SHK4_DTFAC", "0.25"))               # AMENDMENTS A4 (if used): scales every dt limit
QMIN = 0.05; DTMAX = 0.5; CHECK_EVERY = 10; EDIAG_EVERY = 200; STEP_CAP = 4_000_000   # SHK4: step cap only
GLX, GLW = np.polynomial.legendre.leggauss(8)
NN = np.arange(2, 160); NN1 = np.arange(1, 160)


def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def wp(s): return s / (1.0 - s)
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
def Qlaw(r):
    r = np.asarray(r, float); return r**2 * slaw(Mb(r) / r**2)
def glaw(r):
    y = Mb(r) / r**2; return y + slaw(y)


# ---------------- VSH1's hydro_step, copied (nu = 0 branch kept; physical viscosity unused) + irreversible heat
def hydro_step(t, dt, r, v, e, dM, dm, grav, nu, gam, heat=True):
    rl = np.concatenate([[0.0], r[:-1]]); vl = np.concatenate([[0.0], v[:-1]])
    V = (FOURPI / 3) * (r ** 3 - rl ** 3); rho = dM / V
    dv = v - vl
    cs = np.sqrt(gam * (gam - 1) * np.maximum(e, 0.0))
    comp = (r * r * v - rl * rl * vl) < 0.0
    q = np.where(comp, rho * (CQ * dv * dv + CL * cs * np.abs(dv)), 0.0)
    p = (gam - 1) * rho * e
    P = p + q
    a = grav(t, r) - FOURPI * r * r * (np.concatenate([P[1:], [0.0]]) - P) / dm
    v = v + dt * a
    rn = r + dt * v
    rln = np.concatenate([[0.0], rn[:-1]])
    Vn = (FOURPI / 3) * (rn ** 3 - rln ** 3)
    if np.any(Vn <= 0.0):
        raise FloatingPointError('zone inverted')
    dV = Vn - V
    den = 1.0 + 0.5 * (gam - 1) * (dM / Vn) * dV / dM
    if heat:
        en = (e - (0.5 * p + q) * dV / dM) / den
        en = np.maximum(en, 0.0)
        qh = -q * dV / dM / den
    else:
        en = np.zeros_like(e); qh = np.zeros_like(e)
    return rn, v, en, qh, a


FSCALE = {"g": None, "w2": 0.0}                     # AMENDMENTS A2: gravity magnitude and push stiffness from the last force call


def pick_dt(r, v, e, a_est, gam, dt_prev, dt_max):
    rl = np.concatenate([[0.0], r[:-1]]); vl = np.concatenate([[0.0], v[:-1]])
    dr = r - rl; dv = np.abs(v - vl)
    cs = np.sqrt(gam * (gam - 1) * np.maximum(e, 0.0))
    d1 = CFL * np.min(dr / (cs + 2.0 * dv + 1e-30))
    d2 = 0.02 * np.min(r / np.maximum(np.abs(v), 1e-3))
    d3 = 0.05 * np.min(np.sqrt(r / np.maximum(np.abs(a_est), 1e-12)))
    dts = [d1, d2, d3]
    if FSCALE["g"] is not None and FSCALE["g"].shape == r.shape:       # A2: gravity scale (not the net force) ...
        dts.append(0.05 * float(np.min(np.sqrt(r / np.maximum(FSCALE["g"], 1e-12)))))
    if FSCALE["w2"] > 0.0:                                              # ... and the held push's stiffness
        dts.append(0.2 / math.sqrt(FSCALE["w2"]))
    return min(DTFAC * min(dts), dt_max, 1.2 * dt_prev)                 # A4: DTFAC scales the physical limits


# ---------------- the held field (STP1's node form, tail included)
def held_masses(H, dM):
    hz = H * dM
    return 0.5 * (hz + np.concatenate([hz[1:], [0.0]]))


def push_acc(r, dmh, dm, stats=None):
    if not dmh.any():
        FSCALE["w2"] = 0.0
        return np.zeros_like(r)
    Sb = np.cumsum(dmh) - dmh; Sa = Sb + dmh
    sb = Sb / r**2; sa = Sa / r**2
    if stats is not None:
        stats["clip"] += int(np.sum((sa > SCLIP) & (dmh > 0))); stats["heldsteps"] += int(np.sum(dmh > 0))
    sb = np.minimum(sb, SCLIP); sa = np.minimum(sa, SCLIP)
    acc = r**2 * (w(sa) - w(sb)) / dm
    hm = dmh > 0
    FSCALE["w2"] = float(np.max(acc[hm] * 2.0 / (r[hm] * (1.0 - sa[hm])))) if hm.any() else 0.0
    return acc


def E_W(r, dmh):
    if not dmh.any():
        return 0.0
    Sa = np.cumsum(dmh)
    a_ = r[:-1]; b_ = r[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
    rr = mid[:, None] + half[:, None] * GLX[None, :]
    sv = np.minimum(Sa[:-1, None] / rr**2, SCLIP)
    val = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * w(sv), axis=1)))
    St, Rt = Sa[-1], r[-1]
    x = St / Rt**2
    if x < 1.0:
        val += float(Rt**3 * np.sum(x ** NN / (NN * (2 * NN - 3))))
    return val


def Psi_nodes(r, dmh):
    """Psi_j = Int_{r_j}^inf w'(S(r)/r^2) dr with the current held layout (first-order marginal cost at node j)."""
    Sa = np.cumsum(dmh)
    a_ = r[:-1]; b_ = r[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
    rr = mid[:, None] + half[:, None] * GLX[None, :]
    sv = np.minimum(Sa[:-1, None] / rr**2, SCLIP)
    seg = half * np.sum(GLW[None, :] * wp(sv), axis=1)
    St, Rt = Sa[-1], r[-1]; x = min(St / Rt**2, SCLIP)
    tail = float(Rt * np.sum(x ** NN1 / (2 * NN1 - 1)))
    Psi = np.empty_like(r)
    Psi[-1] = tail
    Psi[:-1] = tail + np.cumsum(seg[::-1])[::-1]
    return Psi


# ---------------- set-up
def load_cell(footing, lM):
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    key = "%g" % lM
    r2 = rrg["%s|z0.0|k2|%s" % (footing, key)]; r3 = rrg["%s|z0.0|k3|%s" % (footing, key)]
    lam = float(os.environ.get("SHK4_LAMBDA_%s" % key.replace(".", "p"), "1.0"))   # AMENDMENTS A3, supply S2 (1.0 = S1)
    return dict(lam=lam, x_ta=lam * r2["x_ta"], X_s=r2["X_s"], x_k2=r2["x_k"], x_k3=r3["x_k"], demand2=r2["demand"], demand3=r3["demand"])


def setup(cell, p, NZ):
    xta, Xs = cell["x_ta"], cell["X_s"]
    if ZGRID == "geom":                                            # as frozen
        Qe = np.concatenate([[0.0], np.geomspace(QMIN, 1.25 * Xs, NZ)])
    else:                                                          # AMENDMENTS A3: equal-mass zones
        Qe = np.linspace(0.0, 1.25 * Xs, NZ + 1)
    dM = np.diff(Qe)
    dm = 0.5 * (dM + np.concatenate([dM[1:], [0.0]]))
    Qc = 0.5 * dM[0]
    Qn = Qe[1:]                                                   # charge coordinate of node j
    M = 1.0 + Qn; M0 = 1.0 + Xs
    t0 = math.pi * math.sqrt(xta**3 / (8 * M0))
    tta = t0 * (M / M0) ** p; rta = (8 * M * tta**2 / math.pi**2) ** (1 / 3)
    ts = 0.5 * tta[0]
    th = np.full(NZ, 1.0)
    for _ in range(200):
        f = th - np.sin(th) - math.pi * ts / tta
        th = np.clip(th - f / (1 - np.cos(th) + 1e-300), 1e-6, math.pi - 1e-9)
    r = rta * (1 - np.cos(th)) / 2
    v = (rta / 2) * np.sin(th) * math.pi / (tta * (1 - np.cos(th)))
    assert np.all(np.diff(r) > 0), "initial nodes not ordered"
    return r, v, dM, dm, Qc, Qn, t0, ts


def make_grav(dM, dm, Qc, Hget, stats):
    C = np.cumsum(dm) - dm
    def grav(t, rr):
        g = -(Mb(rr) + Qc * rr**3 / (rr * rr + B * B) ** 1.5 + C + 0.5 * dm) / rr**2
        FSCALE["g"] = np.abs(g)
        H = Hget()
        if H is not None and H.any():
            g = g + push_acc(rr, held_masses(H, dM), dm, stats)
        return g
    return grav, C


def energy(r, v, e, dM, dm, Qc, C, H):
    KE = 0.5 * float(np.sum(dm * v * v))
    PE = float(np.sum(dm * (Phib(r) - Qc / np.sqrt(r * r + B * B)))) - float(np.sum(dm * (C + 0.5 * dm) / r))
    EWv = E_W(r, held_masses(H, dM)) if H.any() else 0.0
    U = float(np.sum(dM * e))
    return KE, PE, EWv, U


def enclosed(r, dM, Qc, R):
    """charge inside radius R: Qc + nodes' cumulative charge, linear in r between nodes (r = 0 -> Qc)."""
    cum = np.cumsum(dM)                              # node j encloses zones 0..j (Qc is zone 0's lower half)
    rr = np.concatenate([[0.0], r]); cc = np.concatenate([[Qc], cum])
    return np.interp(R, rr, cc)


def pool_idx(i, N):
    """AMENDMENTS A5 (POST HOC diagnostic arm pp): the zones whose heat pays zone i's switch (i and its two neighbours)."""
    return np.arange(max(0, i - 1), min(N, i + 2))




# ================= SHK4: the held charge on its own shell set (FROZEN_CRITERIA.md section 1)
RMIN_H = 1e-3


def held_sorted(rh, mh):
    o = np.argsort(rh, kind="stable")
    return o, rh[o], mh[o]


def EW_held(rh, mh):
    """E_W of the held shell set (SHK1's E_W on the sorted shells, tail included)."""
    if rh.size == 0:
        return 0.0
    o, rs, ms = held_sorted(rh, mh)
    return E_W(rs, ms)


def Psi_at(rh, mh, q):
    """Psi(q) = Int_q^inf w'(S(r')/r'^2) dr' for the current held shells (SHK1's Psi_nodes extended to any radius)."""
    q = np.asarray(q, float)
    if rh.size == 0:
        return np.zeros_like(q)
    o, rs, ms = held_sorted(rh, mh)
    PsiN = Psi_nodes(rs, ms)                                   # at the sorted shells
    Sa = np.cumsum(ms)
    k = np.searchsorted(rs, q, side="right")                   # shells with r <= q
    S = np.where(k > 0, Sa[np.maximum(k - 1, 0)], 0.0)
    out = np.empty_like(q)
    inner = k < rs.size
    if inner.any():
        a_ = q[inner]; b_ = rs[k[inner]]; Sq = S[inner]
        mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
        rr = mid[:, None] + half[:, None] * GLX[None, :]
        sv = np.minimum(Sq[:, None] / rr**2, SCLIP)
        out[inner] = half * np.sum(GLW[None, :] * wp(sv), axis=1) + PsiN[k[inner]]
    if (~inner).any():
        qq = q[~inner]; x = np.minimum(Sa[-1] / qq**2, SCLIP)
        out[~inner] = qq * np.sum(x[:, None] ** NN1[None, :] / (2 * NN1[None, :] - 1), axis=1)
    return out


def held_push(rh, mh, stats=None):
    """exact derivative of E_W on each held shell (SHK1's push_acc with the shell's own mass), plus the stiffness omega^2."""
    n = rh.size
    if n == 0:
        return np.zeros(0), 0.0
    o, rs, ms = held_sorted(rh, mh)
    Sb = np.cumsum(ms) - ms; Sa = Sb + ms
    sb = Sb / rs**2; sa = Sa / rs**2
    if stats is not None:
        stats["clip"] += int(np.sum(sa > SCLIP)); stats["heldsteps"] += n
    sb = np.minimum(sb, SCLIP); sa = np.minimum(sa, SCLIP)
    acc_s = rs**2 * (w(sa) - w(sb)) / ms
    w2 = float(np.max(acc_s * 2.0 / (rs * (1.0 - sa))))
    acc = np.empty(n); acc[o] = acc_s
    return acc, w2


def grav_all(r, dm, Qc, C, rh, mh):
    """gravity on hot nodes (SHK1's formula + held charge below) and on held shells (combined stable sort, hot first)."""
    core = Mb(r) + Qc * r**3 / (r * r + B * B) ** 1.5 + C + 0.5 * dm
    if rh.size == 0:
        return -core / r**2, np.zeros(0)
    o, rs, ms = held_sorted(rh, mh)
    cumh = np.concatenate([[0.0], np.cumsum(ms)])
    hb_hot = cumh[np.searchsorted(rs, r, side="left")]           # held strictly below each hot node
    ghot = -(core + hb_hot) / r**2
    cumd = np.concatenate([[0.0], np.cumsum(dm)])
    hot_below = cumd[np.searchsorted(r, rs, side="right")]       # hot nodes at or below each held shell
    held_below = cumh[:-1]
    gs = -(Mb(rs) + Qc * rs**3 / (rs * rs + B * B) ** 1.5 + hot_below + held_below + 0.5 * ms) / rs**2
    gh = np.empty_like(gs); gh[o] = gs
    return ghot, gh


def PE_all(r, dm, Qc, rh, mh):
    rr = np.concatenate([r, rh]); mm = np.concatenate([dm, mh]); typ = np.concatenate([np.zeros(r.size), np.ones(rh.size)])
    o = np.lexsort((typ, rr)); rs = rr[o]; ms = mm[o]
    below = np.cumsum(ms) - ms
    return float(np.sum(mm * (Phib(rr) - Qc / np.sqrt(rr * rr + B * B)))) - float(np.sum(ms * (below + 0.5 * ms) / rs))


def hot_pressure_acc(r, v, e, dM, dm):
    """MUTATE MP: the hot grid's node pressure acceleration (thermal + q), as in hydro_step."""
    rl = np.concatenate([[0.0], r[:-1]]); vl = np.concatenate([[0.0], v[:-1]])
    V = (FOURPI / 3) * (r ** 3 - rl ** 3); rho = dM / V
    dv = v - vl
    cs = np.sqrt(GAM * (GAM - 1) * np.maximum(e, 0.0))
    comp = (r * r * v - rl * rl * vl) < 0.0
    q = np.where(comp, rho * (CQ * dv * dv + CL * cs * np.abs(dv)), 0.0)
    P = (GAM - 1) * rho * e + q
    return -FOURPI * r * r * (np.concatenate([P[1:], [0.0]]) - P) / dm


def enclosed_total(r, dM, Qc, rh, mh, R):
    """total charge inside R: hot (SHK1's node interpolation) + held (cumulative charge at shell centres, linear in r)."""
    Qh = enclosed(r, dM, Qc, R)
    if rh.size == 0:
        return Qh
    o, rs, ms = held_sorted(rh, mh)
    cc = np.cumsum(ms) - 0.5 * ms
    Qp = np.interp(R, np.concatenate([[0.0], rs]), np.concatenate([[0.0], cc]), right=float(np.sum(ms)))
    return Qh + Qp


def run(arm, footing, lM, p, kth, NZ):
    T0 = time.time()
    cell = load_cell(footing, lM)
    r, v, dM, dm, Qc, Qn, t0, ts = setup(cell, p, NZ)
    N = NZ
    e = np.zeros(N); keyed = np.zeros(N, bool); hirr = np.zeros(N); zid = np.arange(N)
    t_switch = np.full(N, np.nan); r_switch = np.full(N, np.nan); e_before = np.full(N, np.nan); cost_sw = np.full(N, np.nan)
    hot_first_t = np.full(N, np.nan)
    rh = np.zeros(0); uh = np.zeros(0); mh = np.zeros(0); src = np.zeros(0, int)       # held shells (src = zone id)
    stats = dict(clip=0, heldsteps=0, reflect=0)
    C = np.cumsum(dm) - dm
    GH = {"rh": rh, "mh": mh}

    def grav(t_, rr):                                   # hot nodes (SHK1's call signature); held positions frozen during the step
        if GH["rh"].size == 0:
            g = -(Mb(rr) + Qc * rr**3 / (rr * rr + B * B) ** 1.5 + C + 0.5 * dm) / rr**2
        else:
            g, _ = grav_all(rr, dm, Qc, C, GH["rh"], GH["mh"])
        FSCALE["g"] = np.abs(g)
        return g

    t = ts; dt = 1e-6; step = 0; status = "done"
    ev_abs = 0.0; ev_n = 0; Wsw = 0.0; U_res = 0.0; remesh_abs = 0.0; resid_moved = 0.0; resid_recv = 0.0; t_first = float("nan")
    xk2, xk3 = cell["x_k2"], cell["x_k3"]
    D2s = []; D3s = []; nsamp = 0; t_last = 0.9 * t0; Elog = []
    tag = f"{arm}_{footing}_{lM:g}_N{NZ}"
    os.makedirs(OUTD, exist_ok=True)
    cfg_hash = hashlib.sha256(json.dumps([arm, footing, lM, p, kth, NZ, cell["lam"]]).encode()).hexdigest()[:16]
    swarm = arm in ("main", "mu", "mp", "ma")

    def Etot():
        KE = 0.5 * float(np.sum(dm * v * v)) + 0.5 * float(np.sum(mh * uh * uh))
        PE = PE_all(r, dm, Qc, rh, mh)
        EWv = Wsw if arm == "ma" else EW_held(rh, mh)
        U = float(np.sum(dM * e))
        return KE, PE, EWv, U

    FSCALE["w2"] = 0.0
    a = grav(t, r)
    KE, PE, EWv, U = Etot(); E0 = KE + PE + EWv + U + U_res; Escale = abs(KE) + abs(PE) + EWv + U; drift = 0.0
    try:
        while t < t0 - 1e-12:
            if step >= STEP_CAP:
                status = "stopped (step cap)"; break
            nh = rh.size
            if nh:
                _, gh = grav_all(r, dm, Qc, C, rh, mh)
                ph, w2 = held_push(rh, mh, stats) if arm != "ma" else (np.zeros(nh), 0.0)
                if arm == "ma":
                    stats["heldsteps"] += nh
                ah = gh + ph
                if arm == "mp":
                    apn = hot_pressure_acc(r, v, e, dM, dm)
                    ah = ah + np.interp(rh, np.concatenate([[0.0], r]), np.concatenate([[0.0], apn]), right=0.0)
                dth = [0.05 * float(np.min(np.sqrt(rh / np.maximum(np.abs(gh), 1e-12)))),
                       0.02 * float(np.min(rh / np.maximum(np.abs(uh), 1e-3))),
                       0.05 * float(np.min(np.sqrt(rh / np.maximum(np.abs(ah), 1e-12))))]
                if w2 > 0.0:
                    dth.append(0.2 / math.sqrt(w2))
                dt_h = DTFAC * min(dth)
            else:
                dt_h = float("inf")
            FSCALE["w2"] = 0.0
            dt = min(pick_dt(r, v, e, a, GAM, dt, DTMAX), dt_h, t0 - t)
            if dt < 1e-12:
                status = "dt underflow"; break
            r, v, e, qh, a = hydro_step(t, dt, r, v, e, dM, dm, grav, 0.0, GAM, True)
            hirr += qh
            if nh:
                uh = uh + dt * ah
                rh = rh + dt * uh
                lo_ = rh < RMIN_H
                if lo_.any():
                    rh = np.where(lo_, 2 * RMIN_H - rh, rh); uh = np.where(lo_, -uh, uh); stats["reflect"] += int(lo_.sum())
                GH["rh"] = rh
            t += dt; step += 1
            if step % 100000 == 0:                                   # progress (stderr; no effect on results)
                print(f"  [{tag}] step {step} t/t0 {t / t0:.4f} dt {dt:.2e} hot zones {zid.size} held shells {rh.size} clip {stats['clip'] / max(1, stats['heldsteps']):.2e}", file=sys.stderr, flush=True)
            if step % CHECK_EVERY == 0 and swarm:
                rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl)
                V = (FOURPI / 3) * (r**3 - rl**3); rho = dM / V
                K = (GAM - 1) * e * rho ** (-2.0 / 3.0)
                keyed |= K >= kth
                cand_ids = zid[(keyed) & (np.arange(zid.size) >= 1)]
                if cand_ids.size:
                    cand_ids = cand_ids[np.argsort(rc[np.searchsorted(zid, cand_ids)], kind="stable")]
                    for cid in cand_ids:
                        i = int(np.searchsorted(zid, cid))
                        if i < 1 or i >= zid.size or zid[i] != cid:
                            continue
                        heat = dM[i] * e[i]
                        newr = np.array([r[i - 1], r[i]]); newm = np.array([0.5 * dM[i], 0.5 * dM[i]])
                        if arm != "mu":
                            clin = float(np.sum(newm * Psi_at(rh, mh, newr)))
                            if heat < clin:
                                continue
                        EWo = EW_held(rh, mh); EWn = EW_held(np.concatenate([rh, newr]), np.concatenate([mh, newm]))
                        cst = EWn - EWo
                        if arm != "mu" and heat < cst:
                            continue
                        # ---- the event (energy before, at fixed positions)
                        KEb, PEb, EWb, Ub = Etot(); Eb = KEb + PEb + EWb + Ub + U_res
                        e_before[cid] = e[i]; cost_sw[cid] = cst / dM[i]; t_switch[cid] = t
                        r_switch[cid] = 0.5 * (r[i] + r[i - 1])
                        if np.isnan(t_first):
                            t_first = t
                        # 1. transfer: two half-shells at the edge nodes, with the nodes' velocities
                        rh = np.concatenate([rh, newr]); uh = np.concatenate([uh, [v[i - 1], v[i]]]); mh = np.concatenate([mh, newm])
                        src = np.concatenate([src, [cid, cid]])
                        Wsw += cst
                        # 2. payment: residual heat to the hot neighbours
                        resid = heat - cst if arm != "mu" else heat
                        resid = max(resid, 0.0)
                        nz = zid.size
                        hi_ok = i + 1 < nz
                        e[i] = 0.0
                        if hi_ok:
                            e[i - 1] += 0.5 * resid / dM[i - 1]; e[i + 1] += 0.5 * resid / dM[i + 1]
                        else:
                            e[i - 1] += resid / dM[i - 1]
                        resid_moved += resid; resid_recv += resid
                        # 3. re-mesh: delete zone i, merge nodes i-1 and i (free expansion; momentum conserved)
                        a_m = 0.5 * dM[i - 1]; b_m = 0.5 * dM[i + 1] if hi_ok else 0.0
                        rs_ = (a_m * r[i - 1] + b_m * r[i]) / (a_m + b_m); vs_ = (a_m * v[i - 1] + b_m * v[i]) / (a_m + b_m)
                        r = np.delete(r, i); v = np.delete(v, i); r[i - 1] = rs_; v[i - 1] = vs_
                        a = np.delete(a, i)
                        dM = np.delete(dM, i); e = np.delete(e, i); hirr = np.delete(hirr, i); keyed = np.delete(keyed, i); zid = np.delete(zid, i)
                        dm = 0.5 * (dM + np.concatenate([dM[1:], [0.0]])); C = np.cumsum(dm) - dm
                        GH["rh"] = rh; GH["mh"] = mh
                        KEa, PEa, EWa, Ua = Etot(); Ea_raw = KEa + PEa + EWa + Ua + U_res
                        dE = Eb + (cst if arm == "mu" else 0.0) - Ea_raw        # the re-mesh change, put back as heat
                        remesh_abs += abs(dE)
                        nb = [i - 1] + ([i] if hi_ok else [])                  # zones i-1 and (old) i+1 after the delete
                        mtot = float(np.sum(dM[nb]))
                        for j in nb:
                            ej = e[j] + dE * (dM[j] / mtot) / dM[j]
                            if ej < 0.0:
                                U_res += ej * dM[j]; ej = 0.0
                            e[j] = ej
                        KEa, PEa, EWa, Ua = Etot(); Ea = KEa + PEa + EWa + Ua + U_res
                        ev_abs += abs(Ea - Eb)                                  # 0 to rounding when paid; = cost when unpaid (MU)
                        ev_n += 1
                    if ev_n:
                        FSCALE["w2"] = 0.0; a = grav(t, r)
            if step % EDIAG_EVERY == 0:
                KE, PE, EWv, U = Etot()
                Et = KE + PE + EWv + U + U_res
                Escale = max(Escale, abs(KE) + abs(PE) + EWv + U)
                drift = max(drift, abs(Et - E0 - (Wsw if arm == "mu" else 0.0)))
                if step % (EDIAG_EVERY * 50) == 0:
                    Elog.append([t, KE, PE, EWv, U, U_res])
            if t >= t_last + nsamp * 0.001 * t0 and t > t_last:
                D2s.append(float(enclosed_total(r, dM, Qc, rh, mh, xk2)) / cell["demand2"])
                D3s.append(float(enclosed_total(r, dM, Qc, rh, mh, xk3)) / cell["demand3"]); nsamp += 1
    except FloatingPointError as ex:
        status = str(ex)
    KE, PE, EWv, U = Etot()
    Et = KE + PE + EWv + U + U_res
    Escale = max(Escale, abs(KE) + abs(PE) + EWv + U)
    drift = max(drift, abs(Et - E0 - (Wsw if arm == "mu" else 0.0)))
    rl = np.concatenate([[0.0], r[:-1]]); V = (FOURPI / 3) * (r**3 - rl**3); rho = dM / V
    ghot, gh = grav_all(r, dm, Qc, C, rh, mh)
    ph = held_push(rh, mh)[0] if (rh.size and arm != "ma") else np.zeros(rh.size)
    np.savez(os.path.join(OUTD, tag + ".npz"), r=r, v=v, e=e, dM=dM, dm=dm, Qc=Qc, zid=zid, keyed=keyed, hirr=hirr, rho=rho,
             rh=rh, uh=uh, mh=mh, src=src, gh=gh, ph=ph, ghot=ghot, t=t, t0=t0, ts=ts, p=p, kth=kth, NZ=NZ,
             t_switch=t_switch, r_switch=r_switch, e_before=e_before, cost_sw=cost_sw,
             D2s=np.array(D2s), D3s=np.array(D3s), Elog=np.array(Elog))
    summ = dict(arm=arm, footing=footing, logMb=lM, p=p, k_th=kth, NZ=NZ, status=status, t=t, t0=t0, steps=step,
                seconds=round(time.time() - T0, 1), E0=E0, E_end=Et, E_scale=Escale, drift_abs=drift, drift_rel=drift / Escale,
                event_abs=ev_abs, event_rel=ev_abs / Escale, n_events=ev_n, W_switch=Wsw, remesh_abs=remesh_abs,
                remesh_over_Wsw=remesh_abs / Wsw if Wsw > 0 else 0.0, U_res=U_res, resid_moved=resid_moved, resid_recv=resid_recv,
                ledger_rel=abs(resid_moved - resid_recv) / max(resid_moved, 1e-300), t_first_switch=t_first,
                clip=stats["clip"], heldsteps=stats["heldsteps"], clip_frac=stats["clip"] / max(1, stats["heldsteps"]),
                reflect=stats["reflect"], KE=KE, PE=PE, EW=EWv, U=U, n_hot_zones=int(zid.size), n_held_shells=int(rh.size),
                held_charge=float(np.sum(mh)), cell=cell, cfg_hash=cfg_hash, step_cap=STEP_CAP, DTFAC=DTFAC, ZGRID=ZGRID)
    json.dump(summ, open(os.path.join(OUTD, tag + ".json"), "w"), indent=1, default=float)
    return summ


# ---------------- known answers
def noh(N=400, gam=GAM, tend=0.6):
    r = np.linspace(1.0 / N, 1.0, N); MX = (FOURPI / 3) * r ** 3
    dM = np.diff(np.concatenate([[0.0], MX])); dm = 0.5 * (dM + np.concatenate([dM[1:], [0.0]]))
    v = -np.ones(N); e = np.full(N, 1e-12)
    E0 = float(np.sum(0.5 * dm * v * v) + np.sum(dM * e))
    grav = lambda t, rr: np.zeros_like(rr)
    t = 0.0; dt = 1e-6; n = 0
    while t < tend - 1e-15:
        dt = min(pick_dt(r, v, e, np.zeros(N), gam, dt, 1e-3), tend - t)
        r, v, e, _, _ = hydro_step(t, dt, r, v, e, dM, dm, grav, 0.0, gam); t += dt; n += 1
    rl = np.concatenate([[0.0], r[:-1]]); V = (FOURPI / 3) * (r ** 3 - rl ** 3); rho = dM / V; rc = 0.5 * (r + rl)
    hot = rho > 32.0
    rsh = float(rc[hot].max()) if hot.any() else 0.0
    sel = (rc > 0.05 * rsh) & (rc < 0.9 * rsh)
    rho_post = float(np.sum(dM[sel]) / np.sum(V[sel])) if sel.any() else float('nan')
    E1 = float(np.sum(0.5 * dm * v * v) + np.sum(dM * e))
    ok = abs(rsh / (tend / 3) - 1) <= 0.05 and abs(rho_post / 64 - 1) <= 0.15 and abs(E1 - E0) / E0 <= 0.02
    return dict(N=N, steps=n, r_shock=rsh, r_exact=tend / 3, rho_post=rho_post, E_rel=abs(E1 - E0) / E0, pass_=bool(ok))


def kas(NZ=400):
    """SHK1's KA-S set-up (held law at rest, Qc 0.5, no hot charge), integrated with THIS lane's held-shell integrator."""
    Qe = np.concatenate([[0.0], np.geomspace(1.0, float(Qlaw(60.0)), NZ)])
    dM = np.diff(Qe); dm = 0.5 * (dM + np.concatenate([dM[1:], [0.0]])); Qc = 0.5 * dM[0]
    H = np.ones(NZ); dmh = held_masses(H, dM); C = np.cumsum(dm) - dm
    Sb = np.cumsum(dmh) - dmh; Sa = Sb + dmh

    def F0(rr):
        sb = np.minimum(Sb / rr**2, SCLIP); sa = np.minimum(Sa / rr**2, SCLIP)
        return rr**2 * (w(sa) - w(sb)) / dm - (Mb(rr) + Qc * rr**3 / (rr * rr + B * B) ** 1.5 + C + 0.5 * dm) / rr**2
    lo = np.log(np.sqrt(Sa / SCLIP) * 1.0000001 + 1e-9); hi = np.log(np.full(NZ, 500.0))
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    r0 = np.exp(0.5 * (lo + hi)); ordered = bool(np.all(np.diff(r0) > 0))
    rh = r0.copy(); uh = np.zeros(NZ); mh = dmh.copy()
    ez = np.zeros(0); stats = dict(clip=0, heldsteps=0)
    Tdyn = 10.0 / math.sqrt((Mb(10.0) + Qlaw(10.0)) / 10.0); T = 20 * Tdyn; t = 0.0; dt = 1e-4; n = 0
    while t < T - 1e-12:
        _, gh = grav_all(ez, ez, Qc, ez, rh, mh); ph, w2 = held_push(rh, mh, stats); ah = gh + ph
        dth = [0.05 * float(np.min(np.sqrt(rh / np.maximum(np.abs(gh), 1e-12)))), 0.02 * float(np.min(rh / np.maximum(np.abs(uh), 1e-3))),
               0.05 * float(np.min(np.sqrt(rh / np.maximum(np.abs(ah), 1e-12)))), 0.2 / math.sqrt(w2)]
        dt = min(min(dth), DTMAX, 1.2 * dt, T - t)                       # DTFAC 1 as SHK1's KA-S
        uh = uh + dt * ah; rh = rh + dt * uh; t += dt; n += 1
    dev = float(np.max(np.abs(rh / r0 - 1)))
    yb = (Mb(r0) + Qc * r0**3 / (r0 * r0 + B * B) ** 1.5) / r0**2
    lawdev = float(np.median(np.abs(np.log10((yb * r0**2 + C + 0.5 * dm) / r0**2 / (yb + slaw(yb))))))
    return dict(NZ=NZ, ordered=ordered, max_dev=dev, Tdyn=Tdyn, steps=n, clip=stats["clip"], median_dlog_g_vs_law=lawdev,
                pass_S=bool(ordered and dev <= 1e-3), pass_Gi=bool(lawdev <= 1e-3))


def kag():
    """KA-G (ii): GLR1's own shell set (glr1_shells.py setup, c0y = 1, 300 shells, Plummer scale 1; its midpoint push)
    vs this lane's exact node-form push: equilibrium radii and the charge inside R12 = 4/3 against the law."""
    R12 = 4.0 / 3.0; RC = 1e-3; RMAX = 1e2; NSH = 300; c0y = 1.0
    def PLf(r): return r ** 3 / (1 + r * r) ** 1.5
    def QlawG(m, r):
        yl = m * PLf(r) / r ** 2; return r ** 2 * (-yl + np.sqrt(yl * yl + 4 * yl)) / 2
    re_ = np.geomspace(RC, RMAX, NSH + 1); Qe = QlawG(c0y, re_); dQ = np.diff(Qe); Qc = float(Qe[0])
    below = Qc + np.concatenate([[0.0], np.cumsum(dQ)[:-1]])
    def solve(F):
        lo = np.log(np.maximum(re_[:-1] / 3, np.sqrt((below + dQ) / (1 - 1e-12)) * (1 + 1e-12))); hi = np.log(re_[1:] * 3)
        for _ in range(100):
            mid = 0.5 * (lo + hi); fm = F(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
        return np.exp(0.5 * (lo + hi))
    def F_glr1(r):
        sm = (below + dQ / 2) / r ** 2; return sm / (1 - sm) - (c0y * PLf(r) + below + dQ / 2) / r ** 2
    def F_node(r):
        sb = np.minimum(below / r**2, SCLIP); sa = np.minimum((below + dQ) / r**2, SCLIP)
        return r**2 * (w(sa) - w(sb)) / dQ - (c0y * PLf(r) + below + dQ / 2) / r ** 2
    rg = solve(F_glr1); rn = solve(F_node)
    def q12(rs):
        cc = Qc + np.cumsum(dQ) - dQ / 2; return float(np.exp(np.interp(math.log(R12), np.log(rs), np.log(cc))))
    QL = float(QlawG(c0y, R12))
    med = float(np.median(np.abs(rn / rg - 1)))
    return dict(median_rel_r=med, Q12_glr1_over_law=q12(rg) / QL, Q12_node_over_law=q12(rn) / QL, ordered=bool(np.all(np.diff(rn) > 0)),
                pass_=bool(med <= 1e-2 and abs(q12(rg) / QL - 1) <= 1e-2 and abs(q12(rn) / QL - 1) <= 1e-2))


if __name__ == "__main__":
    if sys.argv[1] == "ka":
        T0 = time.time(); kn = noh(); ks = kas(); kg = kag()
        out = [f"KA-N Noh (copied hydro, nu 0): r_shock {kn['r_shock']:.4f} (exact {kn['r_exact']:.4f}), post-shock density {kn['rho_post']:.2f} (64), "
               f"energy drift {kn['E_rel']:.2e} -> {'PASS' if kn['pass_'] else 'FAIL'}",
               f"KA-S held law at rest on this lane's held-shell integrator, 400 shells, 20 Tdyn ({ks['steps']} steps, clips {ks['clip']}): "
               f"max |r/r0 - 1| = {ks['max_dev']:.2e}, ordered {ks['ordered']} -> {'PASS' if ks['pass_S'] else 'FAIL'}",
               f"KA-G (i) node equilibrium vs the law (baryons + Qc): median |dlog g| {ks['median_dlog_g_vs_law']:.2e} dex -> {'PASS' if ks['pass_Gi'] else 'FAIL'}",
               f"KA-G (ii) GLR1's shell set: median |r_node/r_GLR1 - 1| {kg['median_rel_r']:.2e}; Q(<R12)/law: GLR1 {kg['Q12_glr1_over_law']:.5f}, node form "
               f"{kg['Q12_node_over_law']:.5f} -> {'PASS' if kg['pass_'] else 'FAIL'}",
               f"runtime {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed."]
        print("\n".join(out))
        json.dump(dict(KA_N=kn, KA_S=ks, KA_G=kg), open(os.path.join(HERE, "shk4_fluid_ka.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "shk4_fluid_ka.out"), "w").write("\n".join(out) + "\n")
    else:
        arm, fo, lM, p = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
        kth = float(sys.argv[5]) if len(sys.argv) > 5 else float("nan")
        NZ = int(sys.argv[6]) if len(sys.argv) > 6 else 400
        s = run(arm, fo, lM, p, kth, NZ)
        print(json.dumps({k: s[k] for k in ("arm", "footing", "logMb", "NZ", "status", "steps", "seconds", "drift_rel", "event_rel", "n_events",
                                            "W_switch", "remesh_over_Wsw", "U_res", "clip_frac", "reflect", "n_held_shells", "held_charge", "ledger_rel")},
                         default=float))
