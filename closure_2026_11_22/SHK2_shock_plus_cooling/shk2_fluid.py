#!/usr/bin/env python3
"""SHK2 (copy of SHK1's shk1_fluid.py; SHK2 FROZEN_CRITERIA.md section 1): SHK1's runs plus a cooling channel.

SHK2 changes only: (i) after every hydro step, zones in the cooling mask lose internal energy at the rate e / t_cool,
t_cool = A T_dyn (c_psi / sigma)^n, sigma^2 = (gamma - 1) e, T_dyn = sqrt(rc^3 / (M_b(rc) + Q(<rc))), A = 1, by the exact
update e <- e (1 + (n/2) dt / t_cool)^(-2/n); (ii) the radiated energy E_rad enters the ledger E = KE + PE + E_W + U + E_rad;
(iii) mask "all" (held or not) or "unswitched" (MUTATE MC); (iv) wall cap SHK2_CAP_S (default 240 s); (v) outputs in
SHK2_OUTD with the cooling point in the tag. Env: SHK2_CPSI (c_psi in v_f; "none" = no cooling), SHK2_NCOOL, SHK2_COOLMASK.
With SHK2_CPSI=none the code path is SHK1's exactly.

SHK1's docstring follows.
SHK1 Parts B and C: spherical Lagrangian runs of the clock's charge with an internal-energy dof (FROZEN_CRITERIA.md).

VSH1's hydro_step (closure_2026_11_10/VSH1_viscous_shock_settling/vsh1.py) is copied below with nu = 0 (shock capture
only) and one addition: the irreversible (q dV) heat per zone is returned. Gravity is STP1's conservative node form;
the held phase is GLR1's held fluid in STP1's node form (push = exact derivative of E_W, tail included). Units
G = a0 = M_b = 1. Plummer baryons b = 0.3. Supply: STP1's cycloid set-up with turnaround exponent p (KA-SUP).

    python3 -I -B shk1_fluid.py ARM FOOTING LOGMB P [K_TH] [NZ]      ARM in base, main, m1, m3, dg
    python3 -I -B shk1_fluid.py ka                                   KA-N (Noh) and KA-S (held law at rest)

Outputs: fluid_runs/<arm>_<footing>_<logMb>_N<NZ>.npz (final state, time series) and .json (summary).
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time, signal, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTD = os.path.join(HERE, os.environ.get("SHK2_OUTD", "runs"))
B = 0.3; GAM = 5.0 / 3.0; CQ = 2.0; CL = 0.3; CFL = 0.3; FOURPI = 4 * math.pi; SCLIP = 0.999999
ZGRID = os.environ.get("SHK1_ZGRID", "geom")
DTFAC = float(os.environ.get("SHK1_DTFAC", "1.0"))                 # AMENDMENTS A4 (if used): scales every dt limit
QMIN = 0.05; DTMAX = 0.5; CHECK_EVERY = 10; EDIAG_EVERY = 200; CKPT_S = 600.0
CAP_S = float(os.environ.get("SHK2_CAP_S", "240"))                  # SHK2 (iv): per-run wall cap
_cp = os.environ.get("SHK2_CPSI", "none")
COOL = _cp.lower() != "none"                                         # SHK2 (i): the cooling channel
CPSI = float(_cp) if COOL else float("inf")
NCOOL = float(os.environ.get("SHK2_NCOOL", "3")); ACOOL = 1.0
COOLMASK = os.environ.get("SHK2_COOLMASK", "all")
COOLRMIN = float(os.environ.get("SHK2_COOLRMIN", "0"))            # AMENDMENTS A1 (POST HOC diagnostic): no cooling for zones with rc < COOLRMIN
COOLTAG = ("c%gn%g" % (CPSI, NCOOL) + ("_mc" if COOLMASK == "unswitched" else "") + ("_core%g" % COOLRMIN if COOLRMIN > 0 else "")) if COOL else "nocool"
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


# ---------------- SHK2: the cooling step (exact at fixed T_dyn over the step)
def cool_step(r, e, dM, Qc, H, dt, cpsi=None, ncool=None, mask=None):
    cpsi = CPSI if cpsi is None else cpsi; ncool = NCOOL if ncool is None else ncool; mask = COOLMASK if mask is None else mask
    rl = np.concatenate([[0.0], r[:-1]]); rcz = 0.5 * (r + rl)
    Td = np.sqrt(rcz**3 / (Mb(rcz) + enclosed(r, dM, Qc, rcz)))
    x = (ncool / 2.0) * dt / (ACOOL * Td) * (((GAM - 1) * np.maximum(e, 0.0)) / cpsi**2) ** (ncool / 2.0)
    en = e * (1.0 + x) ** (-2.0 / ncool)
    if mask == "unswitched":
        en = np.where(H > 0.5, e, en)
    if COOLRMIN > 0:                                                    # A1 diagnostic only (default 0: code path unchanged)
        en = np.where(rcz < COOLRMIN, e, en)
    return en, float(np.sum(dM * (e - en)))


# ---------------- set-up
def load_cell(footing, lM):
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    key = "%g" % lM
    r2 = rrg["%s|z0.0|k2|%s" % (footing, key)]; r3 = rrg["%s|z0.0|k3|%s" % (footing, key)]
    lam = float(os.environ.get("SHK1_LAMBDA_%s" % key.replace(".", "p"), "1.0"))   # AMENDMENTS A3, supply S2 (1.0 = S1)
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


# ---------------- one run
def run(arm, footing, lM, p, kth, NZ, resume=True):
    T0 = time.time()
    cell = load_cell(footing, lM)
    r, v, dM, dm, Qc, Qn, t0, ts = setup(cell, p, NZ)
    N = NZ
    e = np.zeros(N); H = np.zeros(N); keyed = np.zeros(N, bool); hirr = np.zeros(N)
    t_switch = np.full(N, np.nan); r_switch = np.full(N, np.nan); e_before = np.full(N, np.nan); cost_sw = np.full(N, np.nan)
    hot_first_t = np.full(N, np.nan); hot_first_r = np.full(N, np.nan); hot_first_e = np.full(N, np.nan)
    stats = dict(clip=0, heldsteps=0)
    Hbox = [H]
    grav, C = make_grav(dM, dm, Qc, lambda: Hbox[0], stats)
    t = ts; dt = 1e-6; step = 0; status = "done"
    ev_abs = 0.0; ev_n = 0; Wsw = 0.0; resid_removed = 0.0
    xk2, xk3 = cell["x_k2"], cell["x_k3"]
    D2s = []; D3s = []; nsamp = 0; t_last = 0.9 * t0
    E0 = None; Escale = 0.0; drift = 0.0; Elog = []
    tag = f"{arm}_{footing}_{lM:g}_N{NZ}_{COOLTAG}"
    Erad = 0.0
    os.makedirs(OUTD, exist_ok=True)
    ck = os.path.join(OUTD, tag + "_ckpt.npz")
    cfg_hash = hashlib.sha256(json.dumps([arm, footing, lM, p, kth, NZ, COOLTAG]).encode()).hexdigest()[:16]
    stop = {"flag": False}
    signal.signal(signal.SIGTERM, lambda *a_: stop.__setitem__("flag", True))
    if resume and os.path.exists(ck):
        z = np.load(ck, allow_pickle=True)
        if str(z["cfg_hash"]) == cfg_hash:
            r, v, e, H, keyed, hirr = z["r"], z["v"], z["e"], z["H"], z["keyed"], z["hirr"]
            t_switch, r_switch, e_before, cost_sw = z["t_switch"], z["r_switch"], z["e_before"], z["cost_sw"]
            hot_first_t, hot_first_r, hot_first_e = z["hot_first_t"], z["hot_first_r"], z["hot_first_e"]
            t, dt, step = float(z["t"]), float(z["dt"]), int(z["step"])
            sc = json.loads(str(z["scal"])); ev_abs, ev_n, Wsw, resid_removed = sc["ev_abs"], sc["ev_n"], sc["Wsw"], sc["resid_removed"]
            Erad = sc.get("Erad", 0.0)
            E0, Escale, drift, nsamp = sc["E0"], sc["Escale"], sc["drift"], sc["nsamp"]
            stats.update(sc["stats"]); D2s, D3s, Elog = sc["D2s"], sc["D3s"], sc["Elog"]
            Hbox[0] = H
    t_ck = time.time()

    def save_ckpt():
        np.savez(ck, cfg_hash=cfg_hash, r=r, v=v, e=e, H=H, keyed=keyed, hirr=hirr, t_switch=t_switch, r_switch=r_switch,
                 e_before=e_before, cost_sw=cost_sw, hot_first_t=hot_first_t, hot_first_r=hot_first_r, hot_first_e=hot_first_e,
                 t=t, dt=dt, step=step, scal=json.dumps(dict(ev_abs=ev_abs, ev_n=ev_n, Wsw=Wsw, resid_removed=resid_removed, E0=E0, Erad=Erad,
                                                              Escale=Escale, drift=drift, nsamp=nsamp, stats=stats, D2s=D2s, D3s=D3s, Elog=Elog)))

    a = grav(t, r)
    if E0 is None:
        KE, PE, EWv, U = energy(r, v, e, dM, dm, Qc, C, H); E0 = KE + PE + EWv + U
    try:
        while t < t0 - 1e-12:
            dt = min(pick_dt(r, v, e, a, GAM, dt, DTMAX), t0 - t)
            if dt < 1e-12:
                status = "dt underflow"; break
            r, v, e, qh, a = hydro_step(t, dt, r, v, e, dM, dm, grav, 0.0, GAM, True)
            hirr += qh
            if COOL:                                                    # SHK2 (i)-(iii): cooling, booked in E_rad
                e, dEr = cool_step(r, e, dM, Qc, H, dt); Erad += dEr
            t += dt; step += 1
            if step % CHECK_EVERY == 0:
                rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl)
                V = (FOURPI / 3) * (r**3 - rl**3); rho = dM / V
                gz = (Mb(rc) + enclosed(r, dM, Qc, rc)) / rc**2
                hot = (GAM - 1) * e >= 0.05 * rc * gz
                newhot = hot & np.isnan(hot_first_t)
                if newhot.any():
                    hot_first_t[newhot] = t; hot_first_r[newhot] = rc[newhot]; hot_first_e[newhot] = e[newhot]
                if arm in ("main", "m1", "m3", "dg", "pp"):
                    K = (GAM - 1) * e * rho ** (-2.0 / 3.0)
                    keyed |= K >= (3.0 * kth if arm == "m3" else kth)          # (pp uses the MAIN threshold)
                    cand = np.where(keyed & (H < 0.5))[0]
                    if cand.size:
                        cand = cand[np.argsort(rc[cand])]
                        dmh = held_masses(H, dM)
                        if arm == "m1":
                            ok_lin = np.ones(cand.size, bool)
                        else:
                            Psi = Psi_nodes(r, dmh)
                            Pm = np.concatenate([[0.0], Psi])          # zone i's lower half sits on node i-1 (none for zone 0)
                            lo = np.where(cand > 0, 0.5 * dM[cand] * Pm[cand], 0.0)
                            clin = lo + 0.5 * dM[cand] * Psi[cand]
                            if arm == "pp":
                                heat_av = np.array([float(np.sum(dM[pool_idx(i, N)] * e[pool_idx(i, N)])) for i in cand])
                            else:
                                heat_av = dM[cand] * e[cand]
                            ok_lin = heat_av >= clin                    # exact cost >= linear cost (w convex): see AMENDMENTS A1
                        changed = False
                        for i in cand[ok_lin]:
                            if changed and arm != "m1":
                                # re-screen after a switch changed the held layout outside earlier zones
                                dmh = held_masses(H, dM); Psi = Psi_nodes(r, dmh); Pm = np.concatenate([[0.0], Psi])
                                cl = (0.5 * dM[i] * Pm[i] if i > 0 else 0.0) + 0.5 * dM[i] * Psi[i]
                                if (float(np.sum(dM[pool_idx(i, N)] * e[pool_idx(i, N)])) if arm == "pp" else dM[i] * e[i]) < cl:
                                    continue
                            Hn = H.copy(); Hn[i] = 1.0
                            EWo = E_W(r, held_masses(H, dM)); EWn = E_W(r, held_masses(Hn, dM))
                            cst = EWn - EWo
                            if arm != "m1" and (float(np.sum(dM[pool_idx(i, N)] * e[pool_idx(i, N)])) if arm == "pp" else dM[i] * e[i]) < cst:
                                continue
                            Eb = EWo + float(np.sum(dM * e))
                            e_before[i] = e[i]; cost_sw[i] = cst / dM[i]; t_switch[i] = t; r_switch[i] = rc[i]
                            if arm == "pp":                         # A5: drawn from the pooled zones in proportion to their heat
                                pi_ = pool_idx(i, N); hp = dM[pi_] * e[pi_]; e[pi_] = e[pi_] - cst * (hp / hp.sum()) / dM[pi_]
                            elif arm != "m1":
                                e[i] = e[i] - cst / dM[i]          # the switch work is drawn from the element's own heat
                            removed_i = 0.0
                            if arm == "dg":                         # diagnostic only: residual heat deleted (energy NOT conserved)
                                removed_i = dM[i] * e[i]; resid_removed += removed_i; e[i] = 0.0
                            H = Hn; Hbox[0] = H; changed = True
                            Ea = EWn + float(np.sum(dM * e))
                            ev_abs += abs(Ea - Eb + removed_i)      # 0 to rounding when paid; = cost for the unpaid M1
                            ev_n += 1; Wsw += cst
                        if changed:
                            a = grav(t, r)
            if step % EDIAG_EVERY == 0:
                KE, PE, EWv, U = energy(r, v, e, dM, dm, Qc, C, H)
                Et = KE + PE + EWv + U
                Escale = max(Escale, abs(KE) + abs(PE) + EWv + U)
                drift = max(drift, abs(Et + Erad - E0 - (Wsw if arm == "m1" else 0.0) + (resid_removed if arm == "dg" else 0.0)))
                if step % (EDIAG_EVERY * 50) == 0:
                    Elog.append([t, KE, PE, EWv, U] + ([Erad] if COOL else []))
            if t >= t_last + nsamp * 0.001 * t0 and t > t_last:
                D2s.append(float(enclosed(r, dM, Qc, xk2)) / cell["demand2"]); D3s.append(float(enclosed(r, dM, Qc, xk3)) / cell["demand3"]); nsamp += 1
            if time.time() - t_ck > CKPT_S:
                save_ckpt(); t_ck = time.time()
            if stop["flag"]:
                save_ckpt(); status = "checkpointed (SIGTERM)"; break
            if time.time() - T0 > CAP_S:
                save_ckpt(); status = "stopped (cap)"; break
    except FloatingPointError as ex:
        status = str(ex)
    KE, PE, EWv, U = energy(r, v, e, dM, dm, Qc, C, H)
    Et = KE + PE + EWv + U
    Escale = max(Escale, abs(KE) + abs(PE) + EWv + U)
    drift = max(drift, abs(Et + Erad - E0 - (Wsw if arm == "m1" else 0.0) + (resid_removed if arm == "dg" else 0.0)))
    # final diagnostics
    rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl); V = (FOURPI / 3) * (r**3 - rl**3); rho = dM / V
    gnode = -(Mb(r) + Qc * r**3 / (r * r + B * B) ** 1.5 + C + 0.5 * dm) / r**2
    P = (GAM - 1) * rho * e
    apres = -FOURPI * r * r * (np.concatenate([P[1:], [0.0]]) - P) / dm
    apush = push_acc(r, held_masses(H, dM), dm) if H.any() else np.zeros_like(r)
    np.savez(os.path.join(OUTD, tag + ".npz"), r=r, v=v, e=e, H=H, keyed=keyed, hirr=hirr, dM=dM, dm=dm, Qc=Qc, Qn=Qn,
             t=t, t0=t0, ts=ts, p=p, kth=kth, gnode=gnode, apres=apres, apush=apush, rho=rho, t_switch=t_switch, r_switch=r_switch,
             e_before=e_before, cost_sw=cost_sw, hot_first_t=hot_first_t, hot_first_r=hot_first_r, hot_first_e=hot_first_e,
             D2s=np.array(D2s), D3s=np.array(D3s), Elog=np.array(Elog), Erad=Erad)
    summ = dict(arm=arm, footing=footing, logMb=lM, p=p, k_th=kth, NZ=NZ, status=status, t=t, t0=t0, steps=step,
                seconds=round(time.time() - T0, 1), E0=E0, E_end=Et, E_scale=Escale, drift_abs=drift, drift_rel=drift / Escale,
                event_abs=ev_abs, event_rel=ev_abs / Escale, n_events=ev_n, W_switch=Wsw, resid_removed=resid_removed,
                clip=stats["clip"], heldsteps=stats["heldsteps"], clip_frac=stats["clip"] / max(1, stats["heldsteps"]),
                KE=KE, PE=PE, EW=EWv, U=U, n_held=int(H.sum()), held_charge=float(np.sum(H * dM)), cell=cell, cfg_hash=cfg_hash,
                E_rad=Erad, cool=dict(on=COOL, c_psi=CPSI if COOL else None, n=NCOOL if COOL else None, A=ACOOL, mask=COOLMASK if COOL else None, tag=COOLTAG),
                cap_s=CAP_S)
    json.dump(summ, open(os.path.join(OUTD, tag + ".json"), "w"), indent=1, default=float)
    if status == "done" and os.path.exists(ck):
        os.remove(ck)
    return summ


# ---------------- known answers KA-N and KA-S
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
    r0 = np.exp(0.5 * (lo + hi)); r = r0.copy(); v = np.zeros(NZ); e = np.zeros(NZ)
    ordered = bool(np.all(np.diff(r0) > 0))
    stats = dict(clip=0, heldsteps=0)
    grav, _ = make_grav(dM, dm, Qc, lambda: H, stats)
    Tdyn = 10.0 / math.sqrt((Mb(10.0) + Qlaw(10.0)) / 10.0); T = 20 * Tdyn; t = 0.0; dt = 1e-4; n = 0
    a = grav(0.0, r)
    while t < T - 1e-12:
        dt = min(pick_dt(r, v, e, a, GAM, dt, DTMAX), T - t)
        r, v, e, _, a = hydro_step(t, dt, r, v, e, dM, dm, grav, 0.0, GAM); t += dt; n += 1
    dev = float(np.max(np.abs(r / r0 - 1)))
    # the equilibrium is the law: compare enclosed held+central charge with Q_law at the node radii
    # the node equilibrium is the law for the baryons PLUS the non-held central charge Qc (= 0.5 here): check that
    yb = (Mb(r0) + Qc * r0**3 / (r0 * r0 + B * B) ** 1.5) / r0**2
    lawdev = float(np.median(np.abs(np.log10((yb * r0**2 + C + 0.5 * dm) / r0**2 / (yb + slaw(yb))))))
    return dict(NZ=NZ, ordered=ordered, max_dev=dev, Tdyn=Tdyn, steps=n, median_dlog_g_vs_law=lawdev, pass_=bool(ordered and dev <= 1e-3))


if __name__ == "__main__":
    if sys.argv[1] == "ka":
        T0 = time.time(); kn = noh(); ks = kas()
        out = [f"KA-N Noh (copied hydro, nu 0): r_shock {kn['r_shock']:.4f} (exact {kn['r_exact']:.4f}), post-shock density {kn['rho_post']:.2f} (64), "
               f"energy drift {kn['E_rel']:.2e} -> {'PASS' if kn['pass_'] else 'FAIL'}",
               f"KA-S held law profile at rest, cold, 400 held zones, 20 Tdyn ({ks['steps']} steps): max |r/r0 - 1| = {ks['max_dev']:.2e}, ordered {ks['ordered']}; "
               f"node equilibrium vs the law for (baryons + non-held centre) median |dlog g| {ks['median_dlog_g_vs_law']:.2e} -> {'PASS' if ks['pass_'] else 'FAIL'}",
               f"runtime {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed."]
        print("\n".join(out))
        json.dump(dict(KA_N=kn, KA_S=ks), open(os.path.join(HERE, "shk2_fluid_ka.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "shk2_fluid_ka.out"), "w").write("\n".join(out) + "\n")
    else:
        arm, fo, lM, p = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
        kth = float(sys.argv[5]) if len(sys.argv) > 5 else float("nan")
        NZ = int(sys.argv[6]) if len(sys.argv) > 6 else 400
        s = run(arm, fo, lM, p, kth, NZ)
        print(json.dumps({k: s[k] for k in ("arm", "footing", "logMb", "status", "steps", "seconds", "drift_rel", "event_rel", "n_events",
                                            "W_switch", "clip_frac", "n_held", "held_charge", "E_rad")} | {"cool": COOLTAG}, default=float))
