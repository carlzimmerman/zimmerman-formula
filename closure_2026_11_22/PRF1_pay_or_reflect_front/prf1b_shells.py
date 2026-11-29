#!/usr/bin/env python3
"""SKE1 forward model (FROZEN_CRITERIA.md section 2). Copy-and-modify of STP1's stp1_shells_A3.py (STP1 untouched).
Changes: switch rule W in {apo, peri, front}; a sink family F0-F10 (and PC, STP1's constant-rate positive control) acting
on HELD shells only as an exact exponential operator v -> v exp(-Gamma dt/2) before and after each kick-drift-kick; a
layout metric. With W = apo and F0 the arithmetic is STP1's control arm (KA1).
Units G = a0 = M_b = 1 (so v_f = 1 and energies are in M_b v_f^2). Cold dark energy is a gravitating field component,
never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

B = 0.3; RC = 0.05; QMIN = 0.05; ETA = 0.01; SCLIP = 0.999999
GLX, GLW = np.polynomial.legendre.leggauss(8)
LAYR = np.array([0.25, 0.35, 0.5, 0.7, 0.85, 1.0])
H0G = 67.4 / 977.792          # 1/Gyr
OML = 0.685; TAU0 = 13.8       # borrowed flat background for F6 only (disclosed)
TEQ = math.asinh(1.0) / math.asinh((0.315 / 0.685) ** -0.5)   # AMENDMENTS A3: matter-DE equality as a fraction of t0 (z 0.296)

def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def u(s): return 2 * w(s) - s * s / (1 - s)
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + np.sqrt(y * y + 4 * y)) / 2
def rho_b(r): return 3.0 * B * B / (4 * math.pi * (r * r + B * B) ** 2.5)
def H_h(t, t0):
    tau = max(TAU0 * t / t0, 1e-6); sl = math.sqrt(OML)
    return H0G * sl / math.tanh(1.5 * sl * H0G * tau) * (TAU0 / t0)

def forces(r, dq, Qc, held, stats, lam=0.0):
    n = r.size; o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]; hs = held[o]
    cg = np.cumsum(dqs) - dqs
    acc_s = -(Mb(rs) + Qc + cg + dqs / 2) / rs**2
    if hs.any():
        hq = dqs * hs; Sb = np.cumsum(hq) - hq; Sa = Sb + hq
        sb = Sb / rs**2; sa = Sa / rs**2
        nclip = int(np.sum((sa > SCLIP) & hs)); stats["clip"] += nclip; stats["heldsteps"] += int(hs.sum())
        sb = np.minimum(sb, SCLIP); sa = np.minimum(sa, SCLIP)
        push = np.where(hs, rs**2 * (w(sa) - w(sb)) / np.where(hs, dqs, 1.0), 0.0)
        acc_s = acc_s + push
    a = np.empty(n); a[o] = acc_s
    if lam: a = a + lam * r                                 # AMENDMENTS A4: Lambda repulsion Omega_L H0^2 r
    return a

def energy(r, v, dq, Qc, held, lam=0.0):
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; cg = np.cumsum(dqs) - dqs
    KE = 0.5 * float(np.sum(dq * v * v))
    PE = float(np.sum(dqs * (Phib(rs) - Qc / rs))) - float(np.sum(dqs * (cg + dqs / 2) / rs))
    if lam: PE -= 0.5 * lam * float(np.sum(dq * r * r))
    hs = held[o]; EW = 0.0; Ssc = 0.0
    if hs.any():
        rh = rs[hs]; hq = dqs[hs]; S = np.concatenate([[0.0], np.cumsum(hq)])
        edges = rh; a_ = edges[:-1]; b_ = edges[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
        rr = mid[:, None] + half[:, None] * GLX[None, :]
        sv = np.minimum(S[1:-1, None] / rr**2, SCLIP)
        EW = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * w(sv), axis=1)))
        Ssc = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * u(sv), axis=1)))
        St, Rt = S[-1], rh[-1]
        if St < Rt**2:
            nn = np.arange(2, 120); EW += float(Rt**3 * np.sum((St / Rt**2) ** nn / (nn * (2 * nn - 3))))
    return KE, PE, EW, Ssc

def setup(xta, Xs, nsh):
    Qe = np.geomspace(QMIN, 1.25 * Xs, nsh + 1); dq = np.diff(Qe); Qmid = Qe[:-1] + dq / 2
    M = 1.0 + Qmid; M0 = 1.0 + Xs
    t0 = math.pi * math.sqrt(xta**3 / (8 * M0))
    tta = t0 * (M / M0) ** 1.5; rta = (8 * M * tta**2 / math.pi**2) ** (1 / 3)
    ts = 0.5 * tta[0]
    th = np.full(nsh, 1.0)
    for _ in range(200):
        f = th - np.sin(th) - math.pi * ts / tta; th = np.clip(th - f / (1 - np.cos(th) + 1e-300), 1e-6, math.pi - 1e-9)
    r = rta * (1 - np.cos(th)) / 2; v = (rta / 2) * np.sin(th) * math.pi / (tta * (1 - np.cos(th)))
    assert np.all(np.diff(r) > 0), "initial shells not ordered"
    return r, v, dq, QMIN, t0, ts

def sink_rate(F, A, r, v, dq, Qc, held, t, t0, tsw, gconst):
    """Gamma on held shells (FROZEN_CRITERIA.md section 3). Returns (indices, Gamma)."""
    idx = np.where(held)[0]
    o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]
    gt = np.empty_like(r); gt[o] = (Mb(rs) + Qc + np.cumsum(dqs) - dqs / 2) / rs**2
    rh = r[idx]; vh = v[idx]; g = gt[idx]
    Om = np.sqrt(g / rh); vc = np.sqrt(g * rh); vreg = np.sqrt(vh * vh + (0.1 * vc) ** 2)
    if F == "F1": G = Om
    elif F == "F2": G = 1.0 / vreg
    elif F == "F3": G = g / vreg
    elif F == "F4": G = np.sqrt(Mb(rh) / rh**2) / vreg
    elif F == "F5": G = np.abs(vh) / rh
    elif F == "F6": G = np.full(idx.size, H_h(t, t0))
    elif F == "F7":
        oh = np.argsort(rh, kind="stable"); rr = rh[oh]; qq = dq[idx][oh]; n = rr.size
        if n < 3:
            rho = qq / (4 * math.pi / 3 * rr**3)
        else:
            cs = np.concatenate([[0.0], np.cumsum(qq)]); ii = np.arange(n)
            lo = np.maximum(ii - 5, 0); hi = np.minimum(ii + 5, n - 1)
            vol = 4 * math.pi / 3 * (rr[hi]**3 - rr[lo]**3) + 1e-12 * rr**3
            rho = (cs[hi + 1] - cs[lo]) / vol
        G = np.empty(n); G[oh] = np.sqrt(4 * math.pi * rho)
    elif F == "F8": G = Om * (1.0 - (Mb(rh) / rh**2) / g)
    elif F == "F9": G = Om * np.exp(-Om * np.maximum(t - tsw[idx], 0.0))
    elif F == "F10": G = np.sqrt(4 * math.pi * rho_b(rh))
    elif F == "PC": G = np.full(idx.size, gconst)
    else: raise ValueError(F)
    return idx, A * G

def apply_sink(F, A, r, v, dq, Qc, held, t, t0, tsw, gconst, h):
    idx, Gm = sink_rate(F, A, r, v, dq, Qc, held, t, t0, tsw, gconst)
    vb = v[idx].copy(); v[idx] = vb * np.exp(-Gm * h)
    return 0.5 * float(np.sum(dq[idx] * (vb * vb - v[idx] ** 2)))

def run(cfg):
    fo, lM, k, W, F, A = (cfg[q] for q in ("footing", "logMb", "k", "W", "F", "A"))
    xta, xk, Xs, nsh = cfg["x_ta"], cfg["x_k"], cfg["X_s"], cfg["nsh"]; gconst = cfg.get("gconst", 0.0)
    T0 = time.time()
    r, v, dq, Qc, t0, t = setup(xta, Xs, nsh)
    lam = 0.0
    PAYREF = W.endswith("P")                                 # PRF1: suffix P = pay-or-reflect at the front (implies E)
    if PAYREF: W = W[:-1] + "E"
    ECONS = W.endswith("E")                                  # ICF1: W suffix E = energy-conserving (inelastic) conversion
    if ECONS: W = W[:-1]
    nrefl = [0]
    if W.endswith("L"):                                    # AMENDMENTS A4
        W = W[:-1]; lam = OML * (H0G * TAU0 / t0) ** 2
    held = np.zeros(nsh, bool); ncent = np.zeros(nsh, int); tsw = np.full(nsh, np.nan)
    stats = dict(clip=0, heldsteps=0)
    a = forces(r, dq, Qc, held, stats, lam)
    E0 = sum(energy(r, v, dq, Qc, held, lam)[:3]); Esw = 0.0; loss = 0.0; drift = 0.0
    Claw = float(Qlaw(xk)); last = []; t_last = 0.9 * t0; nsamp = 0; step = 0
    sink_on = (F != "F0") and (A != 0.0)

    paid = [0.0, 0.0]                                       # ICF1: [cost absorbed from the batch's kinetic energy, total cost]
    def switch(sw, a):
        nonlocal Esw
        Eb = sum(energy(r, v, dq, Qc, held, lam)[:3]); held[sw] = True; tsw[sw] = t
        Ea = sum(energy(r, v, dq, Qc, held, lam)[:3]); cost = Ea - Eb
        if ECONS and cost > 0:                                # ICF1: the converting charge's kinetic energy pays the cost
            KEb = 0.5 * float(np.sum(dq[sw] * v[sw] ** 2)); pay = min(cost, KEb)
            if KEb > 0: v[sw] = v[sw] * math.sqrt(max(0.0, (KEb - pay) / KEb))
            paid[0] += pay; paid[1] += cost
            Ea = sum(energy(r, v, dq, Qc, held, lam)[:3])
        elif cost > 0: paid[1] += cost
        Esw += Ea - Eb
        return forces(r, dq, Qc, held, stats, lam)

    while t < t0:
        dt = ETA * float(np.min(np.minimum(r / (np.abs(v) + 1e-12), np.sqrt(r**3 / (Mb(r) + Qc + 1e-12)))))
        dt = min(max(dt, 1e-7), 0.5, t0 - t)
        vold = v.copy()
        if sink_on and held.any(): loss += apply_sink(F, A, r, v, dq, Qc, held, t, t0, tsw, gconst, 0.5 * dt)
        v = v + 0.5 * dt * a
        r = r + dt * v
        low = r < RC
        if low.any():
            r[low] = 2 * RC - r[low]; v[low] = -v[low]; ncent[low] += 1
        t += dt
        a = forces(r, dq, Qc, held, stats, lam)
        v = v + 0.5 * dt * a
        if sink_on and held.any(): loss += apply_sink(F, A, r, v, dq, Qc, held, t, t0, tsw, gconst, 0.5 * dt)
        if W == "peri" and low.any():
            sw = np.where(low & (~held) & (ncent >= k))[0]
            if sw.size: a = switch(sw, a)
        turn = (vold > 0) & (v <= 0) & (ncent >= 1)
        keff = (1 if t >= TEQ * t0 else k) if W == "eq" else k          # AMENDMENTS A3: k before equality, 1 after
        if W in ("apo", "front", "frontW", "frontW0", "eq") and turn.any():
            idx = np.where(turn)[0]
            sw = idx[(~held[idx]) & (ncent[idx] >= keff)]
            if sw.size: a = switch(sw, a)
        if W in ("front", "frontW", "frontW0") and held.any():
            Rh = float(np.max(r[held]))
            sw = np.where((~held) & (ncent >= (0 if W == "frontW0" else 1)) & (r < Rh))[0]   # A2: frontW0 converts first infall too
            if sw.size and W in ("frontW", "frontW0"):                    # FRW1: convert only where the held field stays below the wall
                oo = np.argsort(r, kind="stable"); hq = (dq * held)[oo]; cb = np.empty_like(r); cb[oo] = np.cumsum(hq) - hq
                Sh_below = cb[sw]                                # held charge strictly below (ties: stable order)
                sw = sw[(Sh_below + dq[sw]) / r[sw] ** 2 <= 0.9]
            if sw.size and PAYREF:                               # PRF1 A1: closed-form first-order cost dq * Psi(r)
                rh = np.sort(r[held]); qh = dq[held][np.argsort(r[held])]; Sh = np.cumsum(qh)      # S_h just above each held radius
                def seg(S, a, b):                                # Int_a^b S/(x^2 - S) dx, a < b, x^2 > S
                    q = np.sqrt(S); return 0.5 * q * (np.log((b - q) / (b + q)) - np.log((a - q) / (a + q)))
                tail = np.where(rh[-1] ** 2 > Sh[-1] * 1.000001, -0.5 * np.sqrt(Sh[-1]) * np.log((rh[-1] - np.sqrt(Sh[-1])) / (rh[-1] + np.sqrt(Sh[-1]))), np.inf)
                if rh.size > 1:
                    Sm, am, bm = Sh[:-1], rh[:-1], rh[1:]
                    okm = am * am > Sm * 1.000001
                    sg = np.where(okm, seg(np.where(okm, Sm, 0.0), np.where(okm, am, 2.0), np.where(okm, bm, 3.0)), np.inf)
                    PsiH = np.concatenate([np.cumsum(sg[::-1])[::-1], [0.0]]) + tail
                else:
                    PsiH = np.array([tail])
                ok = []
                for i_ in sw:
                    k_ = np.searchsorted(rh, r[i_])              # first held radius above r_i
                    S_ = Sh[k_ - 1] if k_ > 0 else 0.0
                    if k_ >= rh.size: psi = (-0.5 * math.sqrt(S_) * math.log((r[i_] - math.sqrt(S_)) / (r[i_] + math.sqrt(S_)))) if r[i_] ** 2 > S_ * 1.000001 else np.inf
                    else: psi = PsiH[k_] + ((seg(S_, r[i_], rh[k_]) if r[i_] ** 2 > S_ * 1.000001 else np.inf) if S_ > 0 else 0.0)
                    if dq[i_] * psi <= 0.5 * dq[i_] * v[i_] ** 2: ok.append(i_)
                    elif v[i_] < 0: v[i_] = -v[i_]; nrefl[0] += 1
                sw = np.array(ok, dtype=int)
            if sw.size: a = switch(sw, a)
        step += 1
        if step % 2000 == 0:
            KE, PE, EW, _ = energy(r, v, dq, Qc, held, lam)
            drift = max(drift, abs(KE + PE + EW - E0 - Esw + loss) / (abs(KE) + abs(PE) + abs(EW)))
        if t >= t_last + nsamp * 0.001 * t0 and t > t_last:
            Din = (Qc + float(np.sum(dq[r < xk]))) / Claw; last.append(Din); nsamp += 1
    KE, PE, EW, Ssc = energy(r, v, dq, Qc, held, lam)
    drift = max(drift, abs(KE + PE + EW - E0 - Esw + loss) / (abs(KE) + abs(PE) + abs(EW)))
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; gtot = (Mb(rs) + Qc + np.cumsum(dqs) - dqs / 2) / rs**2
    g = np.empty(nsh); g[o] = gtot
    m = held & (r < xk)
    fosc = float(np.sum(dq[m] * v[m]**2) / np.sum(dq[m] * g[m] * r[m])) if m.any() else float("nan")
    Dk = (Qc + float(np.sum(dq[r < xk]))) / Claw
    Dl = np.array(last) if last else np.array([Dk])
    rj = xk * LAYR
    Qenc = np.array([Qc + float(np.sum(dq[r < x])) for x in rj])
    lay = float(np.sqrt(np.mean(np.log10(Qenc / Qlaw(rj)) ** 2)))
    clip = stats["clip"] / max(1, stats["heldsteps"])
    stops = bool(fosc == fosc and fosc <= 0.05 and Dl.std() <= 0.05 * Dl.mean())
    holds = bool(0.794 <= Dk <= 1.26); lay_ok = bool(lay <= 0.10); health = bool(drift <= 1e-2 and clip <= 1e-2)
    hc = float(np.sum(dq[held]))
    if cfg.get("return_state"):                      # diagnostic only (ske1_diag_dust.py); does not touch the arithmetic
        cfg["_state"] = dict(r=r.tolist(), dq=dq.tolist(), held=held.tolist(), Qc=Qc)
    return dict(footing=fo, logMb=lM, k=k, W=cfg["W"], F=F, A=A, nsh=nsh, x_ta=xta, x_k=xk, X_s=Xs, t0=t0, steps=step,
                D_k=Dk, D_k_last_mean=float(Dl.mean()), D_k_last_sd=float(Dl.std()), f_osc=fosc, layout_dex=lay,
                held_charge=hc, held_inside_xk=float(np.sum(dq[m])), dust_inside_xk=float(np.sum(dq[(~held) & (r < xk)])),
                n_held=int(held.sum()), clip_frac=clip, E_drift=drift, E_switch=Esw, E_loss=loss,
                E_loss_per_held=loss / hc if hc > 0 else float("nan"),
                stops=stops, holds=holds, lay_ok=lay_ok, health=health, forms=bool(stops and holds and lay_ok and health),
                seconds=round(time.time() - T0, 1), cost_total=paid[1], cost_paid_by_infall=paid[0],
                unpaid_per_held=(paid[1] - paid[0]) / hc if hc > 0 else float("nan"), n_reflect=nrefl[0],
                R_edge=float(np.max(r[held])) if held.any() else float("nan"),
                R_e95=float(np.sort(r[held])[max(0, int(0.95 * held.sum()) - 1)]) if held.any() else float("nan"),
                rar_dex=[float(np.log10(((Mb(x) + Qc + float(np.sum(dq[r < x]))) / x**2) / (Mb(x) / x**2 + (-(Mb(x) / x**2) + math.sqrt((Mb(x) / x**2) ** 2 + 4 * Mb(x) / x**2)) / 2))) for x in xk * np.array([0.1, 0.25, 0.5, 0.7, 1.0])])

def kas(F, A, nsh=500):
    """KA3: STP1's KA-S (a held law profile at rest, 20 dynamical times) with sink F on at amplitude A."""
    Qe = np.geomspace(1.0, Qlaw(60.0), nsh + 1); dq = np.diff(Qe); Qc = QMIN
    below = np.concatenate([[0.0], np.cumsum(dq)[:-1]])
    def F0(rr):
        sb = np.minimum(below / rr**2, SCLIP); sa = np.minimum((below + dq) / rr**2, SCLIP)
        return rr**2 * (w(sa) - w(sb)) / dq - (Mb(rr) + Qc + below + dq / 2) / rr**2
    lo = np.log(np.sqrt((below + dq) / SCLIP) * 1.0000001 + 1e-9); hi = np.log(np.full(nsh, 500.0))
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    r0 = np.exp(0.5 * (lo + hi)); r = r0.copy(); v = np.zeros(nsh); held = np.ones(nsh, bool); tsw = np.zeros(nsh)
    stats = dict(clip=0, heldsteps=0)
    Tdyn = 10.0 / math.sqrt((Mb(10.0) + Qlaw(10.0)) / 10.0); T = 20 * Tdyn; t = 0.0
    a = forces(r, dq, Qc, held, stats); nst = 0
    while t < T:
        gg = (Mb(r) + Qc + np.cumsum(dq) - dq / 2) / r**2
        dt = min(ETA * float(np.min(np.sqrt(r / gg))), T - t, 0.5)
        apply_sink(F, A, r, v, dq, Qc, held, t + T, 2 * T, tsw, 0.1, 0.5 * dt)
        v += 0.5 * dt * a; r += dt * v; low = r < RC; r[low] = 2 * RC - r[low]; v[low] = -v[low]; t += dt
        a = forces(r, dq, Qc, held, stats); v += 0.5 * dt * a
        apply_sink(F, A, r, v, dq, Qc, held, t + T, 2 * T, tsw, 0.1, 0.5 * dt); nst += 1
    dev = float(np.max(np.abs(r / r0 - 1)))
    return dict(F=F, A=A, max_dev=dev, steps=nst, pass_=bool(dev <= 1e-3))
