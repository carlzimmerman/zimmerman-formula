#!/usr/bin/env python3
"""STP1 T6 stopping runs, POST HOC A4 copy (AMENDMENTS.md A3 + A4: energy-conserving centre reflection): caustic radii read as R_j = max r over shells with exactly j
centre passages at t0; integrator step factor ETA set by STP1_ETA (default 0.01). Outputs stp1_shells_A3_<ARM>.*
Original docstring follows.
 (FROZEN_CRITERIA.md section 3, T6). Adapted from GLR1's glr1_shells.py (copy and modify; GLR1 untouched).
Spherical Lagrangian shells, units G = a0 = M_b = 1. Cold dust on self-similar (eps = 1) cycloids from turnaround, Plummer
baryons b = 0.3, centre reflection RC = 0.05, N_sh = 500 shells (Q log-spaced in [0.05, 1.25 X_s]; the inner 0.05 is a fixed
central charge). A dust shell switches to HELD at its first apocentre after its k-th centre passage; held shells feel the
push from the held charge below, written as the exact derivative of E_W = Int r^2 w(s) dr (conservative; GLR1's A = s/(1-s)
in the continuum). Arms:
  dust     no switch (KA-C caustic ratios)            control  switch, no term
  term     C-C at beta_max: Rayleigh radiation reaction, dE/dt = -Gamma Sdot^2, Gamma = 2 beta^2 / (c/v_f)^5,
           S = Int r^2 (w - wstar)(s) dr (the held sector's scalar charge)
  pc       positive control (not a term): friction -gamma v on held shells, gamma = v_law(x_k)/x_k
  m1       MUTATE M1: beta -> 1e3 beta_max (Gamma x 1e6)       m2   MUTATE M2: ghost chi, Gamma -> -Gamma(M1)
  kas      KA-S: a held law profile at rest, 20 dynamical times
Usage: nice -n 19 python3 -I -B stp1_shells.py ARM [ARM ...]   -> stp1_shells_<ARM>.out / .json
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = 0.3; RC = 0.05; NSH = 500; QMIN = 0.05; ETA = float(os.environ.get("STP1_ETA", "0.01")); SCLIP = 0.999999
KIDS = (9.4, 10.45, 10.7, 10.9)
GLX, GLW = np.polynomial.legendre.leggauss(8)
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def u(s): return 2 * w(s) - s * s / (1 - s)                 # w - wstar
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + np.sqrt(y * y + 4 * y)) / 2

def held_profile(r, dq, held):
    """sorted order, held charge below each shell (exclusive) and the held weights."""
    o = np.argsort(r, kind="stable"); rs = r[o]; hq = dq[o] * held[o]
    Sb = np.cumsum(hq) - hq
    return o, rs, hq, Sb

def forces(r, v, dq, Qc, held, Gam, gam, stats):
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
        if Gam != 0.0:
            dS = np.where(hs, rs**2 * (u(sb) - u(sa)), 0.0)
            Sdot = float(np.sum(dS * v[o]))
            acc_s = acc_s - np.where(hs, Gam * Sdot * dS / dqs, 0.0)
            stats["Sdot"] = Sdot
        if gam != 0.0:
            acc_s = acc_s - np.where(hs, gam * v[o], 0.0)
    a = np.empty(n); a[o] = acc_s
    return a

def energy(r, v, dq, Qc, held):
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; cg = np.cumsum(dqs) - dqs
    KE = 0.5 * float(np.sum(dq * v * v))
    PE = float(np.sum(dqs * (Phib(rs) - Qc / rs))) - float(np.sum(dqs * (cg + dqs / 2) / rs))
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

def reflect(r, v, dq, Qc, low):
    """A4: reflect at RC keeping each shell's specific energy (gravity of the charge below it held fixed during the jump)."""
    o = np.argsort(r, kind="stable"); cg = np.empty_like(r); cs = np.cumsum(dq[o]) - dq[o]; cg[o] = cs
    rn = 2 * RC - r[low]; ro = r[low]; Me = Qc + cg[low] + dq[low] / 2
    dPhi = (Phib(rn) - Phib(ro)) + Me * (1 / ro - 1 / rn)
    v[low] = np.sqrt(np.maximum(v[low]**2 - 2 * dPhi, 0.0))
    r = r.copy(); r[low] = rn
    return r

def setup(xta, Xs):
    Qe = np.geomspace(QMIN, 1.25 * Xs, NSH + 1); dq = np.diff(Qe); Qmid = Qe[:-1] + dq / 2
    M = 1.0 + Qmid; M0 = 1.0 + Xs
    t0 = math.pi * math.sqrt(xta**3 / (8 * M0))
    tta = t0 * (M / M0) ** 1.5; rta = (8 * M * tta**2 / math.pi**2) ** (1 / 3)
    ts = 0.5 * tta[0]
    th = np.full(NSH, 1.0)
    for _ in range(200):                                   # Newton for theta - sin(theta) = pi ts / tta
        f = th - np.sin(th) - math.pi * ts / tta; th = np.clip(th - f / (1 - np.cos(th) + 1e-300), 1e-6, math.pi - 1e-9)
    r = rta * (1 - np.cos(th)) / 2; v = (rta / 2) * np.sin(th) * math.pi / (tta * (1 - np.cos(th)))
    assert np.all(np.diff(r) > 0), "initial shells not ordered"
    return r, v, dq, QMIN, t0, ts

def run(cfg):
    fo, lM, k, arm, xta, xk, Xs, Gam, gam = (cfg[q] for q in ("footing", "logMb", "k", "arm", "x_ta", "x_k", "X_s", "Gamma", "gamma"))
    T0 = time.time()
    r, v, dq, Qc, t0, t = setup(xta, Xs)
    held = np.zeros(NSH, bool); ncent = np.zeros(NSH, int); napo = np.zeros(NSH, int)
    apo = [[] for _ in range(NSH)]
    stats = dict(clip=0, heldsteps=0, Sdot=0.0)
    a = forces(r, v, dq, Qc, held, Gam, gam, stats)
    E0 = sum(energy(r, v, dq, Qc, held)[:3]); Esw = 0.0; loss = 0.0; drift = 0.0
    Claw = float(Qlaw(xk)); last = []; t_last = 0.9 * t0; nsamp = 0; Sd2 = []; step = 0
    switch_t = np.full(NSH, np.nan)
    while t < t0:
        oo = np.argsort(r, kind="stable"); gfull = np.empty_like(r); gfull[oo] = (Mb(r[oo]) + Qc + np.cumsum(dq[oo]) - dq[oo] / 2) / r[oo]**2
        dt = ETA * float(np.min(np.minimum(r / (np.abs(v) + 1e-12), np.sqrt(r / gfull))))   # A4: full gravity scale incl. shells below
        dt = min(max(dt, 1e-7), 0.5, t0 - t)
        vold = v.copy()
        v = v + 0.5 * dt * a
        r = r + dt * v
        low = r < RC
        if low.any():
            r = reflect(r, v, dq, Qc, low); ncent[low] += 1
        t += dt
        a = forces(r, v, dq, Qc, held, Gam, gam, stats)
        v = v + 0.5 * dt * a
        # losses (sinks) over this step
        if Gam != 0.0 and held.any():
            loss += Gam * stats["Sdot"]**2 * dt
        if gam != 0.0 and held.any():
            loss += gam * float(np.sum(dq[held] * v[held]**2)) * dt
        # apocentres: outward -> inward, after the first centre passage
        turn = (vold > 0) & (v <= 0) & (ncent >= 1)
        if turn.any():
            idx = np.where(turn)[0]
            napo[idx] += 1
            for i in idx: apo[i].append((t, float(r[i])))
            if arm not in ("dust",):
                sw = idx[(~held[idx]) & (ncent[idx] >= k)]
                if sw.size:
                    Eb = sum(energy(r, v, dq, Qc, held)[:3]); held[sw] = True; switch_t[sw] = t
                    Ea = sum(energy(r, v, dq, Qc, held)[:3]); Esw += Ea - Eb
                    a = forces(r, v, dq, Qc, held, Gam, gam, stats)
        step += 1
        if step % 2000 == 0:
            KE, PE, EW, _ = energy(r, v, dq, Qc, held)
            drift = max(drift, abs(KE + PE + EW - E0 - Esw + loss) / (abs(KE) + abs(PE) + abs(EW)))
            if held.any() and arm in ("control",) and t > 0.5 * t0: Sd2.append(stats["Sdot"]**2 if Gam != 0 else np.nan)
        if t >= t_last + nsamp * 0.001 * t0 and t > t_last:
            Din = (Qc + float(np.sum(dq[r < xk]))) / Claw; last.append(Din); nsamp += 1
    KE, PE, EW, Ssc = energy(r, v, dq, Qc, held)
    drift = max(drift, abs(KE + PE + EW - E0 - Esw + loss) / (abs(KE) + abs(PE) + abs(EW)))
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; gtot = (Mb(rs) + Qc + np.cumsum(dqs) - dqs / 2) / rs**2
    g = np.empty(NSH); g[o] = gtot
    m = held & (r < xk)
    fosc = float(np.sum(dq[m] * v[m]**2) / np.sum(dq[m] * g[m] * r[m])) if m.any() else float("nan")
    Dk = (Qc + float(np.sum(dq[r < xk]))) / Claw
    Dl = np.array(last) if last else np.array([Dk])
    # caustic radii at t0 from apocentre records (j-th apocentre after collapse)
    Rj = {}
    for j in (1, 2, 3):                                        # A3: R_j = outer edge of the stream with j centre passages
        mj = ncent == j
        Rj[j] = float(np.max(r[mj])) if mj.sum() >= 3 else float("nan")
    for j in ():
        tt = []; rr = []
        for i in range(NSH):
            if len(apo[i]) >= j: tt.append(apo[i][j - 1][0]); rr.append(apo[i][j - 1][1])
        if len(tt) > 3:
            tt = np.array(tt); rr = np.array(rr); oo = np.argsort(tt); tt = tt[oo]; rr = rr[oo]
            Rj[j] = float(np.interp(t0, tt, rr)) if tt[-1] >= t0 * 0.98 else float("nan")
        else:
            Rj[j] = float("nan")
    # held-sector oscillation energy and Sdot^2 average (for the analytic sink fraction)
    KEh = 0.5 * float(np.sum(dq[held] * v[held]**2)) if held.any() else 0.0
    return dict(footing=fo, logMb=lM, k=k, arm=arm, x_ta=xta, x_k=xk, X_s=Xs, t0=t0, Gamma=Gam, gamma=gam, steps=step,
                D_k=Dk, D_k_last_mean=float(Dl.mean()), D_k_last_sd=float(Dl.std()), f_osc=fosc,
                held_charge=float(np.sum(dq[held])), held_inside_xk=float(np.sum(dq[m])), dust_inside_xk=float(np.sum(dq[(~held) & (r < xk)])),
                n_held=int(held.sum()), clip_frac=stats["clip"] / max(1, stats["heldsteps"]), E_drift=drift, E_switch=Esw, E_loss=loss,
                KE_held=KEh, S_scalar=Ssc, R1=Rj[1], R2=Rj[2], R3=Rj[3],
                R2_over_R1=Rj[2] / Rj[1] if Rj[1] == Rj[1] and Rj[1] > 0 else float("nan"),
                R3_over_R1=Rj[3] / Rj[1] if Rj[1] == Rj[1] and Rj[1] > 0 else float("nan"),
                stops=bool(fosc == fosc and fosc <= 0.05 and Dl.std() <= 0.05 * Dl.mean()),
                holds=bool(0.794 <= Dk <= 1.26), not_evaluable=bool(stats["clip"] / max(1, stats["heldsteps"]) > 0.01),
                seconds=round(time.time() - T0, 1))

def kas(cfg):
    """KA-S: all shells held on the law profile for the Plummer baryons, at rest; 20 dynamical times at x = 10."""
    Qe = np.geomspace(1.0, Qlaw(60.0), NSH + 1); dq = np.diff(Qe); Qc = QMIN          # AMENDMENTS A1: grid from Q = 1 (r_eq > RC)
    below = np.concatenate([[0.0], np.cumsum(dq)[:-1]])
    # equilibrium with the exact discrete push: bisection in log r
    def F0(rr):
        sb = np.minimum(below / rr**2, SCLIP); sa = np.minimum((below + dq) / rr**2, SCLIP)
        return rr**2 * (w(sa) - w(sb)) / dq - (Mb(rr) + Qc + below + dq / 2) / rr**2
    lo = np.log(np.sqrt((below + dq) / SCLIP) * 1.0000001 + 1e-9); hi = np.log(np.full(NSH, 500.0))
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    r0 = np.exp(0.5 * (lo + hi)); r = r0.copy(); v = np.zeros(NSH); held = np.ones(NSH, bool)
    stats = dict(clip=0, heldsteps=0, Sdot=0.0)
    Tdyn = 10.0 / math.sqrt((Mb(10.0) + Qlaw(10.0)) / 10.0); T = 20 * Tdyn; t = 0.0
    a = forces(r, v, dq, Qc, held, 0.0, 0.0, stats); nst = 0
    while t < T:
        gg = (Mb(r) + Qc + np.cumsum(dq) - dq / 2) / r**2                         # AMENDMENTS A2: step from the gravity scale
        dt = min(ETA * float(np.min(np.sqrt(r / gg))), T - t, 0.5)
        v += 0.5 * dt * a; r += dt * v; low = r < RC; r[low] = 2 * RC - r[low]; v[low] = -v[low]; t += dt; a = forces(r, v, dq, Qc, held, 0.0, 0.0, stats); v += 0.5 * dt * a; nst += 1
    dev = float(np.max(np.abs(r / r0 - 1)))
    return dict(arm="kas", max_dev=dev, ordered=bool(np.all(np.diff(r0) > 0)), Tdyn=Tdyn, steps=nst, pass_=bool(dev <= 1e-3))

def main():
    arms = sys.argv[1:]
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    num = json.load(open(os.path.join(HERE, "stp1_numbers.json")))
    cvf = {(c["footing"], c["logMb"]): c["c_over_vf"] for c in num["cells"]}
    for arm in arms:
        T0 = time.time(); OUT = []
        def P(*x):
            s = " ".join(str(y) for y in x); print(s, flush=True); OUT.append(s)
        if arm == "kas":
            res = kas({}); P(f"KA-S held law profile at rest, 20 Tdyn ({res['steps']} steps): max |r/r0 - 1| = {res['max_dev']:.2e} -> {'PASS' if res['pass_'] else 'FAIL'}")
            json.dump(res, open(os.path.join(HERE, f"stp1_shells_A4_{arm}.json"), "w"), indent=1)
            open(os.path.join(HERE, f"stp1_shells_A4_{arm}.out"), "w").write("\n".join(OUT) + "\n"); continue
        cfgs = []
        for fo in ("canonical", "alt"):
            bmax = num["per_footing"][fo]["beta_max"]
            for k in ((2,) if arm == "dust" else (2, 3)):
                for lM in KIDS:
                    rw = rrg["%s|z0.0|k%d|%s" % (fo, k, lM)]
                    cd = cvf[(fo, lM)]; G1 = 2 * bmax**2 / cd**5
                    Gam = {"term": G1, "m1": 1e6 * G1, "m2": -1e6 * G1}.get(arm, 0.0)
                    xk = rw["x_k"]; vlaw = math.sqrt((Mb(xk) + Qlaw(xk)) / xk)
                    gam = vlaw / xk if arm == "pc" else 0.0
                    cfgs.append(dict(footing=fo, logMb=lM, k=k, arm=arm, x_ta=rw["x_ta"], x_k=xk, X_s=rw["X_s"], Gamma=Gam, gamma=gam))
        with Pool(min(12, len(cfgs))) as pool:
            rows = pool.map(run, cfgs)
        P(f"STP1 T6 (POST HOC A4 = A3 + energy-conserving reflection, ETA {ETA}) arm {arm}: {len(rows)} runs; N_sh {NSH}, RC {RC}, Plummer b {B}; units G = a0 = M_b = 1. kappa = 1/2 FITTED; not theory closed.")
        for o in rows:
            P(f"  [{o['footing']}] log M_b {o['logMb']:5.2f} k {o['k']}: x_k {o['x_k']:6.2f} t0 {o['t0']:.1f} | D_k {o['D_k']:.3f} (last 10 %: {o['D_k_last_mean']:.3f} +- {o['D_k_last_sd']:.3f}) "
              f"f_osc {o['f_osc']:.3f} | held {o['held_charge']:.2f} (inside x_k {o['held_inside_xk']:.2f}, dust inside {o['dust_inside_xk']:.2f}) | clip {o['clip_frac']:.1e} "
              f"| E drift {o['E_drift']:.1e}, switch work {o['E_switch']:+.3f}, loss {o['E_loss']:.3e}, KE_held {o['KE_held']:.3f} | R2/R1 {o['R2_over_R1']:.3f} R3/R1 {o['R3_over_R1']:.3f} "
              f"| stops {o['stops']} holds {o['holds']} NE {o['not_evaluable']} | {o['steps']} steps {o['seconds']} s")
        summ = {}
        for fo in ("canonical", "alt"):
            rs_ = [o for o in rows if o["footing"] == fo]; n = len(rs_)
            nst = sum(o["stops"] and not o["not_evaluable"] for o in rs_); nsh = sum(o["stops"] and o["holds"] and not o["not_evaluable"] for o in rs_)
            if arm == "dust":
                r21 = [o["R2_over_R1"] for o in rs_]; r31 = [o["R3_over_R1"] for o in rs_]
                ok = all(abs(x - 0.682) <= 0.05 for x in r21) and all(abs(x - 0.535) <= 0.05 for x in r31)
                summ[fo] = dict(R2_over_R1=r21, R3_over_R1=r31, KA_C=bool(ok))
                P(f"[{fo}] KA-C R2/R1 {['%.3f' % x for x in r21]} R3/R1 {['%.3f' % x for x in r31]} -> {'PASS' if ok else 'FAIL'}")
                continue
            word = ("STOPS AND HOLDS" if nsh >= 7 else "STOPS OFF THE LAYOUT") if nst >= 7 else ("DOES NOT STOP" if nst <= 1 else "PARTIAL")
            fo_mean = float(np.nanmean([o["f_osc"] for o in rs_]))
            summ[fo] = dict(n=n, stops=nst, stops_and_holds=nsh, word=word, f_osc_mean=fo_mean, f_osc=[o["f_osc"] for o in rs_],
                            D_k=[o["D_k"] for o in rs_], E_drift_max=max(o["E_drift"] for o in rs_), clip_max=max(o["clip_frac"] for o in rs_))
            P(f"[{fo}] arm {arm}: stops {nst}/{n}, stops and holds {nsh}/{n} -> {word}; mean f_osc {fo_mean:.3f}; D_k {min(summ[fo]['D_k']):.3f}-{max(summ[fo]['D_k']):.3f}; "
              f"max E drift {summ[fo]['E_drift_max']:.1e}")
        P(f"runtime {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
        json.dump(dict(arm=arm, rows=rows, summary=summ, criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]),
                  open(os.path.join(HERE, f"stp1_shells_A4_{arm}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"stp1_shells_A4_{arm}.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
