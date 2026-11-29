#!/usr/bin/env python3
"""PMX1 POST HOC diagnostic (AMENDMENTS.md A2): a copy of pmx1_shells.py for ONE dust cell that also saves, per shell, the
label Q, |x| and centre passages at t0, the first-passage time, and the specific energy before and after each passage
in the instantaneous potential. Writes diag/<tag>_diag.npz and prints a summary. Physics identical to pmx1_shells.py.
Original docstring follows.
PMX1 Part B (FROZEN_CRITERIA.md section 3; AMENDMENTS.md A1): held shell dynamics, phase mixing and the
coarse-grained layout. Modified copy of STP1's stp1_shells_A3.py (closure_2026_11_22/STP1_stopping_term, untouched).
Changes (frozen): N_sh 1000, sqrt(Q)-spaced charges; a signed coordinate through a softened centre (eps = 0.05) in
place of STP1's RC reflection (KA-C cure attempt); a step rule with the enclosed charge and the push (A1: held
length scale r (1 - s_a)); a recorder of Q(<r, t) in windows W0, W1, W2 (2 Gyr each); arms
  dust  CA (switch at the first apocentre after the k-th centre passage, STP1's rule)  CP (switch at the k-th passage)
  Hcoh / Hinc (all held from the law equilibrium, displaced to r_eq e^(A u), at rest)  KAS (A = 0)
  MT1 (same period: -omega0^2 (r - r_eq))  MT2 (Hcoh at A sqrt 3)  MT3 (Hcoh with the push off)
Units G = a0 = M_b = 1, Plummer baryons b = 0.3.
Usage: nice -n 19 python3 -I -B pmx1_shells.py PROCS RUNSPEC [RUNSPEC ...]
       RUNSPEC = arm:footing:logMb:k:A   (k used by CA / CP; A by H arms and MUTATE)
Writes runs/<tag>.json and runs/<tag>.npz (compact profiles).
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory
closed. The CA / CP switch is an explicit gate whose energy is unpaid."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTD = os.path.join(HERE, "diag")
B = 0.3; EPS = 0.05; EPS2 = EPS * EPS; NSH = 1000; QMIN = 0.05; SCLIP = 0.999999
ETA = float(os.environ.get("PMX1_ETA", "0.01"))
STEPCAP = int(float(os.environ.get("PMX1_STEPCAP", "2.0e7")))       # timing probes only may lower it (disclosed)
DTMIN = 1e-7; DTMAX = 0.5; NPW = 100; SEED = 20261122
GSI = 6.6743e-11; MSUN = 1.98841e30; GYR = 3.15576e16
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
RGRID = np.geomspace(0.05, 100.0, 400)
GLX, GLW = np.polynomial.legendre.leggauss(8)
NN = np.arange(2, 120)

def gb(r): return r / (r * r + B * B) ** 1.5                     # M_b(<r)/r^2
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
def Qlaw(r):
    r = np.asarray(r, float); return r**2 * slaw(gb(r))
def glaw(r):
    y = gb(r); return y + slaw(y)

def t_unit_gyr(fo, lM):
    GM = GSI * 10.0**lM * MSUN; a0 = A0[fo]
    return math.sqrt(GM / a0) / (GM * a0) ** 0.25 / GYR

def r_lo_of():
    lo, hi = 0.05, 20.0
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(Qlaw(mid)) < 1.0: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)
RLO = r_lo_of()

def forces(x, dq, Qc, held, mode, req, om0, stats):
    """acceleration along x, the scale max(|gravity|, |push|), and s_a (held charge at and below / r^2) per shell."""
    r = np.abs(x); sg = np.where(x >= 0, 1.0, -1.0); n = r.size
    if mode == "MT1":
        acc = -om0**2 * (r - req)
        return sg * acc, np.abs(acc) + 1e-300, np.zeros(n)
    o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]; hs = held[o]
    cg = np.cumsum(dqs) - dqs
    sr2 = rs * rs + EPS2
    grav = -(gb(rs) + (Qc + cg + 0.5 * dqs) * rs / sr2**1.5)
    acc = grav; asc = np.abs(grav); sas = np.zeros(n)
    if hs.any() and mode != "MT3":
        hq = dqs * hs; Sb = np.cumsum(hq) - hq; Sa = Sb + hq
        r2 = np.maximum(rs * rs, 1e-300)
        sb = Sb / r2; sa = Sa / r2
        stats["clip"] += int(np.sum((sa > SCLIP) & hs)); stats["heldsteps"] += int(hs.sum())
        sb = np.minimum(sb, SCLIP); sa = np.minimum(sa, SCLIP)
        push = np.where(hs, rs * rs * (w(sa) - w(sb)) / dqs, 0.0)
        acc = acc + push; asc = np.maximum(asc, np.abs(push)); sas = np.where(hs, sa, 0.0)
    a = np.empty(n); s_ = np.empty(n); q_ = np.empty(n)
    a[o] = acc; s_[o] = asc; q_[o] = sas
    return sg * a, s_, q_

def energy(x, v, dq, Qc, held, mode, req, om0):
    r = np.abs(x); KE = 0.5 * float(np.sum(dq * v * v))
    if mode == "MT1":
        return KE, 0.5 * float(np.sum(dq * om0**2 * (r - req) ** 2)), 0.0
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; cg = np.cumsum(dqs) - dqs; sr = np.sqrt(rs * rs + EPS2)
    PE = float(np.sum(dqs * (Phib(rs) - Qc / sr))) - float(np.sum(dqs * (cg + 0.5 * dqs) / sr))
    EW = 0.0; hs = held[o]
    if hs.any() and mode != "MT3":
        rh = rs[hs]; hq = dqs[hs]; S = np.concatenate([[0.0], np.cumsum(hq)])
        if rh.size > 1:
            a_ = rh[:-1]; b_ = rh[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
            rr = mid[:, None] + half[:, None] * GLX[None, :]
            sv = np.minimum(S[1:-1, None] / np.maximum(rr, 1e-300) ** 2, SCLIP)
            EW = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * w(sv), axis=1)))
        St, Rt = S[-1], rh[-1]
        if St < Rt**2:
            EW += float(Rt**3 * np.sum((St / Rt**2) ** NN / (NN * (2 * NN - 3))))
    return KE, PE, EW

def spec_energy(x, v, dq, Qc):
    r = np.abs(x); o = np.argsort(r); rs = r[o]; dqs = dq[o]; cg = np.cumsum(dqs) - dqs
    # potential at shell i from baryons, centre, charge below (at their radii: -dq_j/sqrt(r_i^2+eps^2)) and above (-dq_j/sqrt(r_j^2+eps^2))
    sr = np.sqrt(rs * rs + EPS2)
    above = np.cumsum((dqs / sr)[::-1])[::-1] - dqs / sr
    phi = Phib(rs) - Qc / sr - (cg + 0.5 * dqs) / sr - above
    e = np.empty(r.size); e[o] = 0.5 * v[o] ** 2 + phi
    return e

def law_equilibrium(dq, Qc):
    below = np.concatenate([[0.0], np.cumsum(dq)[:-1]])
    def F0(rr):
        sb = np.minimum(below / rr**2, SCLIP); sa = np.minimum((below + dq) / rr**2, SCLIP)
        return rr**2 * (w(sa) - w(sb)) / dq - (gb(rr) + (Qc + below + 0.5 * dq) * rr / (rr * rr + EPS2) ** 1.5)
    lo = np.log(np.sqrt((below + dq) / SCLIP) * 1.0000001 + 1e-12); hi = np.log(np.full(dq.size, 500.0))
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    return np.exp(0.5 * (lo + hi))

def omega_cont(X, r):
    """A7: small-amplitude omega of a held shell at r with charge X below (continuum shell equation, Plummer)."""
    def F(rr):
        s = X / rr**2; return s / (1 - s) - (Mb(rr) + X) / rr**2
    h = 1e-5 * r
    k = -(F(r + h) - F(r - h)) / (2 * h)
    return np.sqrt(np.maximum(k, 0.0))

def readout(S, dq, Qc, xk, held_end, tag_has_W0):
    """metrics on G60 for one k readout. S: dict of sample arrays per window tag."""
    G = np.geomspace(RLO, xk, 60); y = gb(G); gl = glaw(G)
    def Qprof(rsamp):
        out = np.empty((rsamp.shape[0], G.size))
        for j in range(rsamp.shape[0]):
            o = np.argsort(rsamp[j]); cs = np.concatenate([[0.0], np.cumsum(dq[o])])
            out[j] = Qc + cs[np.searchsorted(rsamp[j][o], G)]
        return out
    def pin(rsamp):            # p_i(R): fraction of samples with shell i below R -> var_inc(R)
        var = np.empty(G.size)
        for m, R in enumerate(G):
            p = (rsamp < R).mean(axis=0); var[m] = float(np.sum(dq**2 * p * (1 - p)))
        return var
    r1, r2 = S[1]["r"], S[2]["r"]
    Q1, Q2 = Qprof(r1), Qprof(r2)
    Qb1, Qb2 = Q1.mean(0), Q2.mean(0)
    Delta = np.log10((Mb(G) + Qb2) / (G**2 * gl))
    tr = y >= 0.1; dp = ~tr
    L = float(np.median(np.abs(Delta))); Ltr = float(np.median(np.abs(Delta[tr]))) if tr.any() else float("nan")
    Ldp = float(np.median(np.abs(Delta[dp]))) if dp.any() else float("nan")
    S1 = float(np.median(np.abs(np.log10(np.maximum(Qb2, 1e-12) / np.maximum(Qb1, 1e-12)))))
    r12 = np.vstack([r1, r2]); Qb12 = np.vstack([Q1, Q2]).mean(0)
    vinc12 = pin(r12); Dshot = float(np.median(np.sqrt(2 * vinc12) / (Qb12 * math.log(10))))
    vinc2 = pin(r2); vt2 = Q2.var(axis=0)
    C = np.where(vinc2 > 0, vt2 / np.where(vinc2 > 0, vinc2, 1.0), 1.0)
    S2C = float(np.median(C))
    fl2 = float(np.median(np.log10(np.maximum(Q2, 1e-12)).std(axis=0)))
    fl0 = float("nan")
    if tag_has_W0 and 0 in S and S[0]["r"].shape[0] > 2:
        fl0 = float(np.median(np.log10(np.maximum(Qprof(S[0]["r"]), 1e-12)).std(axis=0)))
    # D_k and f_osc per W2 sample
    Cl = float(Qlaw(xk)); Dk = []; fo_ = []
    for j in range(r2.shape[0]):
        rr = r2[j]; vv = S[2]["v"][j]; hh = S[2]["h"][j]
        Dk.append((Qc + float(np.sum(dq[rr < xk]))) / Cl)
        o = np.argsort(rr); rs = rr[o]; dqs = dq[o]; cg = np.cumsum(dqs) - dqs
        g = np.empty(rr.size); g[o] = gb(rs) + (Qc + cg + 0.5 * dqs) * rs / (rs * rs + EPS2) ** 1.5
        m = hh & (rr < xk)
        fo_.append(float(np.sum(dq[m] * vv[m] ** 2) / np.sum(dq[m] * g[m] * rr[m])) if m.any() else float("nan"))
    Dk = np.array(Dk); fo_ = np.array(fo_)
    # W2 held Pi profile on RGRID bins (Jeans check)
    edges = RGRID; Pi = np.zeros(edges.size - 1)
    for j in range(r2.shape[0]):
        hh = S[2]["h"][j]
        Pi += np.histogram(r2[j][hh], bins=edges, weights=(dq * S[2]["v"][j] ** 2)[hh])[0]
    Pi = Pi / r2.shape[0] / np.diff(edges)
    QR = np.empty((r2.shape[0], RGRID.size))
    for j in range(r2.shape[0]):
        o = np.argsort(r2[j]); cs = np.concatenate([[0.0], np.cumsum(dq[o])]); QR[j] = Qc + cs[np.searchsorted(r2[j][o], RGRID)]
    return dict(x_k=xk, r_lo=RLO, L=L, L_tr=Ltr, L_deep=Ldp, n_tr=int(tr.sum()), n_deep=int(dp.sum()),
                Delta_min=float(Delta.min()), Delta_max=float(Delta.max()), Delta_med_signed=float(np.median(Delta)),
                S1=S1, D_shot=Dshot, S1_pass=bool(S1 <= 0.02 or S1 <= 2 * Dshot), S2_C=S2C, S2_pass=bool(S2C <= 2.0),
                fluct_W2=fl2, fluct_W0=fl0, fluct_ratio=float(fl2 / fl0) if fl0 == fl0 and fl0 > 0 else float("nan"),
                D_k=float(Dk.mean()), D_k_sd=float(Dk.std()), D_k_in_band=bool(0.794 <= Dk.mean() <= 1.26),
                f_osc=float(np.nanmean(fo_)) if np.isfinite(fo_).any() else float("nan"),
                f_osc_sd=float(np.nanstd(fo_)) if np.isfinite(fo_).any() else float("nan"),
                layout_pass=bool(L <= 0.054), stationary=bool((S1 <= 0.02 or S1 <= 2 * Dshot) and S2C <= 2.0),
                _Delta=Delta.tolist(), _G=G.tolist(), _y=y.tolist(), _QbR2=QR.mean(0).tolist(), _Pi2=Pi.tolist())

def run(spec):
    arm, fo, lM, k, A = spec
    T0 = time.time()
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    rw = {kk: rrg["%s|z0.0|k%d|%s" % (fo, kk, ("%g" % lM))] for kk in (2, 3)}
    xta, Xs = rw[2]["x_ta"], rw[2]["X_s"]
    assert abs(rw[3]["x_ta"] - xta) < 1e-9 and abs(rw[3]["X_s"] - Xs) < 1e-9
    t0 = math.pi * math.sqrt(xta**3 / (8 * (1.0 + Xs)))
    tu = t_unit_gyr(fo, lM); Wlen = 2.0 / tu
    req = None; om0 = 0.0; mode = arm
    if arm in ("dust", "CA", "CP"):
        Qe = np.linspace(math.sqrt(QMIN), math.sqrt(1.25 * Xs), NSH + 1) ** 2; dq = np.diff(Qe); Qmid = Qe[:-1] + dq / 2
        Qc = QMIN; M = 1.0 + Qmid; M0 = 1.0 + Xs
        tta = t0 * (M / M0) ** 1.5; rta = (8 * M * tta**2 / math.pi**2) ** (1 / 3); ts = 0.5 * tta[0]
        th = np.full(NSH, 1.0)
        for _ in range(200):
            f = th - np.sin(th) - math.pi * ts / tta; th = np.clip(th - f / (1 - np.cos(th) + 1e-300), 1e-6, math.pi - 1e-9)
        x = rta * (1 - np.cos(th)) / 2; v = (rta / 2) * np.sin(th) * math.pi / (tta * (1 - np.cos(th)))
        assert np.all(np.diff(x) > 0)
        held = np.zeros(NSH, bool); t = ts; t_start = ts; t_end = t0
        kreads = (2, 3) if arm == "dust" else (k,)
    else:
        Qe = np.linspace(0.0, math.sqrt(1.25 * Xs), NSH + 1) ** 2; dq = np.diff(Qe); Qc = 0.0     # A1: no central charge
        req = law_equilibrium(dq, Qc); assert np.all(np.diff(req) > 0), "law equilibrium not ordered"
        held = np.ones(NSH, bool)
        u = np.random.default_rng(SEED).uniform(-1.0, 1.0, NSH) if arm == "Hinc" else np.ones(NSH)
        Aeff = 0.0 if arm == "KAS" else (A * math.sqrt(3.0) if arm == "MT2" else A)
        x = req * np.exp(Aeff * u); v = np.zeros(NSH); t = 0.0; t_start = 0.0; t_end = t0
        if arm == "MT1":
            below = np.concatenate([[0.0], np.cumsum(dq)[:-1]])
            om = omega_cont(below + 0.5 * dq, req); sel = req < rw[2]["x_k"]
            om0 = float(np.median(om[sel]))
        kreads = (2, 3)
    ncent = np.zeros(NSH, int)
    stats = dict(clip=0, heldsteps=0)
    Qlab = np.cumsum(dq) - 0.5 * dq + Qc; e_init = spec_energy(x, v, dq, Qc); t_first = np.full(NSH, np.nan)
    e_pre = np.full((NSH, 4), np.nan); e_post = np.full((NSH, 4), np.nan); e_last = e_init.copy(); nlog = 0
    a, asc, sa = forces(x, dq, Qc, held, mode, req, om0, stats)
    KE, PE, EW = energy(x, v, dq, Qc, held, mode, req, om0); E0 = KE + PE + EW; Esw = 0.0; drift = 0.0
    sched = []
    if arm not in ("dust", "CA", "CP"):
        sched += [(t_start + j * Wlen / NPW, 0) for j in range(NPW)]
    sched += [(t_end - 2 * Wlen + j * Wlen / NPW, 1) for j in range(NPW)]
    sched += [(t_end - Wlen + j * Wlen / NPW, 2) for j in range(NPW)]
    sched.sort(); si = 0
    S = {0: dict(r=[], v=[], h=[]), 1: dict(r=[], v=[], h=[]), 2: dict(r=[], v=[], h=[])}
    tser = []; nser = 0; maxdev = 0.0
    step = 0; status = "done"
    def record(tag):
        S[tag]["r"].append(np.abs(x).copy()); S[tag]["v"].append(v.copy()); S[tag]["h"].append(held.copy())
    while t < t_end - 1e-12:
        r = np.abs(x)
        ls = np.sqrt(r * r + EPS2)
        if mode not in ("MT1", "MT3") and held.any():
            ls = np.where(held, np.minimum(ls, np.maximum(r * (1.0 - sa), 1e-9)), ls)     # A1
        dt = ETA * min(float(np.min(ls / (np.abs(v) + 1e-12))), float(np.min(np.sqrt(ls / asc))))
        dt = min(max(dt, DTMIN), DTMAX, t_end - t)
        xold = x.copy(); rdo = np.where(xold >= 0, 1.0, -1.0) * v
        v = v + 0.5 * dt * a
        x = x + dt * v
        t += dt
        a, asc, sa = forces(x, dq, Qc, held, mode, req, om0, stats)
        v = v + 0.5 * dt * a
        cross = (np.signbit(x) != np.signbit(xold))
        sw = None
        if cross.any():
            ec = spec_energy(x, v, dq, Qc)
            for i in np.where(cross)[0]:
                j = ncent[i]
                if j < 4:
                    e_post[i, j] = ec[i]
                    e_pre[i, j] = e_last[i]
                if j == 0: t_first[i] = t
            ncent[cross] += 1
            if arm == "CP":
                sw = np.where(cross & (~held) & (ncent >= k))[0]
        if arm == "CA":
            rdn = np.where(x >= 0, 1.0, -1.0) * v
            sw = np.where((rdo > 0) & (rdn <= 0) & (ncent >= k) & (~held))[0]
        if sw is not None and sw.size:
            Eb = sum(energy(x, v, dq, Qc, held, mode, req, om0)); held[sw] = True
            Ea = sum(energy(x, v, dq, Qc, held, mode, req, om0)); Esw += Ea - Eb
            a, asc, sa = forces(x, dq, Qc, held, mode, req, om0, stats)
        step += 1
        if step % 50 == 0:
            e_last = spec_energy(x, v, dq, Qc)
        if step % 2000 == 0:
            KE, PE, EW = energy(x, v, dq, Qc, held, mode, req, om0)
            drift = max(drift, abs(KE + PE + EW - E0 - Esw) / (abs(KE) + abs(PE) + abs(EW)))
            if req is not None:
                maxdev = max(maxdev, float(np.max(np.abs(np.abs(x) / req - 1))))
        while si < len(sched) and t >= sched[si][0]:
            record(sched[si][1]); si += 1
        if t >= nser * 0.002 * t_end:
            rr = np.abs(x)
            tser.append([t] + [(Qc + float(np.sum(dq[rr < rw[kk]["x_k"]]))) / float(Qlaw(rw[kk]["x_k"])) for kk in (2, 3)]); nser += 1
        if step >= STEPCAP:
            status = "step cap"; break
    if status == "done":
        while si < len(sched):
            record(sched[si][1]); si += 1
        record(2)
    KE, PE, EW = energy(x, v, dq, Qc, held, mode, req, om0)
    drift = max(drift, abs(KE + PE + EW - E0 - Esw) / (abs(KE) + abs(PE) + abs(EW)))
    if req is not None:
        maxdev = max(maxdev, float(np.max(np.abs(np.abs(x) / req - 1))))
    out = dict(arm=arm, footing=fo, logMb=lM, k=k, A=A, t0=t0, t_unit_Gyr=tu, W_len=Wlen, t_start=t_start, t_end=t_end,
               steps=step, status=status, E_drift=drift, E_switch=Esw, clip=stats["clip"], heldsteps=stats["heldsteps"],
               clip_frac=stats["clip"] / max(1, stats["heldsteps"]), n_held=int(held.sum()),
               held_charge=float(np.sum(dq[held])), omega0=om0, KAS_maxdev=maxdev if arm == "KAS" else None,
               x_k={kk: rw[kk]["x_k"] for kk in (2, 3)}, ETA=ETA, NSH=NSH)
    out["not_evaluable"] = bool(out["clip_frac"] > 0.01 or status != "done")
    rr = np.abs(x)
    if arm in ("dust", "CA", "CP"):
        Rj = {}
        for j in (1, 2, 3):
            mj = ncent == j
            Rj[j] = float(np.percentile(rr[mj], 90)) if mj.sum() >= 10 else float("nan")
        out.update(R1=Rj[1], R2=Rj[2], R3=Rj[3], R1_over_xta=Rj[1] / xta, R2_over_R1=Rj[2] / Rj[1], R3_over_R1=Rj[3] / Rj[1],
                   x_ta=xta, ncent_hist=np.bincount(ncent).tolist())
    if status == "done":
        for tg in S:
            for q in ("r", "v", "h"):
                S[tg][q] = np.array(S[tg][q]) if S[tg][q] else np.zeros((0, NSH))
        out["readouts"] = {}
        for kk in kreads:
            out["readouts"][kk] = readout(S, dq, Qc, rw[kk]["x_k"], held, arm not in ("dust", "CA", "CP"))
    out["tseries"] = tser
    os.makedirs(OUTD, exist_ok=True)
    e_end = spec_energy(x, v, dq, Qc)
    np.savez(os.path.join(OUTD, f"{arm}_{fo}_{lM:g}_diag.npz"), Q=Qlab, r=np.abs(x), ncent=ncent, t_first=t_first, e_init=e_init, e_end=e_end,
             e_pre=e_pre, e_post=e_post, x_ta=xta, t0=t0)
    m1 = ncent == 1
    if m1.sum() >= 10:
        rr = np.abs(x)[m1]; qq = Qlab[m1]; tf = t_first[m1]; p90 = np.percentile(rr, 90); top = rr >= p90
        print(f"DIAG {arm} {fo} {lM}: 1-passage shells {m1.sum()}, Q range {qq.min():.2f}-{qq.max():.2f}; top decile (r >= {p90:.1f} = {p90 / xta:.2f} x_ta): "
              f"Q {np.round(np.sort(qq[top]), 2).tolist()}, first passage at t/t0 {np.round(np.sort(tf[top] / t0), 3).tolist()}; "
              f"specific energy init -> end (median over the top decile) {np.median(e_init[m1][top]):.3f} -> {np.median(e_end[m1][top]):.3f}; "
              f"change across the first passage (post - pre, median top decile) {np.nanmedian((e_post[:, 0] - e_pre[:, 0])[m1][top]):+.3f}, all shells {np.nanmedian(e_post[:, 0] - e_pre[:, 0]):+.4f}", flush=True)
    out["seconds"] = round(time.time() - T0, 1)
    tag = f"{arm}_{fo}_{lM:g}" + (f"_k{k}" if arm in ("CA", "CP") else "") + (f"_A{A:g}" if arm not in ("dust", "CA", "CP", "KAS") else "")
    os.makedirs(OUTD, exist_ok=True)
    json.dump(out, open(os.path.join(OUTD, tag + ".json"), "w"), default=float)
    print(f"{tag}: status {status}, steps {step}, drift {drift:.2e}, clip {out['clip_frac']:.2e}, {out['seconds']} s", flush=True)
    return tag

def main():
    procs = min(4, int(sys.argv[1])); specs = []
    for s in sys.argv[2:]:
        a, fo, lM, k, A = s.split(":"); specs.append((a, fo, float(lM), int(k), float(A)))
    T0 = time.time()
    with Pool(procs) as pool:
        tags = pool.map(run, specs, chunksize=1)
    print(f"done {len(tags)} runs in {time.time() - T0:.0f} s wall. kappa = 1/2 FITTED; not theory closed.", flush=True)

if __name__ == "__main__":
    main()
