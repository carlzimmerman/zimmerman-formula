#!/usr/bin/env python3
"""MSE1 POST HOC DIAGNOSTIC copy (AMENDMENTS A1): records where max s >= 0.999 is first reached (radius, shell charge, velocity, original or converted) and the R_90 of the original 200 shells. Otherwise identical physics.
MSE1 shell runs (FROZEN_CRITERIA.md section 3; sha256 in FROZEN_SHA256.txt). Copied from HRE2's hre2_shells_pc.py
(closure_2026_11_22/HRE2_falling_edge_dynamics; itself from STP1/GLR1) and modified here:
- held shells exactly as HRE2 (truncated E_W, edge force lambda R_e^2 w(s_X)/dq on the outermost held shell, reading H);
- NEW: collisionless radial stream shells (gravity only, they gravitate), injected inbound at R_inj = 1.25 x_k with
  v^2 = 2 Int_r^{x_ta} g_law dr, reflected at r = 0.5 (pericentre), a fraction f flagged as converters;
- NEW: conversion at the held edge crossing (outward after the pericentre: MAIN; inward: MI), the converted element
  joins the held phase as a held shell KEEPING its velocity (MAIN), at rest (MD, reading O as written), or merged
  inelastically into the outermost held shell (TG, the lost kinetic energy tallied as the outlet demand);
- gravity on every shell from all enclosed charge (baryons + Q_c + held + streams); push from held charge only.
Units G = a0 = M_b = 1. Usage: nice -n 19 python3 -I -B mse1_shells.py GROUP [GROUP ...] [--cells "fo|k|lM,..."]
GROUP in M T MI MD MF TG TH TR KA0 KAS -> mse1_shells_<GROUP>.out / .json. Deterministic: step and time caps only.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = 0.3; RIN = 0.5; RC = 0.05; RSR = 0.5; ETA = 0.005; SCLIP = 0.999999; STEPCAP = 1_500_000; NSAMP = 100
G = 6.6743e-11; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
GLX, GLW = np.polynomial.legendre.leggauss(8)
TX, TW = np.polynomial.legendre.leggauss(64); TX = 0.5 * (TX + 1); TW = 0.5 * TW
FOSC_MAX = {"canonical": 0.58, "alt": 0.57}
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + np.sqrt(y * y + 4 * y)) / 2
def glaw(r): return (Mb(r) + Qlaw(r)) / r**2
def phi_w(u):
    u = np.asarray(u, float); return np.where(u < 1e-4, 0.5 + u / 3 + u * u / 4, w(np.minimum(u, SCLIP)) / np.maximum(u, 1e-300)**2)
def tail(R, S):
    sX = min(S / R**2, SCLIP); return float(S**1.5 * math.sqrt(sX) * np.sum(TW * phi_w(sX * TX**2)))
def age(z): return quad(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1 / (1 + z), limit=500, epsabs=1e-13, epsrel=1e-11)[0]
def vfall(r, xta): return math.sqrt(2 * quad(lambda x: float(glaw(x)), r, xta, limit=500, epsabs=1e-12, epsrel=1e-11)[0])

def gravity(r, dq, Qc):
    o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]
    Mex = Qc + np.cumsum(dqs) - dqs
    g = np.empty_like(r); g[o] = (Mb(rs) + Mex + dqs / 2) / rs**2
    return g, o, Mex

def forces(r, dq, held, Qc, lam, st):
    g, _, _ = gravity(r, dq, Qc)
    a = -g.copy()
    hi = np.nonzero(held)[0]; smax = 0.0; wall = np.full(r.size, np.inf); FT = 0.0
    if hi.size:
        rh = r[hi]; dqh = dq[hi]; o = np.argsort(rh, kind="stable"); rs = rh[o]; dqs = dqh[o]
        Sb = Qc + np.cumsum(dqs) - dqs; Sa = Sb + dqs; sau = Sa / rs**2; smax = float(np.max(sau))
        if smax > SCLIP: st["clipsteps"] += 1
        sb = np.minimum(Sb / rs**2, SCLIP); sa = np.minimum(sau, SCLIP)
        push = rs**2 * (w(sa) - w(sb)) / dqs
        FT = lam * rs[-1]**2 * w(sa[-1]); push[-1] -= FT / dqs[-1]
        tmp = np.empty_like(push); tmp[o] = push; a[hi] += tmp
        wl = np.empty_like(push); wl[o] = rs - np.sqrt(np.minimum(Sa, rs**2 * 4)); wall[hi] = wl
    return a, smax, wall, g, FT

def energy(r, v, dq, held, Qc, lam):
    KE = 0.5 * float(np.sum(dq * v * v))
    o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]; Mex = Qc + np.cumsum(dqs) - dqs
    PE = float(np.sum(dqs * Phib(rs))) - float(np.sum(dqs * (Mex + dqs / 2) / rs))
    hi = np.nonzero(held)[0]; EW = 0.0
    if hi.size:
        rh = np.sort(r[hi], kind="stable"); dqh = dq[hi][np.argsort(r[hi], kind="stable")]
        Sa = Qc + np.cumsum(dqh); edges = np.concatenate([[RIN], rh]); Sint = np.concatenate([[Qc], Sa[:-1]])
        a_, b_ = edges[:-1], edges[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
        rr = mid[:, None] + half[:, None] * GLX[None, :]
        EW = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * w(np.minimum(Sint[:, None] / rr**2, SCLIP)), axis=1)))
        if lam != 1.0: EW += (1.0 - lam) * tail(rh[-1], Sa[-1])
    return KE, PE, EW

def equilibrium(Qc, dq, n):
    below = Qc + dq * np.arange(n)
    def F0(rr):
        sb = np.minimum(below / rr**2, SCLIP); sa = np.minimum((below + dq) / rr**2, SCLIP)
        return rr**2 * (w(sa) - w(sb)) / dq - (Mb(rr) + below + dq / 2) / rr**2
    lo = np.log(np.sqrt((below + dq) / SCLIP) * (1 + 1e-9)); hi = np.log(np.full(n, 1e3))
    assert np.all(F0(np.exp(lo)) > 0) and np.all(F0(np.exp(hi)) < 0), "equilibrium not bracketed"
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    r0 = np.exp(0.5 * (lo + hi)); assert np.all(np.diff(r0) > 0), "equilibrium not ordered"
    return r0

def run(cfg):
    T0 = time.time()
    lam, Nh, Mdot, frac, mode, xk = cfg["lam"], cfg["Nh"], cfg["Mdot_in"], cfg["f"], cfg["mode"], cfg["x_k"]
    tu, t0u = cfg["t_unit_Gyr"], cfg["t0_u"]; Trun = 2.0 / tu
    Rk = lambda tt: xk * ((t0u + tt) / t0u) ** (8 / 9)
    Qc = float(Qlaw(RIN)); dqh = (float(Qlaw(xk)) - Qc) / Nh
    r0 = equilibrium(Qc, dqh, Nh)
    Rinj = 1.25 * xk; Rrem = 1.3 * xk; vinj = cfg["v_inj"]; tau = 2.5 * xk / cfg["v_k"]
    dqs = min(dqh / 2, Mdot * tau / 200) * cfg.get("dqs_fac", 1.0) if Mdot > 0 else 0.0
    r = r0.copy(); v = np.zeros(Nh); dq = np.full(Nh, dqh); held = np.ones(Nh, bool)
    conv = np.zeros(Nh, bool); peri = np.zeros(Nh, bool)
    st = dict(clipsteps=0); led = dict(P_conv=0.0, P_del=0.0, I_T=0.0, KE_lost=0.0, KE_del=0.0, n_conv=0, n_apo=0, n_inj=0, n_rem=0, n_miss=0,
                                       mom_err=0.0, Ejump=0.0, n_refl_h=0, n_peri=0)
    acc_f = 0.0; inj_cum = 0.0
    def inject(tt_since):
        nonlocal r, v, dq, held, conv, peri, acc_f, inj_cum
        n_new = 0
        while Mdot > 0 and Mdot * tt_since - inj_cum >= dqs:
            inj_cum += dqs; acc_f += frac; c = acc_f >= 1 - 1e-12
            if c: acc_f -= 1.0
            r = np.append(r, Rinj); v = np.append(v, -vinj); dq = np.append(dq, dqs); held = np.append(held, False)
            conv = np.append(conv, c); peri = np.append(peri, False); n_new += 1
        return n_new
    def remove(Re):
        nonlocal r, v, dq, held, conv, peri
        kill = (~held) & (v > 0) & (r > max(Rrem, 1.05 * Re))
        if kill.any():
            led["n_rem"] += int(np.sum(kill & ~conv)); led["n_miss"] += int(np.sum(kill & conv))
            keep = ~kill; r, v, dq, held, conv, peri = r[keep], v[keep], dq[keep], held[keep], conv[keep], peri[keep]
            return True
        return False
    def step_dt(a, g, wall):
        h = held; dtc = np.full(r.size, np.inf)
        dtc = np.minimum(dtc, np.sqrt(r / (np.abs(a) + 1e-300)))
        dtc[h] = np.minimum(dtc[h], np.sqrt(r[h] / (g[h] + 1e-12)))
        dtc[h] = np.minimum(dtc[h], (np.abs(v[h]) + 0.1) / (np.abs(a[h]) + 1e-300))
        inw = h & (v < 0)
        if inw.any(): dtc[inw] = np.minimum(dtc[inw], np.maximum(wall[inw], 1e-9) / (-v[inw]))
        s_ = ~h
        if s_.any(): dtc[s_] = np.minimum(dtc[s_], r[s_] / (np.abs(v[s_]) + 1e-12))
        return ETA * float(np.min(dtc))
    # ---- warm-up: held frozen, no conversion
    t = -2 * tau; tw0 = t; step = 0
    if Mdot > 0:
        while t < 0:
            Re = float(np.max(r[held]))
            a, smax, wall, g, FT = forces(r, dq, held, Qc, 0.0, st)
            a[held] = 0.0
            dt = min(step_dt(a, g, wall) if (~held).any() else 0.5, 0.5, -t)
            s_ = ~held
            v[s_] += 0.5 * dt * a[s_]; r[s_] += dt * v[s_]
            low = s_ & (r < RSR)
            if low.any(): r[low] = 2 * RSR - r[low]; v[low] = -v[low]; peri[low] = True
            t += dt
            n_before = r.size
            inject(t - tw0)
            a, smax, wall, g, FT = forces(r, dq, held, Qc, 0.0, st); a[held] = 0.0
            old = np.zeros(r.size, bool); old[:n_before] = s_      # second half kick for shells that existed at the step start
            v[old] += 0.5 * dt * a[old]
            remove(Re); step += 1
    warm_steps = step; step = 0
    for _k in ("n_rem", "n_miss", "n_peri"): led[_k] = 0      # A0: count main-phase events only
    # ---- main phase
    a, smax, wall, g, FT = forces(r, dq, held, Qc, lam, st)
    KE0, PE0, EW0 = energy(r, v, dq, held, Qc, lam); E0 = KE0 + PE0 + EW0
    samples = []; tsamp = [Trun * (j + 1) / NSAMP for j in range(NSAMP)]; js = 0
    t = 0.0; t_se = None; capped = False; drift = 0.0; maxdev = 0.0; inj_t0 = Mdot * (0 - tw0) if Mdot > 0 else 0.0
    def sample():
        nonlocal drift
        KE, PE, EW = energy(r, v, dq, held, Qc, lam); E = KE + PE + EW
        d = abs(E - E0 - led["Ejump"]) / (abs(KE) + abs(PE) + abs(EW)); drift = max(drift, d)
        gg, _, _ = gravity(r, dq, Qc)
        hi = np.nonzero(held)[0]; rh = r[hi]; Re = float(np.max(rh)); oh = np.argsort(rh); cq = np.cumsum(dq[hi][oh])
        R90 = float(rh[oh][min(np.searchsorted(cq, 0.9 * cq[-1]), len(oh) - 1)])
        Rkt = Rk(t); Dk = (Qc + float(np.sum(dq[r < Rkt]))) / float(Qlaw(Rkt))
        Dk_h = (Qc + float(np.sum(dq[held & (r < Rkt)]))) / float(Qlaw(Rkt))
        Dg = float(np.median(np.abs(np.log10(gg[hi]) - np.log10(glaw(rh)))))
        fosc = float(np.sum(dq[hi] * v[hi]**2) / np.sum(dq[hi] * gg[hi] * rh))
        samples.append(dict(t=t, t_Gyr=t * tu, Re=Re, Rk=Rkt, R90=R90, smax=smax, Dk=Dk, Dk_held=Dk_h, Dg=Dg, fosc=fosc, KE=KE, PE=PE, EW=EW,
                            n_held=int(hi.size), n_str=int(r.size - hi.size), P_conv=led["P_conv"], I_T=led["I_T"], KE_lost=led["KE_lost"]))
    while t < Trun:
        if step >= STEPCAP: capped = True; break
        dt = min(step_dt(a, g, wall), 0.5, Trun - t)
        if js < NSAMP: dt = min(dt, max(tsamp[js] - t, 1e-12))
        Re_old = float(np.max(r[held])); r_old = r.copy(); vh_old = v.copy()
        led["I_T"] += FT * dt
        v += 0.5 * dt * a; r += dt * v
        lowh = held & (r < RC)
        if lowh.any(): r[lowh] = 2 * RC - r[lowh]; v[lowh] = -v[lowh]; led["n_refl_h"] += int(lowh.sum())
        lows = (~held) & (r < RSR)
        if lows.any(): r[lows] = 2 * RSR - r[lows]; v[lows] = -v[lows]; peri[lows] = True; led["n_peri"] += int(lows.sum())
        t += dt
        Re_new = float(np.max(r[held]))
        # conversions (decided on the drifted positions)
        if mode == "inflow":
            cand = (~held) & conv & (r_old > Re_old) & (r <= Re_new) & (v < 0)
        else:
            cand = (~held) & conv & peri & (r_old < Re_old) & (r >= Re_new) & (v > 0)
        events = cand.any()
        a_mid = None
        if events:
            Eb = sum(energy(r, v, dq, held, Qc, lam)); Pb = float(np.sum(dq * v)); Pd0 = led["P_del"]; Pabs = float(np.sum(dq * np.abs(v)))
            idx = np.nonzero(cand)[0]
            for i in idx:
                led["n_conv"] += 1
                if mode == "delete":
                    led["P_del"] += dq[i] * v[i]; led["KE_del"] += 0.5 * dq[i] * v[i]**2; v[i] = 0.0; held[i] = True
                elif mode == "merge":
                    hi = np.nonzero(held)[0]; e = hi[np.argmax(r[hi])]
                    p = dq[e] * v[e] + dq[i] * v[i]; m_ = dq[e] + dq[i]; ke0 = 0.5 * (dq[e] * v[e]**2 + dq[i] * v[i]**2)
                    led["P_conv"] += dq[i] * v[i]; v[e] = p / m_; dq[e] = m_; led["KE_lost"] += ke0 - 0.5 * m_ * v[e]**2
                    dq[i] = 0.0
                else:
                    led["P_conv"] += dq[i] * v[i]; held[i] = True
            if mode == "merge":
                keep = dq > 0; r, v, dq, held, conv, peri = r[keep], v[keep], dq[keep], held[keep], conv[keep], peri[keep]
                vh_old = vh_old[keep]
            Pa = float(np.sum(dq * v))
            led["mom_err"] = max(led["mom_err"], abs(Pa + (led["P_del"] - Pd0) - Pb) / (Pabs + 1e-30))
            Ea = sum(energy(r, v, dq, held, Qc, lam)); led["Ejump"] += Ea - Eb
        a, smax, wall, g, FT = forces(r, dq, held, Qc, lam, st)
        v += 0.5 * dt * a
        # apocentre conversion at rest inside the held region (reading O): converter, after pericentre, v turned + -> -
        if mode != "inflow":
            apo = (~held) & conv & peri & (vh_old[:r.size] > 0) & (v <= 0) & (r < float(np.max(r[held])))
            if apo.any():
                Eb = sum(energy(r, v, dq, held, Qc, lam))
                for i in np.nonzero(apo)[0]:
                    led["n_apo"] += 1; led["P_del"] += dq[i] * v[i]; led["KE_del"] += 0.5 * dq[i] * v[i]**2; v[i] = 0.0; held[i] = True
                led["Ejump"] += sum(energy(r, v, dq, held, Qc, lam)) - Eb
                a, smax, wall, g, FT = forces(r, dq, held, Qc, lam, st)
        # injection / removal (energy jumps tallied)
        if Mdot > 0:
            Eb = None
            need_inj = Mdot * (t - tw0) - inj_cum >= dqs
            Re_now = float(np.max(r[held]))
            need_rem = bool(np.any((~held) & (v > 0) & (r > max(Rrem, 1.05 * Re_now))))
            if need_inj or need_rem:
                Eb = sum(energy(r, v, dq, held, Qc, lam))
                n0 = r.size
                if need_inj: led["n_inj"] += inject(t - tw0)
                if need_rem: remove(Re_now)
                led["Ejump"] += sum(energy(r, v, dq, held, Qc, lam)) - Eb
                a, smax, wall, g, FT = forces(r, dq, held, Qc, lam, st)
        if lam == 0.0 and Mdot == 0: maxdev = max(maxdev, float(np.max(np.abs(r[:Nh] / r0 - 1))))
        step += 1
        if smax >= 0.999 and t_se is None:
            t_se = t
            hi = np.nonzero(held)[0]; rh = r[hi]; o_ = np.argsort(rh, kind="stable"); Sa_ = Qc + np.cumsum(dq[hi][o_]); j = int(np.argmax(Sa_ / rh[o_]**2)); ii = hi[o_][j]
            orig = ii < Nh
            ro = np.sort(r[:Nh][held[:Nh]]); 
            led["diag"] = dict(r_se=float(r[ii]), r_se_over_xk=float(r[ii] / xk), dq_se=float(dq[ii]), v_se=float(v[ii]), original=bool(orig),
                               R90_orig_over_xk=float(ro[int(0.9 * len(ro)) - 1] / xk), n_fast_held_inward=int(np.sum(held & (v < -1.0))))
        if js < NSAMP and (t >= tsamp[js] - 1e-12 or t_se is not None):
            sample(); js += 1
        if t_se is not None: break
    # momentum-ledger self-test: conversion keeps Sum dq v exactly (checked on a synthetic event)
    o = dict(cfg); o.update(steps=step, warm_steps=warm_steps, capped=capped, seconds=round(time.time() - T0, 1), dq_h=dqh, dq_s=dqs, tau=tau,
                            t_se=t_se, t_se_Gyr=t_se * tu if t_se is not None else None, t_end=t, t_end_Gyr=t * tu, drift=drift,
                            clip_frac=st["clipsteps"] / max(step, 1), KA_S_maxdev=maxdev if (lam == 0.0 and Mdot == 0) else None,
                            ledger=led, Pi_sup=(led["P_conv"] / led["I_T"]) if led["I_T"] > 0 else None,
                            E0=dict(KE=KE0, PE=PE0, EW=EW0), samples=samples)
    return o

def cells():
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    hre = json.load(open(os.path.join(REPO, "closure_2026_11_22", "HRE1_held_region_edge", "hre1_numbers.json")))["cells"]
    t0s = age(0.0); out = []
    for fo in ("canonical", "alt"):
        for k in (2, 3):
            for lM in ("9.4", "10.45", "11.5"):
                rw = rrg["%s|z0.0|k%d|%s" % (fo, k, lM)]
                hc = [c for c in hre if c["footing"] == fo and c["z"] == 0.0 and c["k"] == k and abs(c["logMb"] - float(lM)) < 1e-9][0]
                a0 = FOOT[fo]; M = 10**float(lM) * MSUN; rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25; tu = rM / vf
                xk = rw["x_k"]; xta = hc["x_ta"]; t0u = t0s / tu
                vk = vfall(xk, xta); vinj = vfall(1.25 * xk, xta)
                h = 1e-5 * xk; Qp = (float(Qlaw(xk + h)) - float(Qlaw(xk - h))) / (2 * h)
                Qdot = Qp * (8 / 9) * xk / t0u
                FT0 = xk**2 * float(w(Qlaw(xk) / xk**2))
                out.append(dict(footing=fo, k=k, logMb=float(lM), x_k=xk, x_ta=xta, t0_u=t0u, t_unit_Gyr=tu / GYR, t0_Gyr=t0s / GYR,
                                r_M_kpc=rM / KPC, v_f_kms=vf / 1e3, v_k=vk, v_inj=vinj, Qp=Qp, Qdot_law=Qdot, F_T0=FT0, N_s_ref=hc["N_s_ref"]))
    return out

# group -> (lam, Nh, flux key, f key, mode, k filter, dqs_fac)
GROUPS = {"M": (1.0, 200, "law", "1/k", "keep", None, 1.0), "T": (1.0, 200, "req", 1.0, "keep", None, 1.0),
          "MI": (1.0, 200, "req", 1.0, "inflow", 2, 1.0), "MD": (1.0, 200, "req", 1.0, "delete", 2, 1.0),
          "MF": (1.0, 200, "req0.1", 1.0, "keep", 2, 1.0), "TG": (1.0, 200, "req", 1.0, "merge", 2, 1.0),
          "TH": (1.0, 200, "req0.5", 1.0, "keep", 2, 1.0), "TR": (1.0, 400, "req", 1.0, "keep", 2, 0.5),
          "KA0": (1.0, 200, "none", 0.0, "keep", None, 1.0), "KAS": (0.0, 200, "none", 0.0, "keep", None, 1.0)}

def main():
    args = sys.argv[1:]; sel = None
    if "--cells" in args: i = args.index("--cells"); sel = args[i + 1].split(","); del args[i:i + 2]
    cfgs = []
    for gname in args:
        lam, Nh, fl, fk, mode, kf, fac = GROUPS[gname]
        for c in cells():
            if kf is not None and c["k"] != kf: continue
            if gname == "TR" and c["logMb"] != 10.45: continue
            if sel and f"{c['footing']}|{c['k']}|{c['logMb']}" not in sel: continue
            c = dict(c)
            if fl == "law": Md = c["k"] * c["Qdot_law"]
            elif fl.startswith("req"): Md = c["F_T0"] / c["v_k"] * (float(fl[3:]) if len(fl) > 3 else 1.0)
            else: Md = 0.0
            f = (1.0 / c["k"]) if fk == "1/k" else float(fk)
            c.update(group=gname, lam=lam, Nh=Nh, Mdot_in=Md, f=f, mode=mode, dqs_fac=fac); cfgs.append(c)
    with Pool(4) as pool:
        rows = pool.map(run, cfgs, chunksize=1)
    sha = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
    for gname in args:
        rs_ = [o for o in rows if o["group"] == gname]; OUT = []
        def P(*x):
            s = " ".join(str(y) for y in x); print(s, flush=True); OUT.append(s)
        P(f"MSE1 group {gname}: lam {GROUPS[gname][0]} N_h {GROUPS[gname][1]} flux {GROUPS[gname][2]} f {GROUPS[gname][3]} mode {GROUPS[gname][4]}; criteria {sha[:12]}. kappa = 1/2 FITTED; not theory closed.")
        for o in rs_:
            L = o["samples"][-1] if o["samples"] else {}
            P(f"  [{o['footing'][:5]}] k{o['k']} {o['logMb']:5.2f} x_k {o['x_k']:6.2f} Mdot_in {o['Mdot_in']:.4f} f {o['f']:.3f} dq_s {o['dq_s']:.4f} | end {o['t_end_Gyr']:.3f} Gyr "
              f"t_se {o['t_se_Gyr'] if o['t_se_Gyr'] is None else round(o['t_se_Gyr'], 3)} | Re/Rk {L.get('Re', float('nan')) / L.get('Rk', float('nan')):.3f} Dk {L.get('Dk', float('nan')):.3f} "
              f"Dg {L.get('Dg', float('nan')):.3f} fosc {L.get('fosc', float('nan')):.3f} | Pi_sup {o['Pi_sup'] if o['Pi_sup'] is None else round(o['Pi_sup'], 4)} "
              f"conv {o['ledger']['n_conv']} apo {o['ledger']['n_apo']} inj {o['ledger']['n_inj']} miss {o['ledger']['n_miss']} | drift {o['drift']:.1e} | KA-S {o['KA_S_maxdev']} | {o['steps']} steps{' CAPPED' if o['capped'] else ''} {o['seconds']} s")
        json.dump(dict(group=gname, criteria_sha256=sha, rows=rs_), open(os.path.join(HERE, f"mse1_diag_{gname}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"mse1_diag_{gname}.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
