#!/usr/bin/env python3
"""HRE2 DIAGNOSTIC copy (AMENDMENTS A2), not graded (AMENDMENTS A1): same physics as hre2_shells.py; options --cap N (step cap), --eta E (step factor), --tag T (output suffix).
HRE2 shell runs (FROZEN_CRITERIA.md sections 2-4, 6; sha256 in FROZEN_SHA256.txt). Copied from STP1's stp1_shells.py /
GLR1's glr1_shells.py (exact discrete push r^2 (w(s_a) - w(s_b))/dq, the derivative of E_W) and modified here: every
shell is held; a fixed central held charge Q_c = Q_law(0.5); Plummer baryons b = 0.3; the held functional is TRUNCATED
at the outermost held shell, E_W(lambda) = interior + (1 - lambda) T(r_n, S_n), so the outermost shell carries the edge
force lambda r_n^2 w(s_X)/dq (= 4 pi R_e^2 W(P_X), HRE1 E1(b) at N = 0). lambda = 1 main, 0 edge off (KA-S), 2 doubled.
Set-up A: law truncated at x_k, isolated, t in [0, t0]. Set-up B: law truncated at x_k (1/2)^(8/9) at t0/2, supply S_law
(held charge injected at rest at R_k(t) = x_k (t/t0)^(8/9) at rate dQ_law(R_k(t))/dt), to t0; B0 = supply off.
Units G = a0 = M_b = 1. Usage: nice -n 19 python3 -I -B hre2_shells.py GROUP [GROUP ...]  (GROUP in A1 A1N400 A0 A2 B1 B1N400 B0)
-> hre2_shells_<GROUP>.out / .json.  Deterministic: step caps and simulated-time caps only.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = 0.3; RIN = 0.5; RC = 0.05; ETA = 0.02; SCLIP = 0.999999; STEPCAP = 4_000_000; NSAMP = 200
G = 6.6743e-11; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
GLX, GLW = np.polynomial.legendre.leggauss(8)
TX, TW = np.polynomial.legendre.leggauss(64); TX = 0.5 * (TX + 1); TW = 0.5 * TW
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + np.sqrt(y * y + 4 * y)) / 2
def glaw(r): return (Mb(r) + Qlaw(r)) / r**2
def phi_w(u):
    u = np.asarray(u, float); out = np.where(u < 1e-4, 0.5 + u / 3 + u * u / 4, w(np.minimum(u, SCLIP)) / np.maximum(u, 1e-300)**2)
    return out
def tail(R, S):
    """T(R, S) = Int_R^oo r^2 w(S/r^2) dr = S^(3/2) s^(1/2) Int_0^1 phi(s t^2) dt, s = S/R^2, phi = w/u^2."""
    sX = min(S / R**2, SCLIP); return float(S**1.5 * math.sqrt(sX) * np.sum(TW * phi_w(sX * TX**2)))
def age(z): return quad(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1 / (1 + z), limit=500, epsabs=1e-13, epsrel=1e-11)[0]

def forces(r, dq, Qc, lam, st):
    o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]
    Sb = Qc + np.cumsum(dqs) - dqs; Sa = Sb + dqs
    sau = Sa / rs**2; smax = float(np.max(sau))
    if smax > SCLIP: st["clipsteps"] += 1
    sb = np.minimum(Sb / rs**2, SCLIP); sa = np.minimum(sau, SCLIP)
    acc = rs**2 * (w(sa) - w(sb)) / dqs - (Mb(rs) + Sb + dqs / 2) / rs**2
    acc[-1] -= lam * rs[-1]**2 * w(sa[-1]) / dqs[-1]
    a = np.empty_like(r); a[o] = acc
    wall = np.empty_like(r); wall[o] = rs - np.sqrt(np.minimum(Sa, rs**2 * 4))   # distance to s_a = 1 at fixed S_a
    return a, smax, wall

def energy(r, v, dq, Qc, lam):
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; Sb = Qc + np.cumsum(dqs) - dqs; Sa = Sb + dqs
    KE = 0.5 * float(np.sum(dq * v * v))
    PE = float(np.sum(dqs * Phib(rs))) - float(np.sum(dqs * (Sb + dqs / 2) / rs))
    edges = np.concatenate([[RIN], rs]); Sint = np.concatenate([[Qc], Sa[:-1]])     # interval k: (edges[k], edges[k+1]) holds S = Sint[k]
    a_, b_ = edges[:-1], edges[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
    rr = mid[:, None] + half[:, None] * GLX[None, :]
    EW = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * w(np.minimum(Sint[:, None] / rr**2, SCLIP)), axis=1)))
    if lam != 1.0: EW += (1.0 - lam) * tail(rs[-1], Sa[-1])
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

def radii(r, dq):
    o = np.argsort(r); rs = r[o]; c = np.cumsum(dq[o]); tot = c[-1]
    return float(rs[min(np.searchsorted(c, 0.5 * tot), len(rs) - 1)]), float(rs[min(np.searchsorted(c, 0.9 * tot), len(rs) - 1)]), float(rs[-1])

def layout(r, dq, Qc):
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; Sb = Qc + np.cumsum(dqs) - dqs
    g = (Mb(rs) + Sb + dqs / 2) / rs**2
    return float(np.median(np.abs(np.log10(g) - np.log10(glaw(rs)))))

def run(cfg):
    global STEPCAP, ETA
    STEPCAP = cfg['stepcap']; ETA = cfg['eta']
    T0 = time.time()
    setup, lam, N, supply = cfg["setup"], cfg["lam"], cfg["N"], cfg["supply"]
    xk, tA = cfg["x_k"], cfg["t0_u"]
    if setup == "A": t, tend, xks = 0.0, tA, xk
    else: t, tend, xks = 0.5 * tA, tA, xk * 0.5 ** (8 / 9)
    Rk = lambda tt: xk if setup == "A" else xk * (tt / tA) ** (8 / 9)
    Qc = float(Qlaw(RIN)); dq0 = (float(Qlaw(xks)) - Qc) / N
    r0 = equilibrium(Qc, dq0, N); r = r0.copy(); v = np.zeros(N); dq = np.full(N, dq0)
    st = dict(clipsteps=0)
    a, smax, wall = forces(r, dq, Qc, lam, st)
    E0 = sum(energy(r, v, dq, Qc, lam)); Einj = 0.0; drift_pre = 0.0; drift_all = 0.0
    R50_0, R90_0, Re_0 = radii(r, dq); Qsup0 = float(Qlaw(xks)); ninj = 0
    samples = []; tsamp = [t + (tend - t) * (j + 1) / NSAMP for j in range(NSAMP)]; js = 0
    t_clip = None; t_se = None; t_cross = None; nrefl = 0; step = 0; capped = False; maxdev = 0.0; tstart = t
    KE0, PE0, EW0 = energy(r, v, dq, Qc, lam)
    while t < tend:
        if step >= STEPCAP: capped = True; break
        gsc = (Mb(r) + Qc) / r**2 + 1e-12
        dtc = np.minimum(np.sqrt(r / (np.abs(a) + 1e-300)), np.sqrt(r / gsc))
        inward = v < 0
        if inward.any(): dtc[inward] = np.minimum(dtc[inward], np.maximum(wall[inward], 1e-9) / (-v[inward]))
        dt = min(ETA * float(np.min(dtc)), 0.5, tend - t)
        if js < NSAMP: dt = min(dt, max(tsamp[js] - t, 1e-12))
        v += 0.5 * dt * a; r += dt * v
        low = r < RC
        if low.any(): r[low] = 2 * RC - r[low]; v[low] = -v[low]; nrefl += int(low.sum())
        t += dt
        a, smax, wall = forces(r, dq, Qc, lam, st)
        v += 0.5 * dt * a; step += 1
        if smax > SCLIP and t_clip is None: t_clip = t
        if smax >= 0.999 and t_se is None:
            t_se = t; oo = np.argsort(r); rs_ = r[oo]; Sa_ = Qc + np.cumsum(dq[oo]); ii = int(np.argmax(Sa_ / rs_**2))
            print('DIAG t_se', cfg['group'], cfg['footing'], cfg['k'], cfg['logMb'], 'rank', ii, 'of', r.size, 'r', round(float(rs_[ii]), 4), 'v', round(float(v[oo][ii]), 3), 'label', int(oo[ii]), 'R_e', round(float(rs_[-1]), 3), 'ninj', ninj, 'v_min', round(float(v.min()), 3), flush=True)
        if t_cross is None and np.any(np.diff(r) < 0): t_cross = t
        if lam == 0.0 and setup == "A": maxdev = max(maxdev, float(np.max(np.abs(r[:N] / r0 - 1))))
        # supply (B): inject held shells of charge dq0 at rest at R_k(t)
        if supply:
            while float(Qlaw(Rk(t))) - Qsup0 >= (ninj + 1) * dq0:
                Eb = sum(energy(r, v, dq, Qc, lam))
                r = np.append(r, Rk(t)); v = np.append(v, 0.0); dq = np.append(dq, dq0); ninj += 1
                Ea = sum(energy(r, v, dq, Qc, lam)); Einj += Ea - Eb
                a, smax, wall = forces(r, dq, Qc, lam, st)
        if js < NSAMP and t >= tsamp[js] - 1e-12:
            KE, PE, EW = energy(r, v, dq, Qc, lam); E = KE + PE + EW
            d = abs(E - E0 - Einj) / (abs(KE) + abs(PE) + abs(EW)); drift_all = max(drift_all, d)
            if t_clip is None: drift_pre = max(drift_pre, d)
            R50, R90, Re = radii(r, dq); Rkt = Rk(t)
            o = np.argsort(r); rs = r[o]; dqs = dq[o]; Sb = Qc + np.cumsum(dqs) - dqs; gs = (Mb(rs) + Sb + dqs / 2) / rs**2
            fosc = float(np.sum(dqs * v[o]**2) / np.sum(dqs * gs * rs))
            samples.append(dict(t=t, R50=R50, R90=R90, Re=Re, Rk=Rkt, smax=smax, Qin=(Qc + float(np.sum(dq[r < Rkt]))) / float(Qlaw(Rkt)),
                                Dg=layout(r, dq, Qc), fosc=fosc, KE=KE, PE=PE, EW=EW, Einj=Einj, n=int(r.size)))
            js += 1
    tu = cfg["t_unit_Gyr"]
    # t_c: first time max s >= 0.999 or R90 < 0.5 R90(0)
    t90 = next((s_["t"] for s_ in samples if s_["R90"] < 0.5 * R90_0), None)
    cands = [x for x in (t_se, t90) if x is not None]; tc = min(cands) if cands else None
    o = dict(cfg); o.update(steps=step, capped=capped, seconds=round(time.time() - T0, 1), r_e0=Re_0, R50_0=R50_0, R90_0=R90_0,
                            t_clip=t_clip, t_se=t_se, t_cross=t_cross, t_c=tc, t_start=tstart, t_end=t,
                            t_c_Gyr=(tc - tstart) * tu if tc is not None else None, t_cross_Myr=(t_cross - tstart) * tu * 1e3 if t_cross else None,
                            clip_frac=st["clipsteps"] / max(step, 1), drift_pre_clip=drift_pre, drift_all=drift_all, n_refl=nrefl,
                            n_inj=ninj, KA_S_maxdev=maxdev if lam == 0.0 and setup == "A" else None,
                            E0=dict(KE=KE0, PE=PE0, EW=EW0), tail0=tail(r0[-1], Qc + N * dq0), samples=samples)
    return o

def cells():
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    t0s = age(0.0); out = []
    for fo in ("canonical", "alt"):
        for k in (2, 3):
            for lM in ("9.4", "10.45", "11.5"):
                rw = rrg["%s|z0.0|k%d|%s" % (fo, k, lM)]
                a0 = FOOT[fo]; M = 10**float(lM) * MSUN; rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25; tu = rM / vf
                out.append(dict(footing=fo, k=k, logMb=float(lM), x_k=rw["x_k"], t0_u=t0s / tu, t_unit_Gyr=tu / GYR, t0_Gyr=t0s / GYR, r_M_kpc=rM / KPC, v_f_kms=vf / 1e3))
    return out
GROUPS = {"A1": ("A", 1.0, 200, False), "A1N400": ("A", 1.0, 400, False), "A0": ("A", 0.0, 200, False), "A2": ("A", 2.0, 200, False),
          "B1": ("B", 1.0, 200, True), "B1N400": ("B", 1.0, 400, True), "B0": ("B", 1.0, 200, False)}

def main():
    global STEPCAP, ETA
    args = sys.argv[1:]; tag = ''
    if '--cap' in args: i = args.index('--cap'); STEPCAP = int(args[i + 1]); del args[i:i + 2]
    if '--eta' in args: i = args.index('--eta'); ETA = float(args[i + 1]); del args[i:i + 2]
    if '--tag' in args: i = args.index('--tag'); tag = args[i + 1]; del args[i:i + 2]
    if '--cells' in args: i = args.index('--cells'); sel = args[i + 1]; del args[i:i + 2]
    else: sel = None
    groups = args; cfgs = []
    for gname in groups:
        su, lam, N, sp_ = GROUPS[gname]
        for c in cells():
            if sel and f"{c['footing']}|{c['k']}|{c['logMb']}" not in sel.split(','): continue
            c = dict(c); c.update(group=gname, setup=su, lam=lam, N=N, supply=sp_, stepcap=STEPCAP, eta=ETA); cfgs.append(c)
    with Pool(4) as pool:
        rows = pool.map(run, cfgs, chunksize=1)
    sha = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
    for gname in groups:
        rs_ = [o for o in rows if o["group"] == gname]; OUT = []
        def P(*x):
            s = " ".join(str(y) for y in x); print(s, flush=True); OUT.append(s)
        P(f"HRE2 group {gname}: setup {rs_[0]['setup']} lambda {rs_[0]['lam']} N {rs_[0]['N']} supply {rs_[0]['supply']}; units G = a0 = M_b = 1; Plummer b {B}; criteria {sha[:12]}. kappa = 1/2 FITTED; not theory closed.")
        for o in rs_:
            last = o["samples"][-1] if o["samples"] else {}
            P(f"  [{o['footing'][:5]}] k{o['k']} {o['logMb']:5.2f} x_k {o['x_k']:6.2f} | R90_0 {o['R90_0']:.2f} -> end R90 {last.get('R90', float('nan')):.2f} Re {last.get('Re', float('nan')):.2f} "
              f"(R_k {last.get('Rk', float('nan')):.2f}) | t_c {o['t_c_Gyr'] if o['t_c_Gyr'] is None else round(o['t_c_Gyr'], 3)} Gyr, t_cross {o['t_cross_Myr'] if o['t_cross_Myr'] is None else round(o['t_cross_Myr'], 1)} Myr, "
              f"s>=0.999 at {o['t_se']} | Dg_end {last.get('Dg', float('nan')):.3f} fosc {last.get('fosc', float('nan')):.3f} | drift pre-clip {o['drift_pre_clip']:.1e} all {o['drift_all']:.1e} clip {o['clip_frac']:.1e} "
              f"| inj {o['n_inj']} refl {o['n_refl']} | KA-S {o['KA_S_maxdev']} | {o['steps']} steps{' CAPPED' if o['capped'] else ''} {o['seconds']} s")
        json.dump(dict(group=gname, criteria_sha256=sha, rows=rs_), open(os.path.join(HERE, f"hre2_shells_{gname}{tag}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"hre2_shells_{gname}{tag}.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
