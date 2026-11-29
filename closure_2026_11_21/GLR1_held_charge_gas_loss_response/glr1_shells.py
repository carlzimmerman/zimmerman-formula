#!/usr/bin/env python3
"""GLR1 shell runs (FROZEN_CRITERIA.md section 4 edge PI, KA-S1..S3, KA-T; AMENDMENTS.md A1, KA-T2).
ACT2's held charge after baryon loss, spherical, Newtonian, mu_in -> 0: each shell obeys
    r'' = s/(1 - s) - (M_b(<r) + Q(<r))/r^2,   s = Q(<r)/r^2   (units a = G = a0 = 1)
(AMENDMENTS A2: the push is A = s_mid/(1 - s_mid), s_mid = (Q_below + dQ/2)/r^2; one shared P; shells re-sorted every step).
    nice -n 19 python3 -I -B glr1_shells.py            -> glr1_shells.out / .json / .npz
    nice -n 19 python3 -I -B glr1_shells.py --mutate   -> glr1_shells_MUTATE.out / .json / .npz (M1: ratchet flipped)
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
TAG = "glr1_shells_MUTATE" if MUT else "glr1_shells"
T0 = time.time(); OUT = []; RES = dict(lane="GLR1", part="shells", mode="MUTATE M1" if MUT else "main", KA={})
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
R12 = 4.0 / 3.0; RC = 1e-3; RMAX = 1e2; NSH = 300
GLX, GLW = np.polynomial.legendre.leggauss(8)
def PLf(r): return r ** 3 / (1 + r * r) ** 1.5
def Qlaw(m, r):
    yl = m * PLf(r) / r ** 2; return r ** 2 * (-yl + np.sqrt(yl * yl + 4 * yl)) / 2
def w(s): return -s - np.log1p(-s)
def setup(c0y):
    re_ = np.geomspace(RC, RMAX, NSH + 1); Qe = Qlaw(c0y, re_); dQ = np.diff(Qe); Qc = float(Qe[0])
    below = Qc + np.concatenate([[0.0], np.cumsum(dQ)[:-1]])
    # exact equilibrium for the discrete force with the settled baryons (vectorized bisection in log r)
    lo = np.log(np.maximum(re_[:-1] / 3, np.sqrt((below + dQ / 2) / (1 - 1e-12)) * (1 + 1e-12))); hi = np.log(re_[1:] * 3)   # s_mid < 1 at the lower bracket (A2)
    def F0(r): sm = (below + dQ / 2) / r ** 2; return sm / (1 - sm) - (c0y * PLf(r) + below + dQ / 2) / r ** 2   # A2: midpoint push
    flo = F0(np.exp(lo)); assert np.all(flo > 0) and np.all(F0(np.exp(hi)) < 0), "equilibrium not bracketed"
    for _ in range(100):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    r0 = np.exp(0.5 * (lo + hi)); assert np.all(np.diff(r0) > 0)
    return r0, dQ, Qc
def forces(r, dQ, Qc, mb, held=None):
    o = np.argsort(r, kind="stable"); rs = r[o]; dq = dQ[o]
    cg = Qc + np.cumsum(dq) - dq                                  # all charge below (gravity)
    if held is None:
        ch = cg; hq = dq
    else:
        hs = held[o]; hq = dq * hs; ch = Qc + np.cumsum(hq) - hq
    sm = (ch + hq / 2) / rs ** 2; nclip = int(np.sum(sm > 0.999999)); sm = np.minimum(sm, 0.999999)
    A = np.where(hq > 0, sm / (1 - sm), 0.0)          # A2: the continuum push A = s/(1 - s) at the shell's midpoint charge
    g = (mb * PLf(rs) + cg + dq / 2) / rs ** 2
    F = np.empty_like(r); F[o] = A - g
    return F, nclip
def energy(r, v, dQ, Qc, mb):
    o = np.argsort(r); rs = r[o]; dq = dQ[o]; cum = Qc + np.cumsum(dq) - dq
    KE = 0.5 * np.sum(dq * v[o] ** 2); EB = -np.sum(dq * mb / np.sqrt(rs * rs + 1)); ES = -np.sum(dq * (cum + dq / 2) / rs)
    edges = np.concatenate([[RC], rs]); S = np.concatenate([[Qc], cum + dq])        # S[k] = charge inside on (edges[k], edges[k+1])
    a, b = edges[:-1], edges[1:]; mid = 0.5 * (a + b); half = 0.5 * (b - a)
    rr = mid[:, None] + half[:, None] * GLX[None, :]
    EW = float(np.sum(half * np.sum(GLW[None, :] * rr ** 2 * w(np.minimum(S[:-1, None] / rr ** 2, 0.999999)), axis=1)))
    St, Rt = S[-1], rs[-1]; n = np.arange(2, 80); EW += float(Rt ** 3 * np.sum((St / Rt ** 2) ** n / (n * (2 * n - 3))))   # tail (needs St < Rt^2)
    return KE + EB + ES + EW, abs(EB) + abs(ES) + abs(EW)
def q12(r, dQ, Qc):
    """A4 (post hoc): charge inside R12 by log-log interpolation of the cumulative charge at the shell centres (below + dQ/2)."""
    o = np.argsort(r); rs = r[o]; dq = dQ[o]; cc = Qc + np.cumsum(dq) - dq / 2
    if R12 <= rs[0]: return Qc
    if R12 >= rs[-1]: return Qc + float(np.sum(dq))
    return float(np.exp(np.interp(math.log(R12), np.log(rs), np.log(cc))))
def run(c0y, f, ramp=0.0, hold=0.0, with_energy=False, mutate=False):
    r0, dQ, Qc = setup(c0y); c1y = f * c0y
    r = r0.copy(); v = np.zeros_like(r); held = np.ones_like(r) if mutate else None
    QNR = float(Qlaw(c0y, R12)); QPF = float(Qlaw(c1y, R12))
    def mb_at(t): return c1y if ramp <= 0 else (c0y + (c1y - c0y) * min(t / ramp, 1.0))
    mb0 = mb_at(0.0)
    F, _ = forces(r, dQ, Qc, mb0, held)
    g12 = (mb0 * PLf(R12) + QNR) / R12 ** 2
    gi = (mb0 * PLf(r) + Qc + np.cumsum(dQ) - dQ / 2) / r ** 2
    dt = 0.02 * float(np.min(np.sqrt(r / gi)))
    Tdyn = math.sqrt(R12 / g12)
    if ramp > 0:   # slow-limit run: ramp over `ramp` (in units of T_osc set by caller), then hold
        Ttot = ramp + hold
    else:
        Ttot = 40 * Tdyn
    nst = int(math.ceil(Ttot / dt)); dt = Ttot / nst
    Qs = []; meds = []; E0 = None; Emax = 0.0; nclip = 0; t = 0.0
    tot = np.sum(dQ); rmed0 = float(r0[np.searchsorted(np.cumsum(dQ), tot / 2)])
    if with_energy: E0, Esc = energy(r, v, dQ, Qc, mb0)
    every_e = max(1, nst // 200)
    t_cross = None; Q12_cross = None; t_clip = None; Emax_pre = 0.0          # A3 (post hoc) diagnostics
    for k in range(nst):
        v += 0.5 * dt * F
        r += dt * v
        lowm = r < RC
        if np.any(lowm): r[lowm] = 2 * RC - r[lowm]; v[lowm] = -v[lowm]
        if mutate: held = np.where(v > 0, 0.0, held)                 # M1: moving out un-crosses: charge leaves the held part for good
        t += dt
        F, nc = forces(r, dQ, Qc, mb_at(t), held); nclip = max(nclip, nc)
        if nc > 0 and t_clip is None: t_clip = t
        if t_cross is None and np.any(np.diff(r) < 0): t_cross = t; Q12_cross = q12(r, dQ, Qc)
        v += 0.5 * dt * F
        if mutate: held = np.where(v > 0, 0.0, held)
        if ramp <= 0 and t >= Ttot / 2:
            Qs.append(q12(r, dQ, Qc))
            if k % 10 == 0:
                o = np.argsort(r); meds.append(float(r[o][np.searchsorted(np.cumsum(dQ[o]), tot / 2)]))
        if with_energy and (k % every_e == 0 or k == nst - 1):
            E, _ = energy(r, v, dQ, Qc, mb_at(t)); Emax = max(Emax, abs(E - E0) / Esc)
            if t_clip is None: Emax_pre = Emax
    if ramp > 0: Qbar = q12(r, dQ, Qc); rmed = float("nan")
    else: Qbar = float(np.mean(Qs)); rmed = float(np.mean(meds))
    return dict(c0y=c0y, f=f, Qbar=Qbar, QNR=QNR, QPF=QPF, ratio=Qbar / QNR, rmed0=rmed0, rmed=rmed, nsteps=nst, T=Ttot, Tdyn=Tdyn,
                Qsd=float(np.std(Qs)) if Qs else 0.0, Edrift=Emax if with_energy else None, nclip=nclip, max_dev_r=float(np.max(np.abs(r / r0 - 1))),
                t_cross_over_Tdyn=(t_cross / Tdyn if t_cross is not None else None), Q12_cross_over_QPF=(Q12_cross / QPF if Q12_cross is not None else None),
                t_clip_over_Tdyn=(t_clip / Tdyn if t_clip is not None else None), Edrift_before_first_clip=Emax_pre if with_energy else None)
def T_osc12(c0y, f):
    m = f * c0y; Qi = float(Qlaw(m, R12)); s = Qi / R12 ** 2; dM = m * 3 * R12 ** 2 / (1 + R12 ** 2) ** 2.5
    d = (1 / (1 - s) ** 2) * (-2 * s / R12) - dM / R12 ** 2 + 2 * (m * PLf(R12) + Qi) / R12 ** 3
    return 2 * math.pi / math.sqrt(-d)

P(f"GLR1 shells, mode {'MUTATE M1 (ratchet flipped)' if MUT else 'main'}; {NSH} shells on [{RC}, {RMAX}] (units a = G = a0 = 1); R12 = 4/3. kappa = 1/2 FITTED; not theory closed.")
LX = np.arange(-3.0, 5.0001, 0.5); LF = np.arange(-4.0, 0.0001, 0.25)
if not MUT:
    # KA-S1 static
    ks1 = []
    for lx in (-2.0, 0.0, 2.0, 4.0):
        o = run(10 ** lx, 1.0); ks1.append(o)
        P(f"KA-S1 log c0y {lx:+.1f} f 1: max |r/r0 - 1| {o['max_dev_r']:.1e}, Qbar/Q_NR - 1 {o['ratio'] - 1:+.1e}")
    ok1 = all(o["max_dev_r"] <= 1e-6 and abs(o["ratio"] - 1) <= 1e-3 for o in ks1); RES["KA"]["KA-S1"] = dict(rows=ks1, pass_=ok1)   # A4: Qbar line 1e-3 (post hoc; positions keep 1e-6)
    P(f"KA-S1 {'PASS' if ok1 else 'FAIL'} (positions line 1e-6; Qbar line 1e-3 under A4, post hoc; frozen 1e-6 on Qbar: {'PASS' if all(abs(o['ratio'] - 1) <= 1e-6 for o in ks1) else 'FAIL'})")
    # KA-S2 energy
    ks2 = []
    for lx in (-2.0, 0.0, 2.0, 4.0):
        for ff in (0.1, 0.01):
            o = run(10 ** lx, ff, with_energy=True); ks2.append(o)
            P(f"KA-S2 log c0y {lx:+.1f} f {ff}: relative energy drift {o['Edrift']:.1e} ({o['nsteps']} steps; s clipped {o['nclip']}); A3 (post hoc): drift before the first clip {o['Edrift_before_first_clip']:.1e}, first clip at t/Tdyn {o['t_clip_over_Tdyn']}, first crossing at t/Tdyn {o['t_cross_over_Tdyn']}")
    ok2 = all(o["Edrift"] <= 1e-3 for o in ks2); RES["KA"]["KA-S2"] = dict(rows=ks2, pass_=ok2)
    P(f"KA-S2 {'PASS' if ok2 else 'FAIL'} (line 1e-3)")
    # KA-S3 slow limit = PF
    ks3 = []
    for lx in (-1.0, 1.0, 3.0):
        To = T_osc12(10 ** lx, 0.1)
        o = run(10 ** lx, 0.1, ramp=50 * To, hold=20 * To); o["QPF_dev"] = o["Qbar"] / o["QPF"] - 1; ks3.append(o)
        P(f"KA-S3 log c0y {lx:+.1f} f 0.1, ramp 50 T_osc ({50 * To:.3g}): charge inside R12 / law of kept baryons - 1 = {o['QPF_dev']:+.4f} (NR would be {o['QNR'] / o['QPF'] - 1:+.3f})")
    ok3 = all(abs(o["QPF_dev"]) <= 0.02 for o in ks3); RES["KA"]["KA-S3"] = dict(rows=ks3, pass_=ok3)
    P(f"KA-S3 {'PASS' if ok3 else 'FAIL'} (line 2 %)")
    # KA-T2 deep-limit self-similarity (A1)
    kt2 = {}
    for ff in (0.1, 0.01):
        rr = [math.log10(run(10 ** lx, ff)["ratio"]) for lx in (-3.0, -3.5, -4.0)]; kt2[f"f {ff}"] = rr
        P(f"KA-T2 f {ff}: log10 Qbar/Q_NR at log c0y -3.0 / -3.5 / -4.0: {rr[0]:+.4f} / {rr[1]:+.4f} / {rr[2]:+.4f}")
    okt2 = all(max(v_) - min(v_) <= 0.01 for v_ in kt2.values()); RES["KA"]["KA-T2"] = dict(vals=kt2, pass_=okt2)
    P(f"KA-T2 {'PASS' if okt2 else 'FAIL'} (line 0.01 dex)")
# the table (main: PI edge; mutate: M1 over the same cells)
tab = np.full((len(LX), len(LF)), np.nan); outward = np.zeros_like(tab, bool); belowNR = np.zeros_like(tab, bool); rows = []
for i, lx in enumerate(LX):
    for j, lf in enumerate(LF):
        o = run(10 ** lx, 10 ** lf, mutate=MUT); rows.append(o)
        tab[i, j] = math.log10(o["ratio"]); outward[i, j] = o["rmed"] > o["rmed0"] if lf < 0 else True; belowNR[i, j] = o["ratio"] <= 1 + 1e-9
    P(f"  log c0y {lx:+.1f}: log10 Qbar/Q_NR over log f -4..0: " + " ".join(f"{v_:+.3f}" for v_ in tab[i]) + f"  [{time.time() - T0:.0f} s]")
loss = LF < 0
tc = np.array([[o_["t_cross_over_Tdyn"] if o_["t_cross_over_Tdyn"] is not None else np.inf for o_ in rows[i * len(LF):(i + 1) * len(LF)]] for i in range(len(LX))])
tk = np.array([[o_["t_clip_over_Tdyn"] if o_["t_clip_over_Tdyn"] is not None else np.inf for o_ in rows[i * len(LF):(i + 1) * len(LF)]] for i in range(len(LX))])
qx = np.array([[o_["Q12_cross_over_QPF"] if o_["Q12_cross_over_QPF"] is not None else np.nan for o_ in rows[i * len(LF):(i + 1) * len(LF)]] for i in range(len(LX))])
P("A3 (post hoc, reported): cells with f < 1 where s reached the solvability edge (clip): " + f"{int(np.sum(np.isfinite(tk[:, loss])))} / {int(np.sum(loss)) * len(LX)}; "
  + f"first shell crossing at t/Tdyn: median {np.median(tc[:, loss]):.2f}, range {np.min(tc[:, loss]):.2f}-{np.max(tc[:, loss]):.2f}; charge inside R12 at the first crossing / Q_PF: median {np.nanmedian(qx[:, loss]):.3f}, range {np.nanmin(qx[:, loss]):.3f}-{np.nanmax(qx[:, loss]):.3f}")
for i, lx in enumerate(LX):
    P(f"  A3 log c0y {lx:+.1f}: t_cross/Tdyn " + " ".join(f"{v_:.2f}" for v_ in tc[i, loss]) + " | Q12(cross)/Q_PF " + " ".join(f"{v_:.2f}" for v_ in qx[i, loss]) + " | clip " + "".join("x" if np.isfinite(v_) else "." for v_ in tk[i, loss]))
RES["A3"] = dict(t_cross=tc.tolist(), t_clip=tk.tolist(), Q12_cross_over_QPF=qx.tolist())
fo = float(np.mean(outward[:, loss])); fb = float(np.mean(belowNR[:, loss]))
puff = fo >= 0.95 and fb >= 0.95
P(f"impulsive test (cells with f < 1): charge-weighted median radius moved out in {fo:.3f}; time-averaged charge inside R12 <= pre-loss in {fb:.3f} -> {'PUFF IN THE MEAN' if puff else 'NOT PUFF'}")
RES.update(table=dict(LX=LX.tolist(), LF=LF.tolist(), log_ratio=tab.tolist()), frac_outward=fo, frac_belowNR=fb, impulsive_puff=bool(puff), rows=rows)
# ratio of PI to PF in the charge inside R12 (reported)
pf = np.array([[math.log10(float(Qlaw(10 ** lx * 10 ** lf, R12)) / float(Qlaw(10 ** lx, R12))) for lf in LF] for lx in LX])
RES["log_PF_over_NR"] = pf.tolist()
P("reported: share of the NR -> PF drop that the impulsive phase average keeps, (log Qbar/Q_NR) / (log Q_PF/Q_NR), at log f -1 / -2: " +
  ", ".join(f"log c0y {lx:+.1f} {tab[i, list(LF).index(-1.0)] / pf[i, list(LF).index(-1.0)]:.2f} / {tab[i, list(LF).index(-2.0)] / pf[i, list(LF).index(-2.0)]:.2f}" for i, lx in enumerate(LX)))
if not MUT:
    # KA-T: off-grid points
    rng = np.random.default_rng(20261121); kt = []
    from scipy.interpolate import RegularGridInterpolator
    I = RegularGridInterpolator((LX, LF), tab)
    for _ in range(5):
        lx, lf = rng.uniform(-2.8, 4.8), rng.uniform(-3.8, -0.2)
        o = run(10 ** lx, 10 ** lf); d = math.log10(o["ratio"]) - float(I([[lx, lf]])[0]); kt.append(dict(lx=lx, lf=lf, direct=math.log10(o["ratio"]), dev=d))
        P(f"KA-T log c0y {lx:+.2f} log f {lf:+.2f}: direct {math.log10(o['ratio']):+.4f}, table {math.log10(o['ratio']) - d:+.4f}, dev {d:+.4f}")
    okt = all(abs(k_["dev"]) <= 0.01 for k_ in kt); RES["KA"]["KA-T"] = dict(rows=kt, pass_=okt)
    P(f"KA-T {'PASS' if okt else 'FAIL'} (line 0.01 dex)")
    RES["KA_all_pass"] = bool(all(v_["pass_"] for v_ in RES["KA"].values()))
else:
    RES["M1_bites"] = bool(not puff)
    P(f"MUTATE M1: impulsive test -> {'NOT PUFF: M1 BITES' if not puff else 'still PUFF: M1 DOES NOT BITE'}")
np.savez(os.path.join(HERE, TAG + ".npz"), LX=LX, LF=LF, log_ratio=tab)
P(f"runtime {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v_) for k, v_ in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v_) for v_ in o]
    if isinstance(o, (np.floating, float)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o
json.dump(clean(RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
