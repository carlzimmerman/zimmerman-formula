#!/usr/bin/env python3
"""GCR1 known answers KA1-KA5 (FROZEN_CRITERIA section 4). KA6 and KA7 are read from the graded runs (gcr1_grade.py).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 gcr1_ka.py  -> gcr1_ka.out / gcr1_ka.json
"""
import json
import math
import time

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

import gcr1_lib as L

T0 = time.time()
log = L.Log(L.HERE / 'gcr1_ka.out')
log(f'GCR1 known answers. {L.NOTE}')
res = {'note': L.NOTE}

# ---------------- KA5: health code (CP02 examples), gate code vs sympy, Yukawa fold integral, c_pol
Cc, q, eps = 1e6, 1.000001, 1e-6
Sv = math.exp(-1.0)
Spv, Sppv = -3 * Sv, 3 * Sv
ok5 = True
for gam, ref in [(1e-8, dict(D=1.09363832333e-6, A=-596965.019395, n=1.73576073168, w2=-2.90764228269e-6)),
                 (1e-5, dict(D=-8.89636167667e-6, A=899590.858323, n=1.73577072168, w2=1.92951129463e-6))]:
    D = Cc * eps ** 2 * Sppv - gam
    cc = 1 + gam * 1.0 + Cc * (q ** 2 - 1) * Spv
    A = q ** 2 * 2 * Cc * Sv - cc ** 2 / D
    n = q * 2 * Cc * eps * Sv + 1.0 * (1 + gam - Cc * eps ** 2 * Spv)
    w2 = n / A
    rel = max(abs(D / ref['D'] - 1), abs(A / ref['A'] - 1), abs(n / ref['n'] - 1), abs(w2 / ref['w2'] - 1))
    R = 2 * Cc * eps
    good, _, _ = L.healthy(np.array([math.log(R)]), np.array([1.0]), eps, 0.5 * math.log(4 * Cc * gam), gam, 'F3')
    sign_ok = bool(good[0] == (w2 > 0))
    ok = rel <= 1e-4 and sign_ok
    ok5 &= ok
    log(f'KA5 CP02 example gamma {gam:g}: max rel {rel:.1e}; copied test healthy = {bool(good[0])} (omega^2 > 0: {w2 > 0}): '
        f'{"PASS" if ok else "FAIL"}')
uu = sp.symbols('u', positive=True)
Sx = sp.exp(-uu ** 3)
chk = []
for vv in (0.05, 0.7, 1.3, 3.0):
    S0, lS, lSp, lSpp, sgn = L.gate('F3C', np.array([vv]))
    e0 = float(Sx.subs(uu, vv))
    e1 = float(-sp.diff(Sx, uu).subs(uu, vv))
    e2 = float(sp.diff(Sx, uu, 2).subs(uu, vv))
    chk.append(max(abs(S0[0] / e0 - 1), abs(math.exp(lSp[0]) / e1 - 1), abs(sgn[0] * math.exp(lSpp[0]) / e2 - 1)))
gok = max(chk) < 1e-10
ok5 &= gok
log(f'KA5 gate code vs sympy: max rel {max(chk):.1e}: {"PASS" if gok else "FAIL"}')
# Yukawa fold integral with mu = 1: (1/2) Int_0^inf e^{-s} s^{-1/2} ds = sqrt(pi)/2 (substitute s = t^2)
yv = quad(lambda t_: math.exp(-t_ * t_), 0, np.inf)[0]          # = (1/2) Int e^{-s} s^{-1/2} ds
yrel = abs(yv / L.YUK - 1)
yok = yrel < 1e-3
ok5 &= yok
log(f'KA5 Yukawa fold integral: numeric {yv:.8f} vs sqrt(pi)/2 {L.YUK:.8f} (rel {yrel:.1e}): {"PASS" if yok else "FAIL"}')


def w_of(x):
    """(1/2) Int_0^inf e^{-|x - s|} s^{-1/2} ds (mu = 1), s = t^2."""
    f_ = lambda t_: math.exp(-abs(x - t_ * t_))
    if x > 0:
        xs = math.sqrt(x)
        return quad(f_, 0, xs, limit=200)[0] + quad(f_, xs, np.inf, limit=200)[0]
    return quad(f_, 0, np.inf, limit=200)[0]


x0 = brentq(lambda x: x ** -0.5 - w_of(x), 1e-3, 10.0)
cpol = quad(lambda x: x ** -0.5 - w_of(x), 0, x0, limit=200)[0]
log(f'KA5 (derived constant) fold-layer positive polarization: Pi > 0 for d < {x0:.4f}/mu; c_pol = {cpol:.5f} '
    f'(polarization charge per area = c_pol C mu^-1/2)')
res['KA5'] = dict(ok=bool(ok5), yukawa=yv, c_pol=cpol, x0=x0)

# ---------------- KA1: K1-M1 set-up (gate off is this lane's dynamics), Q_ta / M_b
ka1 = {}
ref1 = {'canonical': 1.7271427293112989, 'alt': 1.7273376760311274}
for f in ('canonical', 'alt'):
    cos = L.Cosmo(f, source='KD1')
    Mb = 1e11
    o = L.collapse(cos, Mb, 10.0, f_th=None, Xmin=180.0, Xmax=8000.0, seed='ramp_lin', ramp_gyr=1.0, mode='self',
                   diag=False, log=log)
    q_ = o['Q_ta_over_Mb']
    rel = abs(q_ / ref1[f] - 1)
    ka1[f] = dict(Q_ta=q_, ref=ref1[f], rel=rel, ok=bool(rel <= 0.01), steps=o['steps'], wall_s=o['wall_s'])
    log(f'KA1 {f}: K1-M1 set-up Q_ta/M_b = {q_:.4f} vs {ref1[f]:.4f} (rel {rel:.1e}, line 1e-2): '
        f'{"PASS" if ka1[f]["ok"] else "FAIL"} ({o["steps"]} steps, {o["wall_s"]:.1f} s)')
res['KA1'] = ka1

# ---------------- KA3: COL1's fold time in COL1's set-up
ka3 = {}
for lM, ref in ((10.45, 0.0824), (10.7, 0.0712)):
    cos = L.Cosmo('canonical', source='KD1', Or_override=0.0)
    o = L.collapse(cos, 10 ** lM, 10.0, f_th=None, N=400, Xmin=0.5, Xmax=400.0, seed='ramp_smooth', ramp_gyr=1.0,
                   mode='test', diag=False, stop_first_cross=True, dt_max_myr=0.01, log=log)
    tc = o['first_cross']['t_since_start_gyr'] if o['first_cross'] else float('nan')
    rel = abs(tc / ref - 1)
    ka3[f'{lM}'] = dict(t_first_cross=tc, ref=ref, rel=rel, ok=bool(rel <= 5e-3))
    log(f'KA3 log M_b {lM}: first shell crossing {tc:.5f} Gyr after start vs COL1 {ref} (rel {rel:.1e}, line 5e-3): '
        f'{"PASS" if ka3[f"{lM}"]["ok"] else "FAIL"}')
res['KA3'] = ka3

# ---------------- KA4: M_b = 0 keeps the Hubble flow (self-gravity on). AMENDMENT A1 (b): graded at eps = eps_s = 0.01 kpc
cos = L.Cosmo('canonical')
o = L.collapse(cos, 0.0, 30.0, f_th=None, Xmin=200.0, Xmax=8000.0, mode='self', diag=False, eps=0.01, log=log)
o1 = L.collapse(cos, 0.0, 30.0, f_th=None, Xmin=200.0, Xmax=8000.0, mode='self', diag=False, eps=1.0, log=log)
res['KA4'] = dict(dev=o['hubble_dev_max'], ok=bool(o['hubble_dev_max'] <= 3e-3), steps=o['steps'],
                  reported_eps1_dev_all=o1['hubble_dev_max'], reported_eps1_dev_X_ge_1Mpc=o1['hubble_dev_max_X_ge_1Mpc'])
log(f'KA4 M_b = 0 (eps = eps_s = 0.01 kpc, A1 b): max |r/(a X) - 1| = {o["hubble_dev_max"]:.2e} (line 3e-3): '
    f'{"PASS" if res["KA4"]["ok"] else "FAIL"}; reported at eps 1 kpc: all shells {o1["hubble_dev_max"]:.2e}, '
    f'shells with X >= 1 Mpc {o1["hubble_dev_max_X_ge_1Mpc"]:.2e}')

# ---------------- KA2: EdS secondary infall onto a point seed (law off, gate off)
cos = L.Cosmo(eds=True)
Mb = 1e11
o = L.collapse(cos, Mb, 99.0, f_th=None, eps=5.0, Xmin=120.0, Xmax=8000.0, mode='self', diag=False, log=log,
               profile_a=(0.5,))
rta = o['r_ta_now']
rg = np.array(o['profile_r'])
Mt = np.array(o['profile_Mtot'])
Mta = np.interp(rta, rg, Mt)
mean_over = Mta / (4 * math.pi / 3 * rta ** 3) / cos.rho_m0
Mc = np.array(o['profile_Mcold'])
rmid = np.sqrt(rg[1:] * rg[:-1])
nn = np.diff(Mc) / (4 * math.pi / 3 * (rg[1:] ** 3 - rg[:-1] ** 3))
sel = (rmid >= 0.05 * rta) & (rmid <= 0.3 * rta) & (nn > 0)
slope = float(np.polyfit(np.log(rmid[sel]), np.log(nn[sel]), 1)[0])
ok2 = abs(mean_over / (3 * math.pi / 4) ** 2 - 1) <= 0.03 and abs(slope + 2.25) <= 0.15
# reported (A1 d, post hoc): self-similarity between a = 0.5 and a = 1; r_ta proportional to a^(4/3)
p5 = o['profiles_at_a']['0.5']
lam = np.geomspace(0.03, 0.9, 25)


def scaled_rho(rr, MM, rta_, rhom):
    rr = np.asarray(rr); MM = np.asarray(MM)
    lr = lam * rta_
    dl = 0.08
    lo, hi = lr * math.exp(-dl), lr * math.exp(dl)
    Mlo, Mhi = np.interp(lo, rr, MM), np.interp(hi, rr, MM)
    return (Mhi - Mlo) / (4 * math.pi / 3 * (hi ** 3 - lo ** 3)) / rhom


s1 = scaled_rho(o['profile_r'], o['profile_Mcold'], rta, cos.rho_m0)
s05 = scaled_rho(p5['r'], p5['Mcold'], p5['r_ta_now'], p5['rho_m'])
ss_dev = float(np.max(np.abs(np.log10(s1 / s05))))
ss_med = float(np.median(np.abs(np.log10(s1 / s05))))
rta_ratio = rta / p5['r_ta_now']
s_in = (rmid >= 0.01 * rta) & (rmid <= 0.1 * rta) & (nn > 0)
slope_in = float(np.polyfit(np.log(rmid[s_in]), np.log(nn[s_in]), 1)[0])
res['KA2'] = dict(r_ta=rta, mean_over_rho=mean_over, target=(3 * math.pi / 4) ** 2, slope=slope, n_bins=int(sel.sum()),
                  ok=bool(ok2), ok_mean_part=bool(abs(mean_over / (3 * math.pi / 4) ** 2 - 1) <= 0.03),
                  ok_slope_part=bool(abs(slope + 2.25) <= 0.15), steps=o['steps'], wall_s=o['wall_s'],
                  reported_A1d=dict(selfsim_max_abs_dlog10=ss_dev, selfsim_median_abs_dlog10=ss_med,
                                    r_ta_ratio_a1_over_a05=rta_ratio, expected=2 ** (4 / 3), slope_0p01_0p1=slope_in),
                  ejected_turned=o['ejected_turned_n'])
log(f'KA2 EdS point seed: r_ta {rta:.0f} kpc; mean density inside r_ta / mean = {mean_over:.3f} vs 5.552 (line 3 %): '
    f'{"PASS" if res["KA2"]["ok_mean_part"] else "FAIL"}; log slope on [0.05, 0.3] r_ta = {slope:.3f} vs -2.25 +- 0.15 '
    f'({int(sel.sum())} bins): {"PASS" if res["KA2"]["ok_slope_part"] else "FAIL"} -> KA2 {"PASS" if ok2 else "FAIL"} '
    f'({o["steps"]} steps, {o["wall_s"]:.1f} s; ejected turned shells {o["ejected_turned_n"]})')
log(f'   reported (A1 d, post hoc): self-similar profile a 0.5 vs 1 on [0.03, 0.9] r_ta: median |dlog10 rho| {ss_med:.3f}, '
    f'max {ss_dev:.3f}; r_ta(1)/r_ta(0.5) = {rta_ratio:.3f} vs 2^(4/3) = {2 ** (4 / 3):.3f}; slope on [0.01, 0.1] r_ta {slope_in:.3f}')

res['all_pass'] = bool(res['KA5']['ok'] and all(v['ok'] for v in ka1.values()) and all(v['ok'] for v in ka3.values())
                       and res['KA4']['ok'] and res['KA2']['ok'])
res['runtime_s'] = time.time() - T0
log(f'all KA1-KA5 pass: {res["all_pass"]}; runtime {res["runtime_s"]:.1f} s')
(L.HERE / 'gcr1_ka.json').write_text(json.dumps(res, indent=1, default=float))
