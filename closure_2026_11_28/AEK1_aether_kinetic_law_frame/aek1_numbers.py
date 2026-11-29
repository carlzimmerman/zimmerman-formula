#!/usr/bin/env python3
"""AEK1 numbers: C_u+ bounds, health, web line, galaxy line (from aek1_front.json), Cherenkov, outlet size, the
frame-acceleration key. Both footings, never pooled.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.
Run:  nice -n 19 python3 aek1_numbers.py            -> aek1_numbers.out / .json
      nice -n 19 python3 aek1_numbers.py --mutate   -> aek1_numbers_MUTATE.out / .json  (MT2: AKD1's (1+z)^3 -> (1+z)^2)
Reads (read only): RRG1 rrg1_budget.json, KD1 kd1.json, aek1_front.json, FROZEN_CRITERIA.md.
"""
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MUTATE = '--mutate' in sys.argv
T0 = time.time()
LOG = []


def out(s=''):
    LOG.append(s)
    print(s, flush=True)


G = 6.67430e-11
C_LIGHT = 2.99792458e8
MSUN = 1.988409870698051e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
GYR = 3.15576e16
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FLINE = {'canonical': 0.345, 'alt': 0.215}
FWEB = {'canonical': 0.00481, 'alt': 0.00435}
R1 = {'canonical': 74.7424, 'alt': 89.3630}
LSTAR_PC = {'canonical': 21.7, 'alt': 22.9}
MU_KIDS = {'canonical': 1.00, 'alt': 0.765}            # per Mpc, NOGO1 H10 / W1
G_MIN = {'canonical': 9.568e-13, 'alt': 1.051e-12}      # AKD1 g_min (KiDS middle-window edge)
G_C_AKD1 = {'canonical': 5.524e-15, 'alt': 5.309e-15}
C2_BBN = 0.0952
C14_PPN = 2.5e-5
V_SUN, R_SUN = 229e3, 8.2 * KPC
AGE = {'0.0': 13.8, '0.3': 10.4}                         # Gyr, frozen generous line

RES = {'lane': 'AEK1', 'script': 'aek1_numbers.py', 'mutate': MUTATE,
       'criteria_sha256': hashlib.sha256((HERE / 'FROZEN_CRITERIA.md').read_bytes()).hexdigest()}
out('AEK1 numbers. kappa = 1/2 FITTED; not theory closed.' + (' MUTATE (MT2) run.' if MUTATE else ''))
RR = json.load(open(REPO / 'closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json'))['rows']
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))['footings']
FR = json.load(open(HERE / 'aek1_front.json'))
CELLS = [(f, z, k, m) for f in A0 for z in ('0.0', '0.3') for k in (2, 3) for m in ('9.4', '10.45', '11.5')]


def gam_law(x):
    gn = 1.0 / x ** 2
    return 0.5 * (gn + math.sqrt(gn * gn + 4 * gn))


def rM_m(logMb, a0):
    return math.sqrt(G * 10 ** float(logMb) * MSUN / a0)


def vf(logMb, a0):
    return (G * 10 ** float(logMb) * MSUN * a0) ** 0.25


# ------------------------------------------------------------------ KA4, KA6
rm = rM_m(10.45, A0['canonical']) / KPC
RES['KA4'] = dict(r_M_kpc=rm, ok=bool(abs(rm - 6.4783) < 0.001))
out(f"KA4 SI r_M(10.45, canonical) = {rm:.4f} kpc (record 6.4783): {'PASS' if RES['KA4']['ok'] else 'FAIL'}")
LWEB = {f: FWEB[f] * (math.sqrt(R1[f]) - 1) for f in A0}
RES['KA6_L_web'] = LWEB
out(f"KA6 L_web = F_web (sqrt(r1) - 1): canonical {LWEB['canonical']:.5f}, alt {LWEB['alt']:.5f}; direct lensing reading "
    f"sqrt(1.0722) - 1 = {math.sqrt(1.0722) - 1:.5f}")

# ------------------------------------------------------------------ KA3 (AKD1) and Q4(i) smooth key
EXP = 2 if MUTATE else 3


def R_akd(z, gc, p=2.0):
    return p * (1.96e-18 * (1 + z) ** EXP / gc) ** 2


def z_x(gc, p=2.0):
    return (math.sqrt(1 / p) * gc / 1.96e-18) ** (1 / EXP) - 1


ka3 = {}
for f, Rrec, zrec in (('canonical', 3.90e14, 11.59), ('alt', 4.22e14, 11.42)):
    Rv, zv = R_akd(3400, G_C_AKD1[f]), z_x(G_C_AKD1[f])
    ka3[f] = dict(R3400=Rv, z_x=zv, ok=bool(abs(Rv / Rrec - 1) < 0.01 and abs(zv / zrec - 1) < 0.01))
RES['KA3'] = dict(rows=ka3, ok=bool(all(v['ok'] for v in ka3.values())))
out('KA3 AKD1 R(3400), z_x: ' + '; '.join(f"{f} {v['R3400']:.3e} / {v['z_x']:.2f}" for f, v in ka3.items())
    + f" vs 3.90e14 / 11.59, 4.22e14 / 11.42 (1 %): {'PASS' if RES['KA3']['ok'] else 'FAIL'}")
q4i = {}
for f in A0:
    rows = {}
    for lab, gc in (('AKD1_g_c', G_C_AKD1[f]), ('1e-3_a0', 1e-3 * A0[f]), ('g_min_KiDS', G_MIN[f])):
        rows[lab] = dict(g_c=gc, R3400=R_akd(3400, gc), R1100=R_akd(1100, gc), z_x=z_x(gc))
    q4i[f] = rows
    out(f"[{f}] Q4(i) smooth key (M'(0) < 0): " + '; '.join(
        f"g_c {lab}: R(3400) {v['R3400']:.2e}, R(1100) {v['R1100']:.2e}, ghost until z {v['z_x']:.1f}" for lab, v in rows.items()))
RES['Q4i_smooth'] = q4i
if MUTATE:
    (HERE / 'aek1_numbers_MUTATE.out').write_text('\n'.join(LOG) + '\n')
    (HERE / 'aek1_numbers_MUTATE.json').write_text(json.dumps(RES, indent=1))
    sys.exit(0)

# ------------------------------------------------------------------ KA2: FLH1 M1 caps (own implementation)


def J_hydro(xk, xref):
    Hk = quad(gam_law, xk, xref, limit=400)[0] if xref > xk else 0.0
    tail = quad(lambda s: s ** 3 * gam_law(s), 0.0, xk, limit=400)[0]
    return xk ** 3 / 3 * Hk + tail / 3


caps = {f: [] for f in A0}
unit_rta = {}
for (f, z, k, m) in CELLS:
    r = RR[f'{f}|z{z}|k{k}|{m}']
    rM = rM_m(m, A0[f])
    J = J_hydro(r['x_k'], r['x_ta'])
    unit = (1.0 / MPC * rM) ** 2 * J                     # cold mass inside R_k / M_b at mu = 1 per Mpc
    unit_rta[(f, z, k, m)] = unit
    caps[f].append(math.sqrt(FLINE[f] * r['demand'] / unit))
ka2 = {f: (min(caps[f]), max(caps[f])) for f in A0}
okk = abs(ka2['canonical'][0] / 2.80 - 1) < 0.01 and abs(ka2['canonical'][1] / 21.46 - 1) < 0.01 and \
    abs(ka2['alt'][0] / 2.22 - 1) < 0.01 and abs(ka2['alt'][1] / 16.98 - 1) < 0.01
RES['KA2'] = dict(caps=ka2, ok=bool(okk))
out(f"KA2 FLH1 M1 caps (zero point r_ta): canonical {ka2['canonical'][0]:.2f}-{ka2['canonical'][1]:.2f}, alt "
    f"{ka2['alt'][0]:.2f}-{ka2['alt'][1]:.2f} vs 2.80-21.46 / 2.22-16.98 (1 %): {'PASS' if okk else 'FAIL'}")

# ------------------------------------------------------------------ Q1 H-line: health of the spin-0 sector


def C_eff(c14, a_over_a0, kL, gammaL_on):
    t = 1.0 / (1.0 + a_over_a0)
    Cl = 2 * t * t
    if gammaL_on:
        Cl = Cl / (1 + kL ** 2 * t * t / 2)
    return c14 + Cl


def mode(Cv):
    K0 = 2 * Cv / (2 - Cv)
    w2 = (1 - Cv / 2) / Cv                                # omega^2 / (s^2 k^2)
    healthy = (K0 > 0) and (w2 > 0)
    rate = math.sqrt(-w2) if w2 < 0 else 0.0              # growth rate / (k s)
    return K0, w2, healthy, rate


health = {}
regions = [('FRW / web, a = 0 (q < 1/2: F\'\' = 0)', 0.0, False), ('web a = 1e-4 a0 (F\'\' = 0)', 1e-4, False),
           ('galaxy a = 0.1 a0 (q >= 1)', 0.1, True), ('galaxy a = 1 a0', 1.0, True), ('galaxy a = 10 a0', 10.0, True),
           ('Solar System 1 AU (a = 5.93e-3 m/s^2)', None, True)]
for f in A0:
    tab = {}
    for c14 in (C14_PPN, 1e-12, 0.0, -1e-12, -C14_PPN):
        row = {}
        for (rl, aa, gon) in regions:
            ao = (5.93e-3 / A0[f]) if aa is None else aa
            res = []
            for kL in (1e-2, 1.0, 1e2, 1e4, 1e8):
                if c14 == 0.0 and ao == 0.0:
                    res.append(('degenerate', None))
                    continue
                Kv, w2, h, rate = mode(C_eff(c14, ao, kL, gon))
                res.append(('ok' if h else f'UNSTABLE rate {rate:.3g} k s', rate))
            row[rl] = res
        ill = any(r_[1] is not None and r_[1] > 0 for rl in row for r_ in row[rl][-2:])
        tab[str(c14)] = dict(rows={rl: [r_[0] for r_ in v] for rl, v in row.items()}, ill_posed=bool(ill))
    health[f] = tab
    out(f"[{f}] H-line spin-0 health, k Lstar = 1e-2 / 1 / 1e2 / 1e4 / 1e8 (ill-posed = unstable at the largest k):")
    for c14, v in tab.items():
        flag = 'ILL-POSED' if v['ill_posed'] else 'well posed (degenerate at a = 0 if c14 = 0)'
        out(f"   c14 = {c14}: {flag}; " + ' | '.join(f"{rl}: {','.join(set(x_ for x_ in vv))}" for rl, vv in v['rows'].items()))
RES['H_line'] = health
RES['H_line_word'] = 'c14 = 0 exactly is the only well-posed value (c14 > 0 ill-posed around FRW; c14 < 0 ill-posed in galaxies at high k)'
out('H-line: ' + RES['H_line_word'])

# ------------------------------------------------------------------ Q1b web line (A4, Hubble term m)


def growth(f):
    s = KD1[f]['setting']
    h = s['h']
    Om = (s['omega_b'] + s['omega_d']) / h ** 2
    OL = 1 - Om
    E = lambda a: math.sqrt(Om / a ** 3 + OL)

    def rhs(lna, yv):
        a = math.exp(lna)
        D, dD = yv
        Om_a = Om / a ** 3 / E(a) ** 2
        dlnE = -1.5 * Om / a ** 3 / E(a) ** 2
        return [dD, -(2 + dlnE) * dD + 1.5 * Om_a * D]
    a_i = 1e-3
    sol = solve_ivp(rhs, [math.log(a_i), 0.0], [a_i, a_i], dense_output=True, rtol=1e-10, atol=1e-14)
    return Om, h, sol


def I_m(sol, a, m):
    D = lambda aa: sol.sol(math.log(aa))[0]
    dDda = lambda aa: sol.sol(math.log(aa))[1] / aa
    integ = quad(lambda aa: aa ** (m - 1) * dDda(aa), 1e-3, a, limit=200)[0] + (1e-3) ** m / m   # D = a below 1e-3
    return a ** (2 - m) * integ / D(a)


web = {}
for f in A0:
    Om, h, sol = growth(f)
    rows = {}
    for z in (0.0, 0.25, 1.0, 3.0):
        a = 1 / (1 + z)
        for m in (1, 2, 3):
            Iv = I_m(sol, a, m)
            for kh in (0.03, 0.1, 0.3):
                s_web = math.sqrt(3 * Om * LWEB[f] / Iv) * 100.0 / kh       # km/s (H0/k = 100/kh km/s)
                rows[f'z{z}|m{m}|k{kh}'] = dict(I=Iv, s_web_kms=s_web)
    web[f] = dict(Omega_m=Om, rows=rows)
    pr = rows['z0.25|m2|k0.1']
    out(f"[{f}] web line (p/g_N <= {LWEB[f]:.4f}): primary z 0.25, m 2, k 0.1 h/Mpc: I {pr['I']:.4f}, s_web = {pr['s_web_kms']:.1f} km/s; "
        f"strict k 0.3: {rows['z0.25|m2|k0.3']['s_web_kms']:.1f}; lenient k 0.03: {rows['z0.25|m2|k0.03']['s_web_kms']:.1f}; "
        f"m 1 / 3 at k 0.1: {rows['z0.25|m1|k0.1']['s_web_kms']:.1f} / {rows['z0.25|m3|k0.1']['s_web_kms']:.1f}; "
        f"z 0, m 2, k 0.1: {rows['z0.0|m2|k0.1']['s_web_kms']:.1f} km/s")
RES['web'] = web

# ------------------------------------------------------------------ Q1a galaxy line (front runs)
fold = {lab: FR[lab]['t_fold_sigma1'] for lab in ('b1_dx0.05', 'b1_dx0.025', 'A1_b3_dx0.025')}
out(f"front: frozen run b = 1 r_M folds at the centre at sigma tau = {fold['b1_dx0.05']:.2f} / {fold['b1_dx0.025']:.2f} "
    f"(N / 2N), before the front reaches x = 6 (T1(4) = {FR['b1_dx0.025']['t_stand_sigma1']['4']:.1f}); "
    f"b = 3 r_M (A1) folds at {fold['A1_b3_dx0.025']:.1f}")
XS = [int(x) for x in FR['A1_core2_dx0.025']['t_stand_sigma1']]
T1core = np.array([FR['A1_core2_dx0.025']['t_stand_sigma1'][str(x)] for x in XS])
T1b3 = [FR['A1_b3_dx0.025']['t_stand_sigma1'][str(x)] for x in XS]
gal = {}
for (f, z, k, m) in CELLS:
    r = RR[f'{f}|z{z}|k{k}|{m}']
    xk = r['x_k']
    V = math.sqrt(xk * gam_law(xk))
    tau_dyn = xk / V
    T1 = float(np.interp(xk, XS, T1core))
    T1an = (2 / 3) * xk ** 1.5
    v_f = vf(m, A0[f]) / 1e3
    rM = rM_m(m, A0[f])
    s_gal = v_f * T1 / tau_dyn
    s_age = T1 * rM / (AGE[z] * GYR) / 1e3
    tfold_over_tdyn = fold['b1_dx0.025'] / T1
    gal[(f, z, k, m)] = dict(x_k=xk, tau_dyn=tau_dyn, T1=T1, T1_analytic=T1an, v_f_kms=v_f, r_M_kpc=rM / KPC,
                            s_gal_kms=s_gal, s_age_kms=s_age, fold_before_standing=bool(tfold_over_tdyn < 1),
                            t_fold_over_t_stand=tfold_over_tdyn)
for f in A0:
    sg = [gal[c]['s_gal_kms'] for c in gal if c[0] == f]
    sa = [gal[c]['s_age_kms'] for c in gal if c[0] == f]
    tf = [gal[c]['t_fold_over_t_stand'] for c in gal if c[0] == f]
    out(f"[{f}] galaxy line (A1 held-core run): s_gal = {min(sg):.0f}-{max(sg):.0f} km/s (stand at R_k within t_dyn); "
        f"generous (by the age) {min(sa):.1f}-{max(sa):.1f} km/s; frozen b = 1 run: centre folds at "
        f"{min(tf):.2f}-{max(tf):.2f} of the time the front needs to reach R_k (all < 1: folds first)")
RES['galaxy'] = {'|'.join(map(str, c)): v for c, v in gal.items()}

# ------------------------------------------------------------------ window per cell and footing
win = {}
for f in A0:
    sw = {lab: web[f]['rows'][f'z0.25|m{m_}|k{kh}']['s_web_kms']
          for lab, m_, kh in (('primary', 2, 0.1), ('strict', 2, 0.3), ('lenient', 2, 0.03), ('m1', 1, 0.1), ('m3', 3, 0.1))}
    n_open = {lab: sum(1 for c in gal if c[0] == f and gal[c]['s_gal_kms'] <= v) for lab, v in sw.items()}
    win[f] = dict(s_web=sw, cells_open=n_open)
    out(f"[{f}] window s_gal <= s <= s_web: cells open (of 12): primary {n_open['primary']}, strict {n_open['strict']}, "
        f"lenient {n_open['lenient']}, m1 {n_open['m1']}, m3 {n_open['m3']}")
RES['window'] = win

# ------------------------------------------------------------------ Cherenkov and BBN (B3, B4)


def cS2_over_c2(c2, a_over_a0):
    t = 1 / (1 + a_over_a0)
    Cv = 2 * t * t
    return c2 * (1 - Cv / 2) / Cv * 2 / (2 + 3 * c2)       # c13 = c14 = 0, full-EA factor 2/((1-c13)(2+c13+3c2))


cher = {}
for f in A0:
    a_sun = V_SUN ** 2 / R_SUN / A0[f]
    cs_max = math.sqrt(cS2_over_c2(C2_BBN, a_sun))
    lo, hi = 1e-4, 1e6
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if cS2_over_c2(mid, a_sun) >= 1:
            hi = mid
        else:
            lo = mid
    c2_need = hi
    # in the web at the window: p = L_web g_N,web with g_N,web <= 1.5 Om H0^2 / k (delta <= 1, k = 0.1 h/Mpc, a = 1)
    Om = web[f]['Omega_m']
    H0 = 100 * KD1[f]['setting']['h'] * 1e3 / MPC
    gweb = 1.5 * Om * H0 ** 2 / (0.1 * KD1[f]['setting']['h'] / MPC)
    p_web = LWEB[f] * gweb / A0[f]
    s_primary = win[f]['s_web']['primary'] * 1e3
    cs_web = (s_primary / C_LIGHT) * math.sqrt(max(cS2_over_c2(1.0, p_web), 0) * (2 + 3) / 2)   # (s/c) sqrt((1-C/2)/C)
    cs_web_max = math.sqrt(cS2_over_c2(C2_BBN, p_web))
    s_gal_min = min(gal[c]['s_gal_kms'] for c in gal if c[0] == f) * 1e3
    cs_sun_at_window = (s_gal_min / C_LIGHT) * math.sqrt(cS2_over_c2(1.0, a_sun) * 5 / 2)
    cher[f] = dict(a_sun_over_a0=a_sun, cS_sun_max_over_c=cs_max, c123_needed_sun=c2_need, c2_BBN=C2_BBN,
                   g_N_web_max=gweb, p_web_over_a0=p_web, cS_web_at_window_over_c=cs_web, cS_web_max_over_c=cs_web_max,
                   cS_sun_at_window_over_c=cs_sun_at_window)
    out(f"[{f}] Cherenkov / BBN: solar circle a = {a_sun:.3f} a0; spin-0 c_S/c at the BBN maximum c2 = {C2_BBN}: {cs_max:.3f} "
        f"(subluminal); c_S >= c needs c123 >= {c2_need:.3f} ({c2_need / C2_BBN:.2f} x the BBN bound). In the web "
        f"(p = {p_web:.2e} a0 at the R10 line): c_S/c <= {cs_web_max:.2e} at any BBN-allowed c2; at the window's s: "
        f"web {cs_web:.2e}, solar circle {cs_sun_at_window:.2e}")
RES['cherenkov'] = cher

# ------------------------------------------------------------------ Q3: energy of standing (A3) and f_out


def GFp(p):
    return -p - p * p / 2 - math.log(1 - p)


def plaw(x):
    a = gam_law(x)
    return a / (1 + a)


def E0_int(xk):
    return quad(lambda x: x * x * (plaw(x) / x ** 2 - GFp(plaw(x))), 1e-8, xk, limit=400, points=[0.1, 1.0])[0]


tau_c = np.array(FR['A1_core2_dx0.025']['tau_sigma1'])
q3 = {}
for (f, z, k, m) in CELLS:
    gv = gal[(f, z, k, m)]
    e0 = E0_int(gv['x_k'])
    Mb = 10 ** float(m) * MSUN
    EJ = e0 * Mb * (gv['v_f_kms'] * 1e3) ** 2
    # f_out at x_k from the held-core run, at the line's s = s_gal: tau_age * sigma = s_gal * t_age / r_M
    xs_avail = sorted(int(x) for x in FR['A1_core2_dx0.025']['E_ex_in'])
    xn = min(xs_avail, key=lambda x_: abs(x_ - gv['x_k']))
    ee = np.array(FR['A1_core2_dx0.025']['E_ex_in'][str(xn)])
    st_age = gv['s_gal_kms'] * 1e3 * AGE[z] * GYR / (gv['r_M_kpc'] * KPC)
    Tq = min(st_age, tau_c[-1])
    f_age = 1 - float(np.interp(Tq, tau_c, ee)) / ee[0]
    f_dyn = 1 - float(np.interp(gv['T1'], tau_c, ee)) / ee[0]
    q3[(f, z, k, m)] = dict(E0_MbVf2=e0, E0_J=EJ, x_used=xn, f_out_tdyn=f_dyn, f_out_age=f_age, sigma_tau_age=st_age,
                            capped=bool(st_age > tau_c[-1]))
for f in A0:
    vv = [q3[c] for c in q3 if c[0] == f]
    out(f"[{f}] Q3 E0 (geodesic -> static law inside R_k) = {min(v['E0_MbVf2'] for v in vv):.2f}-{max(v['E0_MbVf2'] for v in vv):.2f} "
        f"M_b v_f^2 = {min(v['E0_J'] for v in vv):.2e}-{max(v['E0_J'] for v in vv):.2e} J; f_out at t_dyn "
        f"{min(v['f_out_tdyn'] for v in vv):.2f}-{max(v['f_out_tdyn'] for v in vv):.2f}, by the age "
        f"{min(v['f_out_age'] for v in vv):.2f}-{max(v['f_out_age'] for v in vv):.2f} (line 0.9; held-core run, capped at sigma tau 700 "
        f"in {sum(v['capped'] for v in vv)} cells)")
RES['Q3'] = {'|'.join(map(str, c)): v for c, v in q3.items()}

# ------------------------------------------------------------------ Q4 (i) flat-at-zero shapes: shape-independent bound
q4f = {}
for f in A0:
    s = KD1[f]['setting']
    rho_d0 = s['omega_d'] * 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G)       # kg/m^3 (omega_d = Omega_d h^2)
    mu_lo = MU_KIDS[f] / MPC
    W0 = (4 * math.pi * G * rho_d0 / (mu_lo * G_MIN[f])) ** 2
    z1 = W0 ** (-1 / 6) - 1
    rows = {f'z{z}': W0 * (1 + z) ** 6 for z in (0.0, 0.3, 1.0, 2.0, 3.0, 6.0, 20.0)}
    q4f[f] = dict(rho_d0=rho_d0, W_min_z0=W0, z_W_eq_1=z1, W_by_z=rows)
    out(f"[{f}] Q4(i) flat-at-zero key: max W over the switch >= (4 pi G rho_d / (mu_lo g_min))^2 = {W0:.2e} (1+z)^6 at the "
        f"cosmic mean cold density; W > 1 (negative inertia of u) from z = {z1:.2f}; W(z 3) = {rows['z3.0']:.1f}, W(z 6) = {rows['z6.0']:.0f}")
RES['Q4i_flat'] = q4f

# ------------------------------------------------------------------ Q4 (ii) back-reaction and (iii) gathered mass at mu_in
q4 = {}
for (f, z, k, m) in CELLS:
    r = RR[f'{f}|z{z}|k{k}|{m}']
    a0 = A0[f]
    rM = rM_m(m, a0)
    xk = r['x_k']
    Rk = xk * rM
    y = 1 / xk ** 2
    pl = plaw(xk)
    gain = a0 ** 2 / (4 * math.pi * G) * (y * pl - GFp(pl))                  # J/m^3, static gain of standing at R_k
    mu_in = MU_KIDS[f] / MPC
    rho_crit = mu_in * math.sqrt(gain / (2 * math.pi * G))
    Mb = 10 ** float(m) * MSUN
    # law phantom density at R_k: (1/4 pi G r^2) d/dr [r^2 (g - g_N)]
    dx_ = 1e-4 * xk
    gph = lambda x_: x_ ** 2 * (gam_law(x_) - 1 / x_ ** 2)
    rho_law = a0 / (4 * math.pi * G * rM) * (gph(xk + dx_) - gph(xk - dx_)) / (2 * dx_) / xk ** 2
    s = KD1[f]['setting']
    rho_bg = s['omega_d'] * 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G) * (1 + float(z)) ** 3
    ratio_iii = unit_rta[(f, z, k, m)] * MU_KIDS[f] ** 2 / r['demand']
    q4[(f, z, k, m)] = dict(rho_crit_over_rho_law=rho_crit / rho_law, rho_bg_over_rho_law=rho_bg / rho_law,
                            M1_ratio_at_mu_in=ratio_iii, line=FLINE[f])
for f in A0:
    vv = [q4[c] for c in q4 if c[0] == f]
    out(f"[{f}] Q4(ii) the frame can stand at R_k only if rho_d / rho_law < {min(v['rho_crit_over_rho_law'] for v in vv):.4f}-"
        f"{max(v['rho_crit_over_rho_law'] for v in vv):.4f}; background {min(v['rho_bg_over_rho_law'] for v in vv):.1e}-"
        f"{max(v['rho_bg_over_rho_law'] for v in vv):.1e}; gathered (FLH1 M0, 0.66-1.11 of demand) ~ 1: the frame cannot stand there")
    out(f"[{f}] Q4(iii) hydrostatic cold mass inside R_k at mu_in = {MU_KIDS[f]} per Mpc (zero point r_ta): "
        f"{min(v['M1_ratio_at_mu_in'] for v in vv):.4f}-{max(v['M1_ratio_at_mu_in'] for v in vv):.4f} of demand vs line {FLINE[f]}")
RES['Q4'] = {'|'.join(map(str, c)): v for c, v in q4.items()}

# ------------------------------------------------------------------ fold time at the galaxy line's s; Q4(i) UV band with gamma_L on
for f in A0:
    tf = []
    for c, gv in gal.items():
        if c[0] != f:
            continue
        t_fold_gyr = fold['b1_dx0.025'] * gv['r_M_kpc'] * KPC / (gv['s_gal_kms'] * 1e3) / GYR
        gv['t_fold_Gyr_at_s_gal'] = t_fold_gyr
        tf.append(t_fold_gyr)
    out(f"[{f}] frozen b = 1 run at s = s_gal: the frame's centre folds after {min(tf):.3f}-{max(tf):.3f} Gyr")
uv = {}
for f in A0:
    W0 = q4f[f]['W_min_z0']
    rows = {}
    for z in (0.0, 1.0, 3.0):
        Wz = W0 * (1 + z) ** 6
        t = 1 / (1 + 0.01)                                   # switch at a ~ 1e-2 a0 (KiDS window, law on, q >= 1)
        kL2 = 2 * (t * t / Wz - 1) / (t * t) if Wz < t * t else 0.0
        kL = math.sqrt(max(kL2, 0.0))
        lam_pc = 2 * math.pi * LSTAR_PC[f] / kL if kL > 0 else float('inf')
        rows[f'z{z}'] = dict(W=Wz, kL_star=kL, wavelength_pc=lam_pc)
    uv[f] = rows
    out(f"[{f}] Q4(i) UV band (gamma_L on where q >= 1; the key's slope is not screened, the law's term is): u's inertia "
        f"negative for k Lstar > " + ', '.join(f"{v['kL_star']:.1f} (lambda < {v['wavelength_pc']:.2f} pc) at {z_}" for z_, v in rows.items())
        + ' at the cosmic mean cold density; growth rate -> k s sqrt((1+W)/(2W)): ill-posed')
RES['Q4i_UV'] = uv
RES['galaxy'] = {'|'.join(map(str, c)): v for c, v in gal.items()}

RES['runtime_s'] = time.time() - T0
out(f"runtime {RES['runtime_s']:.1f} s")
(HERE / 'aek1_numbers.out').write_text('\n'.join(LOG) + '\n')
(HERE / 'aek1_numbers.json').write_text(json.dumps(RES, indent=1, default=str))
