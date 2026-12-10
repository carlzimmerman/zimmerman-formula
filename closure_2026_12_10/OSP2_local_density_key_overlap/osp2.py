#!/usr/bin/env python3
"""OSP2: overlap test for stiffness keys that are functions of local densities, mu_eff(rho_b) and mu_eff(rho_b, n).

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy (a gravitating field component, never a particle). Footings never pooled.
Criteria: FROZEN_CRITERIA.md (committed alone first). Run from the repo root:
    python3 -B closure_2026_12_10/OSP2_local_density_key_overlap/osp2.py            -> osp2.out / osp2.json
    python3 -B closure_2026_12_10/OSP2_local_density_key_overlap/osp2.py --mutate   -> osp2_MUTATE.out / .json, exit 1
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

MUTATE = '--mutate' in sys.argv
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TAG = '_MUTATE' if MUTATE else ''
LINES = []


def out(s=''):
    print(s)
    LINES.append(s)


# ------------------------------------------------------------------ constants (SI)
G = 6.67430e-11
MSUN = 1.988409870698051e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
PC = 1e-3 * KPC
KMS = 1e3
KB_EV = 8.617333262e-5
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
C_FOREST = 13.0 * KMS                      # FLH1 FROZEN_CRITERIA.md:52 (census_A R13)
MU_Z3400 = 198.25                          # MK1 RESULT.md:50 (KD1 B1a)
MU_BBN = 8.89e6                            # CP02 RESULT.md:7; census_B.md:22
MU_WEB = 10.0                              # census_A.md:117 (C56): epoch and scale NOT TRACED, not used
T_BBN_EV, T0_K = 0.1e6, 2.7255             # BBN_STATIC_AUDIT.md:22
Z_BBN = T_BBN_EV / (KB_EV * T0_K)          # 1 + z = 1/a*, a* = 1/(1 + T/(k_B T0))
KIDS_CEIL = {'canonical': 1.00, 'alt': 0.765}   # MK1 RESULT.md:55
SPARC_CEIL = {'canonical': 7.08, 'alt': 5.62}   # MK1 RESULT.md:54
KIDS_MB = [1e10, 1e11, 1e12]               # SLR2a FROZEN_CRITERIA.md:109
SPARC_MB = [1e9, 1e10, 1e11]
SPARC_RD = {1e9: 1.0, 1e10: 2.0, 1e11: 4.0}   # frozen disc scale lengths (kpc), beside only
XC = 57.5                                  # MK1 RESULT.md:69
Z_KIDS = (0.1, 0.5)                        # FN4c FROZEN_CRITERIA.md:28
BS = [1, 3, 10]
FOREST_Z = (2.0, 3.0)
D_MAIN, D_BESIDE = (0.1, 10.0), (0.3, 3.0)
SLR2B_RHOB0 = 6.2085e-09                   # Msun/pc^3, slr2b_screen.out:3
MUTANTS = {'M-a': (0.0, 0.0), 'M-b': (3e4, 3e4)}

KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))['footings']
RHO_C100 = 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G)
MSK = MSUN / KPC ** 3
RES = {'lane': 'OSP2', 'mutate': MUTATE,
       'criteria_sha256': hashlib.sha256((HERE / 'FROZEN_CRITERIA.md').read_bytes()).hexdigest(),
       'header': "Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. "
                 "kappa = 1/2, 5.41 and L* FITTED."}
out('OSP2 ' + RES['header'] + (' MUTATE run.' if MUTATE else ''))
out(f"criteria sha256 {RES['criteria_sha256']}")


def rhob(z, f):
    return KD1[f]['setting']['omega_b'] * RHO_C100 * (1 + z) ** 3


def ncold(z, f):
    return KD1[f]['setting']['omega_d'] * RHO_C100 * (1 + z) ** 3


def muF(z, f):
    return math.sqrt(4 * math.pi * G * ncold(z, f)) / C_FOREST * MPC


def D_law(Mb, a0, r, rref):
    """Phi(rref) - Phi(r) in the law field of a point mass, g = gN nu(gN/a0)."""
    def g(lr):
        rr = math.exp(lr)
        gN = G * Mb / rr ** 2
        return gN * (0.5 + math.sqrt(0.25 + a0 / gN)) * rr
    return quad(g, math.log(r), math.log(rref), limit=400, epsrel=1e-11, epsabs=0)[0]


def ovl(i1, i2):
    return max(i1[0], i2[0]) <= min(i1[1], i2[1])


def gap_slope(L, S, muL, muS):
    """L = large-site interval, S = small-site interval (disjoint). Gap in dex, slope d ln mu/d ln rho."""
    if L[0] > S[1]:
        rat = L[0] / S[1]
    else:
        rat = L[1] / S[0]
    return math.log10(rat) if rat > 1 else math.log10(1 / rat), math.log(muL / muS) / math.log(rat)


# ------------------------------------------------------------------ sites
def large_sites(f, zf=FOREST_Z, d=D_MAIN):
    s = {}
    s['forest'] = dict(rho=(d[0] * rhob(zf[0], f), d[1] * rhob(zf[1], f)),
                       n=(d[0] * ncold(zf[0], f), d[1] * ncold(zf[1], f)), mu=muF(zf[0], f), z=zf,
                       src='FLH1 FROZEN_CRITERIA.md:52; census_A.md:25 (R13); ASSUMPTION D')
    for name, z, mu, src in (('z3400', 3400.0, MU_Z3400, 'MK1 RESULT.md:50; KD1 FROZEN_CRITERIA.md:64'),
                             ('BBN', Z_BBN, MU_BBN, 'CP02 RESULT.md:7; BBN_STATIC_AUDIT.md:22')):
        s[name] = dict(rho=(rhob(z, f),) * 2, n=(ncold(z, f),) * 2, mu=mu, z=(z, z), src=src)
    return s


def small_sites(f):
    a0 = A0[f]
    s = {}
    for Mb_s in KIDS_MB:
        Mb = Mb_s * MSUN
        rM = math.sqrt(G * Mb / a0)
        rout = min(1 * MPC, XC * rM)
        rin = 1 * KPC
        hyd = (KIDS_CEIL[f] / MPC) ** 2 * D_law(Mb, a0, rin, 2 * rout) / (4 * math.pi * G)
        for b in BS:
            s[f'KiDS|{Mb_s:.0e}|b{b}'] = dict(
                rho=(rhob(Z_KIDS[0], f), 3 * b * Mb / (4 * math.pi * rin ** 3)),
                rho_out_upper=3 * b * Mb / (4 * math.pi * rout ** 3),
                rho_30kpc_upper=3 * b * Mb / (4 * math.pi * (30 * KPC) ** 3),
                n=(ncold(Z_KIDS[0], f), ncold(Z_KIDS[1], f) + hyd), hydro=hyd,
                mu=KIDS_CEIL[f], r_in_kpc=rin / KPC, r_out_kpc=rout / KPC, rM_kpc=rM / KPC, Mb=Mb_s, b=b, z=Z_KIDS,
                src='MK1 RESULT.md:55, :69; SLR2a FROZEN_CRITERIA.md:109; FN4c FROZEN_CRITERIA.md:28')
    for Mb_s in SPARC_MB:
        Mb = Mb_s * MSUN
        rin, rout = 1 * KPC, 30 * KPC
        hyd = (SPARC_CEIL[f] / MPC) ** 2 * D_law(Mb, a0, rin, 2 * rout) / (4 * math.pi * G)
        Rd = SPARC_RD[Mb_s] * KPC
        disc = lambda r: Mb / (4 * math.pi * Rd ** 2 * 0.1 * Rd) * math.exp(-r / Rd)
        for b in BS:
            s[f'SPARC|{Mb_s:.0e}|b{b}'] = dict(
                rho=(rhob(0.0, f), 3 * b * Mb / (4 * math.pi * rin ** 3)),
                rho_out_upper=3 * b * Mb / (4 * math.pi * rout ** 3),
                disc_1kpc=disc(rin), disc_30kpc=disc(rout),
                n=(ncold(0.0, f), ncold(0.0, f) + hyd), hydro=hyd, mu=SPARC_CEIL[f],
                r_in_kpc=1.0, r_out_kpc=30.0, Mb=Mb_s, b=b, z=(0.0, 0.0),
                src='MK1 RESULT.md:54; SLR2a FROZEN_CRITERIA.md:109')
    return s


def matrix(f, LS, SS):
    """T2 and T3 cells."""
    cells = {}
    for ln_, L in LS.items():
        for sn, S in SS.items():
            c2 = ovl(L['rho'], S['rho'])
            c3 = c2 and ovl(L['n'], S['n'])
            cell = dict(T2='CLOSED' if c2 else 'NOT CLOSED', T3='CLOSED' if c3 else 'NOT CLOSED')
            if c2:
                cell['rho_overlap'] = (max(L['rho'][0], S['rho'][0]), min(L['rho'][1], S['rho'][1]))
            else:
                g, sl = gap_slope(L['rho'], S['rho'], L['mu'], S['mu'])
                cell.update(gap_dex=g, slope=sl)
            if c2 and not c3:
                cell['n_gap_dex'] = gap_slope(L['n'], S['n'], L['mu'], S['mu'])[0]
            cells[f'{f}|{ln_}|{sn}'] = cell
    return cells


def fm(x):
    return f'{x:.4e}'


# ------------------------------------------------------------------ controls K0a, K0b, K1
ctrl = {}
for f in A0:
    m = muF(2.0, f)
    rb0 = rhob(0, f) / (MSUN / PC ** 3)
    ctrl[f'K0a|{f}'] = dict(val=m, ref=17.0, ok=bool(abs(m / 17.0 - 1) < 0.01))
    ctrl[f'K0b|{f}'] = dict(val=rb0, ref=SLR2B_RHOB0, ok=bool(abs(rb0 / SLR2B_RHOB0 - 1) < 0.01))
    out(f"K0a [{f}] mu_F(z 2, 13 km/s) = {m:.4f} per Mpc vs FLH1 17.0: " + ('PASS' if ctrl[f'K0a|{f}']['ok'] else 'FAIL'))
    out(f"K0b [{f}] omega_b {KD1[f]['setting']['omega_b']:.6f}: rho_b0 = {rhob(0, f):.5e} kg/m^3 = {rb0:.5e} Msun/pc^3 "
        f"vs SLR2b 6.2085e-09 (rel {abs(rb0 / SLR2B_RHOB0 - 1):.2e}): " + ('PASS' if ctrl[f'K0b|{f}']['ok'] else 'FAIL'))
Lp = dict(rho=(1e-30, 1e-29), n=(1e-30, 1e-29), mu=100.0)
Sp = dict(rho=(1e-23, 1e-22), n=(1e-23, 1e-22), mu=1.0)
k1 = matrix('planted', {'P': Lp}, {'Q': Sp})['planted|P|Q']
ctrl['K1'] = dict(cell=k1, ok=bool(k1['T2'] == 'NOT CLOSED' and abs(k1['gap_dex'] - 6.0) < 1e-9))
out(f"K1 planted pair (1e-30..1e-29 vs 1e-23..1e-22): T2 {k1['T2']}, gap {k1['gap_dex']:.6f} dex, slope "
    f"{k1['slope']:+.4f}: " + ('PASS' if ctrl['K1']['ok'] else 'FAIL'))

# ------------------------------------------------------------------ T1 site table
T1, T2, T3B = {}, {}, {}
SS_ALL, LS_ALL = {}, {}
for f in A0:
    LS, SS = large_sites(f), small_sites(f)
    LS_ALL[f], SS_ALL[f] = LS, SS
    out(f"\n[{f}] a0 = {A0[f]:.4e}; omega_b {KD1[f]['setting']['omega_b']:.6f}, omega_d {KD1[f]['setting']['omega_d']:.6f}")
    out(f"[{f}] T1 large sites (rho_b and n in kg/m^3; mu bound per Mpc, >=):")
    for k, L in LS.items():
        out(f"  {k:7s} z {L['z'][0]:.4g}-{L['z'][1]:.4g}  mu >= {L['mu']:.5g}  rho_b [{fm(L['rho'][0])}, {fm(L['rho'][1])}] "
            f"({L['rho'][0] / MSK:.3e}-{L['rho'][1] / MSK:.3e} Msun/kpc^3)  n [{fm(L['n'][0])}, {fm(L['n'][1])}]  [{L['src']}]")
    Lb = large_sites(f, d=D_BESIDE)['forest']
    out(f"  forest beside D [0.3, 3]: rho_b [{fm(Lb['rho'][0])}, {fm(Lb['rho'][1])}]  n [{fm(Lb['n'][0])}, {fm(Lb['n'][1])}]")
    out(f"  lensing web mu >= {MU_WEB:g} per Mpc (census_A.md:117): epoch and scale NOT TRACED, not used")
    out(f"[{f}] T1 small sites (mu <=; rho_b upper = budget at r_in; n upper = n(z_hi) + hydrostatic excess at the ceiling):")
    for k, S in SS.items():
        extra = (f" disc mid-plane 1/30 kpc {fm(S['disc_1kpc'])}/{fm(S['disc_30kpc'])}" if 'disc_1kpc' in S else
                 f" r_M {S['rM_kpc']:.2f} kpc, budget at 30 kpc {fm(S['rho_30kpc_upper'])}")
        out(f"  {k:18s} mu <= {S['mu']:.4g}  r {S['r_in_kpc']:.0f}-{S['r_out_kpc']:.1f} kpc  rho_b [{fm(S['rho'][0])}, "
            f"{fm(S['rho'][1])}] (budget at r_out {fm(S['rho_out_upper'])})  n [{fm(S['n'][0])}, {fm(S['n'][1])}] "
            f"(hydro {fm(S['hydro'])}){extra}")
    T1[f] = dict(large=LS, small=SS, forest_beside=Lb)
    T2.update(matrix(f, LS, SS))
    T3B.update(matrix(f, {'forest_D0.3-3': Lb}, SS))
    out(f"[{f}] neon line 143 gap factor: BBN/KiDS ceiling = {MU_BBN / KIDS_CEIL[f]:.3e}")

# ------------------------------------------------------------------ T2 / T3 matrices
out('\nT2 (one variable, rho_b) and T3 ((rho_b, n) rectangle) overlap matrix; per cell: T2 / T3 [gap dex, slope]')
for k, c in T2.items():
    s = f"  {k:38s} T2 {c['T2']:10s} T3 {c['T3']:10s}"
    if 'gap_dex' in c:
        s += f" gap {c['gap_dex']:.3f} dex, slope d ln mu/d ln rho_b {c['slope']:+.4f}"
    if 'rho_overlap' in c:
        s += f" rho_b overlap [{fm(c['rho_overlap'][0])}, {fm(c['rho_overlap'][1])}]"
    if 'n_gap_dex' in c:
        s += f" n gap {c['n_gap_dex']:.3f} dex"
    out(s)
out('Beside, forest with D [0.3, 3]:')
for k, c in T3B.items():
    if 'KiDS' in k:
        out(f"  {k:44s} T2 {c['T2']:10s} T3 {c['T3']}")

# ------------------------------------------------------------------ T4 dark ages window
T4 = {}
out('\nT4 epochs where the mean baryon density equals galaxy-interior densities')
for f in A0:
    for rho in (1e-24, 1e-21, 1e-19):
        z = (rho / rhob(0, f)) ** (1 / 3) - 1
        T4[f'{f}|{rho:g}'] = z
        out(f"  [{f}] rho_b = {rho:g} kg/m^3 ({rho / MSK:.3e} Msun/kpc^3): z = {z:.2f}")
WINDOW_BOUNDS = [
    'SLR2b K4 H6: linear growth at k = 1 h/Mpc, z 0, (D/D_ref)^2 >= 0.835 needs the key stiff across the window where the '
    'mean rho_b equals the KiDS soft region (z 3.1-29.9); FAILS AT H6 (SLR2b RESULT.md:17, :35-37; FROZEN_CRITERIA.md:68)',
    'census_B R5: cold on minihalo scales from horizon entry (QSO1 seeds), met at 8.9e6 (census_B.md:23)',
    'MK1 row 2: CMB-lensing Jeans line >= 2.512e4 per Mpc (MK1 RESULT.md:51), flagged unvalidated by the 2026-11-12 '
    'correction (MK1 RESULT.md:3-13)']
for w in WINDOW_BOUNDS:
    out('  on record inside the window: ' + w)

# ------------------------------------------------------------------ T5 sensitivity (forest / KiDS, every M_b)
T5 = {}
out('\nT5 sensitivity, forest / KiDS (all three M_b):')
xs = np.geomspace(1.0, 10.0, 101)
bgrid = np.geomspace(1e-6, 10.0, 141)
for f in A0:
    SS = SS_ALL[f]

    def all_ovl(x, b):
        L = large_sites(f, d=(1 / x, x))['forest']
        okk = []
        for Mb_s in KIDS_MB:
            S = dict(SS[f'KiDS|{Mb_s:.0e}|b1'])
            S['rho'] = (S['rho'][0], S['rho'][1] * b)
            okk.append(ovl(L['rho'], S['rho']))
        return all(okk)
    xmin = next((float(x) for x in xs if all_ovl(x, 1.0)), None)
    bmin = next((float(b) for b in bgrid if all_ovl(10.0, b)), None)
    bmin_x1 = next((float(b) for b in bgrid if all_ovl(1.0, b)), None)
    L1 = large_sites(f, d=(1.0, 1.0))['forest']
    marg = {}
    for Mb_s in KIDS_MB:
        S = SS[f'KiDS|{Mb_s:.0e}|b1']
        marg[f'{Mb_s:.0e}'] = dict(upper_margin_dex=math.log10(S['rho'][1] / L1['rho'][0]),
                                   lower_margin_dex=math.log10(L1['rho'][1] / S['rho'][0]),
                                   upper_margin_rout_dex=math.log10(S['rho_out_upper'] / L1['rho'][0]))
    T5[f] = dict(x_min=xmin, b_min_at_x10=bmin, b_min_at_x1=bmin_x1, margins_x1_b1=marg)
    out(f"  [{f}] smallest x on [1, 10] with overlap at b = 1: {xmin}; smallest b on [1e-6, 10] at x = 10: {bmin:.3e}; "
        f"at x = 1: {bmin_x1:.3e}")
    for k, v in marg.items():
        out(f"  [{f}] M_b {k}, x = 1, b = 1: margin at the wells' upper end {v['upper_margin_dex']:.3f} dex "
            f"(budget at r_out instead: {v['upper_margin_rout_dex']:+.3f} dex); at the lower end {v['lower_margin_dex']:.3f} dex")

# ------------------------------------------------------------------ word
ctrl_ok = all(v['ok'] for v in ctrl.values())
t2_ok = all(T2[f'{f}|forest|KiDS|{m:.0e}|b{b}']['T2'] == 'CLOSED' for f in A0 for m in KIDS_MB for b in BS)
t3_ok = all(T2[f'{f}|forest|KiDS|{m:.0e}|b{b}']['T3'] == 'CLOSED' for f in A0 for m in KIDS_MB for b in BS)
if not ctrl_ok:
    W = 'NOT EVALUABLE (a control failed)'
elif t2_ok and t3_ok:
    W = 'LOCAL-DENSITY KEYS CLOSED (conditional on D and the budget bracket)'
elif t2_ok:
    W = 'CLOSED FOR THE ONE-VARIABLE KEY ONLY'
else:
    W = 'OPEN'
RES.update(T1=T1, T2=T2, T2_forest_beside=T3B, T4=T4, T4_bounds_on_record=WINDOW_BOUNDS, T5=T5, controls=ctrl,
           word=dict(word=W, controls_ok=ctrl_ok, T2_forest_KiDS_all=t2_ok, T3_forest_KiDS_all=t3_ok))
out(f"\nControls all pass: {ctrl_ok}; forest/KiDS T2 all cells CLOSED: {t2_ok}; T3 all cells CLOSED: {t3_ok}")
out(f"WORD: {W}")

rc = 0
if MUTATE:
    main = json.load(open(HERE / 'osp2.json'))['T2']
    RES['mutants'] = {}
    bites = False
    for name, zf in MUTANTS.items():
        changed = []
        for f in A0:
            cm = matrix(f, large_sites(f, zf=zf), SS_ALL[f])
            for k, c in cm.items():
                if c['T2'] != main[k]['T2'] or c['T3'] != main[k]['T3']:
                    changed.append((k, main[k]['T2'], c['T2'], main[k]['T3'], c['T3'],
                                    c.get('gap_dex')))
        RES['mutants'][name] = dict(forest_z=zf, changed=changed)
        out(f"MUTATE {name} (forest at z = {zf[0]:g}): {len(changed)} T2/T3 cells changed")
        for k, a, bb, c3a, c3b, g in changed:
            out(f"  {k}: T2 {a} -> {bb}; T3 {c3a} -> {c3b}" + (f"; gap {g:.3f} dex" if g is not None else ''))
        if name == 'M-b' and any(a != bb for _, a, bb, *_ in changed):
            bites = True
    out('MUTATE M-b BITES (T2 word changed)' if bites else 'MUTATE M-b DOES NOT BITE')
    RES['mutate_bites'] = bites
    rc = 1
(HERE / f'osp2{TAG}.out').write_text('\n'.join(LINES) + '\n')
(HERE / f'osp2{TAG}.json').write_text(json.dumps(RES, indent=1, default=lambda o: None))
sys.exit(rc)
