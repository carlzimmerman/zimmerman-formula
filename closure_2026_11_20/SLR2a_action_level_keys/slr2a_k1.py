#!/usr/bin/env python3
"""SLR2a part K1: the clock's continuation past the fold, screened against W1-W3 and the H rows it reaches.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 slr2a_k1.py            -> slr2a_k1.out / slr2a_k1.json
      OMP_NUM_THREADS=1 nice -n 15 python3 slr2a_k1.py --mutate   -> slr2a_k1_MUTATE.out / .json
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / 'a0kit'))
import a0kit  # noqa: E402

T0 = time.time()
MUTATE = '--mutate' in sys.argv
LINES = []


def out(s=''):
    LINES.append(s)
    print(s)


# ---------------------------------------------------------------- constants (a0kit's SI set)
C = a0kit.C
G_SI = a0kit.G
MPC = a0kit.MPC
MSUN = a0kit.MSUN
GYR = 3.15576e16
G_U = G_SI * MSUN * GYR ** 2 / MPC ** 3          # Mpc^3 Msun^-1 Gyr^-2
FOOT = a0kit.footings()
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))
X14 = json.load(open(REPO / 'rebuild_2026_10_22/X14_caustic_completion/x14_caustic_completion_results.json'))
MU_KIDS = {'canonical': 1.00, 'alt': 0.765}
MU_SPARC = {'canonical': 7.08, 'alt': 5.62}
MU_SATURN = 6.22e3
NEED_W2 = {'canonical': 59.49, 'alt': 59.50}
SHARE = 5.41


def setting(f):
    s = KD1['footings'][f]['setting']
    b1 = KD1['footings'][f]['B1']
    h = s['h']
    return dict(h=h, Om=(s['omega_b'] + s['omega_d']) / h ** 2, Od=s['omega_d'] / h ** 2,
                Ob=s['omega_b'] / h ** 2, Or=b1['Omega_r'], I0=s['I0_Mpc-2'],
                muB1a=b1['mu_B1a'], muB1b=b1['mu_B1b'])


def w_of(mu, z, I0):
    x = I0 * (1 + z) ** 3 / (4 * mu ** 2)
    return x / (1 + x)


# ---------------------------------------------------------------- the shell integrator (K1-W2)
class Bg:
    def __init__(self, Om, Or, h):
        self.Om, self.Or, self.OL = Om, Or, 1 - Om - Or
        self.H0 = 100 * h * 1e3 / MPC * GYR             # 1/Gyr
        self.rho_c0 = 3 * self.H0 ** 2 / (8 * math.pi * G_U)  # Msun / Mpc^3

    def H(self, a):
        return self.H0 * math.sqrt(self.Om / a ** 3 + self.Or / a ** 4 + self.OL)

    def addot_over_a(self, a):
        return -self.H0 ** 2 * (0.5 * self.Om / a ** 3 + self.Or / a ** 4 - self.OL)


def shell_turns(bg, x, Mb, a_i=1 / 11., t_ramp=1.0, self_grav=False, Mbg=None):
    """Does the shell of comoving Lagrangian radius x turn around (v <= 0) before a = 1?
    Clock perturbation not self-gravitating (TPA1): r'' = -G Mb(t)/r^2 + (a''/a) r.
    self_grav=True (MUTATE M1): the shell feels its whole Lagrangian mass: r'' = -G (Mb(t) + Mbg)/r^2 + (OL part) r."""
    r0 = a_i * x
    y0 = [a_i, r0, bg.H(a_i) * r0]

    def mb(t):
        if t_ramp <= 0:
            return Mb
        return Mb * min(1.0, t / t_ramp)

    def rhs(t, y):
        a, r, v = y
        if self_grav:
            acc = -G_U * (mb(t) + Mbg) / r ** 2 + bg.H0 ** 2 * bg.OL * r - bg.H0 ** 2 * bg.Or / a ** 4 * r
        else:
            acc = -G_U * mb(t) / r ** 2 + bg.addot_over_a(a) * r
        return [a * bg.H(a), v, acc]

    def ev_turn(t, y):
        return y[2]
    ev_turn.terminal = True
    ev_turn.direction = -1

    def ev_end(t, y):
        return y[0] - 1.0
    ev_end.terminal = True
    ev_end.direction = 1

    sol = solve_ivp(rhs, (0, 40.0), y0, method='DOP853', rtol=1e-10, atol=1e-14,
                    events=[ev_turn, ev_end])
    turned = len(sol.t_events[0]) > 0
    return turned, sol


def x_turnaround(bg, Mb, **kw):
    """Largest Lagrangian x (Mpc) whose shell has turned around by a = 1 (bisection in log x)."""
    lo, hi = 1e-4, 50.0
    t_lo, _ = shell_turns(bg, lo, Mb, **kw)
    t_hi, _ = shell_turns(bg, hi, Mb, **kw)
    if not t_lo:
        return 0.0
    if t_hi:
        return float('inf')
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if shell_turns(bg, mid, Mb, **kw)[0]:
            lo = mid
        else:
            hi = mid
        if hi / lo - 1 < 1e-7:
            break
    return math.sqrt(lo * hi)


def Q_ta_over_Mb(bg, Od, Mb, **kw):
    x = x_turnaround(bg, Mb, **kw)
    if not np.isfinite(x):
        return float('inf'), x
    rho_d0 = Od * bg.rho_c0
    return rho_d0 * 4 * math.pi / 3 * x ** 3 / Mb if Mb > 0 else 0.0, x


# ---------------------------------------------------------------- known answers
res = {'lane': 'SLR2a', 'part': 'K1', 'mutate': MUTATE,
       'header': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.'}
out('SLR2a K1: the clock past the fold. ' + res['header'])
out(f'footings a0 (a0kit): {FOOT}')
ka = {}

# KA1: Mb = 0 keeps the shell on the Hubble flow
s = setting('canonical')
bg = Bg(s['Om'], s['Or'], s['h'])
_, sol = shell_turns(bg, 1.0, 0.0)
a_end, r_end = sol.y[0, -1], sol.y[1, -1]
ka1 = abs(r_end / (a_end * 1.0) - 1)
ka['KA1'] = dict(value=ka1, line=1e-6, ok=bool(ka1 <= 1e-6 and abs(a_end - 1) < 1e-8))
out(f'KA1 Hubble flow, Mb = 0: |r/(a x) - 1| = {ka1:.2e} at a = {a_end:.8f} (line 1e-6): {"PASS" if ka["KA1"]["ok"] else "FAIL"}')

# KA2: EdS self-gravitating top hat, growing mode; turnaround at delta_lin = 1.0624
eds = Bg(1.0, 0.0, 0.7)
a_i, d_i = 1e-4, 1e-3
H_i = eds.H(a_i)
t_i = 2 / (3 * H_i)
r_i = 1.0
M_enc = 4 * math.pi / 3 * (3 * H_i ** 2 / (8 * math.pi * G_U)) * r_i ** 3 * (1 + d_i)
sol2 = solve_ivp(lambda t, y: [y[1], -G_U * M_enc / y[0] ** 2], (t_i, t_i * 1e8),
                 [r_i, H_i * r_i * (1 - d_i / 3)], method='DOP853', rtol=1e-12, atol=1e-16,
                 events=[(lambda t, y: y[1])])
t_ta = sol2.t_events[0][0]
dlin = d_i * (t_ta / t_i) ** (2 / 3)
exact = 0.6 * (3 * math.pi / 4) ** (2 / 3)
ka2 = abs(dlin / exact - 1)
ka['KA2'] = dict(delta_lin=dlin, exact=exact, rel=ka2, line=3e-3, ok=bool(ka2 <= 3e-3))
out(f'KA2 EdS top hat: delta_lin at turnaround {dlin:.5f} vs {exact:.5f} (rel {ka2:.1e}, line 3e-3): {"PASS" if ka["KA2"]["ok"] else "FAIL"}')

# KA3: scale-free
q9, _ = Q_ta_over_Mb(bg, s['Od'], 1e9)
q11, _ = Q_ta_over_Mb(bg, s['Od'], 1e11)
q12, _ = Q_ta_over_Mb(bg, s['Od'], 1e12)
ka3 = max(abs(q9 / q11 - 1), abs(q12 / q11 - 1))
ka['KA3'] = dict(q=[q9, q11, q12], rel=ka3, line=1e-3, ok=bool(ka3 <= 1e-3))
out(f'KA3 scale-free Q_ta/M_b at 1e9 / 1e11 / 1e12: {q9:.5f} / {q11:.5f} / {q12:.5f} (max rel {ka3:.1e}): {"PASS" if ka["KA3"]["ok"] else "FAIL"}')

# KA4: w(z 3400) = 0.01 at mu_B1a
for f in FOOT:
    sf = setting(f)
    wv = w_of(sf['muB1a'], 3400, sf['I0'])
    ka[f'KA4_{f}'] = dict(w=wv, ok=bool(abs(wv / 0.01 - 1) <= 1e-5))
    out(f'KA4 {f}: w(z 3400) at mu_B1a {sf["muB1a"]:.3f} = {wv:.8f}: {"PASS" if ka[f"KA4_{f}"]["ok"] else "FAIL"}')
res['known_answers'] = ka
res['all_known_answers_pass'] = all(v['ok'] for v in ka.values())

# ---------------------------------------------------------------- per footing screen
res['footings'] = {}
for f in FOOT:
    sf = setting(f)
    bg = Bg(sf['Om'], sf['Or'], sf['h'])
    a0 = FOOT[f]
    R = {}
    out('')
    out(f'=== footing {f}: a0 {a0:.4e} m/s^2; h {sf["h"]:.4f}, Omega_m {sf["Om"]:.4f}, Omega_d/Omega_b {sf["Od"]/sf["Ob"]:.3f}')

    # W1: the constant conflict (untouched by any completion acting at or behind folds)
    W1 = dict(mu_B1a=sf['muB1a'], mu_B1b=sf['muB1b'], mu_KiDS=MU_KIDS[f], mu_SPARC=MU_SPARC[f], mu_Saturn=MU_SATURN,
              gap_z3400_vs_KiDS=sf['muB1a'] / MU_KIDS[f], gap_BBN_vs_KiDS=sf['muB1b'] / MU_KIDS[f],
              gap_BBN_vs_SPARC=sf['muB1b'] / MU_SPARC[f], gap_BBN_vs_Saturn=sf['muB1b'] / MU_SATURN,
              w_z3400_at_KiDS=w_of(MU_KIDS[f], 3400, sf['I0']))
    R['W1'] = W1
    out(f'W1 conflict: early mu >= {sf["muB1a"]:.2f} (z 3400) / {sf["muB1b"]:.4g} (BBN) vs KiDS <= {MU_KIDS[f]}: '
        f'gaps x{W1["gap_z3400_vs_KiDS"]:.0f} / x{W1["gap_BBN_vs_KiDS"]:.3g}; at the KiDS ceiling w(z 3400) = {W1["w_z3400_at_KiDS"]:.4f}')

    # (b) X14's C1 window
    bmin = X14['classes']['C1']['FT_window']['beta_min_conservative(M-1=x)'][f]
    bmax01 = X14['classes']['C1']['FT_window']['beta_max']['mu_0.1']
    mu_win = 0.1 * math.sqrt(bmax01 / bmin)
    bwin = dict(beta_min=bmin, beta_max_at_0p1=bmax01, mu_window_max=mu_win,
                w_z3400_at_mu_window_max=w_of(mu_win, 3400, sf['I0']),
                w_z1090_at_mu_window_max=w_of(mu_win, 1090, sf['I0']),
                beta_min_over_beta_max_at_muB1a=bmin / (bmax01 * (0.1 / sf['muB1a']) ** 2),
                beta_min_over_beta_max_at_muB1b=bmin / (bmax01 * (0.1 / sf['muB1b']) ** 2))
    cA = X14['classes']['C1']['FT_window']['c_A_at_beta_max_mu0.1_km_s'][f]
    bwin['c_A_km_s'] = [min(cA), max(cA)]
    bwin['Bullet_Mach_at_4500'] = [4500 / max(cA), 4500 / min(cA)]
    R['b_window'] = bwin
    out(f'(b) C1 window non-empty only for mu <= {mu_win:.4f} per Mpc; there w(z 3400) = {bwin["w_z3400_at_mu_window_max"]:.5f}, '
        f'w(z 1090) = {bwin["w_z1090_at_mu_window_max"]:.5f} (H2 line 0.01)')
    out(f'    at mu_B1a beta_min/beta_max = {bwin["beta_min_over_beta_max_at_muB1a"]:.3g}; at mu_B1b {bwin["beta_min_over_beta_max_at_muB1b"]:.3g}')
    out(f'    H11: c_A {min(cA):.0f}-{max(cA):.0f} km/s at the window top, Bullet Mach {bwin["Bullet_Mach_at_4500"][0]:.1f}-{bwin["Bullet_Mach_at_4500"][1]:.1f}')

    # W2: turnaround charge bound (law-dominated regime)
    Mb = 1e11
    if not MUTATE:
        q_ramp, x_ramp = Q_ta_over_Mb(bg, sf['Od'], Mb, t_ramp=1.0)
        q_inst, x_inst = Q_ta_over_Mb(bg, sf['Od'], Mb, t_ramp=0.0)
        W2 = dict(Q_ta_over_Mb_ramp=q_ramp, x_ta_ramp_Mpc_at_1e11=x_ramp, Q_ta_over_Mb_instant=q_inst,
                  x_ta_instant_Mpc_at_1e11=x_inst, record_COL1_with_law=1.06, record_VSH1_settled=1.4,
                  fair_share=SHARE, need=NEED_W2[f], short_factor_bound=NEED_W2[f] / max(q_ramp, q_inst),
                  short_factor_fair_share=NEED_W2[f] / SHARE, Fb_needed=SHARE / NEED_W2[f])
        out(f'W2 bound (clock perturbation not self-gravitating, no law self-force): Q_ta/M_b = {q_ramp:.4f} (1 Gyr ramp), '
            f'{q_inst:.4f} (at once); x_ta(1e11) = {x_ramp:.4f} / {x_inst:.4f} Mpc')
        out(f'    record with the law (COL1 A4) 1.06; settled (VSH1) 1.4; need {NEED_W2[f]}: short x{W2["short_factor_bound"]:.1f} at the bound; '
            f'fair-share ceiling {SHARE} short x{W2["short_factor_fair_share"]:.2f} (needs F_b <= {W2["Fb_needed"]:.4f})')
    else:
        # M1: clock self-gravity on. The shell feels its whole Lagrangian matter mass plus M_b (ordinary spherical
        # collapse around a point mass), instead of the background tidal field plus M_b.
        rho_m0 = sf['Om'] * bg.rho_c0

        def turns_full(x):
            Mbg = 4 * math.pi / 3 * rho_m0 * x ** 3
            return shell_turns(bg, x, Mb, t_ramp=1.0, self_grav=True, Mbg=Mbg)[0]
        lo, hi = 1e-4, 50.0
        if turns_full(lo) and not turns_full(hi):
            for _ in range(60):
                mid = math.sqrt(lo * hi)
                if turns_full(mid):
                    lo = mid
                else:
                    hi = mid
                if hi / lo - 1 < 1e-7:
                    break
        xm = math.sqrt(lo * hi)
        q_m1 = sf['Od'] * bg.rho_c0 * 4 * math.pi / 3 * xm ** 3 / Mb
        # M2: Mb = 0 -> no shell turns around
        t_m2, _ = shell_turns(bg, 0.5, 0.0)
        q_base, _ = Q_ta_over_Mb(bg, sf['Od'], Mb, t_ramp=1.0)
        W2 = dict(M1_self_gravity_Q_ta_over_Mb=q_m1, base=q_base, M1_bites=bool(q_m1 >= 2 * q_base),
                  M2_Mb0_turns=bool(t_m2), M2_bites=bool(not t_m2))
        out(f'MUTATE M1 (self-gravity on): Q_ta/M_b = {q_m1:.3f} vs base {q_base:.4f}: bites {W2["M1_bites"]}')
        out(f'MUTATE M2 (M_b = 0): any turnaround {t_m2}: bites {W2["M2_bites"]}')
    R['W2'] = W2

    # W3
    pc = MPC / 1e6
    cap_1pc = a0 * pc ** 2 / G_SI / MSUN
    Ns = {f'{m:.3g}': C ** 4 / (4 * G_SI * m * MSUN * a0) for m in (1e4, 1e6, 10 ** 7.7)}
    R['W3'] = dict(cap_inside_1pc_Msun=cap_1pc, Ns_needed_a2=Ns)
    out(f'W3: cap inside 1 pc = {cap_1pc:.0f} Msun (QSG3 671 / 815); (a2) streams needed for a hole: '
        + ', '.join(f'{k} Msun: {v:.2e}' for k, v in Ns.items()))
    res['footings'][f] = R

# ---------------------------------------------------------------- labels (rule: FROZEN_CRITERIA section 4)
if not MUTATE:
    lab = {}
    for f in FOOT:
        R = res['footings'][f]
        W2b = R['W2']
        lab[f] = {
            'K1(a1) multi-stream, shared law sector':
                f'FAILS AT W1 (no mu meets both H3, mu >= {R["W1"]["mu_B1b"]:.3g}, and H9 in a held well, mu <= {MU_KIDS[f]}: '
                f'gap x{R["W1"]["gap_BBN_vs_KiDS"]:.2g}; in unheld multi-stream galaxies the law is absent and W2 decides H9), W2 '
                f'(turned-around charge <= {max(W2b["Q_ta_over_Mb_ramp"], W2b["Q_ta_over_Mb_instant"]):.2f} M_b law-dominated, '
                f'<= {SHARE} fair share, need {NEED_W2[f]}), W3 (cap unchanged). H11 kept.',
            'K1(a2) multi-stream, one action copy per stream':
                f'FAILS AT H8 (O1 K6: law floor x = N - 1, +0.15 dex at N = 2), W1 (as a1), W2 (as a1), W3 '
                f'(needs {R["W3"]["Ns_needed_a2"]["1e+06"]:.1e} streams for a 1e6 Msun hole).',
            'K1(b) regularising beta term (X14 C1)':
                f'FAILS AT H2 (the window needs mu <= {R["b_window"]["mu_window_max"]:.3f}, where w(z 3400) = '
                f'{R["b_window"]["w_z3400_at_mu_window_max"]:.4f}; at mu_B1a beta_min/beta_max = '
                f'{R["b_window"]["beta_min_over_beta_max_at_muB1a"]:.2e}), H11 (Mach {R["b_window"]["Bullet_Mach_at_4500"][0]:.1f}-'
                f'{R["b_window"]["Bullet_Mach_at_4500"][1]:.1f}, single-valued clock), W1, W2, W3.',
            'K1(c) dissipative completion (cite VSH1, QSG4 E2)':
                'FAILS AT H11 (single-valued viscous clock; record Mach 5-27), W1 (untouched), W2 (VSH1 1.4 M_b settled, '
                '1.1-3.5 % of the halo), W3 (QSG4 E2: the cap is a theorem of W, not of the flow).',
        }
    res['labels'] = lab
    out('')
    out('LABELS (K1, per footing)')
    for f in FOOT:
        for k, v in lab[f].items():
            out(f'  [{f}] {k}: {v}')

res['runtime_s'] = time.time() - T0
out('')
out(f'all known answers pass: {res["all_known_answers_pass"]}; runtime {res["runtime_s"]:.1f} s')
stem = 'slr2a_k1_MUTATE' if MUTATE else 'slr2a_k1'
(HERE / f'{stem}.json').write_text(json.dumps(res, indent=1, default=float))
(HERE / f'{stem}.out').write_text('\n'.join(LINES) + '\n')
