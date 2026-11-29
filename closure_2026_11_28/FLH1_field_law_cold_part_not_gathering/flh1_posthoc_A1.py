#!/usr/bin/env python3
"""FLH1 amendment A1 (POST HOC, reported only): the test-field cold mass inside R_k counting shells that turned around
OUTSIDE R_k and fall back through it (the frozen B2 counts only r_ta <= R_k, a lower bound that turned out uninformative).

Each shell of the (non-self-gravitating) cold part falls in the free a0-law field of M_b (as frozen B2, from z 10); after
its turnaround it moves on a radial orbit in the fixed law potential (background terms dropped after turnaround; stated
as a limit) with apocentre r_ta, bouncing through the centre. Two readings at the cell's epoch:
  snapshot: the shell is inside R_k at t_end (phase from the orbit);  phase-mixed: the fraction of the radial period inside R_k.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.
Run: nice -n 19 python3 flh1_posthoc_A1.py -> flh1_posthoc_A1.out / .json
"""
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp, cumulative_trapezoid

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
T0 = time.time()
LOG = []


def out(s=''):
    LOG.append(s)
    print(s, flush=True)


G = 6.67430e-11
MSUN = 1.988409870698051e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
GYR = 3.15576e16
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FLINE = {'canonical': 0.345, 'alt': 0.215}
G_U = G * MSUN * GYR ** 2 / MPC ** 3
RR = json.load(open(REPO / 'closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json'))['rows']
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))['footings']


class Bg:
    def __init__(self, f):
        s, b1 = KD1[f]['setting'], KD1[f]['B1']
        self.h = s['h']
        self.Om = (s['omega_b'] + s['omega_d']) / self.h ** 2
        self.Od = s['omega_d'] / self.h ** 2
        self.Or = b1['Omega_r']
        self.OL = 1 - self.Om - self.Or
        self.H0 = 100 * self.h * 1e3 / MPC * GYR
        self.rho_c0 = 3 * self.H0 ** 2 / (8 * math.pi * G_U)

    def H(self, a):
        return self.H0 * math.sqrt(self.Om / a ** 3 + self.Or / a ** 4 + self.OL)

    def addot(self, a):
        return -self.H0 ** 2 * (0.5 * self.Om / a ** 3 + self.Or / a ** 4 - self.OL)


def t_of_a(bg, a_end, a_i=1 / 11.):
    sol = solve_ivp(lambda tt, y: [y[0] * bg.H(y[0])], (0, 40), [a_i], rtol=1e-11, atol=1e-14,
                    events=[lambda tt, y: y[0] - a_end])
    return sol.t_events[0][0]


def shell(bg, xx, Mb, a0U, t_ramp, a_end, a_i=1 / 11.):
    r0 = a_i * xx

    def rhs(tt, y):
        a, r, vv = y
        m = Mb if t_ramp <= 0 else Mb * min(1.0, tt / t_ramp)
        gn = G_U * m / r ** 2
        return [a * bg.H(a), vv, -0.5 * (gn + math.sqrt(gn * gn + 4 * gn * a0U)) + bg.addot(a) * r]

    def ev_turn(tt, y):
        return y[2]
    ev_turn.terminal, ev_turn.direction = True, -1

    def ev_end(tt, y):
        return y[0] - a_end
    ev_end.terminal, ev_end.direction = True, 1
    sol = solve_ivp(rhs, (0, 40.0), [a_i, r0, bg.H(a_i) * r0], method='DOP853', rtol=1e-9, atol=1e-14,
                    events=[ev_turn, ev_end])
    if len(sol.t_events[0]):
        return sol.t_events[0][0], sol.y_events[0][0][1]
    return None, None


res = {'lane': 'FLH1', 'amendment': 'A1 POST HOC, reported only', 'cells': {}}
for f in A0:
    bg = Bg(f)
    a0U = A0[f] * GYR ** 2 / MPC
    for z in ('0.0', '0.3'):
        a_end = 1 / (1 + float(z))
        t_end = t_of_a(bg, a_end)
        for m in ('9.4', '10.45', '11.5'):
            Mb = 10 ** float(m)
            rM = math.sqrt(G_U * Mb / a0U)                       # Mpc
            # potential of the law (Mpc^2/Gyr^2) on a log grid in r
            rg = np.logspace(math.log10(rM * 1e-5), math.log10(rM * 1e5), 200001)
            gn = G_U * Mb / rg ** 2
            gg = 0.5 * (gn + np.sqrt(gn ** 2 + 4 * gn * a0U))
            Phi = cumulative_trapezoid(gg, rg, initial=0.0)       # Phi(r) - Phi(r_min)

            def dPhi(r1, r2):                                       # Phi(r2) - Phi(r1)
                return np.interp(r2, rg, Phi) - np.interp(r1, rg, Phi)

            def t_from_apo(ra, r):
                # int_r^ra dr'/sqrt(2 (Phi(ra) - Phi(r'))), with r' = ra - w^2
                wmax = math.sqrt(max(ra - r, 0.0))
                ga = float(np.interp(ra, rg, gg))

                def f_(w):
                    if w <= 0:
                        return 2 / math.sqrt(2 * ga)
                    dp = dPhi(ra - w * w, ra)
                    lin = ga * w * w                     # round-off guard near the apocentre
                    if dp < 0.5 * lin:
                        dp = lin
                    return 2 * w / math.sqrt(2 * dp)
                return quad(f_, 0.0, wmax, limit=200)[0]

            for rl, tr in (('ramp', 1.0), ('once', 0.0)):
                xs = np.logspace(-3, math.log10(30.0), 500)
                recs = []
                for xx in xs:
                    tt, ra = shell(bg, xx, Mb, a0U, tr, a_end)
                    if tt is None:
                        break
                    recs.append((xx, tt, ra))
                for k in (2, 3):
                    r = RR[f'{f}|z{z}|k{k}|{m}']
                    Rk = r['R_k_kpc'] / 1e3
                    m_snap = m_mix = 0.0
                    for i, (xx, tt, ra) in enumerate(recs):
                        x_lo = xs[i - 1] if i else 0.0
                        dM = bg.Od * bg.rho_c0 * 4 * math.pi / 3 * (xx ** 3 - x_lo ** 3)
                        if ra <= Rk:
                            m_snap += dM
                            m_mix += dM
                            continue
                        tf = t_from_apo(ra, rg[0] * 10)
                        tR = t_from_apo(ra, Rk)
                        tau = (t_end - tt) % (2 * tf)
                        ph = min(tau, 2 * tf - tau)
                        if ph >= tR:
                            m_snap += dM
                        m_mix += dM * (1 - tR / tf)
                    dem = r['demand']
                    c = dict(snapshot=m_snap / Mb / dem, phase_mixed=m_mix / Mb / dem, n_shells_turned=len(recs))
                    res['cells'][f'{f}|z{z}|k{k}|{m}|{rl}'] = c
                    out(f"[{f}] z{z} k{k} {m} {rl}: test field in the free law, inside R_k / demand: snapshot {c['snapshot']:.3f}, "
                        f"phase-mixed {c['phase_mixed']:.3f} (line {FLINE[f]}); shells turned {len(recs)} of 500")
for f in A0:
    for rl in ('ramp', 'once'):
        ks = [k for k in res['cells'] if k.startswith(f + '|') and k.endswith(rl)]
        for rd in ('snapshot', 'phase_mixed'):
            vals = [res['cells'][k][rd] for k in ks]
            npass = sum(v <= FLINE[f] for v in vals)
            out(f"[{f}] {rl} {rd}: {min(vals):.3f}-{max(vals):.3f}, passes {FLINE[f]} in {npass}/12")
            res[f'{f}|{rl}|{rd}'] = dict(range=[min(vals), max(vals)], passes=f'{npass}/12')
res['seconds'] = round(time.time() - T0, 1)
out(f"seconds {res['seconds']}")
res['log'] = LOG
(HERE / 'flh1_posthoc_A1.out').write_text('\n'.join(LOG) + '\n')
(HERE / 'flh1_posthoc_A1.json').write_text(json.dumps(res, indent=1))
