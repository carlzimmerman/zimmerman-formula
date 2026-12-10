"""BHS1 A1: global static profiles of action (A)'s weak-field clock + metric system, point mass, mu_K = 0.
Units G = M = a0 = 1 (r in r_M = sqrt(GM/a0), speeds in v_f = (G M a0)^{1/4}).  From bhs1_a1_weak.out:
  metric   Phi' = (1 + m)/r^2            (m = 4 pi r^2 P = P flux = enclosed phantom mass)
  clock    m'   = 4 pi F / w             (w Ecal = C, F = -C > 0 inflow; F/w = phantom charge carried by the clock)
  accel    E'   = sigma,  p = m/r^2 = sigma/(1 + sigma) < 1   (P saturates at a0/K)
  flow     (w^2/2)' = sigma - Phi'        (E = Phi + w^2/2)
State (tau, u) with tau = 1 - p = 1/(1 + sigma) (no cancellation), u = w^2:
  tau' = (2 r (1 - tau) - 4 pi F/w)/r^2 ,   u' = 2 [(1 - tau)/tau - 1/r^2 - (1 - tau)]
Launch on the law branch at r0 (tau = 1/(1 + g_law), w = f_w 4 pi F/m_law'), integrate inward.
Outcomes: regular to r_end / P saturates (tau -> 0: clock acceleration -> infinity) / w -> 0 (clock turns).
'free fall reached' = w^2 r >= 1 (half the Painleve value 2/r).  BHS1_A1_MUTATE=1: unbounded J' (sigma = p, M1).
"""
import os, json, numpy as np
from scipy.integrate import solve_ivp
MUT = os.environ.get('BHS1_A1_MUTATE') == '1'
def g_law(r):
    y = 1/r**2; return (y + np.sqrt(y*y + 4*y))/2
def m_law(r): return g_law(r)*r**2 - 1
def dm_law(r):   # analytic: m = g r^2 - 1, g' from g^2 = y (1 + g), y = r^-2
    y = 1/r**2; g = g_law(r); dy = -2/r**3; dg = dy*(1 + g)/(2*g - y)
    return dg*r**2 + 2*g*r
def rhs(r, s, F):
    tau, u = s
    w = np.sqrt(max(u, 1e-300))
    p = 1 - tau
    if MUT:   # sigma = p (no saturation); tau still 1 - p
        sigma = p
    else:     # odd law: p = sigma/(1 + |sigma|)  ->  sigma = p/(1 - |p|)
        sigma = p/(1 - abs(p))
    return [(2*r*(1 - tau) - 4*np.pi*F/w)/r**2, 2*(sigma - 1/r**2 - (1 - tau))]
def ev_sat(r, s, F): return min(s[0], 2 - s[0]) - 1e-7   # |p| within 1e-7 of 1
ev_sat.terminal = True
def ev_u(r, s, F): return s[1]
ev_u.terminal = True
def ev_free(r, s, F): return s[1]*r - 1.0
ev_free.terminal = False
res = []
for F in np.logspace(-2, 1, 13):
    rC = (2*np.pi*F)**2/2                  # where the law-branch inflow speed 2 pi F/r meets free fall sqrt(2/r)
    r0 = max(30.0, 20*rC) if rC > 1 else 20*rC
    rend = rC*1e-3
    for fw in [0.9, 0.99, 1.0, 1.01, 1.1]:
        w0 = fw*4*np.pi*F/dm_law(r0)
        s0 = [1/(1 + g_law(r0)), w0**2]
        evs = [ev_u, ev_free] + ([] if MUT else [ev_sat])
        s = solve_ivp(rhs, (r0, rend), s0, args=(F,), method='Radau', rtol=1e-9, atol=1e-30, events=evs)
        rr, tau, u = s.t, s.y[0], s.y[1]
        if s.status == 0: outcome = 'regular to r_C/1e3'
        elif len(s.t_events[0]): outcome = 'w -> 0 (clock turns)'
        elif (not MUT) and len(s.t_events[2]): outcome = ('P saturates at p = +1' if tau[-1] < 1 else 'P saturates at p = -1')
        else: outcome = 'solver: ' + s.message
        rfree = float(s.t_events[1][0]) if len(s.t_events[1]) else None
        g = 1/rr**2 + (1 - tau)
        pp = 1 - tau
        sigma = pp/(1 - np.abs(pp)) if not MUT else pp
        dev = np.abs(sigma - g)/g
        isig = np.where(sigma <= 0)[0]
        res.append({'F': float(F), 'f_w': fw, 'r0': float(r0), 'r_C': float(rC), 'r_stop/r_C': float(rr[-1]/rC),
                    'r(sigma = 0)/r_C': float(rr[isig[0]]/rC) if len(isig) else None, 'outcome': outcome, 'r_stop': float(rr[-1]), 'r_free': rfree,
                    'w_stop': float(np.sqrt(max(u[-1], 0))), 'tau_stop': float(tau[-1]),
                    'law dev at r >= 3 r_C': float(dev[rr >= 3*rC].max()) if np.any(rr >= 3*rC) else None,
                    'p_stop': float(1 - tau[-1]), 'w^2 r at stop (Painleve = 2)': float(u[-1]*rr[-1]),
                    'predicted r_C = (2 pi F)^2/2': float((2*np.pi*F)**2/2)})
        print({k: (float('%.4g' % v) if isinstance(v, float) else v) for k, v in res[-1].items()}, flush=True)
from collections import Counter
print('MUTATE' if MUT else 'frozen system', Counter(x['outcome'] for x in res))
json.dump(res, open('bhs1_a1_scan_MUTATE.json' if MUT else 'bhs1_a1_scan.json', 'w'), indent=1, default=str)
