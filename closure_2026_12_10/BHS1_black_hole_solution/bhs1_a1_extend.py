"""BHS1 A1: continue the two runs that were regular at r_C/1e3 (F = 5.62, 10; f_w = 1) inward to r = 1e-8 r_M."""
import json, numpy as np
from scipy.integrate import solve_ivp
src = open('bhs1_a1_scan.py').read().split('res = []')[0]
ns = {}; exec(src, ns)
out = []
for F in [10**0.75, 10.0]:
    rC = (2*np.pi*F)**2/2; r0 = max(30.0, 20*rC)
    w0 = 4*np.pi*F/ns['dm_law'](r0)
    s = solve_ivp(ns['rhs'], (r0, 1e-8), [1/(1 + ns['g_law'](r0)), w0**2], args=(F,), method='Radau', rtol=1e-9, atol=1e-30,
                  events=[ns['ev_u'], ns['ev_sat']])
    rr, tau, u = s.t, s.y[0], s.y[1]
    out.append({'F': F, 'r_C': rC, 'status': s.status, 'message': s.message, 'r_stop [r_M]': float(rr[-1]),
                'p_stop': float(1 - tau[-1]), 'saturation event': [float(x) for x in s.t_events[1]],
                'w^2 r at stop': float(u[-1]*rr[-1])})
    print(out[-1], flush=True)
json.dump(out, open('bhs1_a1_extend.json', 'w'), indent=1)
