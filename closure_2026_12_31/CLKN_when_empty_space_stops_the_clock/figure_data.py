"""CLKN figure, the numbers.  Nothing new is computed: the programs of ECS1 (cold matter) and ECS3 (light) are called as they stand.
(a) flat space: the slice that hangs on one event, t(r) = Int_0^r C ds/sqrt(s^4 + C^2), C = (T/A0)^2;  (b) the rate of the clock at the centre
against the time far away: an even ball that becomes an ordinary hole (ECS1, b = 10), and round light whose end is seen from far (ECS3, case A, shift 0.20)."""
import sys, json, os
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import quad
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H)
sys.path[:0] = [os.path.join(UP, 'ECS1_even_clock_at_singular_places'), os.path.join(UP, 'ECS3_the_clock_in_a_collapse_of_light')]
out = {}
# (a)
A0 = quad(lambda s: 1/np.sqrt(s**4+1), 0, 1)[0]+quad(lambda u: 1/np.sqrt(1+u**4), 0, 1)[0]
out['A0'] = A0
r = np.concatenate([[0], np.geomspace(1e-3, 6, 400)])
def hang(T):
    C = (T/A0)**2; f = [0.0]
    for a, b in zip(r[:-1], r[1:]): f.append(f[-1]+quad(lambda s: C/np.sqrt(s**4+C*C), a, b)[0])
    return f
out['r'] = list(r); out['hang'] = {str(T): hang(T) for T in (1, 2, 3)}
# (b) the hole
import ecs1_core as E
cl = E.Cloud(None, 10.0)
def T_of(dc):
    q = E.finish(cl, E.from_centre(cl, dc)); return q['T'] if q['ok'] else None
last = 1.663045748                                     # the centre's time left on the last slice, as ecs1_known.out prints it
taus = np.concatenate([np.linspace(11.5, 2.0, 40)-last, np.geomspace(0.3, 1e-7, 60)])
pts = []
for q in taus:
    h = 1e-4*q; a, b = T_of(-(last+q+h)), T_of(-(last+q-h))
    if a is None or b is None: continue
    pts.append((0.5*(a+b), 2*h/(b-a)))
out['hole'] = sorted(pts)
# (b) the light
import ecs3_caseA as L
from ecs3_lib import s_light
c = L.CaseA(0.2); cn = c.S.cone(); X = np.exp(cn[0][0]); n = cn[0][1]/X**2
c.X, c.n, c.s, c.Tp = X, n, s_light(c.muc/X, n*n), c.S.T(X, n)
sol = c.before(44.0, clock=True); rows = []
for q in np.concatenate([np.linspace(0.02, 6, 120), np.linspace(6.2, 22, 60)]):
    Xq, nq, C, T, dT, V = c.at(sol, q); rows.append((T/c.M, np.exp(-c.r1['xH']-q)/dT, (c.Tp-T)/c.M))
out['light'] = rows; out['light_Tp'] = c.Tp/c.M; out['light_power'] = c.s
json.dump(out, open(os.path.join(H, 'figure_data.json'), 'w'))
print('A0 = %.10f' % A0)
h = np.array(out['hole']); print('hole: %d points, T from %.2f to %.2f, rate from %.4f to %.3e; falls by e in T = %.4f near the end' % (len(h), h[0, 0], h[-1, 0], h[0, 1], h[-1, 1], (h[-1, 0]-h[-12, 0])/np.log(h[-12, 1]/h[-1, 1])))
g = np.array(rows); print('light: T_p = %.5f, power %.6f; T from %.2f, rate from %.4f to %.3e' % (out['light_Tp'], c.s, g[0, 0], g[0, 1], g[-1, 1]))
for want in (0.5, 2, 8, 12):                             # against the lines ecs3_caseA.out prints at L = 0.5, 2, 8, 12
    Xq, nq, C, T, dT, V = c.at(sol, want); print('   L %4.1f  (T_p - T)/M %.6e  rate %.8f' % (want, (c.Tp-T)/c.M, np.exp(-c.r1['xH']-want)/dT))
