"""TRN1B inherit.py: what the runs of flat_b say about inherited turning; writes inherited.json for drives.py. Also a count by hand: charge that ends inside the last ring fell in first, and keeps its turning."""
import json, os, re
import numpy as np
from flat import Disc, solve, round_g, lawg, A, G, EPS
H = os.path.dirname(os.path.abspath(__file__)); FC = 5.41; H0 = 67.4e-3; OM = .0224*(1+FC)/.674**2
X = np.array([.25, .5, .75, 1, 1.5, 2, 3, 4]); R = {}
for l in open(H+'/flat_b_runs.txt'):
    k, v = l.rstrip('\n').split('\t'); g = lambda n: np.array([float(x) for x in re.search(r' %s=(\S+)' % n, v).group(1).split(',')]); R[k] = dict(b=g('b'), bh=g('bhigh'), V=g('V'), n=g('bits'), lam=float(g('measured')[0]), Lz=float(g('Lz')[0]), share=float(g('share')[0]), stren=float(g('strength')[0]))
def hand(M, foot, lam):
    d = Disc(M, 1.); V = solve(d, foot)['V_L']; L = d.RL; Mc = V*V*L/G-M; M0 = 20*M*(1+FC)/FC; J = lambda m: (lambda h: 2**.5*lam*m*np.sqrt(G*m*np.cbrt(G*m/(100*h*h))))(H0*np.sqrt(OM*(M0/m)**3+1-OM)); m = Mc*(1+FC)/FC; j = (J(1.001*m)-J(.999*m))/(.002*m); return j/(L*V), 1.5*j/(L*V)
print('run | measured spin | b near the plane at 0.25 0.5 0.75 1 1.5 2 3 4 last rings | b higher up (0.3 to 1 radius) over b near the plane, at 1 | bits in the ring | pull shape: share flat, strength | V at the last ring')
for k, r in R.items(): print('%-34s %.4f | %s | %.2f | %.0f | %.3f %.3f | %.1f' % (k, r['lam'], ' '.join('%+.3f' % x for x in r['b']), r['bh'][3]/r['b'][3] if abs(r['b'][3]) > .01 else np.nan, r['n'][3], r['share'], r['stren'], r['V'][3]))
print('\nspeed lost at the last ring, dex: run with spin against run without | round formula at that b | flat field at that b (b out to the last ring as run) | by hand: b mean, b in the plane')
out = {}
for f in A:
    q = []
    for M in (3e9, 3e10):
        for lam in (.035, .07):
            k, k0 = '%.0e|%s|%g|' % (M, f, lam), '%.0e|%s|0|' % (M, f)
            if k not in R or k0 not in R: continue
            b = R[k]['b']; d = Disc(M, 1.); o = solve(d, f); g = o['V_L']**2/d.RL; x = g/A[f]; gN = g-A[f]*(x/(1+x)+EPS*x); rf = .5*np.log10(round_g(gN, b[3], A[f])/lawg(gN, A[f]));
            Rr = np.r_[0, X]*d.RL; Vr = np.r_[0, b*R[k]['V']]/R[k0]['V'][3]*o['V_L']; p = solve(d, f, vrot=lambda s: np.interp(s, Rr, Vr)); h = hand(M, f, lam)
            print('%-22s b %.4f | %+.4f | %+.4f | %+.4f | %.3f %.3f   (no spin: run %.1f, law %.1f km/s)' % (k, b[3], np.log10(R[k]['V'][3]/R[k0]['V'][3]), rf, np.log10(p['V_L']/o['V_L']), *h, R[k0]['V'][3], o['V_L']))
            if lam == .035: q.append((X*d.RL/np.sqrt(G*M/A[f]), np.maximum(b, 0)))
    if len(q) == 2: s = np.r_[0, q[0][0]]; out[f] = [list(s), list(np.r_[0, .5*(q[0][1]+np.interp(q[0][0], q[1][0], q[1][1]))])]
if len(out) == 2: json.dump(out, open(H+'/inherited.json', 'w')); print('\ninherited.json written: b against distance over sqrt(G M/a0), mean of the two discs'); [print(f, ' '.join('%.2f:%.3f' % z for z in zip(*out[f]))) for f in out]
