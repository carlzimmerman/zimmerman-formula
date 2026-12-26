"""TRN1B after3.py: made after the numbers; no vote. The inherited part if no turning were moved outward at all: the charge that ends inside the last ring is the charge that fell in first, and keeps its own turning (count by hand of inherit.py), usual spin, supply 20"""
import json, os
import numpy as np
from flat import round_g, lawg, A, G, EPS
from drives import slope, word
H = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(H+'/drives.json')); FC = 5.41; H0 = 67.4e-3; OM = .0224*(1+FC)/.674**2
def hand(M, L, V, lam=.035, X=20, bull=0):
    Mc = V*V*L/G-M; M0 = X*M*(1+FC)/FC; m = Mc*(1+FC)/FC
    if bull: R0 = np.cbrt(G*M0/(100*H0*H0)); return 2.3*(m/M0)**1.3*2**.5*lam*np.sqrt(G*M0*R0)/(L*V)     # shells of a halo of today, j as mass^1.3 (Bullock and others 2001)
    J = lambda m: (lambda h: 2**.5*lam*m*np.sqrt(G*m*np.cbrt(G*m/(100*h*h))))(H0*np.sqrt(OM*max(M0/m, 1)**3+1-OM)); return (J(1.001*m)-J(.999*m))/(.002*m)/(L*V)
for f in A:
    R = [r for r in D['as in the rules'] if r['foot'] == f]
    def lost(r, b): x = r['x']; g = x*A[f]; gN = g-A[f]*(x/(1+x)+EPS*x); return .5*np.log10(round_g(gN, min(b, .95), A[f])/lawg(gN, A[f]))
    for n, k in (('fell in first, own turning kept', dict()), ('the same with today\'s halo, j as mass^1.3', dict(bull=1))):
        b = [hand(r['M'], r['RL'], r['V'], **k) for r in R]
        for w, add in (('alone', 0), ('with gas drives', 1)): s = slope([dict(M=r['M'], q=r['q'], D={'p': lost(r, x+add*r['gas'])}) for r, x in zip(R, b)], 'p'); print('%-10s %-42s %-16s poor b %.3f, rich b %.3f: slope %+.4f %s' % (f, n, w, np.mean([x for r, x in zip(R, b) if r['q'] < .2]), np.mean([x for r, x in zip(R, b) if r['q'] > 9]), s, word(s)))
