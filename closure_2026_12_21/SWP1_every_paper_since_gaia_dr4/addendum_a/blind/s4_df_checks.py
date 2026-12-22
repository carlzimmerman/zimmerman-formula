"""Known-answer checks of the distribution-function machinery."""
import numpy as np
from mwlib import *
from dflib import DF
from scipy.special import hyp2f1
bad = 0
def chk(name, got, want, tol):
    global bad; ok = abs(got/want-1) < tol; bad += (not ok); print(f'{"ok " if ok else "BAD"} {name:66s} got {got:.5g} want {want:.5g}')
# 1. analytic: density ~ Psi^p r^-2b gives f1 ~ eps^(p+b-3/2)   (Hernquist potential, g = Psi^p exactly)
a, M = 20., 1e12; V = G*M/a
class Phg:
    def __call__(s, r): return -G*M/(np.asarray(r)+a)
class DP:                                          # rho = (Psi/V)^p r^-2b  -> r^2b rho = (a/(r+a))^p
    def __init__(s, p, b): s.p, s.b = p, b
    def lnrho(s, r): r = np.asarray(r); return -s.p*np.log(1+r/a) - 2*s.b*np.log(r)
    def slope(s, r): r = np.asarray(r); return s.p*r/(r+a) + 2*s.b
print('1. analytic solution: rho r^(2b) = (Psi/V)^p -> f1 = A eps^(p+b-3/2)')
from scipy.special import gamma as Gam
for p, b in ((3., .6), (4., .65), (3.5, .7)):
    d = DF(DP(p, b), Phg(), b); al = b-.5
    # f1_code * C: int_0^Psi f1 (Psi-e)^-al de = Psi^p/V^p (code normalisation, g max -> exp(ln0))
    want = lambda e: Gam(p+1)/(Gam(p+al)*Gam(1-al))*e**(p+al-1)/V**p/np.exp(d.ln0)
    for e in (0.1*V, 0.4*V, 0.8*V): chk(f'p={p} beta={b} eps={e/V:.1f}V', float(d.f(np.array([e]))[0]), want(e), 2e-3)
print('2. does the distribution function give back the density, and the Jeans dispersion, in the paper\'s potential?')
mw = MW(5.41e11, v0=237.64)
for dens, lab in ((Formula(10.), 'formula rd=10'), (Formula(20.), 'formula rd=20'), (BPL(), 'source BPL')):
    for b in (.6, .7):
        d = DF(dens, mw.Phi, b)
        ep = d.eps[d.neg]; rn = np.exp(d.lnr_of_lP(np.log(ep))) if len(ep) else np.array([np.nan])
        print(f'   {lab}, beta={b}: f < 0 only for energies of orbits confined inside r = {np.nanmax(rn) if len(ep) else 0:.2f} kpc ({d.neg.sum()} of {len(d.eps)} energy nodes)')
        for r in (35., 50., 100.):
            chk(f'{lab} b={b} density ratio at {r:.0f}', d.rho_ratio(r), 1., 4e-3); chk(f'{lab} b={b} sigma_r at {r:.0f} vs Jeans', np.sqrt(d.sigr2(r)), float(sig_at(dens, mw.M, b, r)), 3e-3)
print('FAILED CHECKS:', bad)
