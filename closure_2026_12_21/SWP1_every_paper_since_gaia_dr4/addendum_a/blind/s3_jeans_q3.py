"""Question 3 with the Jeans equation.  'Observed' dispersions = the paper's best model (M200 = 5.41e11, its own density formula).
(a) refit inside the paper's one-number family with the cited source's density; (b) no halo shape assumed."""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from mwlib import *
from paperdata import tables, EXCL1
V0 = 237.64      # reproduces the paper's three (M200, M50) pairs with my razor-thin disc; 235 is run as a variant
def used(T): return [t for t in T if (t['survey'], t['comp'], t['quad'], t['bin']) not in EXCL1 and t['e']]
T = used(tables('1'))
def groups(T, comps='rlb'):
    """collapse the 51 used dispersions into (bin key, comp type, bin) with summed inverse variance"""
    g = {}
    for t in T:
        if t['comp'] in comps: k = (t['key'], 'r' if t['comp'] == 'r' else 't', t['bin']); g[k] = g.get(k, 0)+1/t['e']**2
    return g
GR = groups(T)
def model(dens, mw, beta):
    out = {}
    for key, E in BINS.items():
        s = binned(dens, mw.M, beta, E)
        for i in range(4): out[(key, 'r', i)] = s[i]; out[(key, 't', i)] = s[i]*np.sqrt(1-beta)
    return out
def refit(obs, dens, beta, W, v0=V0, lohi=(1.5e11, 4e12)):
    def chi(lm):
        m = model(dens, MW(np.exp(lm), v0=v0), beta); return sum(w*(m[k]-obs[k])**2 for k, w in W.items())
    r = minimize_scalar(chi, bounds=np.log(lohi), method='bounded', options=dict(xatol=1e-5)); return np.exp(r.x), r.fun
def shift(dens0, dens1, beta, M200=5.41e11, v0=V0, W=GR):
    mw0 = MW(M200, v0=v0); obs = model(dens0, mw0, beta)
    M0, c0 = refit(obs, dens0, beta, W, v0); assert abs(M0/M200-1) < 2e-3, M0
    M1, c1 = refit(obs, dens1, beta, W, v0); mw1 = MW(M1, v0=v0)
    return mw0, mw1, c1, obs
def free(dens0, dens1, beta, r, M200=5.41e11, v0=V0):
    """local Jeans equation at fixed sigma_r(r): M1/M0 = (g1+s-2b)/(g0+s-2b)"""
    mw = MW(M200, v0=v0); q = np.array([r*np.exp(-1e-3), r, r*np.exp(1e-3)]); s = sig_at(dens0, mw.M, beta, q)
    sl = -(np.log(s[2]**2)-np.log(s[0]**2))/2e-3; g0, g1 = float(dens0.slope(r)), float(dens1.slope(r))
    M0 = r*s[1]**2/G*(g0+sl-2*beta); assert abs(M0/float(mw.M(r))-1) < 1e-3, (M0, mw.M(r))
    return s[1], sl, (g1+sl-2*beta)/(g0+sl-2*beta)
if __name__ == '__main__':
    src = BPL()
    print(f'used dispersions {len(T)}, weight in radial part {sum(w for k,w in GR.items() if k[1]=="r")/sum(GR.values()):.2f}')
    print('\n(a) inside the family: bulge 1.2e10 + disc 5e10 + NFW with v_c(Sun) fixed; weights = error bars of the 51 used dispersions')
    print('  rd  beta | M200 -> M200\'  c -> c\'  | M50 -> M50\' [e11]   change | v_c(50) -> v_c\'(50)  change  | rms misfit km/s of radial bins')
    keep = []
    for rd in (10., 15., 20.):
        for b in (0.6, 0.65, 0.7):
            m0, m1, c1, obs = shift(Formula(rd), src, b)
            mm = model(src, m1, b); rr = [mm[k]-obs[k] for k in GR if k[1] == 'r']
            a = float(m1.M(50.)/m0.M(50.)-1); keep.append((rd, b, a, float(m1.vc(50.)-m0.vc(50.))))
            print(f'  {rd:3.0f} {b:4.2f} | {m0.M200/1e11:5.2f} -> {m1.M200/1e11:5.2f}  {m0.c:4.1f} -> {m1.c:4.1f} | {m0.M(50.)/1e11:5.3f} -> {m1.M(50.)/1e11:5.3f}   {100*a:+5.1f}% | {m0.vc(50.):5.1f} -> {m1.vc(50.):5.1f}   {m1.vc(50.)-m0.vc(50.):+5.1f} km/s | {np.sqrt(np.mean(np.square(rr))):.2f}')
    A = np.array(keep); print(f'  range {100*A[:,2].min():+.1f}% to {100*A[:,2].max():+.1f}%, {A[:,3].min():+.1f} to {A[:,3].max():+.1f} km/s; middle (15, 0.65): {100*A[4,2]:+.1f}%, {A[4,3]:+.1f} km/s')
    print('\n(b) no halo shape: local Jeans equation at 50 kpc, same sigma_r(r)')
    print('  rd  beta | sigma_r(50)  slope s  g(50) |  M50\'/M50   v_c(50) -> v_c\'')
    B = []
    for rd in (10., 15., 20.):
        for b in (0.6, 0.65, 0.7):
            s, sl, q = free(Formula(rd), src, b, 50.); v = float(MW(5.41e11, v0=V0).vc(50.)); B.append((q-1, v*np.sqrt(q)-v))
            print(f'  {rd:3.0f} {b:4.2f} |  {s:6.1f}     {sl:5.3f}   {float(Formula(rd).slope(50.)):5.3f} |  {100*(q-1):+5.1f}%    {v:5.1f} -> {v*np.sqrt(q):5.1f}  {v*np.sqrt(q)-v:+5.1f} km/s')
    B = np.array(B); print(f'  range {100*B[:,0].min():+.1f}% to {100*B[:,0].max():+.1f}%, {B[:,1].min():+.1f} to {B[:,1].max():+.1f} km/s; middle {100*B[4,0]:+.1f}%, {B[4,1]:+.1f} km/s')
    print('\n    same at other radii (rd = 15, beta = 0.65): ' + ', '.join(f'{r:.0f} kpc {100*(free(Formula(15.), src, .65, r)[2]-1):+.0f}%' for r in (30., 40., 50., 60., 80., 100., 120.)))
    print('\n    averaged over the uniform prior of rd (10-20), beta = 0.65: ', end='')
    q = [free(Formula(rd), src, .65, 50.)[2]-1 for rd in np.linspace(10, 20, 11)]; print(f'{100*np.mean(q):+.1f}%')
    print('\nvariants of (a), rd = 15, beta = 0.65')
    m0, m1, *_ = shift(Formula(15.), src, .65, v0=235.); print(f'  v_c(Sun) = 235 exactly with my thin disc: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%')
    W1 = {k: 1. for k in GR if k[1] == 'r'}; m0, m1, *_ = shift(Formula(15.), src, .65, W=W1); print(f'  radial bins only, equal weights: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%')
    W2 = {k: w for k, w in GR.items() if k[1] == 'r'}; m0, m1, *_ = shift(Formula(15.), src, .65, W=W2); print(f'  radial bins only, paper errors: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%')
    W3 = {k: w for k, w in GR.items() if k[2] == 0}; m0, m1, *_ = shift(Formula(15.), src, .65, W=W3); print(f'  innermost bins only: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%')
    W4 = {k: w for k, w in GR.items() if k[2] >= 2}; m0, m1, *_ = shift(Formula(15.), src, .65, W=W4); print(f'  two outer bins only: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%')
    for ao, lab in ((4.45, 'outer slope 4.45 (1 sigma)'), (4.66, 'outer slope 4.66 (1 sigma)')):
        m0, m1, *_ = shift(Formula(15.), BPL(aout=ao), .65); print(f'  source {lab}: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%, no halo shape {100*(free(Formula(15.), BPL(aout=ao), .65, 50.)[2]-1):+.1f}%')
    for M2 in (5.19e11, 5.23e11):
        m0, m1, *_ = shift(Formula(15.), src, .65, M200=M2); print(f'  starting from M200 = {M2/1e11:.2f}e11: {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%')
    for b in (0.4, 0.5, 0.75):
        m0, m1, *_ = shift(Formula(15.), src, b); print(f'  beta = {b}: (a) {100*float(m1.M(50.)/m0.M(50.)-1):+.1f}%   (b) {100*(free(Formula(15.), src, b, 50.)[2]-1):+.1f}%')
