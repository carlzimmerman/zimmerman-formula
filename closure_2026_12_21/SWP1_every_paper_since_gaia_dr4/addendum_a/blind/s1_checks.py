"""Known-answer checks of the Jeans solver and of the paper's family of potentials."""
import numpy as np
from mwlib import *
bad = 0
def chk(name, got, want, tol):
    global bad; ok = abs(got/want-1) < tol; bad += (not ok)
    print(f'{"ok " if ok else "BAD"} {name:62s} got {got:.6f} want {want:.6f}')
print('A. power law density in a flat rotation curve: sigma_r^2 = v0^2/(g-2b)')
v0 = 200.
for g in (3.5, 4.55):
    for b in (0., 0.6, 0.7):
        chk(f'g={g} beta={b} r=50', sig_at(Power(g), lambda r: v0**2*r/G, b, 50.), v0/np.sqrt(g-2*b), 1e-5)
print('B. power law density around a point mass: sigma_r^2 = GM/r/(g+1-2b)')
for g, b in ((3.5, 0.6), (4.55, 0.7)):
    chk(f'g={g} beta={b} r=80', sig_at(Power(g), lambda r: 3e11+0*r, b, 80.), np.sqrt(G*3e11/80/(g+1-2*b)), 1e-5)
print('C. Hernquist sphere, isotropic (Hernquist 1990, eq. 10)')
M, a = 1e12, 20.
class Her: 
    def lnrho(s, r): x = np.asarray(r)/a; return -np.log(x)-3*np.log1p(x)
for r in (5., 20., 100.):
    x = r/a
    s2 = G*M/(12*a)*(12*x*(1+x)**3*np.log((1+x)/x) - x/(1+x)*(25+52*x+42*x**2+12*x**3))
    chk(f'r={r}', sig_at(Her(), lambda q: M*q**2/(q+a)**2, 0., r), np.sqrt(s2), 2e-4)
print('D. broken power law: far outside the break it must equal the single power law')
chk('BPL vs Power at 50', sig_at(BPL(), lambda r: v0**2*r/G, .65, 50.), v0/np.sqrt(4.55-1.3), 1e-5)
print('E. exponential disc peak: v^2 max = 0.7734*G M/(2 Rd) ... peak at 2.15 Rd (Freeman)')
m = MW(5.41e11); R = np.linspace(3, 12, 2001); vd = np.sqrt([m.vd2(q) for q in R]); chk('peak radius/Rd', R[np.argmax(vd)]/3.0, 2.15, 5e-3)
chk('peak velocity / sqrt(GM/Rd) = sqrt(0.387)', vd.max()/np.sqrt(G*5e10/3.), np.sqrt(0.387), 2e-3)
print('F. potential derivative = G M / r^2')
for r in (1., 8., 50., 300.):
    h = 1e-4*r; chk(f'dPhi/dr at {r}', (m.Phi(r+h)-m.Phi(r-h))/(2*h), G*m.M(r)/r**2, 1e-5)
print('G. does the one-number family (v_c(Sun) = 235, fixed bulge and disc) reproduce the paper\'s pairs?')
print('   M200[e11]  c200   rs    M(<50)[e11]   paper M(<50)   v_c(50)')
for M200, M50 in ((5.41, 3.34), (5.19, 3.27), (5.23, 3.28)):
    m = MW(M200*1e11); print(f'   {M200:5.2f}   {m.c:6.2f} {m.rs:6.2f}   {m.M(50.)/1e11:6.3f}        {M50:5.2f}        {m.vc(50.):6.1f}')
for R0 in (8.0, 8.122, 8.2, 8.3):
    m = MW(5.41e11, R0=R0); print(f'   R0 = {R0}: c = {m.c:.2f}, M(<50) = {m.M(50.)/1e11:.3f}')
for q in ((5.08, 5.83),):
    a, b = MW(q[0]*1e11), MW(q[1]*1e11); print(f'   1-sigma range of M200 {q}: M(<50) {a.M(50.)/1e11:.3f} to {b.M(50.)/1e11:.3f}  (paper 3.23 to 3.47)')
print('one number v0 that reproduces all three published pairs with my razor-thin disc:')
from scipy.optimize import minimize_scalar
f = lambda v: sum((MW(a*1e11, v0=v).M(50.)/1e11/b-1)**2 for a, b in ((5.41, 3.34), (5.19, 3.27), (5.23, 3.28)))
v = minimize_scalar(f, bounds=(230, 245), method='bounded').x
print(f'   v0 = {v:.2f}: ' + ', '.join(f'{MW(a*1e11, v0=v).M(50.)/1e11:.3f} (paper {b})' for a, b in ((5.41, 3.34), (5.19, 3.27), (5.23, 3.28))) + f'; c = {MW(5.41e11, v0=v).c:.2f}')
print('paper: sqrt(G*3.34e11/50) =', round(float(np.sqrt(G*3.34e11/50)), 1), 'km/s;  +0.13/-0.11 ->', round(float(np.sqrt(G*3.47e11/50)),1), round(float(np.sqrt(G*3.23e11/50)),1))
print('FAILED CHECKS:', bad)
