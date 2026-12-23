"""ONEMU hold (weak field, uses onemu_join.py). C. How far the clock can be held at all with charge not negative, whatever happens outside (largest over the level C), in units of 1/mu_K, up to mu_K = 1e9 per Mpc.
D. How far form B's law holds inside such a region (pull within 10 per cent)."""
import numpy as np
from onemu_join import *
def law_reach(so, b, sj):
    z = np.linspace(np.log(.3*b), np.log(sj), 400); s = np.exp(z); g = xh(so.sol(z)[0]/s**2); gl = xh(s/(s*s+b*b)**1.5)
    bad = np.where(abs(g/gl-1) > .1)[0]; return s[bad[0]] if len(bad) else sj
print("C. farthest radius with the clock held and charge >= 0, times mu_K (largest over the level C); D. law reach there, times mu_K. No join asked for. b = 0.3 r_M or 1/(10 mu) if that is smaller, l = 0")
for q in (.01, .1, 1, 10, 1e3, 1e5):                   # q = mu r_M
    e = q*q; b = min(.3, .1/q); best = (0, 0, 0)
    for C in -np.r_[0, np.geomspace(1e-3, 1, 16)]*(20 if q < 1 else 1)*(3+np.log1p(1/q)+1/b):
        R = rest(C, e, 0, b, smax=300/q)
        if R is None: print("   no end within 300/mu at", q, C); continue
        lr = law_reach(R[3], b, R[0])*q; best = (max(best[0], R[0]*q), max(best[1], lr), C if R[0]*q > best[0] else best[2])
    print(f"   mu r_M = {q:g}: held to at most {best[0]:.2f}/mu; law within 10 per cent to at most {best[1]:.3g}/mu", flush=True)
V = 200e3
for foot in FOOT:
    for kap in (.05, .5, 5):
        a = kap*c*np.sqrt(G*FOOT[foot]); rM = V*V/a; print(f"   {foot} kappa {kap}: V = 200 km/s has r_M = {rM/Mpc*1e3:.3g} kpc; mu r_M at 1e9/Mpc = {1e9*rM/Mpc:.2e}; 1/mu = {Mpc/1e9/1.496e11:.0f} AU")
