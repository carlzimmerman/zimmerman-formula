"""ONEMU table (weak field, uses onemu_join.py).
B. For each footing, kappa and mu_K: the largest flat speed V and mass for which a joined state exists; does it move with kappa at fixed V, or only with the mass?"""
import sys, numpy as np
from onemu_join import *
def law_reach(so, b, sj):
    z = np.linspace(np.log(.3*b), np.log(sj), 400); s = np.exp(z); g = xh(so.sol(z)[0]/s**2); gl = xh(s/(s*s+b*b)**1.5)
    bad = np.where(abs(g/gl-1) > .1)[0]; return s[bad[0]] if len(bad) else sj
def edge(w, b=.3):
    """largest m = mu V/H_L with a join at given w = V H_L/a0"""
    lo, hi = 1., 2.4
    if not join((lo*w)**2, 3*w*w, b, n=14, first=True): return None
    if join((hi*w)**2, 3*w*w, b, n=14, first=True): return np.inf
    for _ in range(6):
        md = np.sqrt(lo*hi)
        if join((md*w)**2, 3*w*w, b, n=14, first=True): lo = md
        else: hi = md
    return np.sqrt(lo*hi)
print("C0. the edge m* = (mu V/H_L)max against w = V H_L/a0, bisected to about 1 per cent (upper end 2.4)")
ws = [1e-3, 1e-2, 1e-1]; ms = []
for w in ws:
    ms.append(edge(w)); print(f"   w = {w:g}: m* = {ms[-1]}", flush=True)
print("B. largest galaxy with a joined state (V in km/s, mass in Msun), and at half that V: join radius / r_M, law reach / r_M")
if all(m and np.isfinite(m) for m in ms):
    for foot in FOOT:
        for mu in (.5, 5., 50., 1e9):
            row = []
            for kap in (.05, .25, .5, 1, 5):
                a = kap*c*np.sqrt(G*FOOT[foot]); V = np.interp(0, [0, 1], [1, 1])*HL*Mpc/mu
                for _ in range(20): V = np.exp(np.interp(np.log(max(V*HL/a, 1e-3)), np.log(ws), np.log(ms)))*HL*Mpc/mu
                Vh = V/2; w = Vh*HL/a; txt = "w too small to run"
                if w > 1e-6:
                    J = join((mu/Mpc*Vh**2/a)**2, 3*w*w, .3, first=True); txt = f"{J[0][1]:.0f}, {law_reach(J[0][4], .3, J[0][1]):.0f}" if J else "none"
                row.append(f"k {kap}: V {V/1e3:.3g}, M {V**4/(G*a)/Ms:.1e} [{txt}]")
            print(f" {foot:9s} mu {mu:g}/Mpc: "+"; ".join(row), flush=True)
