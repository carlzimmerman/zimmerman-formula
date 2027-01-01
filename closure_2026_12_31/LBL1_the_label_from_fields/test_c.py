#!/usr/bin/env python3
"""LBL1 test C: a small satellite well inside a big halo. Which of its bits does the host hold too, and can they lose their label? python3 -B test_c.py
Host, satellites and orbits as in von_neumann_push/scripts/vn7_who_belongs.py (read, not changed). Units kpc, km/s, Msun. Alt a0."""
import os, sys, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); VN = os.path.join(HERE, "..", "..", "von_neumann_push", "scripts", "vn7_who_belongs.py")
sp = importlib.util.spec_from_file_location("vn7", VN); V7 = importlib.util.module_from_spec(sp); sp.loader.exec_module(V7)
D0, EPS, B, G, A0, GYR, KM = 0.0740741, 0.003, 0.0752, 4.30197e-6, 3490.54, 1.022712, 2.0889e-5
LEAST = float(sys.argv[1]) if len(sys.argv) > 1 else 5.   # half-light radii
E1 = D0/(1-D0); rng = np.random.default_rng(7)
def Eh(x): b = 1+EPS-x; return 2*x/(b+np.sqrt(b*b+4*EPS*x))
def E(x): return np.where(x <= D0, 0, np.minimum((x-D0)/EPS, Eh(x)))
def bS1(x): t = np.clip(2*x/D0-1, 0, 1); return 12*B*t*(1-t)/D0
def Dof(g):                                    # E - D = g, as RULES.md section 5
    lo, hi = np.zeros_like(g), 2*g/(1-EPS)+5
    for _ in range(80): m = .5*(lo+hi); s = m-m/(1+m)-EPS*m > g; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
    return np.maximum(D0, lo/(1+lo))+EPS*lo
out_ = lambda f, r: np.concatenate([np.cumsum((.5*(f[1:]+f[:-1])*np.diff(r))[::-1])[::-1], [0]])   # from r outward
class Halo:
    """calm charge at rest on the law around stars: own pull D, push's depth Y, wall's depth W, climb P out of its own calm charge, round speed"""
    def __init__(s, r, ms, least=0.):           # least: where the stars are too few for the recipe of RULES.md section 5, charge at rest on the threshold out to there
        g = G*ms/(r*r*A0); ok = g >= E1-(D0+EPS*E1); s.recipe = bool(ok.any()) and r[np.flatnonzero(ok)[-1]] >= least
        if not s.recipe: ok = r <= least
        i = np.flatnonzero(ok)[-1]; s.edge = r[i]; mc = np.where(ok, Dof(g)*A0*r*r/G, 0.); mc[i+1:] = mc[i]; mc = np.maximum.accumulate(mc)
        s.r, s.N, s.mc, s.ms = r, mc[-1], mc, ms; s.D = G*mc/(r*r*A0); s.Y = out_(A0*E(s.D), r); s.W = out_(A0*bS1(s.D), r); s.P = out_(A0*s.D, r)+G*s.N/r[-1]; s.V = np.sqrt(A0*Eh(s.D)*r)
    def at(s, k, x): return np.interp(np.log(x), np.log(s.r), getattr(s, k))
rh = np.geomspace(1e-2, 3000, 40000); H = Halo(rh, 6.6e10*(rh/(rh+3))**2)
v_near = V7.v_far*V7.far/V7.near
six = "bootes_1 pegasus_4 reticulum_2 segue_1 tucana_4 willman_1".split()
print(f"host: edge {H.edge:.0f} kpc, calm charge {H.N:.3g} Msun, depth of its wall W {H.W[0]:.0f} (km/s)^2, push's depth Y and own climb P at 30 kpc {H.at('Y',30):.0f} {H.at('P',30):.0f}, round speed {H.at('V',30):.0f} km/s")
def orbit(i, n=4000):                          # share of the time spent at each radius, speed there
    a, b = V7.near[i], V7.far[i]; u = (np.arange(n)+.5)/n*np.pi; R = .5*(a+b)-.5*(b-a)*np.cos(u); L = V7.v_far[i]*b; E0 = .5*V7.v_far[i]**2+V7.phi(b)
    v2 = 2*(E0-V7.phi(R)); vr = np.sqrt(np.maximum(v2-(L/R)**2, 1e-9)); w = np.sin(u)/vr; return R, np.sqrt(v2), w/w.sum()
rows = []; rep = []
for i, nm in enumerate(V7.name):
    a = V7.Rh[i]/1.8153; r = np.geomspace(1e-3*V7.Rh[i], 300*V7.Rh[i], 8000); S = Halo(r, V7.Ms[i]*(r/(r+a))**2, LEAST*V7.Rh[i]); R, v, w = orbit(i)
    Yh, Ph, Dh = H.at("Y", R), H.at("P", R), H.at("D", R); calm = R < H.edge                                # host's calm charge is only inside its edge
    lead, lbl = w[.5*v*v < Yh].sum(), w[.5*v*v < Ph].sum(); inn = w[calm].sum(); k = np.argmin(np.where(calm, v, 1e9)) if calm.any() else np.argmin(v); slow = v[k]; Rk = R[k]
    # bits of the satellite at that place and moment. three warmths: a sixth of the round speed, the round speed over root 2, the largest that its own halo can hold
    n = 200000; j = np.searchsorted(S.mc, rng.random(n)*S.N); x = S.r[np.minimum(j, len(r)-1)]; own = S.at("P", x)+S.at("W", x)-S.at("Y", x); top = np.sqrt(2*own)
    Vs = S.at("V", x); lost = []
    for s1 in (Vs/6/np.sqrt(3), Vs/np.sqrt(2), None):
        c = rng.normal(size=(n, 3)); c = c*s1[:, None] if s1 is not None else c/np.linalg.norm(c, axis=1)[:, None]*(top*rng.random(n)**(1/3))[:, None]
        ws2 = (c**2).sum(1); wh2 = ((c+[slow, 0, 0])**2).sum(1); ho = .5*ws2 < own; hh = .5*wh2 < H.at("P", Rk)
        opn = 6*slow <= np.minimum(Vs, H.at("V", Rk)); keep = ho & ~opn; faster = ws2 > wh2
        lost += [np.mean(ho & hh & opn), np.mean(hh), np.mean(ho & faster)]                                   # label open though held / held by the host too / slower against the host than against its own
    lead_loses = np.mean(.5*((rng.normal(size=(n, 3))*(Vs/6/np.sqrt(3))[:, None]+[slow, 0, 0])**2).sum(1) < H.at("Y", Rk))
    rows.append((nm, lead, lbl, inn, slow, Rk, lead_loses, lost)); own0 = np.sqrt(2*(S.P[0]+S.W[0]))
    rep.append(f"  {'*' if nm in six else ' '} {nm:17s} {'own  ' if S.recipe else 'floor'} {S.edge:5.2f} | {V7.near[i]:4.0f} {V7.far[i]:4.0f} | {v_near[i]:4.0f} {V7.v_far[i]:4.0f} | {lead:5.2f} {lbl:5.2f} {inn:5.2f} | {slow:4.0f} at {Rk:4.0f} | {np.sqrt(2*S.W[0]):6.1f} {S.V.max()/6:5.2f} {np.sqrt(2*S.P[0]):6.1f} | {lead_loses:5.2f} | {lost[1]:5.2f} {lost[0]:7.5f} | {lost[4]:5.2f} {lost[3]:7.5f} | {lost[7]:5.2f} {lost[6]:7.5f} {lost[8]:7.5f}")
print(f"\n  own halo: by the recipe of RULES.md where that reaches {LEAST:g} half-light radii, else calm charge on the threshold out to there (floor)\n  name               halo, edge | near far | speed near far | share of the time a bit at rest in it is held by the host: by the lead (push's depth), by own climb; inside the host's edge |\n  slowest inside the edge | own: speed the wall stops, sixth of the round speed, climb speed | LEAD ALONE: share of bits at rest that may be taken there |\n  LBL: held by the host too, label open: cold | round speed | hottest it can hold (last: slower against the host than against its own)")
print("\n".join(rep))
A = np.array([[r[1], r[2], r[3], r[6]]+r[7] for r in rows]); six_ = np.array([r[0] in six for r in rows])
print(f"\nlead alone (held by the host is enough to be taken): satellites with more than half of their resting bits open to the host somewhere inside its edge: {int((A[:,3]>.5).sum())} of 26, of the six {int((A[six_,3]>.5).sum())}")
opened = (A[:, 4] > 0) | (A[:, 7] > 0) | (A[:, 10] > 0)
print(f"LBL: satellites with any bit whose label is open to the host while its own halo holds it: {int(opened.sum())} of 26, of the six {int(opened[six_].sum())}")
# bits of the host inside the satellite: does the satellite take them?
n = 200000; take = 0
for i in range(26):
    a = V7.Rh[i]/1.8153; r = np.geomspace(1e-3*V7.Rh[i], 300*V7.Rh[i], 4000); S = Halo(r, V7.Ms[i]*(r/(r+a))**2, LEAST*V7.Rh[i]); v = rows[i][4]; c = rng.normal(size=(n, 3))*H.at("V", rows[i][5])/np.sqrt(2)
    take = max(take, np.mean(.5*((c-[v, 0, 0])**2).sum(1) < S.P[0]))
print(f"broken bits of the host (round speed over root 2 each way) that a satellite's middle would hold, largest share of the 26: {take:.1e}")
# the pair of points of VN7: label kept = no push of the host on the satellite's cold part; shared push beside it
ref = V7.run(0); kept = lambda q: (q[0] < 3) & (abs(q[1]/ref[1]-1) < .2) & (abs(q[2]/ref[2]-1) < .2); inf = V7.run(np.inf)
print(f"VN7's pair of points, 5 billion years: label kept {int(kept(ref).sum())} of 26 stay together (the six: {int(kept(ref)[six_].sum())}); shared push {int(kept(inf).sum())}; membership by speed of the moment (VN7) 20, none of the six")
# how often a bit of the satellite meets the host's calm charge at all
t = []
for i in np.flatnonzero(six_):
    R, v, w = orbit(i); rho = np.gradient(H.mc, H.r)/(4*np.pi*H.r**2); t.append((w*np.interp(R, H.r, rho)).sum()*KM*GYR*5)
print("meetings of a bit with the host's calm charge in 5 billion years, if all of it met (the six):", np.round(t, 0), "- they can change a label only for a bit that its own halo does not hold; what they do to its motion is not asked here")
