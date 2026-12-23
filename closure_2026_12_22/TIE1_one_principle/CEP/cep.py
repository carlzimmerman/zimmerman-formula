"""TIE1 CEP: entropy made in the causal diamond, and what it says about kappa. CEP_MUTATE=1: the lower cone is left out (must fail)."""
import os, sys
import numpy as np
from scipy.integrate import cumulative_trapezoid as ct, quad
from scipy.optimize import brentq
import obs_part as o
MUT = os.environ.get('CEP_MUTATE') == '1'
GY = 3.1557e16; G, c = o.G, o.c
fails = []; count = [0]
def chk(n, v, ok):
    print(f"{'PASS' if ok else 'FAIL'} {n}: {v}")
    if not ok: fails.append(n)
# ---------- causal diamond, conformal time in units (2/3) tL^(1/3) (a = tL^(2/3) sinh^(2/3))
s_ = np.linspace(0, 30**(1/3), 40001); g_ = np.full_like(s_, 3.); g_[1:] = 3*s_[1:]**2*np.sinh(s_[1:]**3)**(-2/3)
I_ = ct(g_, s_, initial=0)
tail = lambda u: 1.5*2**(2/3)*np.exp(-2*u/3)
Iinf = I_[-1]+tail(30.)
def radius(u):
    e = np.interp(np.minimum(u, 30.)**(1/3), s_, I_); rest = np.where(u < 15, Iinf-e, tail(np.minimum(u, 900.)))
    return rest if MUT else np.minimum(e, rest)
def Vc(t, tL): return 4*np.pi/3*((2/3)*tL**(1/3)*radius(1.5*t/tL))**3
sE = float(np.interp(Iinf/2, I_, s_)); EDGE = sE**3/1.5
chk("conformal age 2.804, edge 0.23, largest volume 11.6", (round(2/3*Iinf, 4), round(EDGE, 4), round(float(Vc(EDGE, 1.)), 2)),
    abs(2/3*Iinf-2.804) < .003 and abs(EDGE-.23) < .005 and abs(float(Vc(EDGE, 1.))-11.6) < .1)
# ---------- stars: entropy rate per mass formed against age (Gyr), arbitrary units
_nu = quad(lambda m: m**-1.5*.5**-.85, .08, .5)[0]+quad(lambda m: m**-2.35, .5, 100)[0]
_mm = quad(lambda m: m**-.5*.5**-.85, .08, .5)[0]+quad(lambda m: m**-1.35, .5, 100)[0]
chk("mean star mass 0.48", round(_mm/_nu, 3), abs(_mm/_nu-.48) < .01)
def Ker(age):
    m = np.where(age < 1e-4, 100., np.minimum((10/np.maximum(age, 1e-4))**.4, 100.)); m = np.maximum(m, .08); b = np.minimum(m, .5)
    return .5**-.85*(b**3-.08**3)/3+np.where(m > .5, (m**2.15-.5**2.15)/2.15, 0.)
T = np.geomspace(1e-2, 3e5, 700)
def entropy_rate(sfr, t=T):
    f = np.geomspace(1e-7, .5, 500); X = t[:, None]*f[None, :]
    return np.trapezoid(X*(sfr(X)*Ker(t[:, None]-X)+sfr(t[:, None]-X)*Ker(X)), np.log(f), axis=1)
# ---------- measured star histories
def z_of_t(t, h, ol):
    tL = 1/(h*1e5/o.Mpc*np.sqrt(ol))/GY; u = 1.5*t/tL
    la = np.log((1-ol)/ol)/3+2/3*np.where(u < 300, np.log(np.sinh(np.minimum(u, 300.))), u-np.log(2))
    return np.exp(np.clip(-la, -600, 600))-1
hb = lambda z: np.maximum(.017+.13*z, 0)/(1+(np.maximum(z, 0)/3.3)**5.3)   # hep-th/0702115 ref 57 = astro-ph/0601463 Table 1
md = lambda z: .015*(1+z)**2.7/(1+((1+z)/2.9)**5.6)                          # 1403.0007
mf = lambda z: .01*(1+z)**2.6/(1+((1+z)/3.2)**6.2)                           # 1606.07887 eq 1
nag = lambda t: .57*t/1.5**2*np.exp(-t/1.5)+.43*t/4.5**2*np.exp(-t/4.5)      # astro-ph/0603257
XX = np.geomspace(1e-9, 1e7, 385); LX = np.log(XX)
sg7 = float(o.lnsig(1.0001e7))
def Fstar(ts, x, tL0):  # Press-Schechter share above 1e7 at the star peak; x = vacuum density over ours
    u = np.minimum(1.5*ts*np.sqrt(x)/tL0, 300)
    y = np.maximum(np.sinh(u)**2, 1e-30); a = (y/(o.r0*x))**(1/3)
    return o.F_gt(np.interp(np.log(y), o.LY, o.DC)*o.D1/(sg7*o.Da(a, x)), True)
def weight(sfr, tL0, resc=True):
    S = entropy_rate(sfr); ts = T[np.argmax(sfr(T))]
    dt = T[None, :]*Vc(T[None, :], tL0/np.sqrt(XX)[:, None])*S[None, :]
    W = np.trapezoid(dt, np.log(T), axis=1)
    F = Fstar(ts, XX, tL0)/Fstar(ts, 1., tL0) if resc else np.ones_like(XX)
    return W*F, S, ts, T[np.argmax(S)], dt*F[:, None]
def quant(w, x=XX):
    C = ct(w, np.log(x), initial=0); C /= C[-1]; u, i = np.unique(C, return_index=True)
    return lambda p: float(np.exp(np.interp(p, u, np.log(x[i]))))
print("\n(a) THE PUBLISHED RESULT (h 0.7, vacuum 0.70, observed 1.25e-123)")
tLp = 1/(.7*1e5/o.Mpc*np.sqrt(.7))/GY; print("t_L", round(tLp, 2), "Gyr (paper 16.7)")
H = lambda t: hb(z_of_t(t, .7, .7))
for n, sfr, pub, pk in (("Hopkins-Beacom", H, (2.1e-123, 2.4e-124, 1.4e-122), 3.3), ("Nagamine", nag, (5.6e-123, 4.2e-124, 5.8e-122), 2.3)):
    W, S, ts, tp, _ = weight(sfr, tLp); q = quant(W*XX); m = [1.25e-123*q(p) for p in (.5, .16, .84)]
    print(f"{n}: star peak {ts:.2f} Gyr, entropy peak {tp:.2f} Gyr (paper {pk}); most likely {1.25e-123*XX[np.argmax(W*XX)]:.2e}")
    chk(f"  {n} entropy peak time", round(tp, 2), abs(tp/pk-1) < .2)
    for nm, a, b in zip(("median", "lower end", "upper end"), m, pub): chk(f"  {n} {nm} (mine, paper, ratio)", (f"{a:.2e}", b, round(a/b, 2)), abs(a/b-1) < .2)
# ---------- (b)
tL0 = 1/o.HL(1.)/GY; K0 = {'canonical': .456, 'alt': .377}; WIN = {'canonical': (.350, .562), 'alt': (.289, .465)}
def report(name, foot, K, w):
    K = np.ravel(K); w = np.ravel(w); i = np.argsort(K); K = K[i]; C = np.cumsum(w[i]); C = (C-.5*w[i])/C[-1]
    q = lambda p: float(np.interp(p, C, K)); P = lambda v: float(np.interp(v, K, C)); k0 = K0[foot]; lo, hi = WIN[foot]; count[0] += 1
    print(f"{name:30s} {foot:9s} med {q(.5):.3f} 68 {q(.16):.3f}-{q(.84):.3f} 95 {q(.025):.3f}-{q(.975):.3f} | ours or more {100*(1-P(k0)):.1f}% window {100*(P(hi)-P(lo)):.1f}%")
    return q(.5), q(.025) < k0 < q(.975)
def crit(t, x):  # critical density over today's
    return x*o.OL/np.tanh(np.maximum(1.5*t*np.sqrt(x)/tL0, 1e-12))**2
def both(name, W, D, Tg=T, x=XX):
    """W weight per x; D weight per (x, ln t)"""
    r = {'canonical': report(name, 'canonical', .456/np.sqrt(x), W*x)}
    r['alt'] = report(name, 'alt', .377/np.sqrt(crit(Tg if np.ndim(Tg) == 2 else Tg[None, :], x[:, None])), D*x[:, None])
    return r
print("\n(b) KAPPA, measured star history; a0 = %.3g fixed; t_L today %.2f Gyr" % (o.A0, tL0))
MAIN = 'Madau-Dickinson 2014 (MAIN)'
hist_ = {MAIN: lambda t: md(z_of_t(t, .674, .685)), 'Madau-Fragos 2017 (check)': lambda t: mf(z_of_t(t, .674, .685)),
         'Hopkins-Beacom 2006': lambda t: hb(z_of_t(t, .674, .685)), 'Nagamine 2006': nag}
res = {}; TP = {}
for n, sfr in hist_.items():
    W, S, ts, tp, D = weight(sfr, tL0); res[n] = both(n, W, D); TP[n] = tp
    if n == MAIN: WM, DM = W, D
report("MAIN, alt at a fixed 13.8 Gyr", 'alt', .377/np.sqrt(crit(13.8, XX)), WM*XX)
W, S, ts, tp, D = weight(hist_[MAIN], tL0, False); both("MAIN, no halo suppression", W, D)
for p in (-.5, .5): both(f"MAIN, prior times rho^{p}", WM*XX**p, DM*XX[:, None]**p)
print("reading (i), most entropy itself: dS at 1e-4, 0.01, 1, 100 times our density:", (np.interp(np.log([1e-4, .01, 1, 100]), LX, WM)/np.interp(0, LX, WM)).round(3),
      "-> best density 0, kappa without limit")
chk("dS never rises with the vacuum energy", "scan", bool(np.all(np.diff(WM[XX > 1e-6]) <= 0)))
print(" star formation in galaxies of the theory (OBS code), entropy with the same kernel and diamond")
def wells(a0=o.A0, **kw):
    W = []; D = []; TG = []; PK = []
    x = np.geomspace(1e-5, 1e5, 51)
    for z in x:
        t, s, a, y = o.hist(z, a0=a0, n=160, **kw); tg = t/GY; Tg = np.geomspace(tg[0], max(60*tL0/np.sqrt(z), 3e2), 260)
        S = entropy_rate(lambda q: np.interp(np.log(np.maximum(q, 1e-30)), np.log(tg), s, left=0, right=0), Tg)
        d = Tg*Vc(Tg, tL0/np.sqrt(z))*S; W.append(np.trapezoid(d, np.log(Tg))); D.append(d*np.log(Tg[1]/Tg[0])); TG.append(Tg); PK.append(Tg[np.argmax(S)])
    return x, np.array(W), np.array(D), np.array(TG), PK[25], W[25]
xw, Ww, Dw, Tw, pk, w1 = wells(); res['law'] = both("stars in the law's wells", Ww, Dw, Tw, xw); print("   entropy peak in our region", round(pk, 2), "Gyr")
xu, Wu, Du, Tu, pu, _ = wells(wells='u'); both("stars in usual wells", Wu, Du, Tu, xu)
print(" black holes (named variant)")
sf = hist_[MAIN](T)
for n, R in (("H1 follows star formation", sf), ("H2 square of stars made", sf*ct(sf, T, initial=0))):
    D = T*Vc(T[None, :], tL0/np.sqrt(XX)[:, None])*R; both(n, np.trapezoid(D, np.log(T), axis=1), D); print("   peak", round(float(T[np.argmax(R)]), 2), "Gyr")
hbar = 1.0546e-34
sb = 8*np.pi*G*(1e8*o.Msun)*o.Msun*1e-3/(hbar*c); sd = .5*.1*.007*o.Msun*c**2/(.02*1.602e-19)
print(f"   entropy per solar mass of stars: holes (1e8 Msun, share 1e-3) {sb:.1e}, dust {sd:.1e}, ratio {sb/sd:.0e}")
late = np.array([float(Fstar(3., z, tL0)) for z in XX]); LC = ct(late, LX, initial=0); A = lambda v: LC[-1]-np.interp(np.log(v), LX, LC)
print("   late decay, weight 1/rho (0903.1622): flat in ln rho; share of kappa below 1:", [round(float(A(.456**2)/A(lo)), 3) for lo in (1e-3, 1e-6, 1e-8)], "for a floor at 1e-3, 1e-6, 1e-8 of our density: no range")
# ---------- (c)
print("\n(c) THE REASON FOR THE PEAK")
CC = np.sqrt(8*np.pi/3); NUM = CC/EDGE; TH = np.tanh(1.5*EDGE)
print(f"kappa = {CC:.3f} t_L a0/c; edge at {EDGE:.4f} t_L; so kappa = {NUM:.2f} t_peak a0/c (alt, at that moment: times {TH:.3f})")
cl = {}
for n, tp in TP.items():
    v = [NUM*tp/101, NUM*tp/111, NUM*TH*tp/84, NUM*TH*tp/111]; cl[n] = v; count[0] += 4
    print(f"  {n:30s} t_peak {tp:.2f} Gyr: canonical, a0 of kappa 1/2 / measured {v[0]:.3f} / {v[1]:.3f}; alt {v[2]:.3f} / {v[3]:.3f}")
print("  c/a0, measured a0:", round(c/o.A0/GY, 1), "Gyr; with kappa = 1/2:", round(c/9.3603e-11/GY, 1), "and", round(c/1.1312e-10/GY, 1))
km = .456/np.sqrt(XX[np.argmax(WM*XX)]); count[0] += 1
chk("most likely kappa of the full sum against the closed form, within 1.6", (round(km, 3), round(cl[MAIN][1], 3)), 1/1.6 < km/cl[MAIN][1] < 1.6)
print(" adopted theory: does a0 move the clock? (law's wells, usual growth)")
am = []
for q in (.01, .1, 1., 10., 100.):
    xq, Wq, Dq, Tq, pq, wq = wells(a0=q*o.A0); k = q*.456/np.sqrt(quant(Wq*xq, xq)(.5)); am.append(k); count[0] += 1
    print(f"   a0 x {q:6}: entropy peak {pq:.2f} Gyr, entropy at our density {wq/w1:.3f}, median kappa {k:.3g}")
sl = np.log(am[3]/am[1])/np.log(100); chk("median kappa keeps following a0 (power 0.6 to 1.1)", round(sl, 2), .6 < sl < 1.1)
print(" posit S: ordinary matter alone collapses under the law, from critical expansion")
ex = lambda r: .5/r**2+np.sqrt(.25/r**4+1/r**2)-1/r**2 if r > 1e-3 else 1.
E = lambda r: 1/r-quad(ex, 0, r, limit=200)[0]
rm = brentq(E, .3, 20); C = 2*quad(lambda s: 2*s/np.sqrt(2*max(E(rm-s*s), 1e-14)), 0, np.sqrt(rm), limit=200)[0]
print(f"   largest radius {rm:.3f} sqrt(GM/a0), collapse time C (GM/a0^3)^(1/4), C = {C:.3f}")
acc = lambda r: -(.5/r**2+np.sqrt(.25/r**4+1/r**2))
r, v, t = 1e-3, np.sqrt(2/1e-3-2e-3), np.sqrt(2)/3*1e-3**1.5  # second way: step the motion itself
while r > 2e-3 or v > 0:
    dt = 2e-3*min(r**1.5, 1.); vh = v+.5*dt*acc(r); r += dt*vh; v = vh+.5*dt*acc(r); t += dt
chk("C two ways", (round(C, 3), round(t, 3)), abs(t/C-1) < .01)
def burst(tc, x, tl=tL0):  # entropy of one burst at tc in a diamond
    a = np.geomspace(1e-5, 3e4, 500); return np.array([np.trapezoid(a*Ker(a)*Vc(tc+a, tl/np.sqrt(z)), np.log(a)) for z in x])
N0 = NUM*C; vm = lambda M: (G*M*o.Msun*o.A0)**.25
print(f"   closed form: kappa = {N0:.0f} V/c, V^4 = G M a0")
for M in (2e10, 1e11, 1e12, 1e15):
    tc = C*(G*M*o.Msun/o.A0**3)**.25/GY; xb = np.geomspace(1e-4, 1e9, 200)
    q = quant(burst(tc, xb)*xb, xb); ks = [.456/np.sqrt(q(p)) for p in (.5, .84, .16)]; count[0] += 2
    print(f"   M {M:.0e}: V {vm(M)/1e3:.0f} km/s, collapse {tc:.2f} Gyr, kappa closed {N0*vm(M)/c:.3f}, full sum median {ks[0]:.3f} (68 {ks[1]:.3f}-{ks[2]:.3f})")
al = 1/137.036; mp = 1.6726e-27; me = 9.109e-31; aG = G*mp**2/(hbar*c); Mc = al**5/aG**2*np.sqrt(mp/me)*mp/o.Msun; count[0] += 1
print(f"   cooling mass alpha^5 alpha_G^-2 (mp/me)^(1/2) mp = {Mc:.1e} Msun: kappa {N0*vm(Mc)/c:.3f}")
print(f"   mass needed for the measured kappa: {(.456/N0*c)**4/G/o.A0/o.Msun:.1e} Msun (canonical)")
f = np.geomspace(1e-4, 3, 120); w = np.array([burst(z*tL0, [1.])[0] for z in f]); j = int(np.argmax(w))
print("   density fixed, a0 free: best t_c/t_L", round(f[j], 3), "; entropy at t_c/t_L = 1e-4, 1e-3, .01, .1, 1:", (np.interp(np.log([1e-4, 1e-3, .01, .1, 1]), np.log(f), w)/w[j]).round(3))
for M in (1e11, 1e12):
    k = CC*(C/f[j])**(4/3)*(G*M*o.Msun/c**3/(tL0*GY))**(1/3); count[0] += 1; print(f"   M {M:.0e}: a0 for the most entropy gives kappa {k:.4f}")
m = res[MAIN]
print("\nWORD:", {f: 'PROBABLE RANGE' if m[f][1] else 'MISS' for f in m}, "| values of kappa in this run:", count[0])
print("FAILS", fails); sys.exit(1 if fails else 0)
