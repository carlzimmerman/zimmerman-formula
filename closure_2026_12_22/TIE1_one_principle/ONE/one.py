"""TIE1 ONE: kappa of every solved or measured one-scale substance found. kappa^2 = 4 pi P/rho.
Readings fixed in PLAN.md. Sources of borrowed numbers: RESULT.md. ONE_MUTATE=1 swaps the statistics of
the fermion systems (Bose for Fermi in the pressure) and must fail."""
import os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import kn, zeta
MUT = os.environ.get("ONE_MUTATE") == "1"
pi, fail = np.pi, []
R = 1.8721/2.2624                     # sqrt(rho_DE/rho_crit): a0 fixed by dark energy, read on the alt footing
W = {"canonical": (0.350, 0.562), "alt": (0.289, 0.465)}
kap = lambda x: np.sqrt(4*pi*x)
def ck(name, ok):
    print(("PASS  " if ok else "FAIL  ")+name)
    if not ok: fail.append(name)

print("== A. exact systems (vacuum mass or gap = 1)")
eta = -1 if MUT else 1
def gas(D):                           # pressure of one massless mode per unit T^(D+1)
    S = {1: 2, 2: 2*pi, 3: 4*pi}[D]/(2*pi)**D
    return S*quad(lambda k: k**(D-1)*eta*np.log1p(eta*np.exp(-k)), 1e-12, 60)[0]
# 1+1 (also weak-coupling BCS: same gap equation and energy): gap eq  int dk/e(k) = int dk tanh(k/2T)/k
def g1(T):
    f = lambda k: 1/np.sqrt(k*k+1)-np.tanh(k/2/T)/k
    return quad(f, 1e-9, 5, limit=200)[0]+quad(f, 5, 4000, limit=400)[0]
Tc1 = brentq(g1, .3, .9)
rho1 = 1/(4*pi)                       # per Dirac flavour: int_0^1 of (s/pi) ln(1/s) ds
rho1n = quad(lambda s: s/pi*np.log(1/s), 0, 1)[0]
P1 = 2*gas(1)*Tc1**2                  # Dirac in 1+1: 2 modes over all k
ck("1+1 and BCS: T_c = e^gamma/pi (gap ratio 1.764)", abs(Tc1-np.exp(np.euler_gamma)/pi) < 1e-3)
ck("1+1: vacuum energy m^2/(4 pi)", abs(rho1-rho1n) < 1e-9)
ck("1+1: pressure pi T^2/6 per Dirac flavour", abs(P1/Tc1**2-pi/6) < 1e-6)
x1, y1 = (P1-rho1)/rho1, 2*P1/(P1-rho1)
xb = (pi**2/3*Tc1**2-.5)/.5
ck("BCS written with N(0) gives the same share", abs(xb-x1) < 2e-3)
# 2+1 Gross-Neveu, per component of the trace
Tc2 = brentq(lambda T: 1-2*T*np.log(2), .1, 2)
gap2 = lambda T: quad(lambda k: 1-k/np.sqrt(k*k+1), 0, 3000, limit=500)[0]-quad(lambda k: 1-np.tanh(k/2/T), 0, 60)[0]
ck("2+1: T_c = 1/(2 ln 2) by integration", abs(gap2(Tc2)) < 2e-3)
rho2 = quad(lambda s: s*(1-s)/(4*pi), 0, 1)[0]; P2 = gas(2)*Tc2**3
ck("2+1: vacuum energy 1/(24 pi)", abs(rho2-1/(24*pi)) < 1e-9)
ck("2+1: Fermi pressure (3/4) zeta(3) T^3/(2 pi)", abs(P2/Tc2**3-.75*zeta(3)/(2*pi)) < 1e-6)
x2, y2 = (P2-rho2)/rho2, 3*P2/(P2-rho2)

print("== B. unitary Fermi gas (measured), energies in E_F per particle")
xi, t, s, mu = .376, .167, .73, .42
P_n = .4*(t*s+mu); P0 = .4*mu**2.5       # P/n; P/n of the free gas at the same mu
heat = P_n/P0-xi**-1.5
uni = {xn: heat/(xi**-1.5-xn**-1.5) for xn in (.45, .54)}
yu = t*s/(heat*P0)
rng = np.random.default_rng(1); n = 20000
d = lambda a, e: rng.normal(a, e, n)
m_ = d(.42, .01); h_ = .4*(d(t, .013)*d(s, .13)+m_)/(.4*m_**2.5)-d(xi, .005)**-1.5
print("   heat pressure/P0(mu) %.3f, 16-84 per cent %s" % (heat, np.round(np.percentile(h_, [16, 84]), 2)))
n0sf = xi**1.5*.4*xi                     # P0(mu) at T=0 in n E_F
cond = {xn: n0sf*(xi**-1.5-xn**-1.5) for xn in uni}

print("== C. pure gauge theory")
TH = np.sqrt(3/(2*pi))                   # closed string, units sqrt(sigma)
Tc = lambda N: .5970+.449/N**2           # Lucini, Teper, Wenger eq. 28
def gb(m, T): return m*m*T*T/(2*pi**2)*kn(2, m/T)
spec = {2: [(3.781,1),(5.349,5),(6.017,1),(6.126,1),(7.017,5),(7.22,5)],
        3: [(3.405,1),(4.894,5),(5.276,1),(5.855,1),(6.065,3),(6.32,5),(6.788,5)],
        4: [(3.271,1),(4.742,5),(5.020,1),(5.827,1),(5.956,3),(6.182,5)],
        6: [(3.102,1),(4.678,5),(4.967,1),(6.020,1),(5.847,3),(6.148,5)],
        8: [(3.099,1),(4.660,5),(4.755,1),(5.87,1),(5.801,3),(6.043,5)]}
def pgas(N, T):
    th, nc = (Tc(2), 1) if N == 2 else (TH, 2)
    dens = lambda m: nc/m*(2*pi*th/3/m)**3*np.exp(m/th)
    # large m: exponentials cancel at T = th; use the scaled form
    from scipy.special import kve
    f = lambda m: nc/m*(2*pi*th/3/m)**3*m*m*T*T/(2*pi**2)*kve(2, m/T)*np.exp(m/th-m/T)
    return sum(g*gb(m, T) for m, g in spec[N])+quad(f, 2*spec[N][0][0], np.inf, limit=500)[0]
p, sT = {}, {}
for N in spec:
    T = Tc(N); p[N] = pgas(N, T)/T**4; h = 1e-4*T
    sT[N] = (pgas(N, T)-pgas(N, T-h))/h/T**3
print("   glueballs + closed string, p/T_c^4:", {k: round(v, 4) for k, v in p.items()}, " s/T_c^3:", {k: round(v, 3) for k, v in sT.items()})
print("   lattice SU(3): p 0.0178 (Giusti 2025), 0.0222 (Borsanyi 2012); s 0.2928")
ck("SU(3): gas of glueballs and strings within 30 per cent of the lattice pressure", abs(p[3]/.0178-1) < .30)
light = gb(spec[3][0][0], Tc(3))/Tc(3)**4
print("   lightest glueball m/T_c = %.2f, one state gives p/T^4 = %.4f, massless one %.4f" % (spec[3][0][0]/Tc(3), light, pi**2/90))
p[3], sT[3] = .0178, .2928
r0T = .7457                              # Francis et al. 2015
rho3 = 11/32*3.18/r0T**4                 # Bali et al., r0^-4, in T_c^4
hbarc = .1973269804; Tg = r0T*hbarc/.5   # GeV with r0 = 0.5 fm
rho3s = 11/32*.012/Tg**4
rs = lambda N: rho3*Tc(3)**4*(N/3)**2/Tc(N)**4     # N^2 scaling in sqrt(sigma): assumed
L = {3: 1.175, **{N: N*N*(.766-.34/N**2)**4 for N in (4, 6, 8)}}
print("   rho/T_c^4: large condensate %.2f, old small one %.2f, bag L/4 %.2f" % (rho3, rho3s, L[3]/4))
Tq = .155; Pq = .726*Tq**4; q = {"0.012": 9/32*.012, "0.077": 9/32*.077}

rows1 = [  # substance, line, share P/rho, weight, T s/P
 ("BCS metal, weak coupling", "exact", xb, 1, y1), ("Gross-Neveu 1+1, large N", "exact", x1, 1, y1),
 ("Gross-Neveu 2+1, large N", "exact", x2, 1, y2),
 ("unitary Fermi gas", "normal state 0.45", uni[.45], .5, yu), ("unitary Fermi gas", "normal state 0.54", uni[.54], .5, yu),
 ("QCD, real quarks", "condensate 0.012", Pq/q["0.012"], .5, 5.34/.726), ("QCD, real quarks", "condensate 0.077", Pq/q["0.077"], .5, 5.34/.726),
 ("SU(2) gauge", "scaled condensate, string gas", p[2]/rs(2), 1, sT[2]/p[2]),
 ("SU(3) gauge", "condensate 3.18/r0^4", p[3]/rho3, .5, sT[3]/p[3]), ("SU(3) gauge", "condensate 0.012", p[3]/rho3s, .5, sT[3]/p[3])]
rows1 += [("SU(%d) gauge" % N, "scaled condensate, string gas", p[N]/rs(N), 1, sT[N]/p[N]) for N in (4, 6, 8)]
rows1 += [("Witten's model, leading N", "exact", 0., 1, np.nan), ("hard wall, leading N", "exact", 0., 1, np.nan)]
rows2 = [("SU(%d) gauge" % N, "bag L/4", p[N]/(L[N]/4), 1, sT[N]/p[N]) for N in (3, 4, 6, 8)]
rows2 += [("Witten's model, leading N", "exact", 0., 1, np.nan), ("hard wall, leading N", "exact", 0., 1, np.nan)]
side = [("S1 SU(3), latent heat/condensate 3.18", L[3]/rho3), ("S1 SU(3), latent heat/condensate 0.012", L[3]/rho3s),
        ("S1 SU(8), latent heat/scaled condensate", L[8]/rs(8)), ("S1 hard wall", 4.), ("S1 Witten's model", 6.),
        ("S2 BCS, critical magnetic field", 1.), ("S2 BCS, pair-breaking flow", 2/3),
        ("S2 unitary gas, flow at sound speed, 0.45", xi/3/cond[.45]), ("S2 unitary gas, flow at sound speed, 0.54", xi/3/cond[.54])]
count = 0
def table(rows, tag):
    global count
    print("== %s. share P/rho, kappa canonical, kappa alt (dark energy = the substance), alt read literally, T s/P" % tag)
    wt = {"canonical": 0., "alt": 0., "alt literal": 0.}; tot = 0; ks = []
    for nme, ln, x, w, y in rows:
        k = kap(x); tot += w; count += 1; ks.append((k, w))
        for f, v, win in (("canonical", k, "canonical"), ("alt", k*R, "alt"), ("alt literal", k, "alt")):
            if W[win][0] <= v <= W[win][1]: wt[f] += w
        print("   %-27s %-30s %8.4f  %6.3f  %6.3f  %6.3f  %5.1f" % (nme, ln, x, k, k*R, k, y))
    print("   substances %g; inside the window: " % tot+", ".join("%s %.2g (%.0f per cent)" % (f, v, 100*v/tot) for f, v in wt.items()))
    a = np.log10([k for k, w in ks if k > 0]); ww = np.array([w for k, w in ks if k > 0])
    mm = np.average(a, weights=ww); sd = np.sqrt(np.average((a-mm)**2, weights=ww))
    print("   non-zero ones: geometric mean %.2f, spread a factor %.1f; range %.2f to %.2f" % (10**mm, 10**sd, 10**a.min(), 10**a.max()))
    return wt, tot, mm, sd
w1 = table(rows1, "R1, main"); w2 = table(rows2, "R2, main")
print("== side readings"); 
for nme, x in side: count += 1; print("   %-45s %7.3f  %6.3f  %6.3f" % (nme, x, kap(x), kap(x)*R))
print("== blind log-uniform guess over 0.01 to 10")
for f, (a, b) in W.items(): print("   %s: chance %.3f, expected in R1 %.2f of %g, in R2 %.2f of %g" % (f, np.log(b/a)/np.log(1000), np.log(b/a)/np.log(1000)*w1[1], w1[1], np.log(b/a)/np.log(1000)*w2[1], w2[1]))
print("   kappa values in the tables: %d" % count)
ck("order one: at least two thirds of the non-zero R1 lines lie within 0.05 to 7", np.mean([.05 <= kap(r[2]) <= 7 for r in rows1 if r[2] > 0]) > .66)
ck("no single value: R1 spread is more than a factor 2 (one sigma)", 10**w1[3] > 2)

print("== D. price: 1 + w = T s/rho, and the share needed")
WS = {"BAO+CMB": (-1.055, .036), "+Pantheon+": (-.995, .023), "+Union3": (-.997, .027), "+DES Y5": (-.971, .021)}
def word(opw):
    z = [(-1+opw-m)/e for m, e in WS.values()]
    return "%.1f to %.1f errors, %s" % (min(z), max(z), "EXCLUDED" if min(z) > 3 else "STRAINED" if max(z) > 3 or min(z) > 2 else "ALLOWED")
for nme, ln, x, w, y in rows1+rows2[:1]:
    if x > 0: print("   %-27s %-30s 1+w = %7.3f  %s" % (nme, ln, x*y, word(x*y)))
for lab, k2 in (("kappa 1/2 canonical", .25), ("measured 0.456 canonical", .456**2), ("kappa 1/2 alt", .25/R**2), ("measured 0.377 alt", (.377/R)**2)):
    x = k2/4/pi; print("   %-26s share %.4f; with SU(3)'s T s/P = %.1f: 1+w = %.3f  %s; most T s/P that stays at 1+w = 0.05: %.1f" % (lab, x, sT[3]/p[3], x*sT[3]/p[3], word(x*sT[3]/p[3]), .05/x))

print("== D2. added after review: dark energy = vacuum plus heat, rho -> rho + T s - P (no conserved number)")
cnt = {}
for tag, rows in (("R1", rows1), ("R2", rows2)):
    cnt[tag] = [0., 0.]; vals = []
    for nme, ln, x, w, y in rows:
        if x == 0: continue
        den = 1+x*(y-1); k = kap(x/den); vals.append(k)
        for i, (v, f) in enumerate(((k, "canonical"), (k*R, "alt"))):
            if W[f][0] <= v <= W[f][1]: cnt[tag][i] += w
        print("   %s %-27s %-30s %6.3f  %6.3f   1+w = %5.3f  %s" % (tag, nme, ln, k, k*R, x*y/den, word(x*y/den)))
    print("   %s inside: canonical %g, alt %g; non-zero range %.2f to %.2f" % (tag, *cnt[tag], min(vals), max(vals)))
ck("counting the heat: 2 of 12 inside on both footings in R1", cnt["R1"] == [2., 2.])
print("   SU(3) bag with L = 1.025: %.3f  %.3f" % (kap(.0178*4/1.025), kap(.0178*4/1.025)*R))
print("   densest coexistence over today's mean cold density (0.387 rho): %.1f, %.1f, %.1f; T s/rho from %.2f, %.2f, %.2f to %.2f, %.2f, %.2f" % (
    *[1.471/r/.387 for r in (rho3, rho3s, L[3]/4)], *[.2928/r for r in (rho3, rho3s, L[3]/4)], *[1.471/r for r in (rho3, rho3s, L[3]/4)]))

print("== E. how long expansion keeps it at T_c")
rat = 1.471/.2928
print("   SU(3): coexistence lasts a volume factor %.2f, a factor %.2f in size: back to z = %.2f at most" % (rat, rat**(1/3), rat**(1/3)-1))
print("   largest T s/rho while both phases are present: %.3f (condensate 3.18), %.2f (0.012)" % (1.471/rho3, 1.471/rho3s))
for N in (4, 6, 8): v = 1+L[N]/sT[N]; print("   SU(%d): volume %.0f, z at most %.1f, kappa %.3f (condensate), %.3f (bag)" % (N, v, v**(1/3)-1, kap(p[N]/rs(N)), kap(4*p[N]/L[N])))
print("   above it: at 1.10 T_c the lattice pressure is %.0f times larger, so a0 is %.1f times larger, at a further %.2f in size" % (.237*1.1**4/.0178, np.sqrt(.237*1.1**4/.0178), (3.499*1.1**3/1.471)**(1/3)))

print("== F. its own early radiation, if it has always been there")
rho_mev = (3*(67.4e3/3.0857e22)**2/(8*pi*6.6743e-11)*2.99792458e8**2*.685*(1.054571817e-34*2.99792458e8)**3)**.25/1.602177e-22
Tg0 = 2.7255*8.617333e-2                    # meV
for lab, rr in (("condensate 3.18", rho3), ("condensate 0.012", rho3s), ("bag", L[3]/4)):
    Tcm = rho_mev/rr**.25; s_now = .2928*Tcm**3              # least comoving entropy, all confined today
    Td = (s_now/(4*pi**2/90*16))**(1/3)                       # as an ideal gluon gas scaled to today
    dN = 16*pi**2/30*Td**4/((7/4)*pi**2/30*(4/11)**(4/3)*Tg0**4)
    print("   SU(3), %-17s T_c = %.2f meV = %.0f K; extra radiation = %.0f neutrino kinds (limit about 0.3)" % (lab, Tcm, Tcm/8.617333e-2, dN))
    ck("early radiation far above the limit (%s)" % lab, dN > 30)
print("\n%d checks failed" % len(fail)); sys.exit(1 if fail else 0)
