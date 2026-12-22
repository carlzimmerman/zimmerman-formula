#!/usr/bin/env python3
"""NWT21: the vacuum as a graviton condensate. Steps 1 to 7 of CANDIDATES.md. Run: nice -n 10 python3 nwt21.py [--mutate]
Exit 0: controls pass and the word is FAILS AT (lensing) on both footings. Exit 1 otherwise. Reads two stored tables, writes only its .out and .json."""
import json, os, re, sys
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = "--mutate" in sys.argv
G, C, MSUN, KPC, AU, GYR = 6.6743e-11, 2.99792458e8, 1.98847e30, 3.0857e19, 1.495978707e11, 3.15576e16
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
H0 = 67.4e3 / 3.0857e22; OL = 0.685; RHOL = OL * 3 * H0**2 / (8 * np.pi * G)
OUT, RES, OK = [], {}, []
def P(s=""): print(s); OUT.append(s)
def check(n, ok): OK.append(bool(ok)); P(f"  [{'PASS' if ok else 'FAIL'}] {n}")

P(f"NWT21{' MUTATE: light feels the full pull' if MUT else ''}; information only; footings never pooled")
P("\n1. Off spheres: Kuzmin disc, scale b. R1 = mass inside r, pull to the centre; R2 = local size, direction of g_N")
def kuz(R, z, b=1.0):            # G M a0 = 1 for the dark part
    s = np.sqrt(R*R + (z+b)**2); r = np.hypot(R, z)
    gN = np.array([R, z+b]) / s**3                 # G M = 1
    # Kuzmin surface density: mass inside a sphere of radius r cuts the plane at R = r
    m = 1 - b / np.sqrt(r*r + b*b)
    return np.sqrt(m)/r * np.array([R, z])/r, gN/np.linalg.norm(gN)**0.5
tab = {}
for R in (0.5, 1, 2, 5, 10):
    a, b_ = kuz(R, 0.0); tab[R] = float(a[0]/b_[0])
    P(f"  in the plane, R/b = {R:4}: R1/R2 of the radial pull = {tab[R]:.3f}")
check("closed form (4 - 2 sqrt2)^(1/2) at R = b", abs(tab[1] - np.sqrt(4-2*np.sqrt(2))) < 1e-12)
a, b_ = kuz(1.0, 0.1); P(f"  just above the disc, R = b, z = 0.1 b: vertical pull R1/R2 = {a[1]/b_[1]:.3f}")
RES["disc"] = dict(plane=tab, vertical=float(a[1]/b_[1]))
h = 1e-4
curl = (kuz(1, .5+h)[1][0]-kuz(1, .5-h)[1][0]-kuz(1+h, .5)[1][1]+kuz(1-h, .5)[1][1])/(2*h)
check(f"R2 has no curl above the disc ({curl:.1e})", abs(curl) < 1e-6)
curl1 = (kuz(1, .5+h)[0][0]-kuz(1, .5-h)[0][0]-kuz(1+h, .5)[0][1]+kuz(1-h, .5)[0][1])/(2*h)
P(f"  curl of R1 at the same point {curl1:.1e}: a central force depending on r only, so it conserves energy too")
P("  Both agree on every sphere. The premises do not choose between them: NOT DETERMINED.")

P("\n2. Shape on spheres: y + sqrt(y) against the law, y = g_N/a0")
y = np.logspace(-6, 6, 240001); law = y/2 + np.sqrt(y*y/4 + y); d = np.log10((y+np.sqrt(y))/law); i = d.argmax()
P(f"  largest excess {d[i]:.4f} dex at y = {y[i]:.3f}; never below the law"); check("0.097 dex at 2.25 (HZN2 Q4)", abs(d[i]-.097) < 1e-3 and abs(y[i]-2.25) < .05)
RES["shape_dex"] = float(d[i])

P("\n5a. Exact lensing ratio of the dark part (metric in areal radius; weak field)")
# g_tt = -(1 + 2 Phi), g_rr = 1 + 2 lam: alpha = b int [Phi'/r + lam/r^2] dz ; energy density gives lam = G m / r, pressure gives none
def defl(s, b=1.0):              # a_D = 1/r (flat curve, V = 1); energy share gives m_D = (1-s) r, so lam = 1 - s
    return 2*quad(lambda t: b/(b*b+t*t)*(1 + (1-s)), 0, np.inf)[0]
for s in (0, .5, 1): P(f"  pressure share s = {s}: deflection {defl(s)/np.pi:.4f} pi V^2/c^2; dark lensing / dark dynamics = {defl(s)/defl(0):.4f}")
check("s = 0 is the isothermal sphere, 2 pi V^2", abs(defl(0)/(2*np.pi)-1) < 1e-8); check("ratio = 1 - s/2", abs(defl(1)/defl(0)-.5) < 1e-8)
pt = lambda p, dp, r: p + r/2*dp
P(f"  outside the baryons p goes as 1/r^2, so the sideways pressure p + r p'/2 = {pt(1.,-2.,1.):.1f} at leading order")

src = open(os.path.join(REPO, "nbody_2026", "stage12_lensing_stack_fit_2026.py")).read()
M = np.array(eval(re.search(r"M24 = np\.array\((\[.*?\n\])\)", src, re.S).group(1)))
x, o, sg = M[:, 0], M[:, 1], np.hypot(M[:, 2], M[:, 3])
B = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
CONV = 4*4.52e-30*3.086e16
t = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt"), comments="#")
tc = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"), comments="#")
gb, go = t[:, 0], CONV*t[:, 1]/t[:, 4]; CI = np.linalg.inv((tc[:, 4]/tc[:, 6]).reshape(len(gb), -1)*CONV**2)
D = np.linspace(-1.5, 1.5, 3001)
def pred(gB, a0, s): return gB + (1 - s/2)*np.sqrt(a0*gB)
def m24(a0, s, dl): return float(np.sum(((o - np.log10(pred(10**(x+dl), a0, s)))/sg)**2))
def b21(a0, s, dl): v = go - pred(gb*10**dl, a0, s); return float(v@CI@v)
def prof(f, a0, s, w): q = [f(a0, s, e) + (e/w)**2 for e in D]; j = int(np.argmin(q)); return q[j], D[j]

for foot, a0 in FOOT.items():
    P(f"\n=== {foot}, a0 = {a0:.4e} m/s^2"); r = RES[foot] = {}
    m1, m2, dd = 7e10*MSUN, 1.5e10*MSUN, 50*KPC
    F = np.sqrt(a0*G)/dd*np.sqrt(m1*m2)*(np.sqrt(m1)-np.sqrt(m2)); f12 = m1*np.sqrt(a0*G*m2)/dd
    r["pair"] = F/f12
    P(f"3. Pair 7e10 and 1.5e10 Msun, 50 kpc: the two dark forces differ by {F/f12:.3f} of the larger; the pair would push itself at {F/(m1+m2):.2e} m/s^2")
    P("   the fluid must carry that; no equation of motion for it is given: NOT EVALUABLE")
    gs = G*MSUN/(9.54*AU)**2; aD = np.sqrt(a0*gs); tide = aD/(9.54*AU); L = C/H0
    r["saturn"] = tide/5.2e-27; r["r0_AU"] = np.sqrt(2*G*MSUN/C**2*L)/AU
    P(f"4. Saturn without the hand switch: extra pull {aD:.2e} m/s^2, tide / bound {tide/5.2e-27:.2e} (FAILS); with it, off inside r0 = {r['r0_AU']:.0f} AU, nothing is left: passes by hand only")
    P(f"   the switch radius is where g_B = c H0/2 = {C*H0/2:.2e}; every lensing point below has g_B <= {10**x.max():.1e}, so all lie outside it, in the authors' domain")
    s = 0.0 if MUT else 1.0
    raw = m24(a0, s, 0) - m24(a0, 0, 0); (c1, e1), (c0, e0) = prof(m24, a0, s, .2), prof(m24, a0, 0, .2); dc = c1 - c0
    f1, f0 = prof(m24, a0, s, 1e9), prof(m24, a0, 0, 1e9)
    bb1, bb0 = prof(b21, a0, s, .2), prof(b21, a0, 0, .2)
    word = "FAILS AT (lensing)" if dc > 9 else "NOT EVALUABLE"
    r.update(raw=raw, dchi2=dc, shift_E1=e1, shift_full=e0, chi2_E1=c1, chi2_full=c0, free=f1[0]-f0[0], shift_free=f1[1], b21=bb1[0]-bb0[0], word=word)
    P(f"5b. Mistele et al. 2024, 15 bins: Delta chi2 {raw:.1f} with no shift; {dc:.1f} with the 0.2 dex prior (chi2 {c1:.1f} at {e1:+.3f} dex against {c0:.1f} at {e0:+.3f} dex); breaker 9")
    P(f"    information: free shift, Delta chi2 {f1[0]-f0[0]:+.1f} at {f1[1]:+.3f} dex (x {10**f1[1]:.1f} in baryon mass) against {f0[1]:+.3f}; other priors 0.1: {prof(m24,a0,s,.1)[0]-prof(m24,a0,0,.1)[0]:.1f}, 0.3: {prof(m24,a0,s,.3)[0]-prof(m24,a0,0,.3)[0]:.1f}")
    P(f"    cross-check, Brouwer et al. 2021, 15 points with covariance, same prior: Delta chi2 {bb1[0]-bb0[0]:.1f} (chi2 {bb1[0]:.1f} against {bb0[0]:.1f}; neither fits well)")
    P("7. Response and pressure (M_b = 1e11 Msun)")
    for rk in (10, 30, 100):
        rr = rk*KPC; ad = np.sqrt(a0*G*1e11*MSUN)/rr; p = ad/(4*np.pi*G*rr); r[f"p_over_rhoL_{rk}"] = p/RHOL
        P(f"   r = {rk:3d} kpc: p/c^2 = {p:.2e} kg/m^3 = {p/RHOL:.1e} x the dark-energy density; crossing time at 200 km/s {rr/2e5/GYR:.3f} Gyr; 1/H = {1/H0/GYR:.1f} Gyr is {1/H0/(rr/2e5):.0f} x longer")
    P(f"WORD ({foot}): {word}")

P("\n6. Cold share")
q = lambda f: (np.sqrt(8/f-3)-1)/2
P(f"  published: baryons = 0.05 of the dark energy gives {q(.05):.2f}; with 0.0493/0.685 = {.0493/.685:.4f} the same formula gives {q(.0493/.685):.2f}. Factors of order one were dropped in its inputs.")
z = 1100; P(f"  dark-energy share at z = {z}: {OL/(0.315*(1+z)**3*(1+(1+z)/3400)):.1e}. E1 adds no energy density at all, so it supplies no cold component; the authors limit the model to today.")
check("published 5.77", abs(q(.05)-5.77) < .01); RES["ratio"] = [float(q(.05)), float(q(.0493/.685))]
words = [RES[f]["word"] for f in FOOT]; good = all(OK) and all(w == "FAILS AT (lensing)" for w in words)
P(f"\ncontrols {sum(OK)}/{len(OK)}; words {words}; exit {0 if good else 1}")
tag = "_MUTATE" if MUT else ""
open(os.path.join(HERE, f"nwt21{tag}.out"), "w").write("\n".join(OUT)+"\n"); json.dump(RES, open(os.path.join(HERE, f"nwt21{tag}.json"), "w"), indent=1, default=float)
sys.exit(0 if good else 1)
