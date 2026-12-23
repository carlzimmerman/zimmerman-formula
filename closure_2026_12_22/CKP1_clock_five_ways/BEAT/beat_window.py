"""CKP1 BEAT, steps 1, 2 and 5: is there a frequency at all? No sky data. python3 -B beat_window.py [control]
k = omega/c. Halo with the swinging push (time mean): r^2 g^2/(a0+g) = G M_b + k^2 int (phi - E) r^2 dr, phi = E at the halo's end.
control: the light travel limit is taken away (k free up to 1e5 per Mpc); then the window must read OPEN, exit 1."""
import sys, math, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
CTRL = len(sys.argv) > 1; L = []; BAD = 0
def P(s): print(s); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
G = 6.6743e-11; C = 2.99792458e8; MS = 1.98847e30; KPC = 3.0856775814913673e19; GYR = 3.15576e16; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); MB = (1e10, 6e10, 2e11)
def halo(Mb, a0, k, Re, n=1500, sgn=1.):
    """pull on a grid by repeated solving; k per Mpc, Re kpc; None if the pull has no solution"""
    r = np.geomspace(1., Re, n) * KPC; kk = k / (1e3 * KPC); src = np.full(n, G * Mb * MS); f = lambda s: (s / r**2) / 2 + np.sqrt((s / r**2)**2 / 4 + (s / r**2) * a0); g0 = f(src); g = g0
    for _ in range(200):
        d = np.diff(r); I = np.r_[0, np.cumsum((g[1:] + g[:-1]) / 2 * d)]; ph = I - I[-1]; w = ph * r * r; s = src + sgn * kk**2 * np.r_[0, np.cumsum((w[1:] + w[:-1]) / 2 * d)]
        if (s <= 0).any(): return None
        gn = f(s)
        if abs(gn / g - 1).max() < 1e-10: break
        g = gn
    return abs(g / g0 - 1).max(), abs(ph[0]) / C**2
P("1. Largest k = omega/c that leaves the law within 5 per cent out to 100 kpc (the halo ends there: the kindest case), and with an end at 300 kpc")
KM = {}
for f, a in A0.items():
    for Re in (100., 300.):
        v = []
        for m in MB:
            def h(k):
                q = halo(m, a, k, Re); return .05 - (1. if q is None else q[0])
            v.append(brentq(h, .1, 60, xtol=1e-3))
        KM[f, Re] = v; P(f"  {f:9s} end {Re:.0f} kpc: " + " ".join(f"{x:.2f}" for x in v) + "  per Mpc for M_b 1e10, 6e10, 2e11")
e = halo(6e10, A0["canonical"], 0., 100.)[0]; ck(e < 1e-12, f"k = 0 gives the law back ({e:.0e})")
P("2. Turns of difference in a fall: N = k eps c T/(2 pi), eps = difference in depth over c^2, T = 4.2 Gyr (soft since redshift 0.5) or 10 Gyr")
open_ = {}
for f in A0:
    kmax = 1e5 if CTRL else max(KM[f, 100.])
    for eps in (1e-7, 1e-6, 1e-5):
        for T in (4.2, 10.):
            N = kmax / (1e3 * KPC) * eps * C * T * GYR / (2 * math.pi); open_[f, eps, T] = N; P(f"  {f:9s} k {kmax:9.2f}  eps {eps:.0e}  T {T:4.1f} Gyr: {N:.2e} turns; one turn needs k = {kmax/N:.2e} per Mpc, {1/N:.1e} times too much")
b = {f: open_[f, 1e-5, 10.] for f in A0}; P("  Plain form: N = (k d)(v/c)/(2 pi) since eps = (v/c)^2 and T = d/v. So calm (k d about 1) and beating (N of 1) differ by c/v, whatever the galaxy.")
for f in A0: P(f"  WINDOW {f}: " + ("OPEN" if b[f] >= 1 else "SHUT") + f" (best corner {b[f]:.2e} turns)")
P("3. Early medium, one phase everywhere. Unevenness t^p: p^2 + p/3 = (2/3)(1 - s), s = K^2/(K^2 - k^2), K the wave's own number then")
for z, q in ((3000, .1), (3000, 5.), (1000, 1.), (3, 5.)):
    for f in A0:
        k = max(KM[f, 100.]); K = q * (1 + z); s = K * K / (K * K - k * k); D = 1 / 9 + 8 / 3 * (1 - s); p = (-1 / 3 + math.sqrt(D)) / 2 if D >= 0 else float("nan"); P(f"  {f:9s} z {z:5d}, {q:4.1f} per Mpc comoving: K/k = {K/k:.1e}, s = {s:.6f}, growing p = " + (f"{p:.6f}" if D >= 0 else "none, it swings") + " (ordinary cold matter 0.666667)")
P("4. The swinging cube (a0 = 1, t = pull of the charge). Law: push t/(1-t) = t + t^2 + ...")
q = math.sqrt(2); av = lambda F: quad(F, 0, math.pi / 2, epsabs=1e-12, limit=200)[0] * 2 / math.pi
c2 = q**3 * av(lambda x: math.cos(x)**3); P(f"  form B's own function, charge times sqrt(2) cos: mean push t + {c2:.4f} t^2, so weak pulls follow the law with a0/{c2:.4f}")
for x in (.01, .1, .5, 1., 2., 2.4):
    t = x / (1 + x); m = av(lambda y: q * math.cos(y) * q * t * math.cos(y) / (1 - q * t * math.cos(y))); P(f"  g = {x:5.2f} a0: mean push over the needed one {m/x:.3f}")
P(f"  above g = {1/(q-1):.3f} a0 the peak has no solution at all")
H = [1 / (q**(n + 1) * av(lambda x, n=n: math.cos(x)**(n + 1))) for n in range(1, 401)]
for t in (.1, .5, .8): m = av(lambda x: q * math.cos(x) * sum(h * (q * t * math.cos(x))**(n + 1) for n, h in enumerate(H))); ck(abs(m / (t / (1 - t)) - 1) < 1e-6, f"a function made for the purpose (all terms positive) gives the law back at charge pull {t}: {m:.6f} against {t/(1-t):.6f}")
P("5. Radiation of a swinging whole halo, 1e12 Msun, massless push, P = G M^2 omega^2/c")
for k in (1., max(KM["canonical", 100.])): w = k * C / (1e3 * KPC); Pw = G * (1e12 * MS)**2 * w * w / C; P(f"  k {k:.2f} per Mpc, one swing {2*math.pi/w/GYR*1e3:.2f} Myr: held energy M (200 km/s)^2 gone in {1e12*MS*4e10/Pw/GYR*1e3:.2g} Myr; rest energy in {1e12*MS*C*C/Pw/GYR:.2g} Gyr")
r = (1e-1)**2 * 1.989e-29; P("  Own energy of the field: v^2/c^2 of the halo's mass, about 1e-6; seen nowhere.")
P("6. Two clusters, eps 3e-5, 1 Gyr: " + ", ".join(f"{f} {max(KM[f,100.])/(1e3*KPC)*3e-5*C*GYR:.2f} rad" for f in A0) + ": in step, the push stays")
if CTRL: P("CONTROL: the window reads " + ("OPEN, as it must" if min(b.values()) >= 1 else "SHUT, the control does not bite")); BAD += 1
P("Termination line: CKP1 BEAT; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open("beat_window" + ("_CONTROL" if CTRL else "") + ".out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
