"""known_answers.py : K2 to K6 of the frozen page (K1, the lone galaxy, is a run of lbl2b.py graded by grade.py).
information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
import sys, time
import numpy as np
from lbl2b import *

h = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
ok = []
def line(name, good, text):
    ok.append(good); print(("PASS " if good else "MISS ") + name + ": " + text, flush=True)

M = 1e10
S = Core(h, 8.0, 1.5 * edge(M) + 3, 45.0, 90.0)
L = S.L
print("grid: cells R %d z %d, active %d %d, to R %.1f z %.1f, far %.0f %.0f, offset %.4g, cell %.2f" % tuple(S.grid))

# ---- the law's functions: the two forms of the same law against each other, U as the integral of E
g = np.geomspace(g1 * 1.001, 5, 40)
e = law_E(g); d = law_D(g)
worst = max(abs(L.law_E(float(x)) / y - 1) for x, y in zip(d, e))
D = np.linspace(0, 1.3, 400001); EE = np.array([L.law_E(float(x)) for x in D[::1]])
U = np.cumsum(np.r_[0, 0.5 * (EE[1:] + EE[:-1]) * np.diff(D)])
wu = max(abs(L.law_U(float(D[i])) - U[i]) / (U[i] + 1e-6) for i in range(0, 400001, 5000))
ws = max(abs((L.law_S(x + 1e-7) - L.law_S(x - 1e-7)) / 2e-7 - L.law_dS(x)) for x in np.linspace(0.02, 0.08, 61))
line("K0 law", worst < 1e-9 and wu < 1e-3 and ws < 1e-4, "E from D against E from g, worst %.1e; U against the integral of E, worst %.1e; slope of S, worst %.1e" % (worst, wu, ws))

# ---- K5 gravity of a round body (Hernquist ball of stars, many bits) against the closed formula
gal = Galaxy(M)
rng = np.random.default_rng(5)
n = 400000
u = (np.arange(n) + 0.5) / n; q = np.sqrt(u * gal.cut); r = gal.a * q / (1 - q)
i = np.arange(n); c = 2 * np.mod(i * 0.7548776662466927 + .3, 1) - 1; p = 2 * np.pi * np.mod(i * 0.5698402909980532, 1); sn = np.sqrt(1 - c * c)
x = np.c_[r * sn * np.cos(p), r * sn * np.sin(p), r * c]
S.load(x, np.zeros_like(x), np.full(n, M / n), np.zeros(n, int)); L.forces()
rt = np.geomspace(1.0, 40, 30); ang = rng.uniform(-1, 1, 30)
pt = np.c_[rt * np.sqrt(1 - ang ** 2), 0 * rt, rt * ang]
v, a, b = S.at(pt, 2)
gr = (a * pt[:, 0] + b * pt[:, 2]) / rt
tr = G * gal.Mstar(rt) / rt ** 2
err = np.abs(gr / tr - 1)
pot = lambda R: np.interp(np.log(R), np.log(gal.r), np.r_[np.cumsum((0.5 * (G * gal.ms[1:] / gal.r[1:] + G * gal.ms[:-1] / gal.r[:-1]) * np.diff(np.log(gal.r)))[::-1])[::-1], 0]) + G * M / gal.R
ep = np.abs(-(v - L_off * M) / pot(rt) - 1) if (L_off := (setattr(L.box_offset, "restype", ct.c_double) or L.box_offset())) else 0
line("K5 gravity", err.max() < 0.01 and ep.max() < 0.01, "pull, worst %.2e (at r = %.2f); height, worst %.2e" % (err.max(), rt[err.argmax()], ep.max()))

# ---- K3 a round halo on the law, its bits spread finely, against sums over shells
n = 400000
uc = (np.arange(n) + 0.5) / n
rc = np.exp(np.interp(uc * gal.mc[-1], gal.mc, np.log(gal.r)))
x = np.c_[rc * sn * np.cos(p), rc * sn * np.sin(p), rc * c]
vz = 100 * np.exp(-rc / 15)                       # a frame that differs from place to place
V = np.c_[0 * rc, 0 * rc, vz]
lab = np.ones(n, int)
m = gal.Mc / n
S.load(x, V, np.full(n, m), lab); L.reset_counts(); L.forces(); L.read_fields()
rr = np.r_[np.geomspace(1e-3, 1, 20001) * gal.R, np.geomspace(1.00001, 60, 20001) * gal.R]
mr = np.interp(np.log(rr), np.log(rc), (np.arange(n) + 0.5) * m, left=0, right=gal.Mc); mr[rr < rc[0]] = 0
dd = G * mr / rr ** 2 / A0
ew = np.array([L.law_E(float(t)) for t in dd]); sw = np.array([L.law_dS(float(t)) for t in dd])
def outer(f): return np.r_[np.cumsum((0.5 * (f[1:] + f[:-1]) * np.diff(rr))[::-1])[::-1], 0]
P1 = outer(A0 * dd) + G * gal.Mc / rr[-1]; H1 = outer(A0 * (ew - BW * sw)); Y1 = outer(A0 * ew)
rt = np.exp(rng.uniform(np.log(1), np.log(1.2 * gal.R), 48)); ang = rng.uniform(-1, 1, 48)
pt = np.c_[rt * np.sqrt(1 - ang ** 2), 0 * rt, rt * ang]
f, a, b = S.at(pt, 0); D3 = np.hypot(a, b) / A0; P3 = -(f - L_off * gal.Mc)
H3 = -S.at(pt, 3)[0]; Y3 = -S.at(pt, 5)[0]
I = lambda q: np.interp(rt, rr, q)
eD, eP, eH, eY = np.abs(D3 / I(dd) - 1), np.abs(P3 / I(P1) - 1), np.abs(H3 - I(H1)) / np.abs(H1).max(), np.abs(Y3 - I(Y1)) / Y1.max()
yb = np.interp(rc, rr, Y1)
def fr1(R): w = yb / np.maximum(R, rc); return (w * vz).sum() / w.sum()
U3 = np.array([S.frame(q, 0) for q in pt[:16]]); U1 = np.array([fr1(R) for R in rt[:16]])
eU = np.abs(U3[:, 2] - U1) / 100; eX = np.abs(U3[:, :2]).max() / 100
line("K3 round halo", max(eD.max(), eP.max(), eH.max(), eY.max(), eU.max(), eX) < 0.03,
     "worst of 48 places: D %.4f  P %.4f  H %.4f (of its largest)  Y %.4f  frame %.4f, across %.4f (of the speed put in, 16 places)" % (eD.max(), eP.max(), eH.max(), eY.max(), eU.max(), eX))
k = [0, 12, 24, 36, 47]; o = np.argsort(rt)[k]
for j in o: print("     r %6.2f  D %.4f / %.4f  P %.0f / %.0f  H %.0f / %.0f  Y %.0f / %.0f" % (rt[j], D3[j], I(dd)[j], P3[j], I(P1)[j], H3[j], I(H1)[j], Y3[j], I(Y1)[j]))
mid = S.mids(); print("     middle of the halo found at z = %.3f; H at the middle %.0f, at the edge %.0f; P at the middle %.0f, at the edge %.0f; Y at the middle %.0f" % (mid[0], H1[0], np.interp(gal.R, rr, H1), P1[0], np.interp(gal.R, rr, P1), Y1[0]))

# ---- K2 the force is the slope of the energy, in a two-halo state out of shape
X, V, mm, lab, org, info = pair(M, 0.15, 4000, 2000, 11)
X[:, 2] -= np.where(org == 2, 30.0, 0) ; X[:, 2] *= np.where(org == 1, 0.9, 1.1)
cold = np.where(lab > 0)[0]; lab = lab.copy()
sw_ = rng.choice(cold, 400, replace=False); lab[sw_] = 3 - lab[sw_]; lab[rng.choice(cold, 200, replace=False)] = 3
S.load(X, V, mm, lab); L.forces(); A = S.state()[2]
def etot():
    L.forces(); q = S.energies(); return q[1] + q[2] + q[3]
rel = {0: [], 1: [], 2: [], 3: []}
for l in range(4):
    for i in rng.choice(np.where(lab == l)[0], 12, replace=False):
        for ax in (0, 2):
            s = 2e-3; f = []
            for sg in (1, -1):
                Y = X.copy(); Y[i, ax] += sg * s; S.load(Y, V, mm, lab); f.append(etot())
            num = -(f[0] - f[1]) / (2 * s) / mm[i]
            rel[l].append(abs(num - A[i, ax]) / np.linalg.norm(A[i]))
al = np.concatenate([rel[l] for l in rel])
line("K2 slope", np.median(al) < 1e-4 and al.max() < 1e-2, "relative difference, median %.1e, worst %.1e (stars %.1e, calm 1 %.1e, calm 2 %.1e, broken %.1e)" % (np.median(al), al.max(), *[max(rel[l]) for l in range(4)]))

# ---- K4 and K6 touches: momentum, energy, odds
S.load(X, V, mm, lab); L.forces()
rng2 = np.random.default_rng(3)
V2 = V + rng2.normal(scale=150, size=V.shape) * (lab > 0)[:, None]
fast = rng2.choice(cold, 600, replace=False); V2[fast] += rng2.normal(scale=900, size=(600, 3))
L.seed_rng(7); res = []; z = np.zeros(4)
S.load(X, V2, mm, lab); L.reset_counts(); L.forces()
mom = 0; en = 0; enx = 0; tot = 0
for it in range(60):
    x0, v0, _, l0 = S.state(); e0 = S.energies(); c0 = S.counts()
    L.touches(0.004 * GYR)
    x1, v1, _, l1 = S.state(); e1 = S.energies(); c1 = S.counts()
    mom = max(mom, np.abs((mm[:, None] * (v1 - v0)).sum(0)).max() / (mm[:, None] * np.abs(v0)).sum())
    enx = max(enx, abs(e1[:4].sum() - e0[:4].sum() + c1[23] - c0[23]) / abs(e0[:4].sum()))
    en += e1[:4].sum() - e0[:4].sum() + c1[22] - c0[22]; tot += c1[22] - c0[22]
c = S.counts()
line("K4 touches", mom < 1e-12 and enx < 1e-9, "momentum change over the summed size, worst %.1e; energy against the exact book, worst %.1e of the binding; the book by the letter off by %.1e of the binding after %d changes of label, let go and broken" % (mom, enx, en / abs(e0[:4].sum()), c[7] + c[8] + c[10] + c[11]))
sig = (c[3] - c[1]) / np.sqrt(c[2])
line("K6 odds", abs(sig) < 4, "%d touches where the odds add up to %.1f: %.2f standard deviations; pairs per step %.3f of half the cold bits" % (c[3], c[1], sig, c[0] / 60 / (len(cold) / 2)))
print("     counts: same %d, blocked %d, done %d, 1 to 2 %d, 2 to 1 %d, by the deeper P %d, let go %d, broken by speed %d, fast but short %d, broken slowed %d, too fast %d" % tuple(c[[4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]]))
t0 = time.time()
S.load(X, V, mm, lab); L.forces(); L.advance(40, 0.0005, 0); t1 = time.time(); L.touches(0.002); t2 = time.time()
print("     time: %.1f ms a step, %.1f ms a round of touches" % ((t1 - t0) / 41 * 1e3, (t2 - t1) * 1e3))
print("KNOWN ANSWERS K0, K2 to K6:", "ALL HOLD" if all(ok) else "NOT ALL HOLD", "| cell", h)
