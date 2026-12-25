#!/usr/bin/env python3
"""RSG1, run R3 (FROZEN_CRITERIA.md b7c5b4f205): round ripples of any size of a whole galaxy, calm charge in place, the resting galaxy of EWG1 (imported, read only).
  python3 -B rsg1_galaxy.py -> rsg1_galaxy.out
The cells are the action's own: S = sum N_i [V_i (F(x_i) - Theta_i^2/2)] - charge y N; varied cell by cell, so its energy is kept exactly.
Units: x = -y'/a0, D = 4 pi G P/a0, r in kpc, time in a0/sqrt(lam/2) kpc^2, Theta = theta sqrt(lam/2)/a0. Section 2 for round ripples:
  (r^2 N D)' = c N, c = (r^2 D_rest)';   dy/dt = N Theta'/D;   dTheta/dt = (r^2 N')'/r^2;   outside the push theta = 0 and N = 1 + const/r
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "EWG1_extra_wave_around_a_galaxy")); ARG, sys.argv = sys.argv[1:], sys.argv[:1]
from decimal import Decimal as Dc, getcontext
from multiprocessing import Pool
import numpy as np, ewg1_round_galaxy as E2
from rsg1_plane import LAM, FOOT
class Round:
    def __init__(g, Mb, ft, rh, n, num, plain=False, where="held", share=1):
        """where: 'whole' = out to the place where the push ends, three cells in the soft shell between 0.08 a0 and 0; 'held' = y held at 0.98 of the calm charge's edge"""
        G = E2.Galaxy(Mb, ft, rh); g.a, g.n, g.re, g.num, g.plain = G.a, n, G.re, num, plain; whole = where == "whole"; rb = G.r80 * (1 - 1e-9) if whole else .98 * G.re; r = np.concatenate([np.geomspace(.02, 1, 2000)[:-1], np.linspace(1, rb, 20000)]); x = G.slope(r); d = np.sqrt(E2.flux(x) / np.sqrt(E2.stiff(x))); ph = np.concatenate([[0], np.cumsum((d[1:] + d[:-1]) / 2 * np.diff(r))])
        f = np.concatenate([np.interp(np.linspace(0, ph[-1], n - 2), ph, r), np.linspace(G.r80, G.rt, 4)[1:]]) if whole else np.interp(np.linspace(0, ph[-1], n + 1), ph, r); c = (f[1:] + f[:-1]) / 2; g.rc = c; q = lambda v: [num(repr(float(a))) if num is Dc else float(a) for a in v]; g.r, C = q(f), q(c); n_ = num; g.eps = n_(3) / n_(1000); g.D0 = n_(8) / n_(108); g.one = n_(1); g.sh = n_(share); g.x = q(np.maximum(G.slope(c), 1e-6)); g.G = G; g.rb = rb
        g.h = [g.r[i + 1] - g.r[i] for i in range(n)]; g.V = [(g.r[i + 1] ** 3 - g.r[i] ** 3) / 3 for i in range(n)]; g.w = [v / h for v, h in zip(g.V, g.h)]; g.dr = [C[i + 1] - C[i] for i in range(n - 1)]; wD = [w * g.D(x) for w, x in zip(g.w, g.x)]; g.C = [(wD[i + 1] - wD[i]) / 2 for i in range(n - 1)]; b = 2 * g.r[n] ** 2 / g.h[-1]; g.k = g.r[n] * b / (b + g.r[n])
        y = [n_(0)] * (n + 1)
        for i in range(n - 1, -1, -1): y[i] = y[i + 1] + g.x[i] * g.h[i]
        g.y = y; g.yr = E2.TK * g.a / math.sqrt(LAM / (1 + 1.5 * LAM) / 2)
    def D(g, x): q = x / (g.one + x); return (q if g.plain or q > g.D0 else g.D0) + g.eps * x
    def rate(g, y, Th):
        """y on faces 0 .. n-1 (y_n = 0), Theta in cells 0 .. n-2 (the last one stays 0)"""
        n = g.n; x = [(y[i] - y[i + 1]) / g.h[i] for i in range(n)]; wD = [w * g.D(a) for w, a in zip(g.w, x)]; N = [g.one]
        for i in range(n - 1): N.append(N[-1] * (wD[i] + 2 * g.sh * g.C[i]) / (wD[i + 1] - 2 * (g.one - g.sh) * g.C[i]))   # the charge between two cells: a share sh sees the inner N, the rest the outer; sh = 1 keeps N above 0 at any size
        last = g.r[n - 1] ** 2 / g.dr[-1]; s = g.k / (g.k * N[-1] + last * (N[-1] - N[-2])); N = [s * a for a in N]; ph = [a * b for a, b in zip(wD, N)]; T = list(Th) + [g.one * 0]
        fl = [g.r[i + 1] ** 2 * (N[i + 1] - N[i]) / g.dr[i] for i in range(n - 1)]; Tt = [(fl[i] - (fl[i - 1] if i else 0)) / g.V[i] for i in range(n - 1)]; yt = [g.one * 0] + [g.r[i + 1] ** 2 * N[i] * N[i + 1] * (T[i + 1] - T[i]) / g.dr[i] / (ph[i] + 2 * g.sh * g.C[i] * N[i]) for i in range(n - 1)]; return yt, Tt, N, x
    def table(g, e):
        n = g.n; z = [g.one * 0] * (n - 1); m = 2 * n - 2; J = [[None] * m for _ in range(m)]                         # unknowns y_1 .. y_n-1, Theta_0 .. Theta_n-2
        for j in range(m):
            o = []
            for s in (1, -1):
                y, T = list(g.y), list(z)
                if j < n - 1: y[j + 1] += s * e
                else: T[j - n + 1] += s * e
                a, b, _, _ = g.rate(y, T); o.append(a[1:n] + b)
            for i in range(m): J[i][j] = (o[0][i] - o[1][i]) / (2 * e)
        return J
def solve(A, b):
    A = [r[:] + [c] for r, c in zip(A, b)]; n = len(A)
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(A[k][i])); A[i], A[p] = A[p], A[i]
        for k in range(i + 1, n):
            f = A[k][i] / A[i][i]
            if f: A[k] = [a - f * c for a, c in zip(A[k], A[i])]
    x = [0] * n
    for i in range(n - 1, -1, -1): x[i] = (A[i][n] - sum(A[i][j] * x[j] for j in range(i + 1, n))) / A[i][i]
    return x
def small(job):
    Mb, ft, rh, n = job[:4]; getcontext().prec = 60; g = Round(Mb, ft, rh, n, Dc, where=job[4] if len(job) > 4 else "held", share=job[5] if len(job) > 5 else Dc("0.5")); J = np.array([[float(a) for a in r] for r in g.table(Dc(10) ** -20)]); m = n - 1; S2 = J[:m, m:] @ J[m:, :m]; o = np.linalg.eigvals(S2); return np.sort_complex(o), g.yr, g.G, g.rb
def run(job):
    Mb, ft, rh, n, sgn, step, plain, wh, sh = job; sh = Dc(sh); o, yr, _, _ = small((Mb, ft, rh, n, wh, sh)); low = math.sqrt(o.real.min()); ratio = math.sqrt(o.real.max()) / low; getcontext().prec = P_ = int(70 + 3.5 * ratio); g = Round(Mb, ft, rh, n, Dc, plain, wh, sh); m = n - 1; J = g.table(Dc(10) ** -(P_ // 3)); s0 = Dc(repr(low * 1.0001)); A = [[a - (s0 if i == j else 0) for j, a in enumerate(r)] for i, r in enumerate(J)]; v = [Dc(1)] * (2 * m)
    for _ in range(max(6, P_ // 8)):                                           # the slowest growing ripple to many digits: shifted inverse steps; each gains about 3 digits
        v = solve(A, v); q = max(v, key=abs); v = [a / q for a in v]
        if _ > 4: lam = sum(a * b for a, b in zip(J[0], v)) / v[0]; A = [[a - (lam * (1 + Dc(10) ** -(P_ // 2)) if i == j else 0) for j, a in enumerate(r)] for i, r in enumerate(J)]
        if _ > 11: break
    dy = [Dc(0)] + v[:m] + [Dc(0)]; dx = [(dy[i] - dy[i + 1]) / g.h[i] for i in range(n)]; q = max((abs(a / b) for a, b in zip(dx, g.x))); i0 = max(range(n), key=lambda i: abs(dx[i] / g.x[i])); q = q.copy_sign(dx[i0]) * sgn; y = [a + Dc("0.01") * b / q for a, b in zip(g.y, dy)]; Th = [Dc("0.01") * b / q for b in v[m:]]
    t, u = 0., 1 / low; fl = lambda v: np.array([float(a) for a in v]); top, end, big, marks = 1., "goes on", 0., {}; F = lambda x: np.where(x > .08, (0 if plain else E2.D0 * .08 - .08 + math.log(1.08)) + x - np.log(1 + x), x - np.log(1 + x) if plain else E2.D0 * x) + .0015 * x * x
    def energy(y, Th, N, x): return np.sum(fl(g.V) * F(fl(x))) - np.sum(2 * fl(g.C) * fl(y)[1:n]) - np.sum(fl(g.V)[:m] * fl(Th) ** 2) / 2
    _, _, N, x = g.rate(y, Th); e0 = energy(y, Th, N, x); ref = np.sum(fl(g.V) * F(fl(g.x))); drift = 0.
    for k in range(200000):
        k1, h1, N, x = g.rate(y, Th); xf, Nf = fl(x), fl(N); top = max(top, Nf.max()); big = max(big, np.abs(xf / fl(g.x) - 1).max()); kx = fl([(k1[i] - (k1[i + 1] if i + 1 < n else 0)) / g.h[i] for i in range(n)]); down = np.where(kx < 0, xf / np.maximum(-kx, 1e-300), 1e300)
        for q in (2, 10, 100, 1e3, 1e4):
            if q not in marks and Nf.max() >= q: marks[q] = t / u
        if Nf.max() < 100: drift = max(drift, abs(energy(y, Th, N, x) - e0) / ref)
        if Nf.max() > 1e4: end = "N to infinity"; break
        if Nf.min() <= 0: end = "no N above 0"; break
        if xf.min() < 1e-5 * fl(g.x).min(): end = "push lets go"; break
        if t > 100 * u: break
        dt_ = min(step / (ratio * low * max(1, Nf.max()) ** 2), step / 3 * down.min()); dt = Dc(repr(float(dt_))); st = lambda a, b, c: [p + c * q for p, q in zip(a, b)]
        k2, h2, _, _ = g.rate(st(y, k1 + [Dc(0)], dt / 2), st(Th, h1, dt / 2)); k3, h3, _, _ = g.rate(st(y, k2 + [Dc(0)], dt / 2), st(Th, h2, dt / 2)); k4, h4, _, _ = g.rate(st(y, k3 + [Dc(0)], dt), st(Th, h3, dt))
        y = [a + dt / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(y, k1 + [Dc(0)], k2 + [Dc(0)], k3 + [Dc(0)], k4 + [Dc(0)])]; Th = [a + dt / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(Th, h1, h2, h3, h4)]; t += dt_
    i = int(np.argmin(xf / fl(g.x))); return dict(job=job, end=end, t=t / u, yr=u * yr, top=top, r=float(g.rc[i]), x0=float(g.x[i]), big=big, marks=marks, drift=drift, Nend=Nf, xend=xf / fl(g.x), rc=g.rc, i=i, steps=k, prec=P_, re=g.re, rb=float(g.r[n]))
if __name__ == "__main__":
    L, bad = [], []
    def say(s=""): L.append(s); print(s, flush=True)
    def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
    GAL = [(Mb, ft, rh) for ft in FOOT for Mb, rh in ((1e10, 3.), (1e11, 6.))]; want = {(1e10, "canonical"): .1318, (1e10, "alt"): .1310, (1e11, "canonical"): 1.346, (1e11, "alt"): 1.341}; say("RSG1, R3: round ripples of any size of a whole galaxy, lam = 0.001")
    if "small" in ARG:
        for g_ in GAL[:2]:
            for wh in ("whole", "held"):
                for n in (12, 16, 24, 32): o, yr, G, rb = small((*g_, n, wh)); say("  %s %s n %d: slowest %s yr" % (g_[:2], wh, n, " ".join("%.4g" % (yr / math.sqrt(q)) for q in np.sort(o.real)[:4])))
                v = E2.motions(G, 60, 1e-3, span=None if wh == "whole" else (None, rb)); w = v[0].real; w = np.sort(np.abs(w[w < 0]))[:0] if 0 else np.sort(np.abs(w))[::-1][:v[2]][::-1][:4]; say("     EWG1's own tables: %s yr; edge of charge %.1f, held at %.1f, pull there %.3f a0" % (" ".join("%.4g" % (E2.TK / math.sqrt(q)) for q in w), G.re, rb, float(G.slope(np.array([rb]))[0])))
        sys.exit()
    jobs = [(*g_, n, s, .08, False, "held", "1") for n in (16, 12) for g_ in GAL for s in (1, -1)] + [(*GAL[1], 12, 1, .04, False, "held", "1")] + [(*GAL[1], 12, s, .08, True, "held", "1") for s in (1, -1)] + [(*g_, 12, s, .08, False, "held", "0.5") for g_ in (GAL[1], GAL[3]) for s in (1, -1)]
    with Pool(4) as po: R = po.map_async(run, jobs, chunksize=1); K = [small((*g_, 24, wh)) for g_ in GAL for wh in ("whole", "held")]; R = R.get()
    say("\nsmall ripples, 24 cells: slowest growth time in years, against EWG1"); dev = []
    for (g_, wh), (o, yr, G, rb) in zip([(g_, wh) for g_ in GAL for wh in ("whole", "held")], K):
        v = E2.motions(G, 60, 1e-3, span=None if wh == "whole" else (None, rb)); e = E2.TK / math.sqrt(np.sort(np.abs(v[0].real))[::-1][:v[2]].min()); m = yr / math.sqrt(o.real.min()); dev.append(abs(m / e - 1)); say("  %-9s %g Msun, %-37s %.4g, EWG1 %.4g" % (g_[1], g_[0], "whole, out to the end of the push:" if wh == "whole" else "y held at %.1f kpc (charge to %.1f):" % (rb, G.re), m, e))
    ok("KA(a) whole galaxy", max(dev) < .05, "worst %.1f per cent" % (100 * max(dev)))
    say("\nR3, start: the slowest growing ripple at 1 per cent of the slope; sign + means steeper where it is largest"); say("  footing    Msun   cells sign | ends after (growth times; years)   what ends it, and where          N there against the mean of its neighbours   largest change of slope   energy kept to")
    for r in R: j = r["job"]; say("  %-9s %6g  %-4d  %s   | %.3f  %-10.3g                 %-14s %5.1f kpc (pull %.2f a0)   %-9.3g                                     %.2f                      %.0e%s" % (j[1], j[0], j[3], "+" if j[4] > 0 else "-", r["t"], r["yr"], r["end"], r["r"], r["x0"], r["Nend"][r["i"]] / ((r["Nend"][r["i"] - 1] + r["Nend"][r["i"] + 1]) / 2), r["big"], r["drift"], "   [half the step]" if j[5] < .05 else "   [law without its threshold]" if j[6] else "   [charge shared evenly between cells]" if j[8] == "0.5" else ""))
    G = E2.Galaxy(*GAL[1]); say("  the whole galaxy with its soft shell is not run: the shell lets go as soon as N there is %.2f per cent above its even value, and the push then ends a little farther in, which is no end of the motion" % (100 * (float(E2.flux(np.float64(.08))) / E2.D0 - 1)))
    H = R; ok("R3", all(r["end"] != "goes on" for r in H), "every run ends, on both footings; none settles"); a = [r for r in H if r["job"][:5] == (*GAL[1], 12, 1) and not r["job"][6] and r["job"][8] == "1"]; ok("KA(d) half the step", abs(a[0]["t"] / a[1]["t"] - 1) < .01, "to %.0e" % abs(a[0]["t"] / a[1]["t"] - 1)); ok("KA(b) energy", max(r["drift"] for r in H) < 1e-6, "to %.0e" % max(r["drift"] for r in H))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: RSG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "rsg1_galaxy.out"), "w").write("\n".join(L) + "\n"); sys.exit(1 if bad else 0)
