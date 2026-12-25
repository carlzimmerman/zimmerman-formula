#!/usr/bin/env python3
"""RSG1, runs R1, R2 and the control (FROZEN_CRITERIA.md b7c5b4f205): plane ripples of any size on a ring of n cells.
  python3 -B rsg1_plane.py            -> rsg1_plane.out
  python3 -B rsg1_plane.py CONTROL    -> rsg1_plane_CONTROL.out    lam with the other sign: small ripples ring
Units: x = slope of y / a0, D = 4 pi G P/a0, z in 1/k, time in a0/(k^2 sqrt(lam/2)), Theta = theta sqrt(lam/2)/a0. Then footing, lam and wave length drop out:
  dx_i/dt = -(f_i+ - f_i-)/(Q h),  f = N_i N_i+1 (Theta_i+1 - Theta_i)/h,  dTheta_i/dt = (N_i+1 - 2 N_i + N_i-1)/h^2,  N_i = Q/D_z(x_i)
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math, time; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
from decimal import Decimal as Dc, getcontext
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EPS, D0, X0 = .003, .08 / 1.08, .08
LAM, KPC, C, YR = 1e-3, 3.0856776e19, 2.99792458e8, 3.15576e7; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
class Push:
    """flux along z for a slope (X across, x along z), in the arithmetic of the numbers it is given"""
    def __init__(p, x0, ang, num):
        p.num = num; p.X = num(x0 * math.sin(math.radians(ang))) if ang else num(0); p.x0 = num(x0 * math.cos(math.radians(ang))); p.eps = num(3) / num(1000); p.D0 = num(8) / num(108); p.xc = num(8) / num(100); p.one = num(1)
    def D(p, x):
        if p.X == 0: return (max(p.D0, x / (p.one + x)) if p.num is not np.float64 else np.maximum(p.D0, x / (1 + x))) + p.eps * x
        s = (x * x + p.X * p.X); s = s.sqrt() if p.num is Dc else np.sqrt(s); m = max(p.D0, s / (p.one + s)) if p.num is Dc else np.maximum(p.D0, s / (1 + s)); return (m / s + p.eps) * x
def stiff(x, X):                                                              # dD_z/dx in floats
    s = np.hypot(x, X); D = np.maximum(D0, s / (1 + s)) + EPS * s; Kl = np.where(s > X0, 1 / (1 + s) ** 2, 0) + EPS; c2 = np.where(s > 0, (x / np.maximum(s, 1e-300)) ** 2, 1.); return Kl * c2 + D / np.maximum(s, 1e-300) * (1 - c2)
def dual(x, X):                                                               # F of the slope, floats
    s = np.hypot(x, X); return np.where(s > X0, D0 * X0 + (s - X0) - np.log((1 + s) / (1 + X0)), D0 * s) + EPS * s * s / 2
def smooth(job, amp="0.01", way="product"):
    """one run in many digits; returns the story"""
    x0, ang, n, step, sgn, last = job[:6]; amp, way = (job[6], job[7]) if len(job) > 6 else (amp, way); X = x0 * math.sin(math.radians(ang)); z0 = x0 * math.cos(math.radians(ang)); l1 = 4 * math.sin(math.pi / n) ** 2 / (2 * math.pi / n) ** 2; ratio = 1 / math.sin(math.pi / n) ** 2
    K0 = float(stiff(np.float64(z0), X)); Dz = float(Push(x0, ang, np.float64).D(np.float64(z0))); sig = math.sqrt(K0) / Dz; getcontext().prec = 60 if sgn < 0 else int(60 + 2 * ratio); p = Push(x0, ang, Dc); pi = Dc("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651")
    cs = [Dc(repr(math.cos(2 * math.pi * i / n))) for i in range(n)]
    if n % 4 == 0: q = n // 4; exact = {0: Dc(1), q: Dc(0), 2 * q: Dc(-1), 3 * q: Dc(0)}; cs = [exact.get(i, c) for i, c in enumerate(cs)]
    def co(a):                                                                # cosine to all digits
        s = t = Dc(1); k = 0; a2 = a * a
        while abs(t) > Dc(10) ** (-getcontext().prec - 2): k += 2; t = -t * a2 / (k * (k - 1)); s += t
        return s
    if n not in (4,): 
        def pi_():                                                            # Machin
            def at(m):
                s = t = Dc(1) / m; k = 1; m2 = m * m
                while abs(t) > Dc(10) ** (-getcontext().prec - 3): t = -t / m2; k += 2; s += t / k
                return s
            return 4 * (4 * at(5) - at(239))
        pi = pi_(); cs = [co(2 * pi * i / n if 2 * i <= n else 2 * pi * (n - i) / n) for i in range(n)]
    h = 2 * pi / n; h2 = h * h; Q = p.D(p.x0); K = (p.D(p.x0 * (1 + Dc(10) ** (-getcontext().prec // 3))) - p.D(p.x0 * (1 - Dc(10) ** (-getcontext().prec // 3)))) / (2 * p.x0 * Dc(10) ** (-getcontext().prec // 3)); sg = K.sqrt() / Q
    dl = [Dc(amp) * p.x0 * c for c in cs]; x = [p.x0 + d for d in dl]; Th = [(Q * sg * d if sgn > 0 else Dc(0)) for d in dl]; cQ = sgn / (Q * h2)
    if way == "waves":                                                          # n points, waves 0 to n/2 - 1 kept, derivatives exact
        M = n // 2 - 1; W1 = [[sum(-2 * Dc(m) * sn[(m * (i - j)) % n] for m in range(1, M + 1)) / n for j in range(n)] for i in range(n)] if (sn := [cs[(i - n // 4) % n] for i in range(n)]) else 0; PJ = [[(1 + sum(2 * cs[(m * (i - j)) % n] for m in range(1, M + 1))) / n for j in range(n)] for i in range(n)]
        mul = lambda A, v: [sum(a * b for a, b in zip(r_, v)) for r_ in A]
    def rhs(x, Th):
        N = [Q / p.D(a) for a in x]
        if way == "waves": g = mul(W1, Th); f = mul(W1, [a * a * b for a, b in zip(N, g)]); return [-a * sgn / Q for a in f], mul(W1, mul(W1, N)), N
        if way == "squares":
            f = [(N[i] ** 2 + N[(i + 1) % n] ** 2) / 2 * (Th[(i + 1) % n] - Th[i]) for i in range(n)]; return [-(f[i] - f[i - 1]) * cQ for i in range(n)], [(N[(i + 1) % n] - 2 * N[i] + N[i - 1]) / h2 for i in range(n)], N
        f = [N[i] * N[(i + 1) % n] * (Th[(i + 1) % n] - Th[i]) for i in range(n)]
        return [-(f[i] - f[i - 1]) * cQ for i in range(n)], [(N[(i + 1) % n] - 2 * N[i] + N[i - 1]) / h2 for i in range(n)], N
    fl = lambda v: np.array([float(a) for a in v]); w = np.array([1.]); t = Dc(0); u = 1 / (sig * l1); marks = {}; xf = fl(x); en0 = np.sum(dual(xf, X) - fl(Th) ** 2 / 2 * sgn); sx0 = sum(x); st0 = sum(Th); I = []; drift = 0.; top = 1.; xmax = 0; tilt = 0.; big = 0.; k = 0; end = "goes on"; xmin0 = float(min(x)); tb = 0.; Sx = float(sx0)
    while True:
        k1, h1, N = rhs(x, Th); xf, Nf, kf = fl(x), fl(N), fl(k1); Tf = fl(Th); fast = 4 / float(h2) * np.max(Nf * np.sqrt(stiff(xf, X)) / np.maximum(Nf * 0 + 1e-300, Dz / Nf)); down = np.where(kf < 0, xf / np.maximum(-kf, 1e-300), 1e300).min(); dt = Dc(repr(float(min(step / fast, step / 3 * down))))
        top = max(top, Nf.max()); xmax = max(xmax, xf.max()); cc = np.cumsum(Tf - Tf.mean()) * float(h); tilt = max(tilt, np.ptp(cc) / 2); big = max(big, np.abs(xf / z0 - 1).max()); I.append((float(t), float(np.sum((Tf - Tf.mean()) * (xf - xf.mean())))))
        for m in (2, 10, 100, 1e3, 1e4):
            if m not in marks and Nf.max() >= m: marks[m] = float(t) / u
        if Nf.max() < 100: drift = max(drift, abs(float(sum(x) - sx0)) / Sx, abs(float(sum(Th) - st0)), abs(np.sum(dual(xf, X) - Tf ** 2 / 2 * sgn) - en0) / en0)
        if Nf.max() >= 1e4: end = "N to infinity"; break
        if X == 0 and xf.min() < 1e-5 * z0: end = "push lets go"; break
        if float(t) > last * u: break
        x2 = [a + dt / 2 * b for a, b in zip(x, k1)]; T2 = [a + dt / 2 * b for a, b in zip(Th, h1)]; k2, h2_, _ = rhs(x2, T2); x2 = [a + dt / 2 * b for a, b in zip(x, k2)]; T2 = [a + dt / 2 * b for a, b in zip(Th, h2_)]; k3, h3, _ = rhs(x2, T2); x2 = [a + dt * b for a, b in zip(x, k3)]; T2 = [a + dt * b for a, b in zip(Th, h3)]; k4, h4, _ = rhs(x2, T2)
        x = [a + dt / 6 * (b + 2 * c_ + 2 * d_ + e) for a, b, c_, d_, e in zip(x, k1, k2, k3, k4)]; Th = [a + dt / 6 * (b + 2 * c_ + 2 * d_ + e) for a, b, c_, d_, e in zip(Th, h1, h2_, h3, h4)]; t += dt; k += 1
        if min(x) <= 0: end = "push lets go" if X == 0 else "N to infinity"; break
    I = np.array(I); early = I[I[:, 0] < .9 * u]; rate = np.log(early[-1, 1] / early[0, 1]) / (early[-1, 0] - early[0, 0]) / 2 if sgn > 0 and early[0, 1] > 0 else float("nan"); rise = bool((np.diff(I[:, 1]) >= -1e-14 * np.abs(I[:, 1]).max()).all())
    S = Sx; x_ = np.linspace(1e-9 * z0, S, 200001); DD = np.asarray(Push(x0, ang, np.float64).D(x_)); c1 = float((float(Q) * stiff(x_, X) / DD ** 2).min()); Nm = float(Q) / float(Push(x0, ang, np.float64).D(np.float64(S))); gam = 2 * math.sqrt(c1 * Nm ** 2 / float(Q)) * l1
    Fm = float(dual(np.float64(S), X)) * n; Imax = math.sqrt(2 * max(Fm - en0, 0) + n * 0) * math.sqrt(n) * S; bound = math.log(max(Imax / I[0, 1], 1)) / gam / u if sgn > 0 else float("nan")
    return dict(x0=x0, ang=ang, n=n, end=end, t=float(t) / u, marks=marks, top=top, xmin=xf.min() / z0, xmax=xmax / z0, tilt=tilt, drift=drift, rate=rate / sig, rise=rise, bound=bound, sig=sig, l1=l1, big=big, steps=k, prec=getcontext().prec)
def rough(job):
    """200 random starts at once in ordinary digits: at what time does each end, in growth times of the longest ripple"""
    x0, ang, n, sgn, last = job; rng = np.random.default_rng(1000 * n + int(10 * x0) + int(ang)); p = Push(x0, ang, np.float64); X = float(p.X); z0 = float(p.x0); m = 200; h = 2 * np.pi / n; Q = float(p.D(np.float64(z0))); sig = np.sqrt(stiff(np.float64(z0), X)) / Q; l1 = 4 * np.sin(np.pi / n) ** 2 / h ** 2; u = 1 / (sig * l1)
    a = rng.normal(size=(m, n)); b = rng.normal(size=(m, n)); a -= a.mean(1, keepdims=True); b -= b.mean(1, keepdims=True); x = z0 * (1 + 1e-3 * a); Th = Q * sig * z0 * 1e-3 * b; I0 = np.sum(Th * a, 1); t = np.zeros(m); end = np.full(m, np.nan); live = np.ones(m, bool); why = np.zeros(m, int); size = np.zeros(m); rise = np.ones(m, bool)
    def rhs(x, Th): N = Q / p.D(np.maximum(x, 1e-300)); f = N * np.roll(N, -1, 1) * (np.roll(Th, -1, 1) - Th) / h; return -sgn * (f - np.roll(f, 1, 1)) / (Q * h), (np.roll(N, -1, 1) - 2 * N + np.roll(N, 1, 1)) / h ** 2, N
    for k in range(400000):
        i = np.where(live)[0]
        if not len(i): break
        X_, T_ = x[i], Th[i]; k1, h1, N = rhs(X_, T_); fast = 4 / h ** 2 * np.max(N * np.sqrt(stiff(X_, X)) * N / Q, 1); down = np.where(k1 < 0, X_ / np.maximum(-k1, 1e-300), 1e300).min(1); size[i] = np.maximum(size[i], np.abs(X_ / z0 - 1).max(1)); dt = np.minimum(.25 / fast, .1 * down)[:, None]
        k2, h2, _ = rhs(X_ + dt / 2 * k1, T_ + dt / 2 * h1); k3, h3, _ = rhs(X_ + dt / 2 * k2, T_ + dt / 2 * h2); k4, h4, _ = rhs(X_ + dt * k3, T_ + dt * h3); Xn, Tn = X_ + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), T_ + dt / 6 * (h1 + 2 * h2 + 2 * h3 + h4)
        rise[i] &= np.sum(Tn * (Xn - z0), 1) - np.sum(T_ * (X_ - z0), 1) >= -1e-12; x[i], Th[i] = Xn, Tn; t[i] += dt[:, 0]; go = (Xn.min(1) < 1e-4 * z0) | (N.max(1) > 1e4); live[i[go]] = False; end[i[go]] = t[i[go]] / u; live[i[t[i] > last * u]] = False
    return dict(x0=x0, ang=ang, n=n, last=int(np.isnan(end).sum()), med=float(np.nanmedian(end)) if np.isfinite(end).any() else float("nan"), mx=float(np.nanmax(end)) if np.isfinite(end).any() else float("nan"), size=float(size.max()), rise=int(rise.sum()), pos=int((I0 > 0).sum()))
if __name__ == "__main__":
    CTL = "CONTROL" in sys.argv; LG, bad = [], []
    def say(s=""): LG.append(s); print(s, flush=True)
    def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
    say("RSG1, plane ripples of any size, lam %s" % ("with the other sign (CONTROL)" if CTL else "= 0.001")); P_, A_ = (.3, 1., 10.), (0, 45, 80); lamh = lambda L: LAM / (1 + 1.5 * LAM)
    day = lambda a0, sig, L=10.: a0 / C ** 2 * KPC / ((2 * math.pi / L) ** 2 * math.sqrt(lamh(0) / 2)) / sig * KPC / C / 86400
    if CTL: jobs = [(x, a, n, .3, -1, 100.) for x in P_ for a in A_ for n in (8,)]
    else: jobs = [(x, a, n, .15, 1, 100.) for n in (24, 16, 8) for x in P_ for a in A_] + [(.3, a, 16, .075, 1, 100.) for a in A_] + [(.3, a, 24, .3, 1, 1., "1e-12", "product") for a in A_] + [(.3, a, n, .3, 1, 100., "0.01", w) for n in (8, 16) for a in (0, 45) for w in ("product", "squares", "waves")]
    with Pool(4) as po: R = po.map_async(smooth, jobs, chunksize=1); Q_ = po.map_async(rough, [(x, a, n, -1 if CTL else 1, 100.) for n in ((8, 16) if CTL else (8, 16, 32)) for x in (.3, 1.) for a in (0, 45)], chunksize=1); R, Q_ = R.get(), Q_.get()
    if CTL:
        say("\nsmooth starts of 1 per cent, 8 cells: size kept for 100 times 1/omega"); [say("  pull %-4g a0, %2d degrees: %s, largest size %.4f of the slope, largest N %.4f, kept quantities to %.0e" % (r["x0"], r["ang"], r["end"], r["big"], r["top"], r["drift"])) for r in R]
        ok("control R1", all(r["end"] == "goes on" and r["big"] < .03 for r in R), "all go on, none passes three times its first size"); [say("  rough, pull %g, %d degrees, %d cells: %d of 200 go on, largest size %.4f" % (q["x0"], q["ang"], q["n"], q["last"], q["size"])) for q in Q_]
    else:
        by = {(r["x0"], r["ang"], r["n"]): r for r in R[:27]}; half = {r["ang"]: r for r in R[27:30]}; tiny = R[30:33]; ways = R[33:]; R = R[:27]
        say("\nR1, smooth starts of 1 per cent. Time to the end in growth times of the small ripple"); say("  pull  angle |  8 cells  16       24      | what ends it (24 cells)   N largest  slope least/most  | N passes 2, 10, 100, 1e3, 1e4 at          | bound on the time   10 kpc: growth time and time to the end, days, canonical / alt")
        for x in P_:
            for a in A_:
                r = by[x, a, 24]; d = [day(f, r["sig"]) for f in FOOT.values()]; say("  %-5g %-5d | %-8.3f %-8.3f %-7.3f | %-24s  %-9.3g  %.2g / %.2f        | %-40s | %-9.3g  %.3g / %.3g and %.3g / %.3g" % (x, a, by[x, a, 8]["t"], by[x, a, 16]["t"], r["t"], r["end"], r["top"], r["xmin"], r["xmax"], "  ".join("%.4f" % r["marks"][m] for m in sorted(r["marks"])), r["bound"], d[0], d[1], d[0] * r["t"], d[1] * r["t"]))
        g = [abs(by[x, a, 24]["l1"] - 1) for x in P_ for a in A_]; m = max(abs(r["rate"] / r["l1"] - 1) for r in tiny); ok("KA(a) small ripples", max(g) < .02 and m < .02, "grid at 24 cells grows at %.4f of EWG1's rate, the runs' first growth agrees with the grid's to %.1e" % (by[.3, 0, 24]["l1"], m)); e = [abs(day(FOOT["canonical"], by[.3, a, 24]["sig"]) / b - 1) for a, b in ((0, 1.30), (45, .860), (80, .199))]; ok("KA(a) against EWG1's days", max(e) < .01, "1.30, 0.860, 0.199 days at 0.3 a0, 10 kpc: to %.1e" % max(e))
        ok("KA(b) kept quantities", max(r["drift"] for r in R) < 1e-6, "largest drift %.1e until N passes 100" % max(r["drift"] for r in R)); say("%s KA(c) of the page, 16 against 24 cells within 5 per cent (A1: cannot hold)  %s" % (("met" if max(abs(by[x, a, 16]["t"] / by[x, a, 24]["t"] - 1) for x in P_ for a in A_) < .05 else "MISSED"), "differences up to %.0f per cent; the finer the grid the sooner the end: %s" % (100 * max(abs(by[x, a, 16]["t"] / by[x, a, 24]["t"] - 1) for x in P_ for a in A_), all(by[x, a, 8]["t"] > by[x, a, 16]["t"] > by[x, a, 24]["t"] for x in P_ for a in A_))))
        say("  three ways to cut space, time to the end:  " + ";  ".join("%d cells, %d degrees: %s" % (ways[i]["n"], ways[i]["ang"], ", ".join("%s %.3f (%s)" % (w, ways[i + j]["t"], ways[i + j]["end"]) for j, w in enumerate(("product", "squares", "waves")))) for i in range(0, 12, 3))); ok("KA(c') three ways", all(r["end"] != "goes on" for r in ways), "all end, none settles")
        ok("KA(d) half the step", max(abs(half[a]["t"] / by[.3, a, 16]["t"] - 1) for a in A_) < .01, "to %.1e" % max(abs(half[a]["t"] / by[.3, a, 16]["t"] - 1) for a in A_)); ok("claim B", all(r["rise"] and r["t"] < r["bound"] for r in R), "the sum of theta s rises at every step of every run, and every run ends before its bound"); ok("R1", all(r["end"] != "goes on" for r in R), "no smooth start goes on")
        a0 = FOOT["alt"] / C ** 2 * KPC; k = 2 * math.pi / 10; t = max(r["tilt"] for r in R) * a0 * math.sqrt(2 / lamh(0)) / k; r = by[.3, 0, 24]
        say("  left out, at the largest of all runs, 10 kpc, alt: tilt of the slices %.1e, squared %.0e; the metric's answer lam = 1e-3 of the ripple; terms of the tilt against the lam term 4 a0^2 D x/(lam k^2) = %.0e at 10 a0; gravity of the push's energy 2 a0^2 D x/k^2 = %.0e" % (t, t * t, 4 * a0 ** 2 * 1. * 10 / LAM / k ** 2, 2 * a0 ** 2 * 10 / k ** 2))
        say("\nR2, rough starts of 1e-3, 200 each, ordinary digits"); [say("  pull %-3g a0, %2d degrees, %2d cells: %d last 100 growth times; time to the end: middle %.3g, longest %.3g growth times of the longest ripple; %d of 200 began with a positive value, it rose at every step in %d" % (q["x0"], q["ang"], q["n"], q["last"], q["med"], q["mx"], q["pos"], q["rise"])) for q in Q_]; ok("R2", all(q["last"] == 0 for q in Q_), "no rough start lasts")
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: RSG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    open(os.path.join(HERE, "rsg1_plane%s.out" % ("_CONTROL" if CTL else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
