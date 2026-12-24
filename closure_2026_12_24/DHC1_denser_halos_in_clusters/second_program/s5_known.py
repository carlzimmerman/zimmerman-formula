"""Step 5: the page's five known answers, before the reading. --sabotage: labels inside and lone swapped for the fit."""
from forecast import *
import sys, time

SAB = "--sabotage" in sys.argv
t0 = time.time()
bad = []


def say(name, ok, txt):
    print("%s: %s  %s" % (name, "ok" if ok else "FAILS", txt), flush=True)
    if not ok:
        bad.append(name)


if not SAB:
    from halolib import job, run, FS
    U = 0.055
    js = []
    for x in (0.2, 0.5, 1.0):
        js += [job("none_%g" % x, x, U, 0), job("round_%g" % x, x, U, 0, broken=True, s=1.0)]
        for kind, gm in (("main", 2.7), ("kind", 0.6)):
            m = kind == "main"
            T = (3.2, 5.3, 7.1) if m else (3.2,)
            js += [job("%s_%g_a" % (kind, x), x, U, gm, main=m, T=T), job("%s_%g_dt" % (kind, x), x, U, gm, main=m, T=T, dtf=0.5),
                   job("%s_%g_N" % (kind, x), x, U, gm, main=m, T=T, N=8000)]
    o = run(js)
    w = 0
    for x in (0.2, 0.5, 1.0):
        for k in ("none", "round"):
            for r in o["%s_%g" % (k, x)]:
                m = abs(np.log10((r[1] + r[3]) / (r[1] + r[2])))
                mc = abs(np.log10(r[3] / r[2]))
                w = max(w, m)
                print("  %-5s x %.1f t %5.1f  log mass inside Re moves by %.5f, cold part alone %.5f" % (k, x, r[0], m, mc))
    say("1 nothing broken / all broken at round speed", w < 0.005, "largest move %.5f (0.005)" % w)
    w = 0
    for x in (0.2, 0.5, 1.0):
        for kind in ("main", "kind"):
            f = [np.mean([FS(r) for r in o["%s_%g_%s" % (kind, x, q)]], 0) for q in ("a", "dt", "N")]
            print("  %s x %.1f  F %.4f, half steps %.4f, twice the charges %.4f | F_s %.4f %.4f %.4f"
                  % (kind, x, f[0][0], f[1][0], f[2][0], f[0][1], f[1][1], f[2][1]))
            w = max(w, abs(f[1][0] - f[0][0]), abs(f[2][0] - f[0][0]))
    say("2 steps and charges", w < 0.02, "largest change of F %.4f (0.02)" % w)

    from s2_rates import share, Rates, PHI, RG, FRC, SIG2, Cc
    rng = np.random.default_rng(3)
    w = 0
    for s in (150, 300, 500, 800, 1100):
        for v in (0, 200, 600, 1000, 1800):
            d = np.linalg.norm(rng.normal(0, s, (400000, 3)) + [v, 0, 0], axis=1)
            w = max(w, abs((d >= W_B).mean() - share(np.array([float(v)]), float(s))[0]))
    say("3 share of fast meetings", w < 0.01, "largest miss %.4f over 25 pairs (0.01)" % w)
    # beside: the orbit mean of the rate against orbits followed in small steps
    R = Rates(n=300, seed=4)
    sig = 800.0
    a = R.gam(sig)
    from s2_rates import draw
    r, v, m = draw(300, np.random.default_rng(4))
    p = np.c_[r, np.zeros(300)]
    q = np.c_[v * m, v * np.sqrt(1 - m * m)]
    acc = lambda p: -(np.interp(np.hypot(*p.T), RG, FRC) / np.hypot(*p.T))[:, None] * p
    dt, tot = 0.0005, 0.0
    from s2_rates import mc
    r2 = r200_of(sig)
    rhos = 3 * sig ** 2 * r2 / G / (4 * np.pi * (r2 / Cc) ** 3 * mc(Cc)) * COLD
    f = acc(p)
    nst = 60000
    for k in range(nst):
        q += 0.5 * dt * f
        p += dt * q
        f = acc(p)
        q += 0.5 * dt * f
        if k % 10 == 0:
            rr, vv = np.hypot(*p.T), np.hypot(*q.T)
            tot = tot + share(vv * np.sqrt(3) * sig, np.sqrt(3 * np.interp(rr, RG, SIG2)) * sig) / (Cc * rr * (1 + Cc * rr) ** 2)
    b = K_MEET * CM2G * 200 * rhos * tot / (nst // 10) / GYR
    print("  beside: orbit means against 300 orbits followed in steps: median ratio %.3f, middle two thirds %.3f to %.3f; medians %.3f %.3f"
          % (np.median(a / b), *np.percentile(a / b, [16.7, 83.3]), np.median(a), np.median(b)))
    print("  %.0f s" % (time.time() - t0), flush=True)

# 4: planted
g = load()
FC = Forecast()
lone, ins = np.where(g["lone"])[0], np.where(g["in"])[0]
M0 = Measure(g, lone, ins)
print("lone %d, inside %d in %d clusters; spread of the lone fit %.4f; masses of galaxies inside opened: %d"
      % (len(lone), len(ins), len(np.unique(M0.cl)), M0.s, np.isfinite(M0.yi).sum()))
y = M0.expected()
sigc = g["S"]["sig"][M0.cl]
F = {(k, f): FC.of(k, f, y, M0.R, sigc) for k in ("main", "kind") for f in A0}
for f in A0:
    x, u, M = split(y, M0.R, f)
    print("%-9s x %s  u %s  F main %.4f kind %.4f  F_s main %.4f kind %.4f"
          % (f, np.percentile(x, [16, 50, 84]).round(3), np.percentile(u, [16, 50, 84]).round(3),
             F["main", f][:, 0].mean(), F["kind", f][:, 0].mean(), F["main", f][:, 1].mean(), F["kind", f][:, 1].mean()))
rng = np.random.default_rng(21)


def feat(idx, s):
    L, R, z, _ = at_distance(g, idx, s)
    return np.c_[L, R, g["col"][idx], z]


Al, Ai = feat(lone, None), feat(ins, M0.cl)
sc = Al.std(0)
near = cKDTree(Al / sc).query(Ai / sc, k=12)[1]
ND, NB = 200, 100
res = {("nothing", "-"): [], ("canonical", "main"): [], ("alt", "main"): []}
seen = {f: 0 for f in A0}
falseword = {f: {} for f in A0}
for d in range(ND):
    used, pick = set(), []
    for i in rng.permutation(len(ins)):
        c = [q for q in near[i][rng.permutation(12)] if q not in used]
        q = c[0] if c else near[i][0]
        used.add(q)
        pick.append((i, q))
    pick = np.array(sorted(pick))[:, 1]
    rest = np.setdiff1d(np.arange(len(lone)), pick)
    m = Measure.__new__(Measure)
    m.g, m.l, m.i, m.cl = g, lone[rest], lone[pick], M0.cl
    m.Xl, m.yl, m.Xi, y0 = M0.Xl[rest], M0.yl[rest], M0.Xl[pick], M0.yl[pick]
    if SAB:                                          # the labels swapped for the fit
        m.Xl, m.Xi = m.Xi, m.Xl
        yy = y0 + F["main", "canonical"][:, 0]
        m.yl, m.yi = yy, M0.yl[rest]
        m.b, m.s = fit(m.Xl, m.yl)
        res["canonical", "main"].append(m.value()[0])
        continue
    m.b, m.s = fit(m.Xl, m.yl)
    m.yi = y0
    v = m.value()[0]
    res["nothing", "-"].append(v)
    e = m.error(nb=NB, seed=d)
    for f in A0:
        m.yi = y0 + F["main", f][:, 0]
        v2 = m.value()[0]
        res[f, "main"].append(v2)
        fm, fk = F["main", f][:, 0].mean(), F["kind", f][:, 0].mean()
        seen[f] += word(v2, e, fm, fk)[0] == "SEEN"
        w0 = word(v, e, fm, fk)[0]
        falseword[f][w0] = falseword[f].get(w0, 0) + 1
if SAB:
    v = np.mean(res["canonical", "main"])
    say("4 with the labels swapped", abs(v - F["main", "canonical"][:, 0].mean()) < 0.01, "planted %.4f, back %.4f"
        % (F["main", "canonical"][:, 0].mean(), v))
else:
    v = np.array(res["nothing", "-"])
    say("4a nothing planted", abs(v.mean()) < 0.01, "mean Delta %.4f, spread %.4f; one draw's error by redraws %.4f" % (v.mean(), v.std(), e))
    for f in A0:
        q = np.mean(res[f, "main"])
        p = F["main", f][:, 0].mean()
        say("4b main forecast planted, " + f, abs(q - p) < 0.01, "planted %.4f, back %.4f" % (p, q))
        say("4c the word, " + f, seen[f] >= 0.95 * ND, "SEEN in %d of %d; with nothing planted the words are %s" % (seen[f], ND, falseword[f]))
print("%s; %.0f s" % ("ALL KNOWN ANSWERS PASS" if not bad else "FAILED: " + "; ".join(bad), time.time() - t0))
sys.exit(1 if bad else 0)
