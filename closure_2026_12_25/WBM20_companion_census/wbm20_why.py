"""WBM20, AFTER the reading and outside its rules: where do the failed checks G2 and G3 come from? Strong pairs (over 6 a0), where Newton and the law agree, so nothing here can choose between them.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_read import *
foot = "can"; N = counts(); V = {k: R18.motions(k) for k in SETS}; Ds, J, T, B, NL = together(SETS, foot, "main"); yu = lambda k2=1.17: [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, k2) for k, D in Ds.items()])]
r = np.concatenate([R18.ruwes(k, D) for k, D in Ds.items()]); g = grades(Ds); pull = J["gN"] / W.A0[foot]
for k2 in (1.17, 1.68, 2.71):
    y, u = yu(k2); p, e, inf, q, z = fit20(J, y, u, B, T, NL, full=True); z = z / z.std(); st = pull[q] > 6; f = lambda k: z[k].mean() * np.sqrt(k.sum())
    print("errors squared times %.2f: beta %.2f" % (k2, p[0]))
    for nm, v in (("error", J["err"][q]), ("distance", J["d"][q]), ("mass", J["M"][q]), ("separation", J["s"][q]), ("RUWE", r[q])):
        out = []
        for h, t in enumerate(GRP):
            s = st & (J["grp"][q] == h); c = np.quantile(v[s], [0, 1 / 3, 2 / 3, 1]); out.append(t + " " + " ".join("%+.1f" % f(s & (v >= c[i]) & (v <= c[i + 1])) for i in range(3)))
        c = np.quantile(v[st], [0, 1 / 3, 2 / 3, 1]); print("   thirds by %-10s: strong pairs together %s (edges %s) | %s" % (nm, " ".join("%+.1f" % f(st & (v >= c[i]) & (v <= c[i + 1])) for i in range(3)), np.round(c, 3), " | ".join(out)))
    for t in (0, 1, 2, 3): s = st & (g[q] == t); print("   grade %d strong pairs %d: %+.1f" % (t, s.sum(), f(s)))
print("sizes, in shares of Newton's mean, errors squared times 1.17")
y, u = yu(); p, e, inf, q, z = fit20(J, y, u, B, T, NL, full=True); A = p[3:7][J["grp"]]; o = np.isfinite(y) & np.isfinite(u); raw = lambda s: (np.mean(y[s] / A[s]), np.std(y[s] / A[s]) / np.sqrt(s.sum())); st = (pull > 6) & q; wk = (pull < 1) & q
for nm, s0 in (("strong (over 6 a0)", st), ("weak (under a0)", wk)):
    print("  %-19s" % nm, "| by grade", " | ".join("%d: %.3f +- %.3f (%d)" % (t, *raw(s0 & (g == t)), (s0 & (g == t)).sum()) for t in (0, 1, 2, 3)))
    print("  %-19s" % nm, "| by RUWE ", " | ".join("%.2f-%.2f: %.3f +- %.3f (%d)" % (a, b, *raw(s0 & (r >= a) & (r < b)), (s0 & (r >= a) & (r < b)).sum()) for a, b in ((.8, 1.), (1., 1.05), (1.05, 1.1), (1.1, 1.2), (1.2, 1.4))))
s = st & np.isfinite(J["err"]); c = np.quantile(J["err"][s], [0, 1 / 3, 2 / 3, 1]); print("  strong, by expected error", " | ".join("%.3f-%.3f: %.3f +- %.3f" % (c[i], c[i + 1], *raw(s & (J["err"] >= c[i]) & (J["err"] <= c[i + 1]))) for i in range(3)), "| same, no sign only", " | ".join("%.3f +- %.3f" % raw(s & (g == 0) & (J["err"] >= c[i]) & (J["err"] <= c[i + 1])) for i in range(3)))
