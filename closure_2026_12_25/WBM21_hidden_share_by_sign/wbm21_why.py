"""WBM21, AFTER the reading and outside its rules: which strong pairs does the fit not describe? Strong pairs only (over 6 a0), where Newton and the law agree.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm21_read import *
foot = "can"; N = counts(); Ds, J, T, B, NL = together(SETS, foot, "main"); V = {k: R18.motions(k) for k in SETS}
y, u = [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, 1.17) for k, D in Ds.items()])]
r = np.concatenate([R18.ruwes(k, D) for k, D in Ds.items()]); th = J["s"] * 1000 / J["d"]; pull = J["gN"] / W.A0[foot]
p, e, inf, q, z = fit21(J, kinds(Ds, J), y, u, B, T, NL, full=True); Z = np.full(len(y), np.nan); Z[q] = z / z.std(); S = q & (pull > 6); A = p[3:7][J["grp"]]
E_ = (0, 1.5, 2, 3, 4, 6, 10, 1e9); BIN = list(zip(E_[:-1], E_[1:])); at = lambda a, b: (th >= a) & (th < b)


def f(k): return "%+.1f (%d)" % (Z[k].mean() * np.sqrt(k.sum()), k.sum()) if k.sum() > 30 else "-"


print("strong pairs, residuals in errors, by angle between the two stars [arcsec]")
for nm, w in (("all", S), ("RUWE under 1.05", S & (r < 1.05)), ("RUWE 1.05 and over", S & (r >= 1.05)), ("nearer than 250 pc", S & (J["d"] < 250)), ("farther", S & (J["d"] >= 250))):
    print("   %-20s" % nm, " | ".join("%g-%g: %s" % (a, b, f(w & at(a, b))) for a, b in BIN))
print("share with RUWE over 1.10:", " | ".join("%g-%g: %.3f" % (a, b, (r[S & at(a, b)] > 1.1).mean()) for a, b in BIN))
print("mean sum over Newton's, mass scale taken out, RUWE over 1.10 and under 1.05:", " | ".join("%g-%g: %.2f, %.2f" % (a, b, np.mean((y / A)[S & at(a, b) & (r > 1.1)]), np.mean((y / A)[S & at(a, b) & (r < 1.05)])) for a, b in BIN))
