#!/usr/bin/env python3
"""GOC3, what the clusters' single mass errors do (after the word; the blind program's agent found the effect, this is my own estimate). A cluster's true mass scatters about its catalogue mass by the catalogue's own error;
pressure grows faster than mass, so a stack fitted with catalogue masses reads high, most in light clusters. Here: planted shares, each cluster's signal averaged over its mass error (lognormal, the catalogue's mass the
median; second order in ln m from the pictures at 0.75, 1 and 1.1 of the mass), stacked with the real weights and fitted as the data are. Then S less this false rise. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import sys; sys.argv = [sys.argv[0], "none"]
import goc3 as m; from goc3 import *; from goc2 import design, solve2
OUT_ = []
def say(t=""): OUT_.append(t); print(t, flush=True)
_f = lambda c: np.asarray(fits.open(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"))[1].data[c], float)
SIG = .5 * np.log(_f("M500_H") / _f("M500_L")); L1, L2 = math.log(.75), math.log(1.1); NEAR = lambda i: C["z"][i] < .35
if not np.nanmedian(SIG[C["M5"] > 0]) < 2: raise SystemExit("mass limits are not limits")
def planted(D, ins, out, far):
    """fit of the stack whose clusters hold these shares, true masses scattered by the catalogue's errors: (s_in, s_out) with the scatter and without"""
    a = np.array([ins, ins, out, far]); T0_, Ta, Tb = (design(D.X, p)[..., :4] @ a for p in ("base", "mass 0.75", "mass 1.1")); c2 = ((Tb - T0_) / L2 - (Ta - T0_) / L1) / (L2 - L1)                      # T = T0 + c1 ln m + c2 ln^2 m
    r = []
    for T in (T0_ + c2 * (SIG[D.i] ** 2)[:, None], T0_): o = fit2(Data(D.i, T, D.X, D.w, D.x, D.c5, D.V), n=20); r += [o["q"][0], o["q"][1]]
    return np.array(r)
def main():
    G2 = real(); sd = [7] + [SEED[n] for n in NAMES]; gr = list(zip([G2.take(gm(G2.i))] + [m.stack(n, True) for n in NAMES], sd)); hv = list(zip([G2.take(~gm(G2.i))] + [m.stack(n, False) for n in NAMES], sd)); LAB = ("GOC2",) + NAMES
    say("GOC3: single mass errors of the catalogue (half the 68 % range in ln M500), and the false rise they make. Median error: " + "; ".join(f"{n} graded {np.median(SIG[d.i]):.2f}, heavy {np.median(SIG[h.i]):.2f}" for n, (d, _), (h, _) in zip(LAB, gr, hv)))
    def tell_(lab, L, truth):
        F_ = [fit2(d, seed=s) for d, s in L]; P_ = [planted(d, *truth) for d, _ in L]; o = join(F_) if len(L) > 1 else F_[0]; w = o["w"] if len(L) > 1 else np.ones(1); b = np.array([p[:2] - p[2:] for p in P_]); f = float(w @ b[:, 1]); say(f"  {lab}, planted {truth[0]:.2f} inside and {truth[1]:.2f} outside: reads high by {w @ b[:, 0]:+.3f} inside, {f:+.3f} outside" + (" (" + ", ".join(f"{n} {x:+.3f}" for n, x in zip(LAB, b[:, 1])) + ")" if len(L) == 4 else "") + f"; S measured {o['S']:+.3f} +- {o['eS']:.3f}, less this {o['S'] - f:+.3f} ({(o['S'] - f) / o['eS']:+.1f} sigma)"); return o["S"] - f, o["eS"]
    cut = lambda L, q: [(d.take(q(d.i)), s) for d, s in L if q(d.i).sum() > 20]
    for lab, tr in (("no gas lost outside", (.43, .43, .43)), ("as measured", (.36, .71, 1.0))):
        say(f"Truth: {lab}"); tell_("graded number", gr, tr); tell_("new clusters alone", gr[1:], tr); tell_("graded, z below 0.35", cut(gr, NEAR), tr); tell_("graded, z 0.35 and more", cut(gr, lambda i: ~NEAR(i)), tr)
    say("Baryons over a full share (X-ray gas and stars inside R500; the same and weighed gas and stars outside to 2 R500; a floor), near and distant clusters apart; in brackets with the false rise from the mass errors taken off")
    m2 = nfwm(2.0, CC["D", True][0]); st = .012 / CB; B_ = {}
    for lab, L, q, fs in (("near, light and medium", gr, NEAR, .39), ("near, heavy", hv, NEAR, FSTAR["heavy"]), ("distant, light and medium", gr, lambda i: ~NEAR(i), .39), ("distant, heavy", hv, lambda i: ~NEAR(i), FSTAR["heavy"])):
        p = cut(L, q); F_ = [fit2(d, seed=s) for d, s in p]; o = join(F_); tr = (.43, .43, .43) if L is gr else (.57, .57, .30); f = float(o["w"] @ [(lambda r: r[1] - r[3])(planted(d, *tr)) for d, _ in p]); g = lambda x, so: (x * (1 + fs) + (so + st) * (m2 - 1)) / m2; e = g(o["xb"], o["b"][:, 1]).std(); B_[lab] = g(o["x"], o["q"][1]), e, g(o["x"], o["q"][1] - f), o["q"][1], o["b"][:, 1].std(), f
        say(f"  {lab}: inside R500 {o['x'] * (1 + fs):.2f}; outside, gas {o['q'][1]:.2f} +- {o['b'][:, 1].std():.2f} ({o['q'][1] - f:.2f}); inside 2 R500 {B_[lab][0]:.2f} +- {e:.2f} ({B_[lab][2]:.2f})")
    for k in ("near", "distant"): x, y = B_[k + ", light and medium"], B_[k + ", heavy"]; say(f"  {k}: light and medium less heavy, gas outside {x[3] - y[3]:+.2f} +- {math.hypot(x[4], y[4]):.2f} ({x[3] - x[5] - y[3] + y[5]:+.2f}); baryons inside 2 R500 {x[0] - y[0]:+.3f} +- {math.hypot(x[1], y[1]):.3f} ({x[2] - y[2]:+.3f})")
    say("Heavy"); tell_("heavy, same data", hv, (.57, .57, .30)); tell_("heavy, z 0.35 and more", cut(hv, lambda i: ~NEAR(i)), (.57, .57, .30)); say(f"[{time.time() - T0:.0f} s]"); open(os.path.join(HERE, "goc3_masserr.out"), "w").write("\n".join(OUT_) + "\n")
if __name__ == "__main__": main()
