#!/usr/bin/env python3
"""ENV3, information only, written AFTER the grades were read, to try to break form B's MEETS THE LINE. Gives no word of the lane. (1) grades against the factor A; (2) grades without the spread of the made sky in the errors; (3) the lane's own stack of the list against the published 48 numbers; (4) sections 5 and 6 done again with each theory's OWN lens term on ALL galaxies: the lane's A was set with ordinary halos as the own term, and a theory with a wider own term must ask for less surroundings.
nice -n 10 python3 -B env3_after.py -> env3_after.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, contextlib
HERE_ = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE_, "env3_grade.py")).read(); i1 = src.index("S = {k: np.concatenate"); i2 = src.index('P(f"list in the made sky'); assert src.count("weights(E3sky(a), Q, 1)[:, 6]") == 1
sys.argv = sys.argv[:1]; G = {"__name__": "g", "__file__": os.path.join(HERE_, "env3_grade.py")}; quiet = contextlib.redirect_stdout(io.StringIO())
head = src[:i1].replace('P = Out("env3_grade"', 'P = Out("env3_after_x"')
with quiet: exec(head, G); exec(src[i1:i2], G)
np = G["np"]; P = G["Out"]("env3_after"); P(__doc__.split("\n")[0]); A = G["A"]; Q = G["Q"]; RES = {}; made, prof, draws, ranges, half, spread, KN, RIX, RC = [G[k] for k in ("made", "prof", "draws", "ranges", "half", "spread", "KN", "RIX", "RC")]
M = G["MD"][1.]; grade, covq, ownterm, TH, FEET, K, Z = [G[k] for k in ("grade", "covq", "ownterm", "TH", "FEET", "K", "Z")]; sur = M["list", "sur"][0]
P("\n(1) chi-square against the factor on the surroundings (lane's A = %.3f +- 0.026; line 73.68), and (2) without the made sky's spread in the errors" % A); AS = (.5, .55, .585, A, .637, .66, .7, .8, 1.)
P("      factor                              " + " ".join(f"{a:7.3f}" for a in AS) + "     (2)")
for f in FEET:
    for t in TH:
        o = ownterm(t, f)[0]; x = [grade(o + a * sur, covq(M, a, t == TH[0])) for a in AS]; y = grade(o + A * sur, 0 * covq(M, A, False)); P(f"   {t + ', ' + f:36s}   " + " ".join(f"{v:7.1f}" for v in x) + f"   {y:6.1f}"); RES[f"scan|{t}|{f}"] = dict(A=AS, chi2=x, no_made_spread=y)
yl, el = prof(Q["list"]); d = K.d.reshape(4, 15); s = np.sqrt(np.diag(Z["COV"])).reshape(4, 15); c = 1 / s ** 2
P("\n(3) the list: published | this lane's stack, weighted with the published errors: " + ", ".join(f"{k} {ranges(d, c)[i]:.2f} | {ranges(yl, c)[i]:.2f} (error published {c[:, RIX[k]].sum() ** -.5:.2f})" for i, k in enumerate(KN)))
OL = {(t, f): ownterm(t, f)[0] for t in TH for f in FEET}; ORAW = {(t, f): G["own"](2 if t.startswith("larger") else 1, G["FB"][f] if t == "form B" else G["FL"][f], "gate", 1., True)[0] for t in TH[1:] for f in FEET}
with quiet: exec(src[i1:i2].replace("weights(E3sky(a), Q, 1)[:, 6]", "weights(E3sky(a), Q, 0)[:, 6]"), G)
ya, ea = prof(Q["all"]); c = 1 / ea ** 2; cl = 1 / el ** 2; ix = np.r_[RIX["middle"], RIX["outer"]]; dy, dl = draws(Q["all"]), draws(Q["list"]); sa = M["all", "sur"][0]
P(f"\n(4) each theory's own lens term on ALL ({len(G['WT']):,} made lenses): the factor ALL galaxies then ask for, the ratios measured / made after it (section 5 wants 0.85 to 1.15 and a factor of 0.6 to 1.4), section 6 with that factor, and the list's chi-square with that factor")
for f in FEET:
    for t in TH:
        oa = M["all", "own"][0] + M["all", "star"][0] if t == TH[0] else G["own"](2 if t.startswith("larger") else 1, G["FB"][f] if t == "form B" else G["FL"][f], "gate", 1., True)[0]; ol = M["list", "own"][0] + M["list", "star"][0] if t == TH[0] else ORAW[t, f]
        fit = lambda y: float((c * (y - oa) * sa)[:, ix].sum() / (c * sa ** 2)[:, ix].sum()); a = fit(ya); da = float(half(np.array([fit(q) for q in dy]))); r = ranges(ya, c) / ranges(oa + a * sa, c); D = oa - ol + a * (sa - sur); p = ranges(ya - D, cl); m = ranges(yl, cl); e = half(ranges(dy - dl, cl)); n = (p - m) / e; x = grade(OL[t, f] + a * sur, covq(M, a, t == TH[0])); w = "inside" if np.all(np.abs(r[1:] - 1) <= .15) and .6 <= a <= 1.4 else "OUTSIDE"
        P(f"   {t + ', ' + f:36s} factor {a:.3f} +- {da:.3f}; ratios inner {r[0]:.3f}, middle {r[1]:.3f}, outer {r[2]:.3f}: {w}; section 6 " + ", ".join(f"{v:+.2f} ({u:+.1f} errors)" for v, u in zip(p - m, n)) + f"; list chi2 {x:.1f}"); RES[f"own|{t}|{f}"] = dict(A=a, eA=da, ratios=r, diff=p - m, n=n, chi2=x)
P.save(RES)
