"""WBM30, second program, written AFTER the reading, no vote: the main row with the second library of companions (drawn afresh), and which fast pairs carry the answer.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import s2_run as R; from s2_model import *
load1 = R.load; R.load = lambda nm, seed: load1(nm, 2); R.row("main", tag="after_other_library"); R.load = load1
S = table(); D = R.real(); t = np.array(json.load(open(EXT / "row_main.json"))["slow"]["t"]); i, L = load("quick", 1); q = S["set"][i] == 2; i = i[q]; L = {k: v[q] for k, v in L.items()}; W = weights(S, i, L); Q = R.model(S, i, L, W["W"], D); a, b = Q.p0(t), Q.p1(t); r = np.log(b / a); o = np.argsort(-r)
print("fast pairs, ln (chance with a hidden star / without): the ten that speak most for", r[o[:10]].round(1), "the ten most against", r[o[-10:]].round(1), "| over 0:", (r > 0).sum(), "of", len(r))
for n in (0, 1, 2, 3, 5, 10): f = fitshare(Q.pick(o[n:]), t); print("without the %2d that speak most for: psi %.2f +- %.2f, ln L over 0 %.1f, over 1 %.1f" % (n, f["psi"], f["e"], f["over0"], f["over1"]))
u = chi_ = R.chi(D[0][i], S["C"][i]) / np.exp((Q.N.X * t[:7]).sum(1)); print("finite", np.isfinite(u).all(), "| changes in scaled errors, largest", np.sort(u)[::-1][:12].round(1)); 
for lo, hi in ((1.7, 1.9), (1.9, 2.2), (2.2, 9)): k = (S["x"][i] >= lo) & (S["x"][i] < hi); f = fitshare(Q.pick(k), t); print("speed %.1f to %.1f: %d pairs, psi %.2f +- %.2f, ln L over 0 %.1f, over 1 %.1f" % (lo, hi, k.sum(), f["psi"], f["e"], f["over0"], f["over1"]))
