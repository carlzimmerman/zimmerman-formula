#!/usr/bin/env python3
"""ENV2 step 5: controls 1 to 6 of section 7 and the power of section 5. No real label is used: company labels here are drawn by chance with the simulation's shares. MUTATE=1: the neighbour term is planted on one set of labels, the split uses shuffled ones; control 4 must fail, exit 1.
nice -n 10 python3 -B env2_controls.py -> env2_controls.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_stack import *
import env2_sim as SIM
from scipy.spatial import cKDTree
MUT = os.environ.get("MUTATE") == "1"; P = Out("env2_controls" + ("_MUTATE" if MUT else "")); RES = {}; P(__doc__.split("\n")[0]); D = setup(); n = len(D["b"]); al = np.ones(n, bool); rng = np.random.default_rng(11); p = pool(); KN = list(RANGES)
P(f"lenses with a real redshift: {n:,} ({', '.join(str(int((D['b'] == b).sum())) for b in range(4))}); mean real redshift {np.array([D['z'][D['b'] == b].mean() for b in range(4)]).round(3)}")
Q = sums(D, np.ones(n)); pr, er = prof(Q); c = 1 / er ** 2; sky = half(np.moveaxis(draws(Q), 0, -1)); P(f"sky error over counted noise, median over rings 4 to 15: {np.median((sky / er)[:, 3:]):.3f}"); RES["sky"] = float(np.median((sky / er)[:, 3:]))
z = [np.load(os.path.join(W, f"sim_{x}.npz")) for x in range(3)]; zz, sn, bb = (np.concatenate([q[k][q["iso"]] for q in z]) for k in ("zl", "seen", "lm")); sn = sn[:, 0]; bb = cb(bb); zi = lambda v: np.clip((v / .05).astype(int), 1, 8); PS = np.array([[sn[(bb == b) & (zi(zz) == k)].mean() if ((bb == b) & (zi(zz) == k)).sum() > 20 else sn[bb == b].mean() for k in range(9)] for b in range(4)]); ps = PS[D["b"], zi(D["z"])]; P(f"simulated share with company seen, used for the chance labels: {ps.mean():.3f}")
def lab(r): return r.random(n) < ps
TN, TC = SIM.term("none")[0], SIM.term("comp")[0]; TD = TC - TN; add0 = TD[D["b"]]
if not MUT:
    # 1
    T = open(os.path.join(NW, "NWT32_random_points", "nwt32_a.py")).read(); a = T.index("def levels("); G = dict(np=np, MB=Q32.MB, pub=Q32.published(), U=np.tile(np.arange(15) >= 3, 4)); V = shear("V8all"); b = cb(p["lm"][V["rows"]]); G["SE2"] = float(V["SE2"]); exec(T[a:T.index("s = Src(")], G); acc = np.zeros((4, 1, 15, 1, 8))
    for q in range(4): k = b == q; acc[q, 0, :, 0, 0], acc[q, 0, :, 0, 1], acc[q, 0, :, 0, 5], acc[q, 0, :, 0, 6] = V["W"][k].sum(0), V["W2"][k].sum(0), V["num"][k].sum(0), V["x"][k].sum(0)
    L, e, c2, rho, xV, eV, _ = G["levels"](acc); REF = np.array([1.014, 1.027, 1.045, 1.009]); P.check("control 1", bool(np.all(np.abs(L - REF) <= 2 * e)), f"whole list V8 ({(b >= 0).sum():,} lenses, photometric distances), published over ours {L.round(3)} +- {e.round(3)}, NWT30 {REF}; shape chi2 {c2:.1f} on 44, shared noise {rho:.2f}"); RES["levels"] = L; np.savez(os.path.join(W, "V8all_prof.npz"), d=xV, e=eV)
    # 2
    X = [np.load(os.path.join(W, f"sh_rand_{i}.npz")) for i in (0, 1)]; S = {k: np.concatenate([x[k] for x in X]).astype(float) for k in ("num", "x", "W", "W2", "ra", "dec")}; r = np.concatenate([x["rows"] for x in X]); q = np.flatnonzero(p["V"] & np.isfinite(p["zs"])); near = cKDTree(unit(p["ra"][q], p["dec"][q])).query(unit(S["ra"], S["dec"]))
    E = dict(num=S["num"], x=S["x"], W=S["W"], W2=S["W2"], SE2=float(X[0]["SE2"]), b=cb(p["lm"][r]), p=p["patch"][q[near[1]]]); use = near[0] < np.radians(.5); s = sums(E, use.astype(float)); o, dd = ranges(prof(s)[0], c), half(ranges(draws(s), c)); sg = ranges(pr, c); P.check("control 2", bool(np.all(np.abs(o) <= 2 * dd)), f"{use.sum():,} random points in the three ranges: " + ", ".join(f"{k} {v:+.3f} +- {w:.3f}" for k, v, w in zip(KN, o, dd)) + "; the lenses there: " + ", ".join(f"{v:.2f}" for v in sg)); RES["random"] = [o, dd]
    # what the lenses with a redshift lack against the whole northern list (photometric distances for both, no split)
    D1 = setup(ipw=True); no = (b >= 0) & (p["dec"][V["rows"]] > -15); hz = np.isfinite(p["zs"][V["rows"]]); w1 = chance()[0][V["rows"]]
    for t, w in (("the whole northern list", no * 1.), ("those with a real redshift", (no & hz) * 1.), ("those without", (no & ~hz) * 1.), ("with one, weighted for what DESI misses", (no & hz) * w1)):
        y = np.array([(w[b == q] @ V["num"][b == q]) / (w[b == q] @ V["W"][b == q]) for q in range(4)]); e = np.array([np.sqrt(w[b == q] ** 2 @ V["W2"][b == q] * G["SE2"]) / (w[b == q] @ V["W"][b == q]) for q in range(4)]); o = ranges(y, c); de = [np.sqrt((c[:, RIX[k]] ** 2 * e[:, RIX[k]] ** 2).sum()) / c[:, RIX[k]].sum() for k in KN]; RES[t] = [o, de]; P(f"   signal of {t:42s} " + ", ".join(f"{k} {v:.2f} +- {x:.2f}" for k, v, x in zip(KN, o, de)))
    for tag, DD in (("", D), (" (weighted for what DESI misses)", D1)):
     g, R = np.zeros(3), []
     for i in range(100): y = ratio(DD, ~lab(np.random.default_rng(500 + i)), al); g += np.abs(y["R"] - 1) <= 2 * y["e"]; R.append([y["R"], y["e"], y["dd"] / y["Sref"]])
     R = np.array(R); P.check("control 3" + tag, bool(np.all(g >= 90)), f"100 splits by chance, R = 1 within 2 errors in {g.astype(int)} ({KN}); mean R {R[:, 0].mean(0).round(3)}, scatter {R[:, 0].std(0).round(3)}, mean error {R[:, 1].mean(0).round(3)}"); RES["power" + tag] = np.median(R[:, 1], 0); RES["split_scatter" + tag] = R[:, 0].std(0); RES["ddiff" + tag] = np.median(R[:, 2] * 0 + R[:, 2], 0)
     P("   POWER" + tag + ", before the real split: median error of R for a split of the simulation's size: " + ", ".join(f"{k} {v:.3f}" for k, v in zip(KN, RES["power" + tag])) + "; SAME needs 0.10 or less")
    bs = np.array([ranges(TN - (TN * (1 - ps.mean()) + TC * ps.mean()), c)]).ravel(); P("   what the simulation expects of none seen less all, Msun/pc^2: " + ", ".join(f"{k} {v:+.2f}" for k, v in zip(KN, bs))); RES["sim_R"] = bs / sg
    P("   signal of all, Msun/pc^2: " + ", ".join(f"{k} {v:.2f} +- {w:.2f}" for k, v, w in zip(KN, sg, half(ranges(draws(Q), c)))))
# 4
rec = []; want = None
for i in range(50):
    L = lab(np.random.default_rng(900 + i)); add = add0 * L[:, None]; use = rng.permutation(L) if MUT else L; f = 1 - 2. * (np.random.default_rng(70 + i).random(n) < .5); E = dict(D, rot=D["rot"] * f[:, None]); y = ratio(E, use, ~use, key="rot", add=add); w, u = match(E, use, ~use); a, b = sums(E, w, "rot"), sums(E, u, "rot"); want = ranges(TD, 1 / prof(b)[1] ** 2); rec.append((y["S"] - y["Sref"]) / want)
rec = np.array(rec); P.check("control 4", bool(np.all(np.abs(rec.mean(0) - 1) <= .2)), f"planted neighbour term (company less none, {', '.join(f'{k} {v:+.2f}' for k, v in zip(KN, want))}) found back over planted, mean of 50 noise and label draws {rec.mean(0).round(3)} +- {(rec.std(0) / 50 ** .5).round(3)}; one draw scatters by {rec.std(0).round(2)}"); RES["plant"] = [rec.mean(0), rec.std(0)]
if not MUT:
    s = sums(D, np.ones(n), "x"); o, dd = ranges(prof(s)[0], c), half(ranges(draws(s), c)); ch = float(np.sum((prof(s)[0] / er)[:, 3:] ** 2)); P.check("control 5", bool(np.all(np.abs(o) <= 2 * dd)), "cross shear " + ", ".join(f"{k} {v:+.3f} +- {w:.3f}" for k, v, w in zip(KN, o, dd)) + f"; chi2 {ch:.1f} on 48"); RES["cross"] = [o, dd]
P(f"controls failed: {P.bad}"); P.save(RES); sys.exit(1 if P.bad else 0)
