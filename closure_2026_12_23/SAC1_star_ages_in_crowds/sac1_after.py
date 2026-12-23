"""SAC1 after the fact, no word: tries to break the reading. python3 -B -W ignore sac1_after.py marks|mass -> sac1_after_<what>.out"""
import sys; part = sys.argv[1]; sys.argv = ["sac1_read.py", "after", "canonical"]; from sac1_read import *; OUT.clear(); S0 = SL["main|wise"]; gas = cat(lambda q: np.log10(1.33) + q.d.lmhi.values - q.d.lms.values); top = Y > np.quantile(Y[FULL], .9); f = lambda t: f"{t[0]:+.4f} +- {t[1]:.4f} ({t[0] / t[1]:+.1f}), {t[0] / t[2]:+.2f} spreads"
def trait2(v, use, extra=(), y=None):
    """trait() with more held beside"""
    y = Y if y is None else y; k = np.flatnonzero(use); lr = A.lr.values[k] - A.lr.values[k].mean(); X = np.c_[base(A.gr.values[k], LD[k]), lr, lr ** 2, np.cos(np.radians(A.inc.values[k])), *[e[k] for e in extra], R.L.dummies(np.unique(G[k], return_inverse=True)[1])]; e = left(v[k], X)[0]; c = R.out_of(X, y[k][:, None])[:, 0]; cc = c @ c; bb = [(w @ np.bincount(q, c * e, m)) / (w @ np.bincount(q, c * c, m)) for q, m, w in draws(k, 400, 3)]; return c @ e / cc, float(np.std(np.concatenate(bb))), float(1.4826 * np.median(abs(e)))
if part == "marks":
    fib = np.log10(3 / A.rr.values)
    for n in ("dn", "hd"):
        v = A[n].values
        for lab, u, ex in (("all marks", FULL, ()), ("gas share held", FULL, (gas,)), ("fibre's share of the disc held", FULL, (fib,)), ("both", FULL, (gas, fib)), ("signal to noise 15", FULL & (A.sn.values >= 15), ()), ("beyond 70 Mpc", FULL & (A.D.values > 70), ()), ("nearer than 70 Mpc", FULL & (A.D.values <= 70), ()), ("most crowded tenth out", FULL & ~top, ()), ("lone", FULL & LONE, ()), ("not lone", FULL & ~LONE, ()), ("old discs", FULL & A.tag.isin(["oldF", "oldA"]).values, ()), ("fresh discs", FULL & ~A.tag.isin(["oldF", "oldA"]).values, ()), ("star mass above 10^10", FULL & (A.lms.values > 10), ()), ("below", FULL & (A.lms.values <= 10), ())): say(f"{n} {lab:32s} n {u.sum():5d}  {f(trait2(v, u, ex))}")
    X = [np.ones(FULL.sum()), A.lr.values[FULL] - A.lr.values[FULL].mean(), LD[FULL]]; k = np.flatnonzero(FULL); Z = np.c_[np.stack(X, 1), R.L.dummies(np.unique(G[k], return_inverse=True)[1])]; c = R.out_of(Z, Y[k][:, None])[:, 0]
    for n in ("gr", "dn", "rz", "rw"): e = R.out_of(Z, A[n].values[k][:, None])[:, 0]; b = c @ e / (c @ c); er = np.std(np.concatenate([(w @ np.bincount(q, c * e, m)) / (w @ np.bincount(q, c * c, m)) for q, m, w in draws(k, 400, 3)])); say(f"{n} at like star light, colour NOT held: {b:+.4f} +- {er:.4f} ({b / er:+.1f})")
else:
    eng = engine(FULL); r = m_of(FULL, S0, eng=eng); say("limits at 2 chance errors on the part star masses make: " + ", ".join(f"{k} m > {v[0] - 2 * v[1]:+.4f}" for k, v in r.items())); true = slope(GAM * Y * -.1, FULL, eng=eng)[0]; Rm = marks(FULL, S0["marks"]); c, d = delta(FULL, S0, Rm)
    for lab, e in (("colour and marks", c + d), ("marks alone", d), ("marks by share", d / S0["share"])): q = slope(GAM * e, FULL, eng=eng)[0]; say(f"{lab}: part of the slope {q:+.4f} = true less listed star mass {-.1 * q / true:+.3f} dex per unit of crowding (needed about -0.10)")
    say(f"hidden star-mass spread no mark sees: {S0['left']:.3f} dex; to make -0.08 it must shift by {.1 * .08 / .0794 / S0['left']:.1f} spreads per unit of crowding")
    for lv in ("dust", "metals", "age", "cut"):
        a = S0["levers"][lv][0]; sh = np.array(S0["shifts"][lv]); C = np.cov(Rm[FULL].T); obs = np.array([trait(A[n].values, FULL)[:2] for n in S0["marks"]]); iv = np.linalg.inv(C); du = sh @ iv @ obs[:, 0] / (sh @ iv @ sh); se = np.sqrt((sh @ iv) ** 2 @ obs[:, 1] ** 2) / (sh @ iv @ sh); say(f"if place moved only {lv}: marks ask for {du:+.2f} +- {se:.2f} spreads per unit of crowding = {du * a:+.4f} +- {se * abs(a):.4f} dex of star mass (needed -0.10)")
    say("mutation: marks' slopes turned round, " + show(m_of(FULL, {**S0, "slopes": [-x for x in S0["slopes"]]}, eng=eng), dict(whole=0, **{"by share": 0}))); pl = A.copy(); rng = np.random.default_rng(4)
    for n, s in zip(S0["marks"], S0["shifts"]["metals"]): pl[n] = A[n] + -.10 * (Y - Y.mean()) / S0["levers"]["metals"][0] * s
    say("planted on the real marks, metals, -0.10 dex: " + show(m_of(FULL, S0, marks(FULL, S0["marks"], pl), eng=eng), dict(whole=0, **{"by share": 0})))
open(os.path.join(HERE, f"sac1_after_{part}.out"), "w").write("\n".join(OUT) + "\nAfter the fact, no word. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
