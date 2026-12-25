"""EXS1 after the word, no votes: how firm it is, what refuses the idea, and how weak the law would have to be for it.
python3 -W ignore -B exs1_after.py canonical | alt  > exs1_after_NAME.out      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import exs1 as X, exs1_far as F, numpy as np; E, O, S, Z = X.E, X.O, X.S, X.Z; ft = sys.argv[1]; a0 = X.A0[ft]; P = lambda s="": print(s, flush=True)
W, D = X.skies(), O.get(); n = len(D["ms"]); N = X.nodes(D, a0, ft); L, M, (z, Ci, e, g) = X.lines(W, ft, "ALL", O.boot(D, a0, ft, False)); a = X.answer(N, z, Ci, g); P(f"== {ft}. C {a['chi']:.0f} ({a['best']} beta {a['beta']:.2g}), G {a['gas']['chi']:.0f}, none {a['none']:.0f}, line {L[0]:.0f}")
# 1 one disc at a time: features with that disc given no weight
fr = O.frame(D); sh = np.zeros(len(D["r"])); T0 = [O.forecast(D, a0, sh, fr)] + [O.forecast(E.broken(D, t, b, a0), a0, sh, fr) for t in X.PLACES for b in X.BN[t][1:]]; T0 = np.array(T0); w = {}; lo = []
for j in range(n):
    v = np.ones(n); v[j] = 0; f = O.features(D, T0, v[None].repeat(len(T0), 0)); R, c = {}, 1
    for t in X.PLACES: k = len(X.BN[t]) - 1; R[t] = np.concatenate([f[:1], f[c:c + k]]); c += k
    q = X.answer(R, z, Ci, g); w[X.word(q, L)] = w.get(X.word(q, L), 0) + 1; lo.append((q["chi"], q["over"], D["name"][j]))
P(f"1. one disc left out, {n} readings: {w}; lowest C {min(lo)[0]:.1f} (without {min(lo)[2]}), smallest C - G {min(q[1] for q in lo):+.1f}")
# 2 without the slope on reach, and other cuts of the ten numbers; lines worked out anew
def cut(k, lab):
    k = np.array(k); zc, C2 = z[k], np.linalg.inv(np.linalg.inv(Ci)[np.ix_(k, k)]); z0, C0, _ = X.zero(W, ft, "ALL"); C0 = np.linalg.inv(np.linalg.inv(C0)[np.ix_(k, k)]); sub = lambda v: {t: v[t][:, k] for t in v}; hi = max(np.percentile([X.answer(sub(v), z0[k], C0, g[k])["chi"] for v in W[f"{ft}|{t}|ALL"]], 97.5) for t in X.YES) if 1 in k else np.nan; q = X.answer(sub(N), zc, C2, g[k]) if 1 in k else None
    P(f"   {lab}: none {q['none']:.0f}, C {q['chi']:.0f} ({q['best']} beta {q['beta']:.2g}), G {q['gas']['chi']:.0f}, line {hi:.0f}")
P("2. other cuts of the ten numbers"); cut([0, 1, 2, 4, 5, 6, 7, 8, 9], "without the slope on reach"); cut([1, 2, 3, 5, 6, 8, 9], "without the three levels"); cut([0, 1, 2, 3], "the edge alone"); cut([0, 1, 3, 4, 5, 7], "without the slopes on mass and the star slopes")
# 3 what refuses each place at the amount companions want, and at its own best
P("3. what is left over, in errors, at each place's best beta and at the 3.7 that companions want: " + ", ".join(X.NAMES))
for t in X.PLACES:
    for b in (a["each"][t]["beta"], 3.7): d = np.array([np.interp(b, X.BG[t], q) for q in X.fine(N, t).T]) - z; P(f"   {t:4s} beta {b:4.2g}: misfit {d @ Ci @ d:4.0f}; " + " ".join(f"{q:+.1f}" for q in d / e))
# 4 how weak must the law be?
P("4. the law weaker (a0 times 10^s): best misfit with broken charge and what it asks of the light (log factor against the law on record with no broken charge; seen " + ("-0.07 +- 0.05 blue, -0.06 +- 0.03 red)" if ft == "canonical" else "-0.10 +- 0.05 blue, -0.09 +- 0.03 red)")); J = F.stored()["light"]; C = {c: J[f"{ft}|{c}|lens"] for c in ("blue", "red")}; Rr = np.geomspace(66, 280, 14)
for s in (0, -.2, -.4, -.6, -.8, -1., -1.3, -1.7):
    a_ = a0 * 10 ** s; Q = X.nodes(D, a_, ft); q = X.answer(Q, z, Ci, g); o = []
    for t in X.PLACES:
        b = q["each"][t]["beta"]; y = []
        for c, v in C.items(): Mw, Mg, rh = 10 ** v["stars"], 10 ** v["gas"], v["half"]; Rd = rh / F.HALF; Rp = E.reach(np.array([Mw + Mg]), a_)[0]; Ms = Mw / (1 + 2 * b * float(F.share(t, np.array([rh]), Rd, Rp)[0])); y.append(X.L10(np.dot(np.repeat(v["weights"], 2) / 2, F.bent(Ms + Mg, Ms, b, t, a_, Rr, Rd) / F.bent(Mw + Mg, Mw, 0, t, a0, Rr, Rd))))
        o.append(f"{t} {q['each'][t]['chi']:.0f} (beta {b:.2g}, trend left {q['each'][t]['left']:+.3f}, light {y[0]:+.2f} / {y[1]:+.2f})")
    P(f"   s {s:+.1f}: none {q['none']:.0f}; " + "; ".join(o))
P(X.END)
