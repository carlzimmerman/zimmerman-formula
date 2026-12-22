#!/usr/bin/env python3
"""FSK1 after the word: both skies together (promised in the criteria), and how far the word hangs on the error estimate (post hoc). Sets no word. python3 -W ignore -B fsk1_after.py -> fsk1_after.out, .json"""
from fsk1_grade import *
o, f = Sky("old"), Sky("fresh"); R = {}; P("FSK1 after the word; sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
for ft in FT:
    v = {s.nm: climb(s, ft)[1] for s in (o, f)}; x = {k: (a[0], je(a[1:])) for k, a in v.items()}; w = {k: 1 / e ** 2 for k, (_, e) in x.items()}; t = sum(w.values()); m = sum(w[k] * x[k][0] for k in x) / t; P(f"[{ft}] both skies, inverse variance: climb {m:.2f} +- {t ** -.5:.2f} ({m * t ** .5:.1f} sigma; the old sky is the part that suggested the climb); fresh less old {x['fresh'][0] - x['old'][0]:+.2f} +- {np.hypot(x['fresh'][1], x['old'][1]):.2f}"); R[ft] = dict(both=[m, t ** -.5])
    # red and blue overall, both skies
    for s in (o, f):
        sel = (s.mid >= 10.9) & (s.mid < 11.3); b = np.clip(((s.mid - 10.9) / .05).astype(int), 0, 7); hr, hb = (np.bincount(b[sel & c], minlength=8).astype(float) for c in (s.red, ~s.red)); wr = np.where(s.red, (np.minimum(hr, hb) / hr)[b], 1.); a = s.A(ft, [sel & s.red], [wr], full=sel & s.red)[0]; c = s.A(ft, [sel & ~s.red], full=sel & ~s.red)[0]; P(f"   {s.nm}: red (blue's star masses) A {pm(a)}, blue {pm(c)}, gap {pm(a - c)}"); R[ft][s.nm] = [float(a[0]), je(a[1:]), float(c[0]), je(c[1:])]
sel = (f.mid >= 10.9) & (f.mid < 11.3); q = f.quarters(sel, f.lam); so = json.load(open(os.path.join(HERE, "fsk1_old.json")))["canonical"]["s"]; s0 = climb(f, "canonical")[1][0]; P("errors of the fresh climb, canonical, by four routes, and the word each gives:"); E = {"jackknife, 20 patches (frozen)": je(climb(f, "canonical")[1][1:]), "jackknife of the cross shear": je(climb(f, "canonical", comp=1)[1][1:]), "crowding shuffled": json.load(open(os.path.join(HERE, "fsk1_fresh.json")))["shuffle"][1]}
rng = np.random.default_rng(8); k = np.flatnonzero(sel & f.red); LS = f.law("canonical", f.mid); d, mo = f.meas(sel & f.red, np.ones(len(f.z)), LS); Wg = np.linalg.solve(cov(d[1:]), mo[0]); T_, WR_, RT_ = rg(f.O[:, 0]), f.WR, rg(f.Or[:, 0]); v = []
for _ in range(1000):
    i = k[rng.integers(0, len(k), len(k))]; a = []
    for j in range(4): u = i[q[i] == j]; dd = f.NR * T_[u].sum(0) / WR_[u].sum(0) - RT_[u].sum(0) / WR_[u].sum(0); a.append(dd @ Wg / ((LS[u].sum(0) / f.WS[u].sum(0)) @ Wg))
    v.append(T4 @ np.array(a) / 5)
E["bootstrap of lenses"] = float(np.std(v))
for n, e in E.items(): P(f"   {n}: {s0:.2f} +- {e:.2f} ({s0 / e:.1f} sigma from zero, {(s0 - so) / np.hypot(e, .1):+.1f} from the old sky) -> {word(s0, e, so)}")
R["errors"] = E; json.dump(R, open(os.path.join(HERE, "fsk1_after.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "fsk1_after.out"), "w").write("\n".join(OUT) + "\n")
