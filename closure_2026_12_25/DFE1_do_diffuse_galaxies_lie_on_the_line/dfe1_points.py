"""DFE1 after both programs, no votes: the second program's points tried in the first one.
python3 -W ignore -B dfe1_points.py canonical|alt      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dfe1 as D, dfe1_table as TB, numpy as np; ft = sys.argv[1]; P = lambda s="": print(s, flush=True); t = D.load(ft); U, O, OS = D.groups(t); c = D.centre(t, U)[:2]; fit = lambda k, co=(), fx={}, s=5: D.fit(D.Group(t, k, list(co)), s, dict(fix=fx), nw=28, nstep=450, burn=220); lv = lambda r: f"{r['mid'][0]:+.3f} +- {r['sd'][0]:.3f}"
def gap(a, b): d = a["mid"][0] - b["mid"][0]; e = float(np.sqrt(a["sd"][0] ** 2 + b["sd"][0] ** 2 + D.OUT ** 2)); return f"gap {d:+.3f} +- {e:.3f} ({d / e:+.1f})"
e = {r["AGC"]: r for r in TB.tab("alfalfa_sdss_durbala2020_t2.tsv")}; T1 = np.array([TB.fl(e[str(a)]["logMsT"]) for a in t["agc"]]); M1 = np.array([TB.fl(e[str(a)]["logMsM"]) for a in t["agc"]]); b = np.isfinite(T1) & np.isfinite(M1)
P(f"== {ft}. Taylor star masses: listed {np.isfinite(T1[U]).sum()} of {U.sum()}, others {np.isfinite(T1[O]).mean():.2f}; McGaugh less Taylor where both: others {np.median((M1 - T1)[b & O]):+.2f}, listed {np.median((M1 - T1)[b & U]):+.2f}"); P(f"   signal as the cut sees it, (signal / 6.5)^2, quartiles: listed {np.round(np.percentile((t['snr'][U] / 6.5) ** 2, [25, 50, 75]), 1)}")
rg = np.random.default_rng(4); W, B = D.made(t, U, np.full(int(U.sum()), -.17), rg, 8.); P(f"   the same on a made-up sky of the first program, listed 0.17 low: {np.round(np.percentile((t['snc'][U] / np.sqrt(W) / 6.5) ** 2, [25, 50, 75]), 1)}")
bad = t["flag"] != 1; u = fit(U); P(f"   listed ones with pictures flagged poor: {(U & bad).sum()} of {U.sum()}; others {(O & bad).sum()} of {O.sum()}")
for lab, k in (("others, best pictures", O & ~bad), ("others, poor pictures", O & bad), ("others, poor pictures, stars and gas like the listed", O & bad & (t["s"] > .7) & (t["mb"] < 9.5))): r = fit(k, c); P(f"   {lab:52s} n {k.sum():4d}: at the listed ones' place {lv(r)}, spread {r['nuis']['scatter'][1]:.2f}, shape error {r['nuis']['eround'][1]:.2f}; {gap(u, r)}")
for s in (.085, .11, .14, .18, .22): a, r = fit(U, (), dict(scatter=s)), fit(O, c, dict(scatter=min(s, .3))); P(f"   one spread of speeds for all, {s:.3f}: listed {lv(a)}, line {lv(r)}, {gap(a, r)}")
for s in (.2, .25, .3): a = fit(U, (), dict(scatter=s)); P(f"   listed alone with spread {s:.2f}: {lv(a)}")
P(D.END)
