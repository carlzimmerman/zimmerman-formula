#!/usr/bin/env python3
"""RBC1 step 2: the known answers of both programs on both skies, judged by DEPARTURES D2 (old line, or within 3 errors of the mocks' own mean; never beyond twice the old line). No real speed is read. python3 -W ignore -B rbc1_checks.py [main] -> rbc1_checks.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; import numpy as np; PART = sys.argv[1] if len(sys.argv) > 1 else "all"; HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data", "rbc1"); O = []; P = lambda s="": (print(s), O.append(s)); ok = {}
def judge(tag, off, sd, n, line): e = sd / np.sqrt(n); g = (abs(off) < line or abs(off) < 3 * e) and abs(off) < 2 * line; ok[tag] = bool(g); return f"{off:+.3f} +- {e:.3f} (line {line}) {'PASS' if g else 'FAIL'}"
cov = lambda tag, c, lo, hi: (ok.__setitem__(tag, bool(lo <= c <= hi)), f"covers {c:.2f} ({lo} to {hi}) {'PASS' if lo <= c <= hi else 'FAIL'}")[1]
P("RBC1 known answers. kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
for sky, a, b, cf in (("new sky", "a", "b", "f0"), ("DESI sky", "c", "d", "idx")):
    A = os.path.join(X, a, "repo", "_external_data"); M = os.path.join(X, b, "repo", "_external_data", "mss2_blind"); P(f"\n{sky}, this program")
    R = sum((json.load(open(os.path.join(A, "rbs1", f"ctl_{k}.json"))) for k in range(6)), []); T = [r for r in R if r["NX"][0] == r["NX"][1]]; G = [r for r in R if r["NX"][0] != r["NX"][1]]; s, t, e = (np.array([r[k] for r in T]) for k in ("s", "tr", "e"))
    for i, q in enumerate(("red", "blue")): P(f"  RBS1 KA1 {q}: speed back over planted less 1 {judge(f'{sky} KA1 {q}', (s / t).mean(0)[i] - 1, (s / t).std(0)[i], len(T), .01)}; {cov(f'{sky} KA1 {q} cover', np.mean(np.abs(s - t)[:, i] < e[:, i]), .6, .76)}")
    for nm, Q, x in (("X = 1", T, 1.), ("X = 3.3", G, 3.3)): v = np.log([r["X"] for r in Q]); w = [r["word"].split(",")[0] for r in Q]; P(f"  twin {nm}: X back {np.exp(np.median(v)):.2f}, spread in ln {v.std():.2f}, stated {np.mean([r['eX'] for r in Q]):.2f}; words {({k: round(w.count(k) / len(w), 2) for k in sorted(set(w))})}")
    L = open(os.path.join(X, a, "repo", "closure_2026_12_22", "RBS1_red_blue_satellite_speeds", "rbs1_controls.out")).read().splitlines(); k3 = [l for l in L if l.startswith(("KA2", "KA3"))]; [P("  RBS1 " + l) for l in k3]; ok[f"{sky} KA2 KA3"] = all(l.endswith("PASS") for l in k3)
    for tr in ("CARRIED", "HALF", "KEPT"):
        z = np.load(os.path.join(A, "knd1", "chk", tr + ".npz")); r, nb = z["r"], int(z["nb"]); sg = r[:nb, 5:].mean(0); be, bx = r[:, 0] - z["e"], r[:, 2] - z["lX"][0]; P(f"  KND1 KA1 {tr}: slope back less planted {judge(f'{sky} {tr} e', be.mean(), be.std(), len(r), .05)}, {cov(f'{sky} {tr} e cover', np.mean(np.abs(be) < sg[0]), .55, .8)}; ln X_S {judge(f'{sky} {tr} XS', bx.mean(), bx.std(), len(r), .10)}, {cov(f'{sky} {tr} XS cover', np.mean(np.abs(bx) < sg[2]), .55, .8)}; error of ln X_S {sg[2]:.2f}")
    z = np.load(os.path.join(A, "knd1", "chk", "SHUFFLE2.npz"))["r"][:, 0]; P(f"  KND1 KA2, central speeds shuffled: slope {judge(f'{sky} KA2 shuffle', z.mean(), z.std(), len(z), .05)}")
    if PART == "main": continue
    P(f"{sky}, second program"); mj = os.path.join(M, "rbs1_" + cf, "mocks.json"); J = json.load(open(mj)) if os.path.exists(mj) else (P("  RBS1 mocks: STILL RUNNING, see DEPARTURES D7; they can touch only the second program's X in word A"), {})[1]
    for k, v in J.items():
        if not isinstance(v, dict): continue
        for q in ("red", "blue"):
            if isinstance(v.get(q), dict): u = v[q]; P(f"  RBS1 {k} {q}: speed back over planted less 1 {judge(f'{sky} second {k} {q}', u['mean'] / u['put_in'] - 1, u['scatter'] / u['put_in'], v['n'], .01)}; covers {u['cover68']:.2f}")
        if "X_true" in v: P(f"  RBS1 {k}: X planted {v['X_true']}, back {v['X_median']:.2f}, words {({a_: round(b_, 2) for a_, b_ in v['words'].items()})}")
        if k == "KA3": P("  RBS1 KA3, hosts moved by +6000 km/s, share of companions left: " + "; ".join(f"{n} {u['share']:.3f} +- {u['err']:.3f}" for n, u in v.items())); ok[f"{sky} second KA3"] = all(u["share"] <= 3 * u["err"] + 1e-3 for u in v.values()); P(f"    {'PASS' if ok[f'{sky} second KA3'] else 'FAIL'}")
    C = json.load(open(os.path.join(M, "knd1_" + cf, "knd1_blind.json")))["controls"]
    for k, v in C.items():
        if isinstance(v, dict) and "e_true" in v and "shuffled" not in k: n = 120; P(f"  KND1 {k}: slope {judge(f'{sky} second {k} e', v['e'] - v['e_true'], v['e_sd'], n, .05)}, covers {v['e_cover']:.2f}; ln X_S {judge(f'{sky} second {k} XS', v['lnXS'] - v['lnXS_true'], v['lnXS_sd'], n, .10)}, covers {v['lnXS_cover']:.2f}")
        elif isinstance(v, dict) and "e_true" in v: P(f"  KND1 {k}: slope {v['e']:+.3f} +- {v['e_sd'] / 40 ** .5:.3f}"); ok[f"{sky} second {k}"] = "less its mass" not in k or abs(v["e"]) < max(.05, 3 * v["e_sd"] / 40 ** .5)
P(f"\n{sum(ok.values())} of {len(ok)} checks pass; failed: {[k for k, v in ok.items() if not v] or 'none'}"); open(os.path.join(HERE, f"rbc1_checks{'_main' if PART == 'main' else ''}.out"), "w").write("\n".join(O) + "\n")
