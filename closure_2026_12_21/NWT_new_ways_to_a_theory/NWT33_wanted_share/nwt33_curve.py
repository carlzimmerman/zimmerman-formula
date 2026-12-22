#!/usr/bin/env python3
"""NWT33 part B, the word: reads the searches of nwt33_search.py, reruns the best settings through rows() (G13a in the harness itself), prints words, clashes and the no-law twin.
    nice -n 10 python3 -B nwt33_curve.py          -> nwt33_curve.json / .out (exit 0)
    nice -n 10 python3 -B nwt33_curve.py MUTATE   -> nwt33_curve_MUTATE.out: observed cluster and group masses x 0.6; the word or the named clash must change; a second mutation lowers the lens data by 15 per cent; exit 1 if every footing changes, else 0
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
import nwt33_lib as L
MUT = "MUTATE" in sys.argv; OUT = []; CJ = os.path.join(L.HERE, "cache"); RES = {}; MULT = .6 if MUT else 1.0
def P(s=""): print(s, flush=True); OUT.append(str(s))
def load(f, l, v, tag=""): n = os.path.join(CJ, f"search_{f}_{'law' if l else 'nolaw'}_{v}{tag}.json"); return json.load(open(n)) if os.path.exists(n) else None
def desc(rec, var): fam, p, a, lx, n = rec; x0 = math.exp(lx); return f"family {fam}, {'t' if fam == 'F' else 'b'} {a:.3f}, x0 {x0:.0f} km/s, n {n:.2f}, puff {p:g}" if var == "v" else f"family {fam}, {'t' if fam == 'F' else 'b'} {a:.3f}, x0 10^{math.log10(x0):.2f} Msun, n {n:.2f}, puff {p:g}"
def at(rec, var): fam, p, a, lx, n = rec; k = L.curve(fam, var, a, math.exp(lx), n); return ", ".join(f"{v} km/s {float(k(M, 1.0, 'disc')):.2f}" for v, M in VS)
import numpy as np
_mg = np.linspace(8, 17, 4000); _vg = L.vesc(10 ** _mg, "disc"); VS = [(v, 10 ** float(np.interp(v, _vg, _mg))) for v in (150, 300, 600, 800, 1200, 2000, 2500, 3500, 4200)]
def word(bad): return "ONE CURVE FITS" if not bad else f"ONE CURVE FITS BUT FOR {bad[0]}" if len(bad) == 1 else "NO ONE CURVE"
def clashes(S, b): return [(k.split("|")[1], v) for k, v in S["clash"].items() if float(k.split("|")[0]) == b]
P(f"NWT33 part B{' MUTATE: observed cluster and group masses x 0.6' if MUT else ''}. Information only; footings never pooled"); tot = 0
for var in ("v",) if MUT else ("v", "M"):
    for f in L.FEET:
        for law in (True,) if MUT else (True, False):
            S = load(f, law, var, "_mutate" if MUT else "")
            if S is None: P(f"[{f}] {'law' if law else 'no law'} {var}: NOT RUN"); continue
            tot += S["settings"]; P(f"\n== [{f}] {'LAW ON BARYONS + kept cold' if law else 'NO LAW (Newton + kept cold)'}, share a function of {'escape speed' if var == 'v' else 'lump mass'}; {S['settings']} settings tried ({S['coarse']} on the grid)"); key = f"{f}|{'law' if law else 'nolaw'}|{var}"; RES[key] = dict(settings=S["settings"], b={})
            for b in (0.0, .1, .2):
                bn = {int(k.split("|")[1]): v for k, v in S["best_by_n"].items() if float(k.split("|")[0]) == b}; n0 = min(bn); q = bn[n0]; lab = f"hydrostatic bias {b:.0%}{' (graded)' if b == 0 else ''}"; cl = clashes(S, b); d = dict(word=word(q["failed"]), failed=q["failed"], rec=q["rec"], v=q["v"], sum=q["sum"], clash=cl)
                if b == 0 and var == "v":
                    fam, p, a, lx, n = q["rec"]; R = L.rows(L.curve(fam, var, a, math.exp(lx), n, p), f, law, b, mult=MULT); d["harness"] = L.show(R); d["harness_failed"] = R["failed"]; d["MW_against"] = R["MW"]["against"]; d["word"] = word(R["failed"]); g = R["G13a"]["value"]; d["emulator_error_Z"] = max(abs(g[0] - q["v"][4]), abs(g[1] - q["v"][5]))
                RES[key]["b"][f"{b:g}"] = d; P(f"  {lab}: {d['word']}; fails {', '.join(d.get('harness_failed', d['failed'])) or 'none'} | {desc(q['rec'], var)}")
                if "harness" in d: P(f"     rerun in the harnesses: {d['harness']}"); P(f"     share at {at(q['rec'], var)}"); k_ = L.curve(fam, var, a, math.exp(lx), n, p); m_ = L.lens_vec(L.ev(k_, L.LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * L.LUMPL, f, law); d["krr_lower"] = [L.krr(m_, x * L.DK) for x in (1, .95, .9, .85)]; P("     G11a if the published lens level is 0 / 5 / 10 / 15 per cent too high: " + " / ".join(f"{x:.1f}" for x in d["krr_lower"]) + f"; against today's published circular speeds: {d['MW_against'] or 'none against'}"); P(f"     G13a fast copy against harness: {d['emulator_error_Z']:.3f}")
                else: P("     G10a %.4f | G11a %.1f | X-COP %+.3f | groups %+.3f | G13a %+.2f, %+.2f" % tuple(q["v"]))
                P("     no setting meets together: " + ("; ".join(f"{k} (closest leaves {v['left']:.2f})" for k, v in cl) or "every set is met"))
            if var == "v" and not MUT:
                P("  other ways to miss, bias 0, by rows failed (best sum of excesses): " + "; ".join(f"{k} {v['sum']:.2f}" for k, v in sorted(S["failed_sets"]["0"].items(), key=lambda z: (z[0].count("+"), z[1]["sum"]))[:8]))
if not MUT:
    P("\n== information: how steep the curve has to be (fast copy, bias 0): best setting with n no larger than the cap")
    for f in L.FEET:
        S = load(f, True, "v")
        for c, q in S["no_steeper"].items(): P(f"  [{f}] n <= {c}: fails {', '.join(q['failed'])} (excess {q['sum']:.2f}) | {desc(q['rec'], 'v')} | " + "G10a %.4f G11a %.1f X-COP %+.3f groups %+.3f G13a %+.2f, %+.2f" % tuple(q["v"]) + f" | {at(q['rec'], 'v')}")
        RES[f"steep|{f}"] = S["no_steeper"]
    P("\n== information: hot systems' lumps at their fair share of gas (lighter groups' lumps up to 0.9 dex lighter than the count's)")
    for f in L.FEET:
        for law in (True, False):
            S = load(f, law, "v", "_fair")
            if S is None: P(f"  [{f}] NOT RUN"); continue
            tot += S["settings"]; q = min((v for k, v in S["best_by_n"].items() if k.startswith("0|")), key=lambda v: (len(v["failed"]), v["sum"])); RES[f"fair|{f}|{law}"] = q; P(f"  [{f}] {'law' if law else 'no law'}: {word(q['failed'])}; fails {', '.join(q['failed']) or 'none'} | {desc(q['rec'], 'v')} | " + "G10a %.4f G11a %.1f X-COP %+.3f groups %+.3f G13a %+.2f, %+.2f" % tuple(q["v"]) + " | not together: " + "; ".join(k for k, _ in clashes(S, 0.0)))
P(f"\nsettings tried in all: {tot}"); RES["settings_total"] = tot
if MUT:
    B = json.load(open(os.path.join(L.HERE, "nwt33_curve.json"))); ch = {f: (B[f"{f}|law|v"]["b"]["0"], RES[f"{f}|law|v"]["b"]["0"]) for f in L.FEET}; first = {}; second = {}
    for f, (x, y) in ch.items():
        c = first[f] = x["word"] != y["word"] or [k for k, _ in x["clash"]] != [k for k, _ in y["clash"]]; P(f"frozen mutation (cluster and group masses x 0.6) [{f}] {x['word']}, never met {[k for k, _ in x['clash']]} -> {y['word']}, never met {[k for k, _ in y['clash']]}: {'CHANGED' if c else 'NOT CHANGED'}")
        bad = [k for k in x["harness_failed"] if k != "G11a"] + (["G11a"] if x["krr_lower"][3] > 73.68 else []); c = second[f] = word(bad) != x["word"]; P(f"second mutation (lens data x 0.85, same curve, nothing searched) [{f}] {x['word']} -> {word(bad)} (G11a {x['krr_lower'][3]:.1f}): {'CHANGED' if c else 'NOT CHANGED'}")
    ok = all(first[f] or second[f] for f in L.FEET); P("frozen mutation bites on: " + (", ".join(f for f in L.FEET if first[f]) or "neither") + "; second on: " + (", ".join(f for f in L.FEET if second[f]) or "neither") + (". Exit 1" if ok else ". Exit 0")); open(os.path.join(L.HERE, "nwt33_curve_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if ok else 0)
json.dump(RES, open(os.path.join(L.HERE, "nwt33_curve.json"), "w"), indent=0, default=float); open(os.path.join(L.HERE, "nwt33_curve.out"), "w").write("\n".join(OUT) + "\n")
