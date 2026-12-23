"""SUP2 step 4: the joined numbers, words and lambda (FROZEN_CRITERIA.md sections 4 to 7, ADDENDUM_A1.md, ADDENDUM_A2.md,. python3 -B sup2_join.py [folder with the json files] -> sup2_join.out, .json. ADDENDUM_A4.md). WHOLE-FIELD LAW = a law of ordinary matter with neither an edge nor an outside pull. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; sys.dont_write_bytecode = True; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); D = sys.argv[1] if len(sys.argv) > 1 else HERE; sys.path.insert(0, HERE)
from sup2_grade import word, FT
OUT = []; J = {}; ld = lambda n: json.load(open(os.path.join(D, f"sup2_{n}.json"))) if os.path.exists(os.path.join(D, f"sup2_{n}.json")) else None
def P(s=""): print(s, flush=True); OUT.append(s)
def unit(r, f): l = r["law"][f]; l = l[0] if isinstance(l, list) else l; return dict(Q=r["Q"], e=r["e"], n=r["n"], l=l, s=r["stuff"][0], g=r["gas"][f] if "gas" in r else l * 2 ** .15)
def join(rs): w = np.array([r["e"] ** -2 for r in rs]); a = lambda k: float((w * [r[k] for r in rs]).sum() / w.sum()); Q = a("Q"); return dict(Q=Q, e=float(w.sum() ** -.5), n=sum(r["n"] for r in rs), l=a("l"), s=a("s"), g=a("g"), chi2=float((w * (np.array([r["Q"] for r in rs]) - Q) ** 2).sum()), dof=len(rs) - 1)
WD = lambda r: word(r["Q"], r["e"], r["l"], r["s"], r["g"]); LIM = {0: 0., 1: 9., 2: 11.83}
def lam(rs, k="l"): x = [((r["s"] - r["Q"]) / (r["s"] - r[k]), r["e"] / (r["s"] - r[k])) for r in rs]; w = np.array([b ** -2 for _, b in x]); return float((w * [a for a, _ in x]).sum() / w.sum()), float(w.sum() ** -.5)
lw = lambda v: "CLOSED AGAINST WHOLE-FIELD LAWS" if v[0] + 3 * v[1] < 1 else "CLOSED FOR A SHORTFALL" if v[0] - 3 * v[1] > 0 else "OPEN"
AK, AD, CS, BK, BD = (ld(n) for n in ("A_kids", "A_decade", "C_sdss", "B_kids", "B_decade")); side = lambda w: 1 if ("ADDS" in w or "ADDING" in w) else -1 if "LESS" in w else 0
for f in FT:
    P(f"== {f} footing"); T = {}
    for nm, src in (("DECADE pairs, DESI redshifts", AD), ("DECADE pairs, SDSS redshifts", CS), ("KiDS groups of three or more", BK), ("DECADE groups of three or more", BD)):
        if src: r = unit(src["main"], f); P(f"{nm}: {r['n']:,}, Q = {r['Q']:.3f} +- {r['e']:.3f}; law {r['l']:.3f}, with hot gas {r['g']:.3f}, simulated {r['s']:.3f} -> {WD(r)}")
    sets = [("pairs, KiDS + DECADE (frozen first)", [AK, AD]), ("pairs, KiDS + DECADE + SDSS", [AK, AD, CS]), ("pairs, new sky only", [AD, CS]), ("groups, KiDS + DECADE", [BK, BD])]
    for nm, S in sets:
        if any(s is None for s in S): P(f"{nm}: not all here"); continue
        r = join([unit(s["main"], f) for s in S]); w = WD(r) if r["chi2"] <= LIM[r["dof"]] else "NOT EVALUABLE (the parts disagree)"; T[nm] = r; J[f"{f}|{nm}"] = dict(r, word=w); P(f"JOINED {nm}: {r['n']:,}, Q = {r['Q']:.3f} +- {r['e']:.3f} (chi-square {r['chi2']:.1f} for {r['dof']}); law {r['l']:.3f} [{(r['Q'] - r['l']) / r['e']:.1f} errors], with hot gas {r['g']:.3f} [{(r['Q'] - r['g']) / r['e']:.1f}], simulated {r['s']:.3f} [{(r['Q'] - r['s']) / r['e']:.1f}] -> {w}")
        rows = [k for k in S[0] if k != "main" and all(k in s for s in S) and "sky" not in k]; v = []
        for k in rows: q = join([unit(s[k], f) for s in S]); v.append(WD(q)); P(f"    {k}: {q['Q']:.3f} +- {q['e']:.3f}, law {q['l']:.2f}, simulated {q['s']:.2f} -> {v[-1]}")
        if rows and "NOT" not in w: bad = any(side(x) * side(w) < 0 for x in v); lost = sum(side(x) != side(w) or (w.startswith("ADDS") and not x.startswith("ADDS")) for x in v); J[f"{f}|{nm}"]["fragile"] = fr = bool(bad or lost > len(v) / 2); P(f"    word lost in {lost} of {len(v)} rows, opposite in {sum(side(x) * side(w) < 0 for x in v)} -> {'FRAGILE' if fr else 'not fragile'}")
    p = T.get("pairs, KiDS + DECADE + SDSS") or T.get("pairs, KiDS + DECADE (frozen first)"); g = T.get("groups, KiDS + DECADE")
    if p and g: a, b = lam([p, g]), lam([p, g], "g"); J[f"{f}|lambda"] = [*a, lw(a)]; P(f"LAMBDA (0 = adds up as simulated halos, 1 = falls short as a law without an edge) = {a[0]:+.2f} +- {a[1]:.2f} -> {lw(a)}; pairs alone {lam([p])[0]:+.2f} +- {lam([p])[1]:.2f}, groups alone {lam([g])[0]:+.2f} +- {lam([g])[1]:.2f}; against the law with hot gas {b[0]:+.2f} +- {b[1]:.2f} -> {lw(b)}")
    if p: o = {"canonical": .918, "alt": .916}[f]; J[f"{f}|outside"] = [o, (p["Q"] - o) / p["e"]]; P(f"A4: a law with an outside pull of about 0.04 a0 asks pairs for {o}; they lie {(p['Q'] - o) / p['e']:+.1f} errors from it -> {'EVEN WITH AN OUTSIDE PULL' if p['Q'] - 3 * p['e'] > o else 'not excluded' if p['Q'] + 3 * p['e'] > o else 'too low for it'}")
    if p: P(f"for information (A2): 'a close pair is one system' under form B asks for at least 0.79 to 0.83; the pairs lie {(p['Q'] - .83) / p['e']:.1f} errors above 0.83")
open(os.path.join(D, "sup2_join.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(D, "sup2_join.json"), "w"), indent=1)
