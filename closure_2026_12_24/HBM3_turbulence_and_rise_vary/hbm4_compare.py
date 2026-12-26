"""HBM4 comparison by the lead (FROZEN_CRITERIA.md). Written before any real number of the second program was seen; two lines of its unfinished first run were seen by the lead before the commit, and nothing was changed after. Kept in this folder, closed to the second writer, until its result is committed.
usage: compare.py   reads the first program's stored fits (HBM3) and the second program's out_real.json"""
import json, math, os
H = os.path.dirname(os.path.abspath(__file__)); W1 = H + "/../../_external_data/hbm3/run_"; R2 = json.load(open(H + "/../HBM4_second_program/out_real.json"))
SAME, IND = .06, math.sqrt(.034**2 + .0125**2 + .02**2); COM = math.sqrt(IND**2 + .018**2 + .025**2)         # HBM3's own scoring errors
NAME = dict(main="base", f1="f1", q0_02="q02", q0_05="q05", nochance="nodet", sig10="sig10", nosupport="noadc", err0="err0", err6="err6"); SAM = dict(A="A", C="C", AC="AC")
one = lambda ft, s, r: json.load(open(f"{W1}{ft}_{s}_{r}.json"))
def first(ft, r):
    a, c, j = (one(ft, s, r) for s in ("A", "C", "AC")); m = lambda x: x["post"]["D"][2]; q = j["post"]["D"]
    z = abs(m(a) - m(c)) / math.sqrt(a["sd"]**2 + c["sd"]**2 + 2 * IND**2); up = q[2] + math.hypot(q[4] - q[2], 1.96 * COM); lo = q[2] - math.hypot(q[2] - q[0], 1.96 * COM)
    return dict(word="TWO ANSWERS" if z > 2 else "LOW" if up < -.1 else "REACHES THE LINE", A=m(a), C=m(c), AC=m(j), half={k: (x["post"]["D"][3] - x["post"]["D"][1]) / 2 for k, x in zip(("A", "C", "AC"), (a, c, j))}, lo=lo, up=up)
def main():
    ok = R2["control1"] and all(v["ok"] for v in R2["controls"].values()); print("second program's controls:", "all passed" if ok else "NOT all passed", {k: (None if v["shift"] is None else round(v["shift"], 3)) for k, v in R2["controls"].items()}, "| fits not converged:", R2["fits_not_converged"]); out = {}
    for ft in ("canonical", "alt"):
        print(f"\n== {ft} ==   first program | second program | second - first"); w1 = {}
        for r, r1 in NAME.items():
            f = first(ft, r1); s = R2[ft]["main"] if r == "main" else R2[ft]["rows"][r]; w1[r] = f["word"]
            if s["word"] == "MISSING": print(f"  {r:10s} second MISSING"); continue
            print(f"  {r:10s} {f['word']:17s} {s['word']:17s} " + "  ".join(f"{k} {f[k]:+.3f} {s[k]['middle']:+.3f} ({s[k]['middle'] - f[k]:+.3f})" for k in ("A", "C", "AC")))
            if r == "main": F, S = f, s
        d = S["AC"]["middle"] - F["AC"]; nb1 = one(ft, "AC", "nobright")["post"]["D"][2]; nb2 = R2[ft]["nobright"]["q"][2]
        w = "NO COMPARISON WORD (a control of the second program failed)" if not ok else "NOT CONFIRMED" if F["word"] != S["word"] else "CONFIRMED" if abs(d) <= SAME else "WORD HOLDS, SIZE DOES NOT"
        out[ft] = w; fr = [r for r in w1 if w1[r] != w1["main"]]
        print(f"  joint 95 per cent: first [{F['lo']:+.3f}, {F['up']:+.3f}]  second [{S['lower95']:+.3f}, {S['upper95']:+.3f}]\n  fit half-widths A, C, A + C: first " + " ".join(f"{F['half'][k]:.3f}" for k in ("A", "C", "AC")) + "  second " + " ".join(f"{S[k]['half']:.3f}" for k in ("A", "C", "AC")))
        print(f"  without the bright: first {nb1:+.3f}  second {nb2:+.3f} | rows that change the word: first {fr or 'none'}, second {R2[ft]['changing_or_missing'] or 'none'}\n  COMPARISON, {ft}: joint middles {d:+.3f} apart (limit {SAME}) -> {w}")
    json.dump(out, open(H + "/hbm4_compare.json", "w"), indent=1)
if __name__ == "__main__": main()
