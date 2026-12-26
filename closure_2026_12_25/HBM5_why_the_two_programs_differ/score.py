"""HBM5 scoring, written before any joint refit was read. Each program by its own unchanged rules (hbm3_sum.py; score_real.py), then HBM4's frozen comparison lines."""
import json, os, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); W = H + "/../../_external_data/hbm5"
def J(p, ft, s, r): f = f"{W}/{p}_{ft}_{s}_{r}.json"; return json.load(open(f)) if os.path.exists(f) else None
ROWS = ["f1", "q02", "q05", "nodet", "sig10", "noadc", "err0", "err6"]; out = {}
K = [json.load(open(f"{W}/sky_{k:02d}.json")) for k in range(16) if os.path.exists(f"{W}/sky_{k:02d}.json")]; CAL1 = .034; sky = False
if len(K) == 16:
    T = np.array([k["truth"]["D"] for k in K]); Q = np.array([k["q"] for k in K]); h = np.array([k["half"] for k in K]); b = Q[:, 2] - T; i68 = np.mean((Q[:, 1] <= T) & (T <= Q[:, 3])); i95 = np.mean((Q[:, 0] <= T) & (T <= Q[:, 4])); x = math.sqrt(max(b.var(ddof=1) - np.mean(h ** 2), 0)); sky = abs(b.mean()) <= .05 and .4 <= i68 <= .95; CAL1 = max(.034, x); old = np.array([k["old"][2] for k in K]) - T
    print(f"control 1, repaired first program, 16 skies: mean off {b.mean():+.3f} +- {b.std(ddof=1)/4:.3f}, scatter {b.std(ddof=1):.3f}, own error {np.sqrt(np.mean(h**2)):.3f}, extra {x:.3f}; in 68 {i68:.2f}, in 95 {i95:.2f} -> {'PASS' if sky else 'FAIL'}; at D 0 {b[T == 0].mean():+.3f}, at -0.5 {b[T == -.5].mean():+.3f} | before the repair mean off {old.mean():+.3f}")
else: print("skies there:", len(K), "of 16")
c1 = json.load(open(H + "/../../closure_2026_12_24/HBM4_second_program/out_control1.json"))["AC"]["extra"]
def word(p, ft, r):
    a, c, j = (J(p, ft, s, r) for s in ("A", "C", "AC"))
    if None in (a, c, j): return None
    x, cal = (0., CAL1) if p == "re" else (c1, max(.034, c1)); own = math.sqrt(cal ** 2 + .0125 ** 2 + .02 ** 2); com = math.hypot(.018, .025); ha, hc = a["half"], c["half"]
    if p == "re": o = math.hypot(own, com)                                      # first program's rule
    else: wa = hc ** 2 / (ha ** 2 + hc ** 2); q = math.hypot(wa, 1 - wa); o = math.sqrt(max(cal * q, x) ** 2 + (.0125 ** 2 + .02 ** 2) * q * q + com ** 2)      # second program's rule
    z = abs(a["q"][2] - c["q"][2]) / math.sqrt(ha ** 2 + hc ** 2 + 2 * own ** 2); q = j["q"]; up = q[2] + math.hypot(q[4] - q[2], 1.96 * o); lo = q[2] - math.hypot(q[2] - q[0], 1.96 * o)
    return dict(word="TWO ANSWERS" if z > 2 else "LOW" if up < -.1 else "REACHES THE LINE", A=a["q"][2], C=c["q"][2], AC=q[2], lo=lo, up=up, apart=z, rhat=max(y["rhat"] for y in (a, c, j)))
for p, n in (("re", "first"), ("re2", "second")):
    m = J(p, "canonical", "AC", "base")
    for r, a, b, t in (("seed2", -.03, .03, "4 seeds"), ("half", -.03, .03, "2 every second node")):
        f = J(p, "canonical", "AC", r)
        if f and m: s = f["q"][2] - m["q"][2]; print(f"{n}: control {t} {s:+.3f} {'PASS' if a <= s <= b else 'FAIL'}")
    f = J(p, "canonicalx10", "AC", "base")
    if f and m: s = f["q"][2] - m["q"][2]; print(f"{n}: control 3 a0 x 10 {s:+.3f} {'PASS' if -.65 <= s <= -.35 else 'FAIL'}")
for ft in ("canonical", "alt"):
    R = {p: {r: word(p, ft, r) for r in ["base"] + ROWS} for p in ("re", "re2")}; print(f"\n== {ft} ==  row | first: word A C A+C [95] apart | second: the same | second - first, A + C")
    for r in ["base"] + ROWS:
        u, v = R["re"][r], R["re2"][r]; f = lambda x: "missing" if x is None else "%-16s %+.3f %+.3f %+.3f [%+.3f, %+.3f] %.1f R%.3f" % (x["word"], x["A"], x["C"], x["AC"], x["lo"], x["up"], x["apart"], x["rhat"]); print(f"  {r:6s} | {f(u)} | {f(v)} |", "" if None in (u, v) else "%+.3f" % (v["AC"] - u["AC"]))
    for p, n in (("re", "first"), ("re2", "second")):
        q = J(p, ft, "AC", "nobright"); b = R[p]["base"]; miss = [r for r in ROWS if R[p][r] is None]
        if b: print(f"  {n}: {b['word']}", "FRAGILE by" if any(R[p][r] and R[p][r]["word"] != b["word"] for r in ROWS) else "no row changes it", [r for r in ROWS if R[p][r] and R[p][r]["word"] != b["word"]], f"missing {miss}" if miss else "", "| without the bright %+.3f" % q["q"][2] if q else "")
    u, v = R["re"]["base"], R["re2"]["base"]
    if u and v: d = v["AC"] - u["AC"]; w = "NOT CONFIRMED" if u["word"] != v["word"] else "CONFIRMED" if abs(d) <= .06 else "WORD HOLDS, SIZE DOES NOT"; print(f"  COMPARISON of the repaired programs, {ft}: {d:+.3f} apart (0.06) -> {w}"); out[ft] = dict(rows=R, apart=d, comparison=w)
json.dump(dict(out=out, sky=bool(sky), cal=CAL1), open(H + "/out_score.json", "w"), indent=1)
