#!/usr/bin/env python3
"""OPR5: join the mu_K limits of opr5_limits.json by the rules of FROZEN_CRITERIA.md.
No fit, no simulation. usage: opr5_join.py [--mutate]"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
INF = math.inf
TIE = 0.05            # a count within 0.05 of a line takes the milder side
MINDEX = 0.05         # smallest width of a window that counts as LEFT

def banned_counts(c, line, carry_above=True):
    """Intervals where the straight-line interpolated count is >= line + TIE."""
    L, out = line + TIE, []
    for (a, ya), (b, yb) in zip(c, c[1:]):
        fa, fb = ya >= L, yb >= L
        if not fa and not fb: continue
        x = b if ya == yb else a + (L - ya) * (b - a) / (yb - ya)
        out.append((a, b) if fa and fb else ((a, x) if fa else (x, b)))
    if carry_above and c[-1][1] >= L: out.append((c[-1][0], INF))
    return out

def banned_range(r):
    lo, hi = r[0] or 0.0, INF if r[1] is None else r[1]
    return ([(0.0, lo)] if lo > 0 else []) + ([(hi, INF)] if hi < INF else [])

def allowed(bans):
    """Complement of the banned intervals in [0, inf); single points dropped."""
    out, x, start_open = [], 0.0, True
    for a, b in sorted(bans):
        if a > x: out.append((x, a))
        x = max(x, b)
    if x < INF: out.append((x, INF))
    return out

def status(wins, grids=()):
    """LEFT, EDGE or EMPTY, with the windows."""
    if not wins: return "EMPTY"
    common = set.intersection(*map(set, grids)) if grids else set()
    for a, b in wins:
        if a == 0 or b == INF or math.log10(b / a) >= MINDEX: return "LEFT"
        if any(a <= g <= b for g in common): return "LEFT"
    return "EDGE"

def rows_for(D, foot, run, drop=(), gset=None, fragile="vote", ceil=None):
    """bans per row for this run. run 1 = R,T; run 2 = R,T,S."""
    line, out = (5 if run == 1 else 3), []
    for r in D["rows"]:
        if r["id"] in drop: continue
        if r["class"] == "G":
            if gset is None or gset not in r["set"]: continue
        if "allowed" in r:
            rng = r["allowed"][foot]
            if ceil and "tolerance" in r: rng = r["tolerance"][ceil][foot]
            bans, grid = banned_range(rng), None
        else:
            c = r["counts"][foot]; grid = [m for m, _ in c]
            if "three_rings" in r and fragile == "three_rings": c = r["three_rings"][foot]
            bans = banned_counts(c, line)
            if "fragile" in r and fragile == "drop":
                keep = [m for m, y in c if m not in r["fragile"] and y >= line + TIE]
                bans = [(0.0, max(keep))] if keep and max(keep) > 0 else []
        out.append((r, bans, grid))
    return out

def join(D, foot, run, **k):
    R = rows_for(D, foot, run, **k)
    def w(sel):
        s = [x for x in R if sel(x[0])]
        wins = allowed([b for _, bs, _ in s for b in bs])
        return wins, status(wins, [g for _, _, g in s if g])
    main = lambda r: r.get("only_join") is None
    return {
     "a":      w(main),
     "b_early":w(lambda r: main(r) and r["epoch"] == "EARLY"),
     "b_late": w(lambda r: main(r) and r["epoch"] == "LATE"),
     "c_fall": w(lambda r: r["place"] == "FALLING"),
     "c_held": w(lambda r: r["place"] == "HELD")}

RANK = {"EMPTY": 0, "EDGE": 1, "LEFT": 2}
def two(j, p, q): return min(j[p][1], j[q][1], key=RANK.get)
def word(j1, j2, p, q):
    if j1["a"][1] == "LEFT" and j2["a"][1] == "LEFT": return "WINDOW LEFT"
    if j1["a"][1] == "EMPTY":
        s1, s2 = two(j1, p, q), two(j2, p, q)
        if s1 == "LEFT" and s2 == "LEFT": return "NO CONSTANT, ONE SWITCH LEFT"
        if s1 == "EMPTY": return "NOTHING LEFT"
    return "CANNOT TELL"
def words(D, foot, **k):
    j1, j2 = join(D, foot, 1, **k), join(D, foot, 2, **k)
    return word(j1, j2, "b_early", "b_late"), word(j1, j2, "c_fall", "c_held"), j1, j2
def fmt(t):
    wins, s = t
    f = lambda x: "inf" if x == INF else f"{x:.4g}"
    return s + (" " + " u ".join(f"[{f(a)}, {f(b)}]" for a, b in wins) if wins else "")

def controls():
    mk = lambda lo, hi: {"id": "x", "epoch": "LATE", "place": "HELD", "class": "R", "allowed": {"canonical": [lo, hi]}}
    J = lambda *r: join({"rows": list(r)}, "canonical", 1)["a"]
    A = J(mk(10, None), mk(0, 1)); B = J(mk(1, None), mk(0, 10)); C = J(mk(1, None), mk(0, 1.01))
    x = banned_counts([[0, 6], [2, 4]], 4.95)            # crossing of 5.00 at mu_K 1
    ok = [("contradictory pair gives an empty window", A == ([], "EMPTY")),
          ("agreeing pair gives [1, 10]", B == ([(1, 10)], "LEFT")),
          ("sliver gives EDGE", C[1] == "EDGE"),
          ("interpolated crossing at 1", abs(x[0][1] - 1) < 1e-12),
          ("a count of 5.04 is on the line, not over it", banned_counts([[0, 5.04], [1, 5.04]], 5) == [])]
    for n, p in ok: print(("PASS " if p else "FAIL ") + n)
    return all(p for _, p in ok)

def main():
    D = json.load(open(os.path.join(HERE, "opr5_limits.json")))
    mut = "--mutate" in sys.argv
    print("OPR5 join" + (" MUTATE: early rows removed" if mut else "")); good = controls()
    base = tuple(r["id"] for r in D["rows"] if r["epoch"] == "EARLY") if mut else ()
    changed = False
    for foot in ("canonical", "alt"):
        wt, wp, j1, j2 = words(D, foot, drop=base)
        print(f"\n===== {foot} =====\nWORD time: {wt}\nWORD place: {wp}")
        for n, j in (("run 1 (R, T)", j1), ("run 2 (R, T, S)", j2)):
            print(n); [print(f"   {k:8s} {fmt(v)}") for k, v in j.items()]
        if mut:
            changed |= j1["a"] != join(D, foot, 1)["a"]; continue
        print("-- what each row alone bans")
        for run in (1, 2):
            for r, bans, _ in rows_for(D, foot, run):
                print(f"   run {run} {r['id']:14s} allows {fmt((allowed(bans), ''))}")
        print("-- variants: word time | word place | late value run 1 | late value run 2 | constant run 1")
        V = [("fragile cells dropped", dict(fragile="drop")), ("MGP1 without its widest ring", dict(fragile="three_rings")),
             ("ceiling at 5 per cent", dict(ceil="5")), ("ceiling at 20 per cent", dict(ceil="20"))]
        V += [("without " + r["id"], dict(drop=(r["id"],))) for r in D["rows"] if r["class"] != "G"]
        early = tuple(r["id"] for r in D["rows"] if r["epoch"] == "EARLY")
        V += [("without all EARLY rows", dict(drop=early)), ("without MGP1 and CLF4", dict(drop=("MGP1", "CLF4_WHOLE", "CLF4_OUTSIDE"))),
              ("without CEILING and KIDS", dict(drop=("CEILING", "KIDS_CAPPED")))]
        V += [("with gates " + g, dict(gset=g)) for g in ("MK1", "KR2", "UNCAPPED", "CLF3")]
        for n, k in V:
            a, b, x, y = words(D, foot, **k)
            print(f"   {n:30s} {a} | {b} | {fmt(x['b_late'])} | {fmt(y['b_late'])} | {fmt(x['a'])}")
            if n == "with gates CLF3": print("      falling value with CLF3's term:", fmt(x["c_fall"]))
    if mut: print("\nMUTATE", "bites: the constant changes" if changed else "DOES NOT BITE"); return 1 if changed else 0
    return 0 if good else 1
if __name__ == "__main__": sys.exit(main())
