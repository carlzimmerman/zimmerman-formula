"""LTS2, second reading of addendum A1, stricter than the page; given only if S1 allows it.   python3 -W ignore -B lts2_second.py test | grade"""
import sys, json; sys.dont_write_bytecode = True; import lts2_grade as G
REP = {"in": .005, "out": 1., "?": .09}; assert all(G.side(v) == k for k, v in REP.items())
def both(a, b): return a if a == b else "?"
def word(V, rows, hard):
    """V: side of each orbit, both draws; rows: side of each of the six rows; hard: {name: {orbit: side}}"""
    n = lambda S: {k: REP[v] for k, v in S.items()}; w = G.word(n(V), [], n(rows), {k: n(S) for k, S in hard.items()}); return "HANGS (a row on the program is not inside)" if w.startswith("PASSES") and set(rows.values()) != {"in"} else w
def one(s, k, t, a="", N=G.N0): z = G.get(s, *k, t, N); return "?" if s == "J" and z["out"][-1]["guard"] >= 5 * N * 1e-3 else G.side(G.d(s, *k, t, a, N))
def grade():
    T = {}
    for s in "PJ":
        V = {k: both(one(s, k, "_c1"), one(s, k, "_c1d3", "_d3")) for k in G.KEYS}; rows = {(t, k): one(s, k, t, t, n) for t, n in (("_r1", 240000), ("_r2", G.N0), ("_r3", G.N0)) for k in G.TROUBLE}
        hard = {t: {("1e11", o): one(s, ("1e11", o), t, t if t in ("_h1", "_h2") else "") for o in ("round500", "o1000_150")} for t in ("_h1", "_h2", "_h5", "_h6", "_h7")}; T[s] = word(V, rows, hard)
        G.P("set %s, change 1, second reading: %s | orbits %s | rows %s | fresh shapes at most %s" % (s, T[s], " ".join(V.values()), " ".join(rows.values()), "-" if s == "P" else max(G.get(s, *k, t)["out"][-1]["guard"] for k in G.KEYS for t in ("_c1", "_c1d3"))))
    return T
def test():
    V = dict.fromkeys(G.KEYS, "in"); R = {(t, k): "in" for t in "abc" for k in G.TROUBLE}; a, b, d = ("1e11", "round500"), ("3e10", "round500"), ("1e11", "o1000_150"); T = [(word(V, R, {}), "PASSES"), (word(V, {**R, ("a", b): "?"}, {})[:5], "HANGS"), (word({**V, a: "?"}, R, {})[:5], "HANGS"), (word({**V, a: "out"}, R, {}), "FAILS"), (word({**V, b: "out"}, R, {})[:5], "HANGS"), (word({**V, b: "out"}, {**R, ("a", b): "out"}, {}), "FAILS"), (word({**V, d: "out"}, R, {})[:5], "HANGS"), (word(V, R, {"h": {a: "out"}})[:15], "PASSES, FRAGILE"), (both("in", "out"), "?"), (both("out", "out"), "out")]
    print("made-up numbers: %d of %d as meant" % (sum(x == y for x, y in T), len(T)), [t for t in T if t[0] != t[1]])
if __name__ == "__main__":
    if sys.argv[1] == "test": test(); sys.exit()
    import lts2_s1
    if not lts2_s1.read(): print("S1 does not allow a second reading"); sys.exit()
    json.dump(grade(), open(G.ME + "/lts2_second.json", "w"), indent=1); G.P(G.END); open(G.ME + "/lts2_second.out", "w").write("\n".join(G.LOG) + "\n")
