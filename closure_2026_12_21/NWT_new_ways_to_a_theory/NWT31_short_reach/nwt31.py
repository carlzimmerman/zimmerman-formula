#!/usr/bin/env python3
"""NWT31: words and tables from the scan, its refinement, the Milky Way and G13a (CANDIDATES.md sections 4). Missing G13a runs are listed in cache/need.txt and the script exits 3; run them with nwt31_g13a.py and repeat.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -> nwt31.out / nwt31.json"""
from nwt31_rank import *
NEED = set(); OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def num(x): return f"{float(x):g}"
def gkey(c, v, hot): return ":".join([c[0], c[1], num(c[2]), num(c[3]), num(c[4]), "1" if VAR[v]["con"] else "0", hot])
def small(c): return {'none': True, 'kpc': c[2] <= 3, 'rs': c[2] <= .1, 'rM': c[2] <= .4, 'w': c[2] >= 1e5}[c[1]]
def g13(c, v, hot, f):
    fn = os.path.join(CACHE, "g13a_" + gkey(c, v, hot).replace(":", "_") + ".json")
    if os.environ.get("NWT31_MUTATE"): return None                             # MUTATE: six rows are enough to change the word
    if not os.path.exists(fn) and c[0] == "N" and small(c):                      # cores far smaller than a cluster's R500 leave G13a alone: reuse when two or more of them agree to 0.01
        q = [json.load(open(os.path.join(CACHE, x)))["Z"][f] for x in os.listdir(CACHE) if x.startswith("g13a_N_") and x.endswith("_".join(gkey(c, v, hot).split(":")[3:]) + ".json")]
        if len(q) >= 2 and np.ptp([z[0] for z in q]) < .01: return q[0]
    if not os.path.exists(fn): NEED.add(gkey(c, v, hot)); return None
    return json.load(open(fn))["Z"][f]
def first(G, v, hot, f):
    """G = cells in order on six rows; adds G13a in the frozen way; returns (n, excess, cell, mw, F, Z)"""
    n0 = lost = None
    for i, (c, m, F) in enumerate(G):
        n, x = len(F), sum(F.values()); n0 = n if n0 is None else n0
        if n > n0 or i > 11: break
        z = g13(c, v, hot, f)
        if z is None or max(map(abs, z)) <= 2: return (n, x, c, m, F, z)
        e = max(map(abs, z)) / 2 - 1
        if lost is None or x + e < lost[1]: lost = (n + 1, x + e, c, m, dict(F, G13a=e), z)
    return lost
def order(A, arms, v, f, hot, st, ruler=None, key=None): return ranked([c for c in A if c[0] in arms and (ruler is None or c[1] == ruler)], v, f, hot, st, *([key] if key else []))
def show(t, hot="H"):
    n, x, c, m, F, z = t; h = (c[9], c[10], c[11]) if hot == "H" else (c[13], c[14], c[15]); return f"{c[0]} {c[1]:4s} {num(c[2]):>8s} s {num(c[3])} cf {num(c[4])} | G10a {c[5]:.4f} | KRR {c[6]:.1f} raw {c[7]:.1f} | Li {c[8]:.1f} | X-COP {h[0]:+.3f} | groups {h[1]:+.3f}, {h[2]:+.3f} | MW {m['word']}, V20 {m['V20'][0]:.0f}-{m['V20'][1]:.0f}, V8 {m['V8'][0]:.0f}-{m['V8'][1]:.0f} | G13a " + ("?" if z is None else "/".join(f"{q:+.2f}" for q in z)) + f" | fails: {', '.join(F) or 'none'}"
ROWS7 = ("G10a", "G11a", "Li", "X-COP", "groups", "MW", "G13a")
def words(f, v, hot, st, law="FDM", cf1=False):
    A = load(f, v); L = first(order([c for c in A if c[0] == "N" or not cf1 or c[4] == 1], law, v, f, hot, st), v, hot, f); passed = [r for r in ROWS7 if r not in L[4]]; w1 = "DESCRIBES THE DATA" if not L[4] else "NO SETTING" if len(L[4]) >= 4 else "PARTLY (" + ", ".join(L[4]) + " fail" + ("s" if len(L[4]) == 1 else "") + ")"
    q0 = N = None                                                             # arm N: fewest failed rows among those the law passes, then the frozen order
    for i, (c, m, F) in enumerate(order(A, "N", v, f, hot, st, key=lambda F: (sum(r in F for r in passed), len(F), sum(F.values())))):
        q = sum(r in F for r in passed); q0 = q if q0 is None else q0
        if q > q0 or i > 60: break
        z = g13(c, v, hot, f); N = N or (len(F), sum(F.values()), c, m, F, z)
        if z is None or max(map(abs, z)) <= 2: N = (len(F), sum(F.values()), c, m, F, z); break
    F = dict(N[4]) | ({"G13a": 1} if N[5] is not None and max(map(abs, N[5])) > 2 else {}); all_ = not any(r in F for r in passed); k = 6 if st == "krr" else 7; dk, dr = N[2][k] - L[2][k], N[2][5] / L[2][5] - 1; worse = dk >= 9 or dr >= .10
    w2 = "LAW NEEDED" if not all_ and worse else "LAW NOT NEEDED" if all_ and not worse else "UNDECIDED"
    return dict(w1=w1, w2=w2, law=L, no=N, dk=dk, dr=dr, all_=all_)
def mutate():
    J = json.load(open(os.path.join(HERE, "nwt31.json"))); bad = 0; o = ["NWT31 MUTATE: a0 x 4, frozen grid, main variant, six rows (no G13a, no refinement)"]
    for f in FEET: w = words(f, "main", "H", "krr"); w0 = J[f"{f}|main|H|krr"]; ch = w["w1"] != w0["w1"]; bad += ch; o.append(f"[{f}] word one {w0['w1']} -> {w['w1']}: {'CHANGED' if ch else 'the same'}\n   {show(w['law'])}")
    o.append(f"exit {1 if bad == 2 else 0}"); print("\n".join(o)); open(os.path.join(HERE, "nwt31_MUTATE.out"), "w").write("\n".join(o) + "\n"); sys.exit(1 if bad == 2 else 0)
if __name__ == "__main__":
    if os.environ.get("NWT31_MUTATE"): mutate()
    P("NWT31. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Lines: G10a 0.0660; KRR 73.68; raw 68.71; Li 30.58; X-COP 0.05; groups FOLLOW; MW not FAILS; G13a 2")
    for f in FEET:
        P(f"\n===== {f}")
        for v, hot, st, nm in (("main", "H", "krr", "THE WORD: lump cut at R200, contracted, NWT28's count, hot reading H, KRR"), ("main", "H", "raw", "raw D7 in KRR's place"), ("ext", "H", "krr", "lump carried on to 4 R200"), ("ext", "H", "raw", "carried on to 4 R200, raw D7"), ("nocon", "H", "krr", "no contraction"), ("own", "H", "krr", "NWT28R's count"), ("main", "L", "krr", "hot reading L (5.41 M_b)")):
            w = words(f, v, hot, st); RES[f"{f}|{v}|{hot}|{st}"] = w; P(f"\n[{f}] {nm}\n   word one {w['w1']}; word two {w['w2']} (no-law passes all rows the law passes: {'yes' if w['all_'] else 'no'}; stack chi2 {w['dk']:+.1f}, G10a {100 * w['dr']:+.0f} per cent)\n   law    {show(w['law'], hot)}\n   no law {show(w['no'], hot)}")
            if v in ("main", "ext") and st == "krr" and hot == "H":
                s = words(f, v, hot, st, cf1=True); RES[f"{f}|{v}|{hot}|{st}|cf 1"] = s; P(f"   law's concentration held at the relation (one number fewer): {s['w1']}; {s['w2']} (stack chi2 {s['dk']:+.1f}, G10a {100 * s['dr']:+.0f} per cent)\n   law    {show(s['law'], hot)}")
                s = words(f, v, hot, st, "FD"); RES[f"{f}|{v}|{hot}|{st}|reach only"] = s; P(f"   with a reach only (arms F, D): {s['w1']}; {s['w2']}\n   law    {show(s['law'], hot)}")
        P(f"\n[{f}] best cell of every arm and ruler, main")
        A = load(f, "main")
        for a, rs in (("F", ("kpc", "rM", "w", "g")), ("D", ("kpc", "rM", "w", "g")), ("M", ("none",)), ("N", ("none", "kpc", "rs", "rM", "w"))):
            for ru in rs: t = first(order(A, a, "main", f, "H", "krr", ru), "main", "H", f); RES[f"{f}|table|{a}|{ru}"] = t; P("   " + show(t))
        n = {v: len(json.load(open(os.path.join(CACHE, f"scan_{f}_{v}.json")))) for v in VAR}; r = sum(len(json.load(open(os.path.join(CACHE, x)))) for x in os.listdir(CACHE) if x.startswith(f"ref_{f}")); P(f"[{f}] settings tried: {sum(n.values())} on the grid in four variants, {r} refined")
    save()
    if NEED: open(os.path.join(CACHE, "need.txt"), "w").write("\n".join(sorted(NEED)) + "\n"); print(len(NEED), "G13a runs needed"); sys.exit(3)
    json.dump(RES, open(os.path.join(HERE, "nwt31.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt31.out"), "w").write("\n".join(OUT) + "\n")
