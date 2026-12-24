#!/usr/bin/env python3
"""WBM13 parts B to D: the weak pairs.
python3 -B wbm13_weak.py fake FOOT CASE CUT I     made-up sky I of the law and of Newton read as if real (test of the program)
python3 -B wbm13_weak.py read FOOT CASE CUT       the real pairs, skies CASE, pairs left out by CUT -> wbm13_weak_FOOT_CASE_CUT.json
python3 -B wbm13_weak.py words                    -> words by the rules"""
import sys, json
from wbm13_known import *
GP = (("old", ZO), ("new", ZN), ("all", ZA), ("near", ("U",)), ("far", ("R",))); ROWS = (("main", "p50"), ("main", "red05"), ("main", "p20ruwe"), ("main", "p20faint"), ("more", "p20"), ("fewer", "p20"), ("blind", "p20"), ("seed2", "p20"))


def read(f, case, cu, R, v):
    o = {}
    for nm, zs in GP:
        S = {k: share(f, {z: R[z][k] for z in zs}, {z: v["%s|N|%s" % (z, k)] for z in zs}, {z: v["%s|B|%s" % (z, k)] for z in zs}, k, zs) for k in STEPS}; g = gap(S); o[nm] = {k: {a: round(S[k][a], 3) for a in ("A", "stat", "err", "zN", "zB")} for k in STEPS}; o[nm]["gap"] = [round(x, 3) for x in g]
        print("%-9s %-6s %-8s %-4s fit %+.2f +- %.2f (from Newton %+.1f, from the law %+.1f) | all strong %+.2f | ten %+.2f | matched %+.2f +- %.2f (%+.1f, %+.1f) | gap %+.2f +- %.2f" % (f, case, cu, nm, *[S["fit"][a] for a in ("A", "err", "zN", "zB")], S["all strong"]["A"], S["ten nearest"]["A"], *[S["matched"][a] for a in ("A", "err", "zN", "zB")], *g))
    return o


def gapword(g):
    """g: gap and error for each footing"""
    q = [x / e for x, e in g]; return "IT IS THERE" if min(q) >= 2.5 else "IT IS NOT THERE" if max(abs(x) for x in q) < 1 else "CANNOT TELL"


def shareword(J, step, extra):
    N, B = [], []
    for f in FOOTS:
        q = J[f][step]; h = extra[f]; N.append(abs(q["A"]) / np.hypot(q["A"] / q["zN"] if q["zN"] else q["err"], h)); B.append(abs(q["A"] - 1) / np.hypot((q["A"] - 1) / q["zB"] if q["zB"] else q["err"], h))
    for near, far, nm in ((N, B, "NEWTON"), (B, N, "THE BOOST")):
        if max(near) < 2 and min(far) >= 2: return ("FAVOURS " if min(far) >= 3 else "LEANS ") + nm, N, B
    return "CANNOT TELL", N, B


if __name__ == "__main__":
    if sys.argv[1] in ("read", "fake"):
        f, case, cu = sys.argv[2:5]; P = props(); K = keep(cu); v = dict(np.load(os.path.join(O13, "val_%s_%s_%s.npz" % (f, case, cu)))); T = [("real", None)] if sys.argv[1] == "read" else [("Newton", "N"), ("law", "B_" + f)]
        for nm, h in T:
            R = {}
            for z in ZA: p = cut(P[z], K[z]); s = sets(p, z, f); x = real(z) if h is None else sky(case, z, h)[int(sys.argv[5])]; R[z] = {k: q[0] for k, q in values(p, s, x[K[z]][None], f).items()}
            print(nm); o = read(f, case, cu, R, v)
            if h is None: json.dump(o, open(os.path.join(H13, "wbm13_weak_%s_%s_%s.json" % (f, case, cu)), "w"), indent=1)
    else:
        J = lambda case, cu, nm: {f: json.load(open(os.path.join(H13, "wbm13_weak_%s_%s_%s.json" % (f, case, cu))))[nm] for f in FOOTS}; no = {f: 0. for f in FOOTS}; show = lambda g: " / ".join("%.2f +- %.2f" % tuple(x) for x in g); G = lambda *a: [J(*a)[f]["gap"] for f in FOOTS]
        print("PART B, the never-used pairs, all of them, skies with hidden stars by colour: gap", show(G("main", "all", "new")), "->", gapword(G("main", "all", "new")), "| beside it: old pairs", show(G("main", "all", "old")), "| new pairs with blind skies", show(G("blind", "all", "new")))
        w = gapword(G("main", "p20", "all")); rows = {"%s %s" % r: gapword(G(*r, "all")) for r in ROWS}; rows["old pairs alone"] = gapword(G("main", "p20", "old")); rows["new pairs alone"] = gapword(G("main", "p20", "new")); print("PART C, no double-looking star, all lists: gap", show(G("main", "p20", "all")), "->", w, "| before leaving any out:", show(G("main", "all", "all"))); [print("     row %-18s %-16s %s" % (k, x, show(G(*k.split(), "all")) if " pairs " not in k else show(G("main", "p20", k[:3])))) for k, x in rows.items()]; print("     FRAGILE" if any(x != w for x in rows.values()) else "     no row changes it")
        q = J("main", "p20", "all"); W = {}
        for st in ("fit", "matched"):
            h = {f: (lambda a: (max(a) - min(a)) / 2)([J(*r, "all")[f][st]["A"] for r in (("main", "p20"),) + ROWS]) for f in FOOTS}; W[st], N, B = shareword(q, st, h); print("PART D, %s: %s -> %s; errors from Newton %s, from the law %s (half the spread of the rows added: %s)" % (st, " / ".join("%.2f +- %.2f" % (q[f][st]["A"], q[f][st]["err"]) for f in FOOTS), W[st], np.round(N, 1), np.round(B, 1), {f: round(x, 2) for f, x in h.items()})); [print("     row %-14s %s  %s" % (" ".join(r), " / ".join("%.2f" % J(*r, "all")[f][st]["A"] for f in FOOTS), shareword(J(*r, "all"), st, no)[0])) for r in ROWS]
        print("PART D, word of the lane:", W["fit"] if W["fit"].split()[-1] == W["matched"].split()[-1] and w != "IT IS THERE" and W["fit"] != "CANNOT TELL" else "CANNOT TELL")
