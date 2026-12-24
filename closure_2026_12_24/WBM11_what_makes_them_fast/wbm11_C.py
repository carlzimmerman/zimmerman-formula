#!/usr/bin/env python3
"""WBM11 part C, the words by the frozen rules from the rows of wbm11_weak.py.   python3 -B wbm11_C.py"""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); FO = ("canonical", "alt"); R = ("main", "directions", "speeds", "more", "fewer", "nohidden"); F1, M7 = "1 frozen fit", "7 three nearest, WBM5"
J = {(r, f): json.load(open(os.path.join(H, "wbm11_weak_%s_%s.json" % (r, f)))) for r in R for f in FO}


def clash(r):
    z = [J[r, f][M7]["from_fit"] / J[r, f][M7]["its_error"] for f in FO]; return ("THE CLASH IS GONE" if max(map(abs, z)) < 2 else "IT STAYS" if min(map(abs, z)) >= 2.5 else "CANNOT TELL"), z


def share(r, step=F1, extra=True):
    N, B = [], []
    for f in FO:
        q = J[r, f][step]; A = [J[k, f][step]["share"] for k in R]; h = (max(A) - min(A)) / 2 if extra else 0.
        for z, x, o in ((q["zN"], q["share"], N), (q["zB"], q["share"] - 1, B)): e = abs(x / z); o.append(abs(x) / (e * e + h * h) ** .5)
    for near, far, nm in ((N, B, "NEWTON"), (B, N, "THE BOOST")):
        if max(near) < 2 and min(far) >= 2: return ("FAVOURS " if min(far) >= 3 else "LEANS ") + nm, N, B
    return "CANNOT TELL", N, B


for r in R:
    c, z = clash(r); s, N, B = share(r, extra=r == "main"); t, n, b = share(r, M7, extra=r == "main")
    print("%-10s matched minus fit %s: %s | fit %s: %s (from Newton %s, from the law %s) | matched %s: %s" % (r, ["%.2f +- %.2f" % (J[r, f][M7]["from_fit"], J[r, f][M7]["its_error"]) for f in FO], c, ["%.2f +- %.2f" % (J[r, f][F1]["share"], J[r, f][F1]["err"]) for f in FO], s, ["%.2f" % x for x in N], ["%.2f" % x for x in B], ["%.2f +- %.2f" % (J[r, f][M7]["share"], J[r, f][M7]["err"]) for f in FO], t))
c, s = clash("main")[0], share("main")[0]
print("PART C: clash:", c, "(FRAGILE)" if any(clash(r)[0] != c for r in R) else "(no row changes it)", "| fit:", s, "(FRAGILE)" if any(share(r, extra=False)[0] != s for r in R) else "(no row changes it)", "| spread of the rows, half:", {f: round((max(J[k, f][F1]["share"] for k in R) - min(J[k, f][F1]["share"] for k in R)) / 2, 3) for f in FO})
