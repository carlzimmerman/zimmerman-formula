#!/usr/bin/env python3
"""H2N3 reported spot check (DEPARTURES D2): the true-H weighted and plain eigenvalues at nd 16, l = 1, in mpmath at
40 digits, so that lambda_w is resolved far below the float64 rounding scale of h2n3_check.py. Same profiles and
stiffness as h2n3_check.py (this lane's own module). Not graded.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import mpmath as mp
import h2n3_check as C

mp.mp.dps = 40


def mpstiff(rf, rc, af, ac, l):
    n = len(rc)
    S = mp.zeros(n, n)
    for k in range(1, n):
        c = af[k] * rf[k] ** 2 / (rc[k] - rc[k - 1])
        S[k - 1, k - 1] += c; S[k, k] += c; S[k - 1, k] -= c; S[k, k - 1] -= c
    S[n - 1, n - 1] += af[n] * rf[n] ** 2 / (rf[n] - rc[n - 1])
    for i in range(n):
        S[i, i] += ac[i] * l * (l + 1) * (rf[i + 1] - rf[i])
    return S


def run(outp):
    res = []
    for foot in ("canonical", "alt"):
        for bg in ("B4", "B5"):
            t0 = time.time()
            B, _ = C.load_bg(bg, foot)
            P = C.profiles(B, bg, 16)
            G = C.GAM * C.fpp(P["q_c"])
            rf = [mp.mpf(float(x)) for x in P["rf"]]; rc = [mp.mpf(float(x)) for x in P["rc"]]
            Yf = [mp.mpf(float(x)) for x in P["Yf"]]; Yc = [mp.mpf(float(x)) for x in P["Yc"]]
            n = len(rc); l = 1
            W = [(rf[i + 1] ** 3 - rf[i] ** 3) / 3 for i in range(n)]
            Wh = [mp.sqrt(w) for w in W]
            Lm = mpstiff(rf, rc, [mp.mpf(1)] * (n + 1), [mp.mpf(1)] * n, l)
            Am = mpstiff(rf, rc, [(1 - y) ** 2 for y in Yf], [1 - y for y in Yc], l)
            Kd = mp.inverse(Am) - mp.inverse(Lm)          # at 40 digits the direct difference is resolved
            Csc = mp.zeros(n, n)
            for i in range(n):
                for j in range(n):
                    Csc[i, j] = Wh[i] * Kd[i, j] * Wh[j]
            Csc = (Csc + Csc.T) / 2
            Gm = [mp.mpf(float(g)) for g in G]
            Sg = [1 / mp.sqrt(g) for g in Gm]
            Cw = mp.zeros(n, n); V2 = Csc.copy()
            for i in range(n):
                V2[i, i] += Gm[i]
                for j in range(n):
                    Cw[i, j] = Sg[i] * Csc[i, j] * Sg[j]
            ew = sorted(mp.eigsy(Cw, eigvals_only=True)); e2 = sorted(mp.eigsy(V2, eigvals_only=True))
            rec = dict(foot=foot, bg=bg, nd=16, l=l, n=n, lamw_minus_1=mp.nstr(ew[0], 15), lam2=mp.nstr(e2[0], 15),
                       c_grid=float(G.min()), seconds=round(time.time() - t0, 1))
            res.append(rec); print(rec, flush=True)
    json.dump(res, open(outp, "w"), indent=1)


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "h2n3_mp_spot.json")
