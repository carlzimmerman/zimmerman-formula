"""KWH3, after the fact, no vote, on an independent reader's request: what is left of the sum with both kinds of clusters if they share the assumed common error?
  python3 -W ignore -B kwh3_shared.py      -> kwh3_shared.out, kwh3_shared.json      (needs kwh3_outer.json)
The two scores of the clusters (mean A less offset, gas and light, both to R500) enter with one covariance: each its own scatter, the common error of 0.2 (or 0.3) with correlation 0, 0.5 or 1. With correlation 0 the sum of kwh3_outer.py must come back.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, math
import numpy as np
import kwh3_sum as SM
O = SM.J(SM.H + "/kwh3_outer.json"); L = []; OUT = {}
def P(s=""): print(s); L.append(s)
P("both kinds of clusters, both skies' light: plain errors of the six tests, kindest setting, when the two kinds share their common error by a part rho")
for f in ("canonical", "alt"):
    for c0 in (.2, .3):
        for rho in (0., .5, 1.):
            best = None
            for z in SM.K2[f]["table"]:
                th, mu = z["th"], z["mu"]
                if th not in (.5, .8) or "light|1|%s|%g|%g" % (f, th, mu) not in O: continue
                g = SM.gas(f, th, mu); q = O["light|1|%s|%g|%g" % (f, th, mu)]; n = g[2] if g[2] is not None else g[0] * SM.E7[f]; sg2, sl2 = (n / g[0]) ** 2 - .04, q["err"] ** 2 - .04; v = np.array([max(n, 0.), max(q["net"], 0.)])
                C = np.array([[sg2 + c0 ** 2, rho * c0 ** 2], [rho * c0 ** 2, sl2 + c0 ** 2]]); cl = float(v @ np.linalg.solve(C, v)); rest = z["light"] ** 2 + max(z["other"] ** 2 - g[0] ** 2, 0.) + z["bullet"] ** 2 + z["mw"] ** 2; x2 = rest + cl
                if best is None or x2 < best["x"] ** 2: best = dict(x=math.sqrt(x2), th=th, mu=mu, clusters=math.sqrt(cl), rest=math.sqrt(rest), plain=SM.nsig(x2, 6), three=SM.nsig(x2, 3))
            OUT["%s|%g|%g" % (f, c0, rho)] = best; P("  %s, common error %.1f, shared by %.1f: %.2f plain errors (%.2f in squares) at theta %g, %g per Mpc; clusters together %.2f" % (f, c0, rho, best["plain"], best["x"], best["th"], best["mu"], best["clusters"]))
    a, b = OUT["%s|0.2|0" % f]["plain"], O["sum|%s|light to R500|iii" % f]["plain"]; P("  %s with nothing shared the sum of kwh3_outer.py comes back: %.3f against %.3f" % ("PASS" if abs(a - b) < .01 else "FAIL", a, b))
json.dump(OUT, open(SM.H + "/kwh3_shared.json", "w"), indent=0); P("KWH3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(SM.H + "/kwh3_shared.out", "w").write("\n".join(L) + "\n")
