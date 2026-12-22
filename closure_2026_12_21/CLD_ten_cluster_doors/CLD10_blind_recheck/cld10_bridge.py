#!/usr/bin/env python3
"""CLD10 after the first number: JCF1's chi-square turned into this lane's, one choice at a time, in JCF1's own statistic.   python3 -I cld10_bridge.py -> bridge.out, bridge.json"""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]; import numpy as np, warnings; warnings.filterwarnings("ignore")
import cld_joint as CJ, cld10_joint as Q; from scipy.stats import chi2; LN = math.log(10)
ORD = ["KiDS IN-Mall", "KiDS MID-T1", "KiDS MID-T2", "KiDS MID-T3", "KiDS OUT-M1", "KiDS OUT-M2", "KiDS OUT-M3", "HSC outer", "HSC inner", "eFEDS 2e14", "eFEDS 5e13", "XXL", "LoCuSS", "CCCP", "CLASH", "SPT", "X-COP"]; pm = np.array([Q.ROWS.index(n) for n in ORD]); ix = {n: i for i, n in enumerate(ORD)}; k7 = np.arange(17) < 7
STEP = ["KiDS values", "KiDS errors", "HSC values", "X-COP own error", "gas response per row", "star response per row", "eRASS1 / eFEDS gas offsets", "XXL counted as a mass", "CCCP 0.030", "HSC scatter and structure", "shared clusters", "X-COP hydrostatic centre", "shear size 0.055", "eFEDS correlation, CLASH 0.034"]
def build(h, on, model="formb"):
    r, S, q, st = CJ.rows("canonical", h); r, S, q, st = r.copy(), S.copy(), q.copy(), st.copy(); v, C = Q.rows(h); v, C = v[pm], C[np.ix_(pm, pm)]; gr = -1.15 * np.ones(17); a = lambda s: s in on
    if a("KiDS errors"): f = (1 + LN * r[:7]) / v[:7] if not a("KiDS values") else np.ones(7); S[:7, :7] = C[:7, :7] / LN ** 2 * np.outer(f, f)
    elif a("KiDS values"): f = v[:7] / (1 + LN * r[:7]); S[:7, :7] *= np.outer(f, f)
    if a("KiDS values"): r[:7] = (v[:7] - 1) / LN
    if a("HSC values"): r[7:9] = v[7:9]
    if a("X-COP own error"): S[16, 16] = C[16, 16]
    if a("gas response per row"): gr = Q.RG[pm].copy()
    if a("star response per row"): st = Q.RS[pm].copy(); q = Q.RC[pm].copy()
    D = Q.DEF; o = {}
    if not a("eRASS1 / eFEDS gas offsets"): o.update(lowfix=((.017, .017 - .048), (0, 0)))
    if a("HSC scatter and structure"): e0, e1, rh = D["extra"]; S[7, 7] += e0 ** 2; S[8, 8] += e1 ** 2; S[7, 8] = S[8, 7] = rh * e0 * e1
    if a("eFEDS correlation, CLASH 0.034"): S[9, 10] = S[10, 9] = .77 * math.sqrt(S[9, 9] * S[10, 10])
    if a("shared clusters"):
        for x, y, m in (("LoCuSS", "CCCP", 18), ("LoCuSS", "CLASH", 3), ("CCCP", "CLASH", 4)): i, j = ix[x], ix[y]; S[i, j] = S[j, i] = D["shared"] * m / math.sqrt(Q.T[x]["n"] * Q.T[y]["n"]) * math.sqrt(S[i, i] * S[j, j])
    sz = .055 if a("shear size 0.055") else .059; col = []; cen = np.zeros(17); u = lambda *n: np.array([any(z.startswith(p) for p in n) for z in ORD], float); col.append(sz * k7); hs = sz * u("HSC", "eFEDS", "XXL"); hs[11] *= 1.4 if a("XXL counted as a mass") else 1; col.append(hs)
    for n, w in (("LoCuSS", .017), ("CCCP", .030 if a("CCCP 0.030") else .012), ("CLASH", .034 if a("eFEDS correlation, CLASH 0.034") else .033), ("SPT", .031), ("X-COP", .041)): col.append(w * u(n))
    col += [gr * .02, st * .10, q * 1.0]; er = gr * u("KiDS", "HSC"); ef = gr * u("eFEDS")
    if a("eRASS1 / eFEDS gas offsets"):
        pa, pb, d, sd = D["low"]; V = np.linalg.inv(np.array([[1 / pa ** 2 + 1 / sd ** 2, -1 / sd ** 2], [-1 / sd ** 2, 1 / pb ** 2 + 1 / sd ** 2]])); m = V @ np.array([d / sd ** 2, -d / sd ** 2]); L = np.linalg.cholesky(V); G = np.stack([er, ef], 1); col += [(G @ L)[:, 0], (G @ L)[:, 1]]; cen += -(G @ (m + np.array([.005, 0])))
    else: col += [(er + ef) * .032, ef * .033]; cen += er * -.022 + ef * .031
    if a("X-COP hydrostatic centre"): cen += .026 * u("X-COP")
    V = np.stack(col, 1); rt = r + cen; Ct = S + V @ V.T; return rt, Ct, r, S
def x2(h, on): rt, C, _, _ = build(h, on); return float(rt @ np.linalg.solve(C, rt))
if __name__ == "__main__":
    OUT = []; RES = {}
    def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
    p = lambda x: chi2.sf(x, 17); b = {h: x2(h, []) for h in (.672, .686)}; e = {h: x2(h, STEP) for h in (.672, .686)}; P(f"JCF1 rebuilt here {b[.672]:.2f} / {b[.686]:.2f} (its own 22.30 / 20.42); every choice of this lane, same statistic {e[.672]:.2f} / {e[.686]:.2f} (this lane's first number, main route: 31.75 / 30.30)")
    P(f"{'choice':34s} put into JCF1 alone       taken out of this lane alone      cumulative"); cum = []
    for s in STEP:
        cum.append(s); o = [x2(h, [s]) - b[h] for h in (.672, .686)]; t = [x2(h, [z for z in STEP if z != s]) - e[h] for h in (.672, .686)]; c = [x2(h, cum) for h in (.672, .686)]; RES[s] = dict(into=o, out=t, cum=c)
        P(f"{s:34s} {o[0]:+6.2f} / {o[1]:+6.2f}            {t[0]:+6.2f} / {t[1]:+6.2f}              {c[0]:6.2f} / {c[1]:6.2f}  p {p(c[0]):.3f}")
    json.dump(dict(base=b, end=e, steps=RES), open(os.path.join(HERE, "bridge.json"), "w"), indent=1); open(os.path.join(HERE, "bridge.out"), "w").write("\n".join(OUT) + "\n")
