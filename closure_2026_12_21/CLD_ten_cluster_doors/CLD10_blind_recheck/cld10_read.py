#!/usr/bin/env python3
"""CLD10 read-out: the 17 rows, their own errors, their covariance and their responses (PLAN.md), for form B and standard cosmology.   python3 -I cld10_read.py -> rows.json, rows.out"""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.argv = ["x", "none"]; import numpy as np
from cld10_rows import kids, ld, REPO, FOFF, chi
NOV = os.path.join(REPO, "closure_2026_11_19"); OUT = []; L10 = math.log(10)
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
J = lambda *p: json.load(open(os.path.join(NOV, *p)))
# ---------------------------------------------------------------- HSC: amplitude of the prediction fitted to the three stacks (weights 1/s^2)
H = ld("hsc"); LC = ld("lcdm"); zc = H["zc"]; G = [(zc > .1) & (zc <= .2), (zc > .2) & (zc <= .4), zc > .4]
def hsc(pred, lo, hi, opt=True):
    n = d = v = 0.0; per = []
    for k in range(3):
        w = H["W"][G[k]]; p = (w[:, None] * pred[G[k]]).sum(0) / w.sum(); m = (H["rr"][k] >= lo) & (H["rr"][k] <= hi); iv = 1 / H["s"][k][m] ** 2; t = p[m] if opt else 1.0
        a = (iv * t * H["d"][k][m]).sum(); b = (iv * t * p[m]).sum(); n += a; d += b; v += (iv * t * t * np.ones(m.sum())).sum(); per.append((math.log10(a / b), math.sqrt((iv * t * t * np.ones(m.sum())).sum()) / a / L10))
    if opt: return math.log10(n / d), math.sqrt(v) / n / L10, per
    w = np.array([1 / x[1] ** 2 for x in per]); return float(sum(w * np.array([x[0] for x in per])) / w.sum()), float(w.sum() ** -.5), per          # ESH1's own convention
# ---------------------------------------------------------------- KiDS-Legacy
z, x, KT = kids(); N = ld("nz"); D = z["D"][:, 0]; EE = z["E"][:, 0]; B = z["den"][:, 0].sum(0) / z["den_r"][:, 0].sum(0); W = np.where(EE < 1e8, 1 / EE ** 2, 0.0); Mg = np.asarray(z["Mgas500"], float); Kf = np.interp(z["z"], N["zl"], N["K"])[:, None]
I = np.isfinite(KT) & (KT > 0); xk = np.where(I, np.log10(np.where(I, KT, 1)), np.nan); qk = np.quantile(xk[I], [1 / 3, 2 / 3]); TK = np.where(I, np.digitize(np.where(I, xk, 0), qk), -1); TM = np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3]))
KR = {"KiDS IN-Mall": (np.ones(326, bool), slice(0, 3)), **{f"KiDS MID-T{t+1}": (TK == t, slice(3, 6)) for t in range(3)}, **{f"KiDS OUT-M{t+1}": (TM == t, slice(6, 8)) for t in range(3)}}
def kr(pred, cal=True, idx=None, opt=False):
    out = []
    for s, b in KR.values():
        w = W[:, b] * (pred[:, b] if opt else 1.0); num = (w * D[:, b] * B[b]).sum(1) * s; den = (w * pred[:, b] * (Kf if cal else 1.0)).sum(1) * s
        out.append(num.sum() / den.sum() if idx is None else num[idx].sum(1) / den[idx].sum(1))
    return np.array(out)
K6 = ld("kids_0.672"); K8 = ld("kids_0.686"); mis = K6["base|m"] / K6["base|c"]
R = {}; rows = ["HSC outer", "HSC inner"] + list(KR); prov = {}
def lg(a): return np.log10(np.asarray(a))
for h, kk in ((0.672, K6), (0.686, K8)):
    p = H[f"base|{h}"]; r = [hsc(p, 1.9, 3.05), hsc(p, .5, 1.4)]; k = kr(kk["base|m"]); rng = np.random.default_rng(10); idx = rng.integers(0, 326, (1000, 326)); bs = kr(kk["base|m"], idx=idx); C = np.cov(bs)
    l = LC[f"hsc|{h}"]; rl = [hsc(l, 1.9, 3.05), hsc(l, .5, 1.4)]; kl = kr(LC[f"kids|{h}"] * mis)
    R[h] = dict(hsc=[(a[0], a[1]) for a in r], kids=k.tolist(), kids_cov=C.tolist(), hsc_lcdm=[a[0] for a in rl], kids_lcdm=kl.tolist(), hsc_stat_conv=[hsc(p, 1.9, 3.05, False)[:2], hsc(p, .5, 1.4, False)[:2]], kids_nocal=kr(kk["base|m"], cal=False).tolist(), kids_opt=kr(kk["base|m"], opt=True).tolist())
    P(f"h {h} HSC outer {r[0][0]:+.3f} +- {r[0][1]:.3f} (per z {' '.join('%+.2f' % a[0] for a in r[0][2])}), inner {r[1][0]:+.3f} +- {r[1][1]:.3f}; ESH1's convention {R[h]['hsc_stat_conv'][0][0]:+.3f} / {R[h]['hsc_stat_conv'][1][0]:+.3f} (GLC3 {'+0.141 / +0.124' if h < .68 else '+0.153 / +0.137'}); standard cosmology {rl[0][0]:+.3f} / {rl[1][0]:+.3f}")
    for i, n in enumerate(KR): P(f"h {h} {n:14s} n {int(KR[n][0].sum()):3d} data/form B {k[i]:.3f} +- {math.sqrt(C[i, i]):.3f} = {lg(k[i]):+.3f} dex (+-{math.sqrt(C[i, i]) / k[i] / L10:.3f}); uncalibrated {lg(R[h]['kids_nocal'][i]):+.3f}; amplitude-weighted {lg(R[h]['kids_opt'][i]):+.3f}; standard cosmology {lg(kl[i]):+.3f}")
cc = np.array(R[.672]["kids_cov"]); sd = np.sqrt(np.diag(cc)); P("bootstrap correlation of the KiDS rows (order as above):"); [P("  " + " ".join(f"{v:+.2f}" for v in q)) for q in cc / np.outer(sd, sd)]
# ---------------------------------------------------------------- responses at h 0.672: d row / d input
b0 = hsc(H["base|0.672"], 1.9, 3.05)[0], hsc(H["base|0.672"], .5, 1.4)[0]; k0 = lg(kr(K6["base|m"])); resp = {}
for v, st in (("gas", .04), ("star", .17609), ("rec", 1.0), ("p24", 1.0)):
    q = H[f"{v}|0.672"]; dh = [hsc(q, 1.9, 3.05)[0] - b0[0], hsc(q, .5, 1.4)[0] - b0[1]]; dk = lg(kr(K6[f"{v}|c"] * mis)) - k0; resp[v] = [float(a / st) for a in dh] + [float(a / st) for a in dk]
for v in resp: P(f"response {v:4s}:", " ".join(f"{a:+.3f}" for a in resp[v]))
fsK = K6["fs"]; P("star share, KiDS gas terciles:", [round(float(np.median(fsK[TM == t])), 3) for t in range(3)], "temperature sample", int(I.sum()))
json.dump(dict(rows=rows, R=R, resp=resp), open(os.path.join(HERE, "rows_shear.json"), "w"), indent=1); open(os.path.join(HERE, "rows_shear.out"), "w").write("\n".join(OUT) + "\n")
