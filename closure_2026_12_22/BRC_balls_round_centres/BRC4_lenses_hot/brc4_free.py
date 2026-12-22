#!/usr/bin/env python3
"""BRC4 question 4: where KRR misses, and whether any far law could cure it. T2's pull is linear in K2, so with the halos held K2(N) is set free (hats in ln N, not below zero, then any sign) and KRR brought to its least by linear least squares; the halos then answer to the law found, three times over. Repeated with all lens masses moved.
nice -n 10 python3 -W ignore -B brc4_free.py -> brc4_free.out, .json. Information only; the gate and its lens masses are not changed; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc4_grade import *
from scipy.optimize import nnls
P = Out("brc4_free"); RES = {}; K = L.K; IX = K.IX; RR = K.Z["RR"]; W = np.linalg.cholesky(K.P).T; b_of, r_of = IX // 15, IX % 15; SIG = np.sqrt(np.diag(K.Z["COV"]))[IX]
LI_ = L.L; WL = np.linalg.cholesky(LI_.P).T
P(f"BRC4: where KRR misses and whether another far law could cure it. Radii used, Mpc: {np.round(RR, 2).tolist()}. Line 73.68 on {len(IX)} points. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 1. Residuals of the frozen energy at sigma 0.05: (data - model)/error, bin by bin, radius by radius; ratio = one factor on the whole model that fits the bin best; each bin's own chi2 (12 points; 1 per cent line 26.2)")
def bins(m, tag):
    o = {}
    for b in range(4):
        i = b_of == b; r = (K.d - m)[IX][i]; C = np.linalg.inv(K.Z["COV"][np.ix_(IX[i], IX[i])]); u = m[IX][i]; a = float(u @ C @ K.d[IX][i] / (u @ C @ u)); o[b] = dict(res=(r / SIG[i]).tolist(), chi2=float(r @ C @ r), ratio=a); P(f"{tag} bin {b + 1}: " + " ".join(f"{x:+5.1f}" for x in r / SIG[i]) + f" | chi2 {o[b]['chi2']:6.1f} | data/model {a:.2f}")
    return o
P("radii of the points, Mpc: " + " ".join(f"{RR[j]:5.2f}" for j in r_of[b_of == 0]))
for f in FEET:
    for n, o in (("frozen energy", Opt()), ("no law", None)): c, m = krr(table(f, o), f, full=True); P(f"[{f}] {n}: KRR {c:.1f}"); RES[f"bins|{f}|{n}"] = bins(m, f"[{f}] {n:13s}")
KN_ = np.linspace(math.log(1e-6), math.log(3.), 12); HS = [Table(np.interp(LY, KN_, np.eye(12)[k], left=0, right=0) * np.sqrt(.05 * Y)) for k in range(12)]              # K2 = sum of c_k hat_k(ln N) sqrt(0.05 N)
for k, h in enumerate(HS):
    if k == 0: h.K = np.where(LY < KN_[0], np.sqrt(.05 * Y), h.K); h.__init__(h.K)
SETS = {"A": dict(), "D": dict(edge="soft")}
def halos(f, K2, **k):
    """per lens mass: ordinary, cold after the answer (law found so far inside), T1 with Newton as a table, unit tables of the hats"""
    base, un = [], []
    for lg in LGG:
        Mb = 10 ** lg; M = float(m200(Mb)); co, R2 = make_halo(M, .3, k.get("edge", "cut")); ob = Matter(Mb); o = Opt(sig=0, K2=K2); m, c2, O = system(RL, ob, co, .3, f, o, R2=R2, more=True); n = ob.inside(RL) + c2.inside(RL); base.append((n + (O["t1"] + O["p1"]) * RL ** 2 / GK) / Mb)
        un.append([(lambda q: (q["t2"] + q["p2"]) * RL ** 2 / GK / Mb)(extra(RL, ob, c2, .3, f, Opt(sig=0, t1=False, K2=h))) for h in HS])
    return np.array(base), np.array(un).transpose(1, 0, 2)
def fit(f, dlg, what="krr", pos=True, **k):
    c = np.interp(KN_, LY, tab(2, .05).K / np.sqrt(.05 * Y)); P0 = K.Z["PTA"][FEET.index(f)].reshape(60)
    for it in range(4):
        K2 = Table(sum(a * h.K for a, h in zip(c, HS))); B, Un = halos(f, K2, **k); v0 = krr_vec(B, f, dlg=dlg); V = np.array([krr_vec(u, f, dlg=dlg) - P0 for u in Un]).T; a0_, b0_ = LI_.parts(F_of(B), dlg=dlg); l0 = a0_ + b0_; LV = np.array([sum(LI_.parts(F_of(u), dlg=dlg)) for u in Un]).T
        A, y = [], []
        if "krr" in what: A.append(W @ V[IX]); y.append(W @ (K.d - v0)[IX])
        if "li" in what: A.append(WL @ LV[LI_.ii]); y.append(WL @ (LI_.d - l0)[LI_.ii])
        A, y = np.vstack(A), np.concatenate(y); c = nnls(A, y, maxiter=1000)[0] if pos else np.linalg.lstsq(A, y, rcond=1e-8)[0]; m = v0 + V @ c; res = (K.chi2(m), LI_.chi2(l0 + LV @ c))
    return res, c, m
P("\n== 2. The far law set free: 12 numbers for K2 as a function of the pull N of all matter; halos answer to it. least KRR | Li et al. it then gives. Set-up A: halo cut at R200; D: soft edge. dlg: all lens masses moved, dex")
for f in FEET:
    for S, k in SETS.items():
        for dlg in ((0., -.2, -.1, .1, .2) if S == "A" else (0., -.1, .1)):
            r, c, m = fit(f, dlg, **k); t = f"[{f}] {S} dlg {dlg:+.1f}: KRR alone {r[0]:6.1f}{ok(r[0], 'krr')} | Li {r[1]:6.1f}{ok(r[1], 'li')}"; RES[f"free|{f}|{S}|{dlg}"] = dict(krr=r[0], li=r[1], c=c.tolist())
            q, cj, _ = fit(f, dlg, "krr li", **k); t += f" || both rows together: KRR {q[0]:6.1f}{ok(q[0], 'krr')} | Li {q[1]:5.1f}{ok(q[1], 'li')}"; RES[f"free|{f}|{S}|{dlg}"].update(joint=q, cj=cj.tolist())
            if dlg == 0.: u, cu, _ = fit(f, dlg, pos=False, **k); t += f" || any sign: KRR {u[0]:6.1f}{ok(u[0], 'krr')} | Li {u[1]:.1f}"; RES[f"free|{f}|{S}|{dlg}"]["any"] = u
            tt = table(f, Opt(), **k); t += f" || frozen energy: KRR {krr(tt, f, dlg=dlg):6.1f} | Li {li(tt, dlg=dlg):5.1f}"; RES[f"free|{f}|{S}|{dlg}"]["frozen"] = (krr(tt, f, dlg=dlg), li(tt, dlg=dlg)); P(t)
            if dlg == 0. and S == "A": P(f"[{f}] the law found, K2 in units of a0 at N/a0 = " + ", ".join(f"{math.exp(x):.1e}: {a * math.sqrt(.05 * math.exp(x)):.1e}" for x, a in zip(KN_, c)) + "; T2 at sigma 0.05 has " + ", ".join(f"{float(tab(2, .05).k(np.array([math.exp(x)]))[0]):.1e}" for x in KN_)); RES[f"bins|{f}|free"] = bins(m, f"[{f}] free far law")
P.end(RES)
