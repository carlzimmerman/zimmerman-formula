#!/usr/bin/env python3
"""BRC4 question 4: where KRR misses, and whether any far law could cure it. T2's pull is linear in K2, so with the halos held K2(N) is set free (hats in ln N, not below zero, then any sign) and KRR brought to its least by linear least squares; then again with the halos answering to the law found. Repeated with all lens masses moved.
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
from scipy.optimize import least_squares
SETS = {"A": dict(), "D": dict(edge="soft")}
def halos(f, **k):
    """per lens mass, the halo answering to its galaxy and to T1's reaction but not to the far law: Newton plus T1, and one table per hat of K2"""
    base, un = [], []
    for lg in LGG:
        Mb = 10 ** lg; co, R2 = make_halo(float(m200(Mb)), .3, k.get("edge", "cut")); ob = Matter(Mb); m, c2, O = system(RL, ob, co, .3, f, Opt(sig=0), R2=R2, more=True); base.append(m / Mb)
        un.append([(lambda q: (q["t2"] + q["p2"]) * RL ** 2 / GK / Mb)(extra(RL, ob, c2, .3, f, Opt(sig=0, t1=False, K2=h))) for h in HS])
    return np.array(base), np.array(un).transpose(1, 0, 2)
def held(f, dlg, HB, what="krr", pos=True):
    """least chi2 with the halos held: exact, one linear problem"""
    B, Un = HB; P0 = K.Z["PTA"][FEET.index(f)].reshape(60); v0 = krr_vec(B, f, dlg=dlg); V = np.array([krr_vec(u, f, dlg=dlg) - P0 for u in Un]).T; l0 = sum(LI_.parts(F_of(B), dlg=dlg)); LV = np.array([sum(LI_.parts(F_of(u), dlg=dlg)) for u in Un]).T; A, y = [], []
    if "krr" in what: A.append(W @ V[IX]); y.append(W @ (K.d - v0)[IX])
    if "li" in what: A.append(WL @ LV[LI_.ii]); y.append(WL @ (LI_.d - l0)[LI_.ii])
    A, y = np.vstack(A), np.concatenate(y); c = nnls(A, y, maxiter=2000)[0] if pos else np.linalg.lstsq(A, y, rcond=1e-9)[0]; m = v0 + V @ c; return (K.chi2(m), LI_.chi2(l0 + LV @ c)), c, m
def free_table(f, q, **k): return table(f, Opt(t1=False, K2=Table(sum(a * h.K for a, h in zip(np.exp(q), HS)))), **k)
def answering(f, dlg, **k):
    """the halos answer to the far law found: KRR brought down directly from sigma 0.045, K2 above zero, its logarithm allowed 5 either way; T2 alone"""
    c0 = np.maximum(np.interp(KN_, LY, tab(2, .045).K / np.sqrt(.05 * Y)), 1e-3); lo = np.log(c0) - 5; r = least_squares(lambda q: W @ (K.d - krr_vec(free_table(f, q, **k), f, dlg=dlg))[IX], np.log(c0), bounds=(lo, np.log(c0) + 5), diff_step=.02, max_nfev=8); t = free_table(f, r.x, **k); return krr(t, f, dlg=dlg), li(t, dlg=dlg), np.exp(r.x)
P("\n== 2. The far law set free: 12 numbers for K2 as a function of the pull N of all matter. Set-up A: halo cut at R200; D: soft edge. dlg: all lens masses moved, dex\n(a) halos held (they answer to galaxy and T1 only): the least KRR there is, and the Li et al. that goes with it; then both rows fitted together; then K2 of any sign")
law_c = lambda c: ", ".join(f"{math.exp(x):.0e}: {a * math.sqrt(.05 * math.exp(x)):.1e}" for x, a in zip(KN_, c))
for f in FEET:
    for S, k in SETS.items():
        HB = halos(f, **k); tt = table(f, Opt(), **k, far_in_answer=False)   # the law as it is, with the same held halos
        for dlg in (0., -.2, -.1, .1, .2):
            r, c, m = held(f, dlg, HB); q, cj, _ = held(f, dlg, HB, "krr li"); u, _, _ = held(f, dlg, HB, pos=False); z = (krr(tt, f, dlg=dlg), li(tt, dlg=dlg)); n0 = held(f, dlg, (HB[0], HB[1] * 0))[0]
            RES[f"held|{f}|{S}|{dlg}"] = dict(krr=r[0], li=r[1], c=c.tolist(), joint=q, any=u, sigma05=z, none=n0)
            P(f"[{f}] {S} dlg {dlg:+.1f}: KRR alone {r[0]:6.1f}{ok(r[0], 'krr')} (Li {r[1]:6.1f}) | both together KRR {q[0]:6.1f}{ok(q[0], 'krr')}, Li {q[1]:5.1f}{ok(q[1], 'li')} | any sign KRR {u[0]:6.1f}{ok(u[0], 'krr')} (Li {u[1]:.0f}) | sigma 0.05: {z[0]:.1f}, {z[1]:.1f} | no far law {n0[0]:.1f}, {n0[1]:.1f}")
            if dlg == 0. and S == "A": P(f"[{f}]    K2 found, in a0, at N/a0 = {law_c(c)}\n[{f}]    T2 at sigma 0.05 has " + ", ".join(f"{float(tab(2, .05).k(np.array([math.exp(x)]))[0]):.1e}" for x in KN_)); RES[f"bins|{f}|free"] = bins(m, f"[{f}] free far law")
P("\n(b) halos answer to the far law too, KRR brought down directly (no proof that it is the least)")
for f in FEET:
    for dlg in (0., -.1): a = answering(f, dlg); RES[f"answering|{f}|{dlg}"] = dict(krr=a[0], li=a[1], c=a[2].tolist()); P(f"[{f}] A dlg {dlg:+.1f}: KRR {a[0]:.1f}{ok(a[0], 'krr')} | Li {a[1]:.1f}{ok(a[1], 'li')} | K2 {law_c(a[2])}")
P("\n(c) the halos' own mass instead: frozen energy at sigma 0.05, every halo of ordinary mass above 3e10 Msun times s (the lighter ones as counted)")
for f in FEET:
    for s in (1., .8, .6, .4):
        T = np.array([eff(10 ** lg, RL, f, Opt(), s=s if lg > 10.45 else 1.) / 10 ** lg for lg in LGG]); v = krr(T, f), li(T); RES[f"heavy|{f}|{s}"] = v; P(f"[{f}] s {s:.1f}: KRR {v[0]:6.1f}{ok(v[0], 'krr')} | Li {v[1]:5.1f}{ok(v[1], 'li')}")
P.end(RES)
