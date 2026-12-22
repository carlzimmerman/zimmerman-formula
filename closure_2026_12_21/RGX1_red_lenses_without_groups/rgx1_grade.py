#!/usr/bin/env python3
"""RGX1 step 3 (FROZEN_CRITERIA.md, 2c57798e7b; DEPARTURES.md): the lensing of red and blue galaxies with and without the lenses that sit in groups. python3 -B rgx1_grade.py controls | python3 -B rgx1_grade.py -> rgx1_controls.out | rgx1.out, rgx1.json
Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "2"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); GP = os.path.join(REPO, "closure_2026_12_21", "GAP1_flip_in_the_speed_gap"); CONLY = "controls" in sys.argv; sys.argv = ["x", "filled"]
src = open(os.path.join(GP, "gap1_grade.py")).read(); g = {"__file__": os.path.join(GP, "gap1_grade.py")}; exec(compile(src[:src.index("# ---- known answers and twins")], "gap1_grade", "exec"), g)
import numpy as np; from scipy.stats import chi2 as C2; np.seterr(all="ignore")          # this Mac's BLAS raises false warnings in matmul; results are checked finite by KA2
Samp, mid, NP, A0, LN, O, Or, NR, patch, ur, z, table, LMG, TAB = (g[k] for k in ("Samp", "mid", "NP", "A0", "LN", "O", "Or", "NR", "patch", "ur", "z", "table", "LMG", "TAB")); F = np.load(os.path.join(REPO, "_external_data", "rgx1", "flags.npz")); L, RES = [], {}; FT = ("canonical", "alt")
def P(s=""): print(s, flush=True); L.append(s)
m1, m2, lam = F["m1"], F["m2"], F["lam"]; line, c0 = float(F["line"]), float(F["c_line"]); FL = m1 | m2 | (lam >= line); je = lambda j: float(np.sqrt((NP - 1) / NP * np.sum((j - j.mean()) ** 2)))
def matched(a, b, m, zz=None):                                # GAP1's rule: both samples weighted to the smaller of their two histograms, 0.05 dex (and, as a stress row, 0.1 in redshift)
    q = np.floor((m - 9) / .05).astype(int) + (0 if zz is None else 1000 * np.floor(zz / .1).astype(int)); n = q.max() + 1; ha, hb = (np.bincount(q[s], minlength=n).astype(float) for s in (a, b)); h = np.minimum(ha, hb); return tuple(np.where(x > 0, h / np.maximum(x, 1), 0.)[q] for x in (ha, hb))
# per-lens ring sums: tangential signal, lens weight, the same at randoms, and the law's signal at N = 1
rg = lambda a: np.add.reduceat(a[:, :9], [0, 3, 6], axis=1); WS, WT, WR, RT = rg(O[:, 2]), rg(O[:, 0]), rg(Or[:, 2]), rg(Or[:, 0])
def lawsum(ft, m, N=1.): T = TAB[ft, 1000.]; x = m + np.log10(N); return rg(O[:, 2, :9] * np.array([np.interp(x, LMG, T[:, k]) for k in range(9)]).T)
def loo(a, sel, w): p = np.array([np.bincount(patch[sel], a[sel, k] * w[sel], NP) for k in range(3)]).T; t = p.sum(0); return np.r_[t[None], t[None] - p]
def meas(sel, w, LS, plant=None):                             # [jackknife row, ring]: signal and law
    W_ = loo(WS, sel, w); m = loo(LS, sel, w) / W_
    if plant is not None: return loo(plant, sel, w) / W_, m
    R_ = loo(WR, sel, w); return W_ / (R_ / NR) * loo(WT, sel, w) / W_ - loo(RT, sel, w) / R_, m
def cov(d): j = d[1:]; return (NP - 1) / NP * (j - j.mean(0)).T @ (j - j.mean(0))
class Pair:                                                   # red and blue, full and clean, one footing
    def __init__(s, ft, m=None, fl=None, cut=2.2, lo=10.9, hi=11.3, zz=None, plant=None, inside=None):
        s.m = mid if m is None else m; s.ft = ft; s.fl = FL if fl is None else fl; ok = (s.m >= lo) & (s.m < hi) & (True if inside is None else inside); s.LS = lawsum(ft, s.m); s.r, s.b = ok & (ur > cut), ok & (ur <= cut); s.zz, s.plant = zz, plant; s.wt = []
        s.w = matched(s.r, s.b, s.m, zz); s.Aall = []
        for sel, w in zip((s.r, s.b), s.w): d, mo = meas(sel, w, s.LS, plant); Wg = np.linalg.solve(cov(d), mo[0]); s.wt.append(Wg); s.Aall.append(d @ Wg / (mo @ Wg))
        s.Acl, s.wc = s.sub(~s.fl); s.Eall, s.Ecl = s.Aall[0] - s.Aall[1], s.Acl[0] - s.Acl[1]
    def sub(s, keep): w = matched(s.r & keep, s.b & keep, s.m, s.zz); return [(lambda dm: dm[0] @ q / (dm[1] @ q))(meas(sel & keep, x, s.LS, s.plant)) for sel, x, q in zip((s.r, s.b), w, s.wt)], w
    def L(s, c): x = (s.Eall - s.Ecl) / c - .5 * s.Eall; return float(x[0]), je(x[1:])
    def share(s, c): x = (1 - s.Ecl / s.Eall) / c; return float(x[0]), je(x[1:])
    def N(s, which=0, keep=None):                             # GAP1's fit of N on the clean lenses
        keep = ~s.fl if keep is None else keep; w = matched(s.r & keep, s.b & keep, s.m, s.zz)[which]; sel = (s.r, s.b)[which] & keep; O_ = None
        if s.plant is not None: ex = np.zeros((len(mid), O.shape[2])); ex[:, [0, 3, 6]] = s.plant; O_ = O[:, 8].copy(); O[:, 8] = ex
        f = Samp(sel, w, mass=s.m, plant=None if s.plant is None else (3, 0.)).fit(s.ft)
        if O_ is not None: O[:, 8] = O_
        return 10 ** f["logN"], 10 ** f["lo"], 10 ** f["hi"]
def word(p, c, sh=None):
    l, e = p.L(c); N = p.N(); s = p.share(c)[0]; W = "GROUPS CARRY IT" if l > 2 * e and (sh is None or s > np.quantile(sh, .975)) and N[0] <= 2.8 else "TYPICAL RED NEED IT" if l < -2 * e and N[0] > 2.8 else "NOT SETTLED"
    return W, l, e, N, s
def sham(p, c, n=500, seed=20261223):
    rng = np.random.default_rng(seed); ok = np.flatnonzero(p.r | p.b); cell = (ur[ok] > 2.2) * 10 ** 6 + np.floor(p.m[ok] / .1).astype(int) * 1000 + np.floor(z[ok] / .05).astype(int); o = np.argsort(cell, kind="stable"); f = p.fl[ok]; out = []
    for _ in range(n): k = np.lexsort((rng.random(len(ok)), cell)); x = np.zeros(len(mid), bool); x[ok[o]] = f[k]; A, _w = p.sub(~x); out.append((1 - (A[0][0] - A[1][0]) / p.Eall[0]) / c)
    return np.array(out)
if CONLY:
    ok = {}; g["mid"] = mid; k = (mid >= 10.6) & (mid < 11.3); a, b = (ur > 2.2) & k, (ur <= 2.2) & k; LS = lawsum("canonical", mid); r = []
    for sel, w in zip((a, b), matched(a, b, mid)): d, mo = meas(sel, w, LS); Ci = np.linalg.inv(cov(d)); x = np.einsum("pi,ij,pj->p", mo, Ci, d) / np.einsum("pi,ij,pj->p", mo, Ci, mo); r += [x[0], je(x[1:])]
    ok["KA2"] = bool(np.max(np.abs(np.array(r) - [1.91, .10, 1.14, .11])) <= .0101); P(f"KA2 full sample 10.6 to 11.3, canonical: red {r[0]:.3f} +- {r[1]:.3f}, blue {r[2]:.3f} +- {r[3]:.3f} (GAP1 1.91 +- 0.10, 1.14 +- 0.11): {ok['KA2']}")
    ok["KA1, KA3"] = all(t in open(os.path.join(HERE, f)).read() for t, f in (("exactly: True", "rgx1_lenses.out"), ("-> PASS", "rgx1_flags.out"))); P(f"KA1 and KA3 (from their own logs): {ok['KA1, KA3']}")
    k = (mid >= 10.9) & (mid < 11.3); px = []
    for nm, s in (("clean red", (ur > 2.2) & k & ~FL), ("clean blue", (ur <= 2.2) & k & ~FL), ("flagged red", (ur > 2.2) & k & FL), ("flagged blue", (ur <= 2.2) & k & FL)): x = Samp(s, sig=1); px.append(float(C2.sf(x.d[0] @ np.linalg.inv(x.C) @ x.d[0] * (NP - 5) / (NP - 1), 3))); P(f"  {nm}: n {s.sum():,}")
    ok["KA4"] = min(px) > .001; P(f"KA4 cross shear p {np.round(px, 3)}: {ok['KA4']}"); P1, P6, X = rg(O[:, 5]), rg(O[:, 6]), rg(O[:, 1]); p = Pair("canonical", plant=P1); v = [p.L(1.)[0], p.Eall[0], p.Ecl[0]]; ok["KA5"] = max(map(abs, v)) <= .02; P(f"KA5 N = 1 for all, no noise: contrast and gaps {np.round(v, 4)}: {ok['KA5']}")
    q = Pair("canonical"); d6, m6 = meas(q.r, q.w[0], q.LS, P6); a6 = float((d6 @ q.wt[0] / (m6 @ q.wt[0]))[0]); f = 1.1 / (a6 - 1); fw = np.sum(WS[q.r & FL].sum(1) * q.w[0][q.r & FL]) / np.sum(WS[q.r].sum(1) * q.w[0][q.r]); red = ur > 2.2; P(f"weight of flagged lenses in the red sample {fw:.3f}; planted: A of N = 6 is {a6:.2f}")
    for nm, t, want in (("G (excess only in flagged red)", (red & FL) * f / fw, "GROUPS CARRY IT"), ("T (excess in all red)", red * f, "TYPICAL RED NEED IT")):
        p = Pair("canonical", plant=P1 + t[:, None] * (P6 - P1) + X); W, l, e, N, s = word(p, 1., sham(p, 1., 200)); ok["twin " + nm[0]] = W == want; P(f"twin {nm}: A red all {p.Aall[0][0]:.2f}, clean {p.Acl[0][0]:.2f}; blue {p.Aall[1][0]:.2f}, {p.Acl[1][0]:.2f}; share {s:.2f}, contrast {l:+.2f} +- {e:.2f}, N clean {N[0]:.2f} [{N[1]:.2f}, {N[2]:.2f}] -> {W} ({'bites' if W == want else 'DOES NOT BITE'})")
    J = np.array([q.Aall[0][1:], q.Acl[0][1:], q.Aall[1][1:], q.Acl[1][1:]]); C = (NP - 1) * np.cov(J, bias=True); P(f"errors, canonical: A red all {C[0, 0] ** .5:.2f}, red clean {C[1, 1] ** .5:.2f}, blue all {C[2, 2] ** .5:.2f}, blue clean {C[3, 3] ** .5:.2f}; full minus clean, red {np.sqrt(C[0, 0] + C[1, 1] - 2 * C[0, 1]):.3f}, blue {np.sqrt(C[2, 2] + C[3, 3] - 2 * C[2, 3]):.3f}")
    rng = np.random.default_rng(1); a28 = float(np.average((lawsum("canonical", mid, 2.8)[q.r & ~FL].sum(0) / lawsum("canonical", mid)[q.r & ~FL].sum(0)), weights=q.wt[0] * q.LS[q.r].sum(0)))
    for nm, cc, mu in (("excess in every red", c0, [2.1, 2.1, .95, .95]), ("groups carry it, c as measured", c0, [2.1, 2.1 - 1.15 * c0, .95, .95]), ("groups carry it, all of them flagged", 1., [2.1, .95, .95, .95])):
        x = rng.multivariate_normal(mu, C, 20000).T; Ea, Ec = x[0] - x[2], x[1] - x[3]; l = (Ea - Ec) / cc - .5 * Ea; v = np.array([[1 / cc - .5, -1 / cc, -(1 / cc - .5), 1 / cc]]); e = float(np.sqrt(v @ C @ v.T)[0, 0]); P(f"power, truth '{nm}' (c {cc:.2f}): contrast error {e:.2f}; GROUPS {np.mean((l > 2 * e) & (x[1] <= a28)):.2f}, TYPICAL {np.mean((l < -2 * e) & (x[1] > a28)):.2f} (supply line N 2.8 is A {a28:.2f})")
    P(f"checks {ok}; c {c0:.2f}, line on Lambda {line:.2f}"); open(os.path.join(HERE, "rgx1_controls.out"), "w").write("\n".join(L) + "\n"); json.dump({k: bool(v) for k, v in ok.items()}, open(os.path.join(HERE, "rgx1_checks.json"), "w")); sys.exit(0 if all(ok.values()) else 1)
CH = json.load(open(os.path.join(HERE, "rgx1_checks.json"))); GOOD = all(CH.values()); RES["checks"] = CH; t3 = lambda f: f"{f[0]:.2f} [{f[1]:.2f}, {f[2]:.2f}]"; pm = lambda a: f"{a[0]:.2f} +- {je(a[1:]):.2f}"
S15, B2 = {}, np.where(ur > 2.2, mid, mid - .2)
for ft in FT:
    p = Pair(ft); sh = sham(p, c0); W, l, e, N, s = word(p, c0, sh); W = W if GOOD else "NOT EVALUABLE"; R = RES[ft] = dict(word=W, L=[l, e], N_clean=N, share=[s, p.share(c0)[1]], A=dict(red_all=pm(p.Aall[0]), blue_all=pm(p.Aall[1]), red_clean=pm(p.Acl[0]), blue_clean=pm(p.Acl[1])))
    P(f"\n[{ft}] log M* 10.9 to 11.3, n red {p.r.sum():,} ({(p.r & FL).sum():,} in groups), blue {p.b.sum():,} ({(p.b & FL).sum():,})"); P(f"  all lenses:     A red {pm(p.Aall[0])}, blue {pm(p.Aall[1])}, gap {pm(p.Eall)}; N red {t3(p.N(0, np.ones(len(mid), bool)))}, blue {t3(p.N(1, np.ones(len(mid), bool)))}"); P(f"  without groups: A red {pm(p.Acl[0])}, blue {pm(p.Acl[1])}, gap {pm(p.Ecl)}; N red {t3(N)}, blue {t3(p.N(1))}")
    P(f"  drop on removal: red {pm(p.Aall[0] - p.Acl[0])}, blue {pm(p.Aall[1] - p.Acl[1])}, gap {pm(p.Eall - p.Ecl)}"); P(f"  share of the gap carried by groups: as removed {p.share(1.)[0]:+.2f} +- {p.share(1.)[1]:.2f}; corrected for c {c0:.2f}: {s:+.2f} +- {p.share(c0)[1]:.2f}; sham 2.5 to 97.5 per cent {np.quantile(sh, .025):+.2f} to {np.quantile(sh, .975):+.2f}, median {np.median(sh):+.2f}"); P(f"  contrast L {l:+.2f} +- {e:.2f} ({l / e:+.1f} sigma) -> {W}{' (for groups we can see)' if c0 < .5 else ''}{' ABOVE THE SUPPLY AT 2 SIGMA' if W[0] == 'T' and N[1] > 2.8 else ''}")
    st = {}; allr = np.ones(len(mid), bool)
    for nm, kw, c in (("star masses -0.15", dict(m=mid - .15), c0), ("star masses +0.15", dict(m=mid + .15), c0), ("blue masses -0.2", dict(m=B2), c0), ("colour cut 2.0", dict(cut=2.0), c0), ("colour cut 2.4", dict(cut=2.4), c0), ("matched in mass and redshift", dict(zz=z), c0), ("10.6 to 11.3", dict(lo=10.6), c0), ("line for 65 per cent", dict(fl=m1 | m2 | (lam >= float(F["line65"]))), float(F["c_line65"])), ("line for 90 per cent", dict(fl=m1 | m2 | (lam >= float(F["line90"]))), float(F["c_line90"])), ("c = 1", {}, 1.)):
        x = Pair(ft, **kw); w_ = word(x, c, sh if c == c0 else None); st[nm] = w_[0]; P(f"    {nm}: red {pm(x.Aall[0])} -> {pm(x.Acl[0])}, blue {pm(x.Aall[1])} -> {pm(x.Acl[1])}; N red clean {t3(w_[3])}; L {w_[1]:+.2f} +- {w_[2]:.2f} -> {w_[0]}")
    R["stress"] = st; R["fragile"] = [k for k, v in st.items() if v != W]; P(f"  FRAGILE: {R['fragile'] or 'no'}")
    P(f"  -- reported, no word"); one = lambda keep: (lambda A: f"n red {(p.r & keep).sum():,}, blue {(p.b & keep).sum():,}: A red {pm(A[0][0])}, blue {pm(A[0][1])}")(p.sub(keep)); P(f"    lenses in groups: {one(FL)}; N red {t3(p.N(0, FL))}")
    for nm, f_ in (("M1 X-ray", m1), ("M2 measured redshifts", m2), ("M3 crowding", lam >= line)): x = Pair(ft, fl=f_); P(f"    removing {nm} alone: red {pm(x.Acl[0])}, blue {pm(x.Acl[1])}, share {x.share(1.)[0]:+.2f} +- {x.share(1.)[1]:.2f}")
    qs = np.quantile(lam[p.r], [0, .25, .5, .75, 1]); qs[0], qs[-1] = -1e9, 1e9
    for a, b in zip(qs[:-1], qs[1:]): P(f"    Lambda {max(a, lam.min()):.1f} to {min(b, lam.max()):.1f}: {one((lam >= a) & (lam < b))}; N red {t3(p.N(0, (lam >= a) & (lam < b)))}")
    P(f"    no counted neighbour within 500 kpc: {one(F['nin'] == 0)}"); sp = F["nsp"] >= 0
    for k in (1, 2, 4): P(f"    measured redshift, fewer than {k} companions: {one(sp & (F['nsp'] < k))}")
    P(f"    measured redshift, 4 or more companions: {one(sp & (F['nsp'] >= 4))}")
OR = [(9, 10), (10, 11), (11, 12)]; k = (mid >= 10.9) & (mid < 11.3); P("\nouter rings 250-400, 400-630, 630-1000 kpc, Msun/pc^2")
for nm, s in (("red clean", (ur > 2.2) & k & ~FL), ("red in groups", (ur > 2.2) & k & FL), ("blue clean", (ur <= 2.2) & k & ~FL)): x = Samp(s, R=OR); P(f"  {nm}: {np.round(x.d[0], 1)} +- {np.round(np.sqrt(np.diag(x.C)), 1)}")
json.dump(RES, open(os.path.join(HERE, "rgx1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "rgx1.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")
