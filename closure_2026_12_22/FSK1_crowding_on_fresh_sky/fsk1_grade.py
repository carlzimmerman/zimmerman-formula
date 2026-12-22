#!/usr/bin/env python3
"""FSK1 step 3 (FROZEN_CRITERIA.md, bb12311cd2): the climb of red galaxies' lensing with crowding. In this order: python3 -W ignore -B fsk1_grade.py old | controls | fresh  -> fsk1_<mode>.out, fsk1_<mode>.json
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; from fsk1_shear import *; from gap1_lib import A0, table, LMG; from scipy.stats import chi2 as C2; np.seterr(all="ignore"); OUT = []; T4 = np.arange(4) - 1.5; FT = ("canonical", "alt"); LN = np.arange(-2, 2.501, .01); PLAIN = dict(lam="lam", src="", lo=10.9)
def P(s=""): print(s, flush=True); OUT.append(s)
je = lambda j: float(np.sqrt((NP - 1) / NP * np.sum((j - j.mean(0)) ** 2, 0))) if np.ndim(j) == 1 else np.sqrt((NP - 1) / NP * np.sum((j - j.mean(0)) ** 2, 0)); pm = lambda a: f"{a[0]:.2f} +- {je(a[1:]):.2f}"
def cov(j): d = j - j.mean(0); return (NP - 1) / NP * d.T @ d
rg = lambda a: np.add.reduceat(a[:, :9], [0, 3, 6], axis=1); Z = {k: v for k, v in np.load(os.path.join(W, "lens.npz")).items()}
class Sky:
    """one sky: lenses, sums, quarters"""
    def __init__(s, nm, src=""):
        F = np.load(os.path.join(W, f"sums_{nm}.npz")); s.O, s.Or, s.patch, s.NR = F["O" + src], F["Or" + src], F["patch"], int(F["NR"]); s.nm = nm
        for k in ("z", "mid", "red", "lam", "lamn", "m1", "flag", "ra", "dec"): setattr(s, k, Z[k][F["idx"]])
        s.RS = s.O[:, 4].sum(0) / s.O[:, 2].sum(0) * 1e3; s.TAB = {f: table(s.RS[:9], A0[f], 1000.) for f in FT}; s.WS, s.WR = rg(s.O[:, 2]), rg(s.Or[:, 2])
    def loo(s, a, sel, w): p = np.array([np.bincount(s.patch[sel], a[sel, k] * w[sel], NP) for k in range(a.shape[1])]).T; t = p.sum(0); return np.r_[t[None], t[None] - p]
    def law(s, ft, m): return rg(s.O[:, 2, :9] * np.array([np.interp(m, LMG, s.TAB[ft][:, k]) for k in range(9)]).T)
    def meas(s, sel, w, LS, comp=0, plant=None):
        W_ = s.loo(s.WS, sel, w); m = s.loo(LS, sel, w) / W_
        if plant is not None: return s.loo(plant, sel, w) / W_, m
        R_ = s.loo(s.WR, sel, w); return s.NR * s.loo(rg(s.O[:, comp]), sel, w) / R_ - s.loo(rg(s.Or[:, comp]), sel, w) / R_, m
    def quarters(s, sel, lam, n=4):
        """rank among the red lenses inside redshift slices of 0.05"""
        rk = np.full(len(s.z), np.nan)
        for a in np.arange(.1, .4999, .05): k = sel & (s.z >= a) & (s.z < a + .05); r = np.sort(lam[k & s.red]); rk[k] = np.searchsorted(r, lam[k]) / max(len(r), 1)
        return np.where(np.isfinite(rk), np.floor(np.clip(np.nan_to_num(rk) * n, 0, n - 1e-6)), -1).astype(int)
    def A(s, ft, sels, ws=None, full=None, comp=0, rings=(0, 1, 2), plant=None, m=None):
        """A for each selection, ring weights from the selection `full`; returns [selection, jackknife row]"""
        o = np.ones(len(s.z)); r = list(rings); LS = s.law(ft, s.mid if m is None else m); d, mo = s.meas(full, o, LS, comp, plant); Wg = np.linalg.solve(cov(d[1:][:, r]) if plant is None else np.eye(len(r)), mo[0][r]); out = []
        for i, q in enumerate(sels): d, mo = s.meas(q, o if ws is None else ws[i], LS, comp, plant); out.append((d[:, r] @ Wg) / (mo[:, r] @ Wg))
        return np.array(out)
    def N(s, ft, sel, w=None):
        """GAP1's fit of N: three rings, factor (NP - 5) / (NP - 1), range at chi-square + 4 widened by 1.1"""
        w = np.ones(len(s.z)) if w is None else w; d, _ = s.meas(sel, w, s.law(ft, s.mid)); C = cov(d[1:]); q = np.clip(((s.mid - 9.5) / .02).astype(int), 0, 199); g = 9.51 + .02 * np.arange(200); H = np.array([np.bincount(q[sel], s.O[sel, 2, k] * w[sel], 200) for k in range(9)]); X = np.array([[H[k] @ np.interp(g + l, LMG, s.TAB[ft][:, k]) for k in range(9)] for l in LN]); M = np.add.reduceat(X, [0, 3, 6], axis=1) / np.add.reduceat(H.sum(1), [0, 3, 6]); r = d[0] - M; c = np.einsum("ni,ij,nj->n", r, np.linalg.inv(C) * (NP - 5) / (NP - 1), r); k = np.flatnonzero(c <= c.min() + 4); return [10 ** LN[c.argmin()], 10 ** LN[k[0]] / 1.1, 10 ** LN[k[-1]] * 1.1]
def climb(s, ft, lam="lam", lo=10.9, hi=11.3, extra=None, eq_mass=False, halves=False, rings=(0, 1, 2), comp=0, red=True, plant=None, q=None, m=None):
    sel = (s.mid >= lo) & (s.mid < hi) & (True if extra is None else extra); q = s.quarters(sel, getattr(s, lam), 2 if halves else 4) if q is None else q; c = sel & (s.red == red); S = [c & (q == k) for k in range(2 if halves else 4)]; ws = None
    if eq_mass: b = np.clip(((s.mid - 10.) / .05).astype(int), 0, 39); h = np.array([np.bincount(b[x], minlength=40) for x in S], float); mn = h.min(0); ws = [np.where(h[i][b] > 0, mn[b] / np.maximum(h[i][b], 1), 0.) for i in range(len(S))]
    a = s.A(ft, S, ws, full=c, rings=rings, comp=comp, plant=plant, m=m); return a, ((a[1] - a[0]) / 2 if halves else T4 @ a / 5), S
def word(x, e, so): return ("CLIMB REPEATS" if x - 2 * e > 0 else "NO CLIMB" if x + 2 * e < so else "NOT SETTLED")
STRESS = [("DESI window 0.005", dict(lam="lamn")), ("sources behind z + 0.3", dict(src="3")), ("same mass mix in every quarter", dict(eq_mass=True)), ("listed groups out", dict(extra="m1")), ("mass 10.6 to 11.3", dict(lo=10.6)), ("halves", dict(halves=True)), ("DESI redshifts only", dict(extra="flag")), ("without 60-100 kpc", dict(rings=(1, 2))), ("without 100-160 kpc", dict(rings=(0, 2))), ("without 160-250 kpc", dict(rings=(0, 1)))]
def report(s, s3, so=None, good=True):
    R = {}; t3 = lambda f: f"{f[0]:.2f} [{f[1]:.2f}, {f[2]:.2f}]"
    for ft in FT:
        a, c, S = climb(s, ft); b, cb, Sb = climb(s, ft, red=False); e = je(c[1:]); r = R[ft] = dict(A=a[:, 0].tolist(), eA=[je(x[1:]) for x in a], s=float(c[0]), e=e, blue=[float(cb[0]), je(cb[1:])], N=[s.N(ft, x) for x in S], n=[int(x.sum()) for x in S]); o = so[ft] if so else None
        P(f"\n[{ft}] {s.nm} sky, log M* 10.9 to 11.3, red per quarter {r['n']}: A " + ", ".join(pm(x) for x in a) + f"; climb {pm(c)} per quarter ({c[0] / e:.1f} sigma)")
        if so: r["word"] = word(c[0], e, o["s"]) if good else "NOT EVALUABLE"; weak = (o["s"] - c[0]) > 2 * np.hypot(e, o["e"]); P(f"  WORD: {r['word']}{', WEAKER THAN BEFORE' if weak and r['word'] == 'CLIMB REPEATS' else ''} (old sky {o['s']:.2f} +- {o['e']:.2f}; difference {(c[0] - o['s']) / np.hypot(e, o['e']):+.1f} sigma)")
        P("  star masses needed (N), red by quarter: " + ", ".join(t3(x) for x in r["N"])); h = S[0] | S[1]; hb = Sb[0] | Sb[1]; al = S[0] | S[1] | S[2] | S[3]; r["half"], r["all"] = s.N(ft, h), s.N(ft, al); r["blue_all"] = s.N(ft, Sb[0] | Sb[1] | Sb[2] | Sb[3]); P(f"  lonelier half red N {t3(r['half'])}, all red {t3(r['all'])}, all blue {t3(r['blue_all'])}, lonelier half blue {t3(s.N(ft, hb))}")
        P("  blue A by quarter " + ", ".join(pm(x) for x in b) + f"; blue climb {pm(cb)}; red less blue {pm(c - cb)}"); st = r["stress"] = {}
        for nm, kw in STRESS:
            kw = dict(kw); y = s3 if kw.pop("src", "") else s; kw["extra"] = {"m1": ~s.m1, "flag": s.flag == 0}.get(kw.get("extra")) if "extra" in kw else None; _, v, _s = climb(y, ft, **kw); st[nm] = [float(v[0]), je(v[1:])] + ([word(v[0], je(v[1:]), o["s"])] if so else []); P(f"    {nm}: climb {pm(v)}" + (f" -> {st[nm][2]}" if so else f" ({v[0] / je(v[1:]):.1f} sigma)"))
        if so: r["fragile"] = [k for k, v in st.items() if v[2] != r["word"]]; P(f"  FRAGILE: {r['fragile'] or 'no'}")
        for nm, k in (("z below 0.3", s.z < .3), ("z above 0.3", s.z >= .3)): _, v, _s = climb(s, ft, extra=k); P(f"    {nm}: climb {pm(v)}"); r[nm] = [float(v[0]), je(v[1:])]
    s_ = (s.mid >= 10.9) & (s.mid < 11.3); q = s.quarters(s_, s.lam); rng = np.random.default_rng(5); k = np.flatnonzero(s_ & s.red); ce = np.floor(s.mid[k] / .1).astype(int) * 1000 + np.floor(s.z[k] / .05).astype(int); od = np.argsort(ce, kind="stable"); v = []
    for _ in range(300): x = q.copy(); x[k[od]] = q[k][np.lexsort((rng.random(len(k)), ce))]; v.append(climb(s, "canonical", q=x)[1][0])
    R["shuffle"] = [float(np.mean(v)), float(np.std(v))]; R["KA5"] = bool(abs(np.mean(v)) < .03); P(f"\nKA5 crowding shuffled, 300 draws, canonical: climb {np.mean(v):+.3f}, spread {np.std(v):.3f}, largest {np.max(np.abs(v)):.2f} -> {'PASS' if R['KA5'] else 'FAIL'}"); return R
if __name__ == "__main__":
    mode = sys.argv[1]; J = lambda n: json.load(open(os.path.join(HERE, f"fsk1_{n}.json"))); P(f"FSK1 {mode}. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    if mode == "old":
        R = report(Sky("old"), Sky("old", "3")); R["KA1"] = bool(all(R[f]["s"] > 3 * R[f]["e"] for f in FT)); P(f"KA1 old-sky climb above 3 of its errors on both footings: {'PASS' if R['KA1'] else 'FAIL'}")
    if mode == "controls":
        old = J("old"); s = Sky("fresh"); sel = (s.mid >= 10.9) & (s.mid < 11.3); q = s.quarters(sel, s.lam); R = {}; pl = rg(s.O[:, 2, :9] * np.array([np.interp(s.mid, LMG, s.TAB["canonical"][:, k]) for k in range(9)]).T); a, _, S = climb(s, "canonical", plant=pl); P(f"KA2 planted N = 1: A by quarter {a[:, 0].round(4).tolist()}"); R["KA2"] = bool(np.max(np.abs(a[:, 0] - 1)) < .01)
        ax, cx, _ = climb(s, "canonical", comp=1); C = cov(ax[:, 1:].T); d, _m = s.meas(sel & s.red, np.ones(len(s.z)), s.law("canonical", s.mid), 1); p1 = float(C2.sf(d[0] @ np.linalg.inv(cov(d[1:])) @ d[0] * (NP - 5) / (NP - 1), 3)); p2 = float(C2.sf((cx[0] / je(cx[1:])) ** 2, 1)); R["KA4"] = bool(min(p1, p2) > .001); P(f"KA4 cross shear, red: p {p1:.3f}; cross-shear climb {pm(cx)}, p {p2:.3f} -> {'PASS' if R['KA4'] else 'FAIL'}"); R["KA3"] = "FAIL" not in open(os.path.join(HERE, "fsk1_lenses.out")).read()
        rng = np.random.default_rng(3); R["power"] = {}
        for f in FT:
            ax, _, _ = climb(s, f, comp=1); C = cov(ax[:, 1:].T); e = float(np.sqrt(T4 @ C @ T4) / 5); o = old[f]; am = np.mean(o["A"]); res = {}
            for nm, sl in (("C", o["s"]), ("F", 0.)): x = rng.multivariate_normal(am + sl * T4, C, 5000) @ T4 / 5; w = [word(v, e, o["s"]) for v in x]; res[nm] = {k: float(np.mean([y == k for y in w])) for k in ("CLIMB REPEATS", "NO CLIMB", "NOT SETTLED")}; P(f"[{f}] twin {nm} (climb {sl:.2f}, error {e:.2f}, 5000 draws): " + ", ".join(f"{k} {v:.2f}" for k, v in res[nm].items()))
            R["power"][f] = res; R[f"twins {f}"] = bool(res["C"]["CLIMB REPEATS"] > max(res["C"]["NO CLIMB"], res["C"]["NOT SETTLED"]) and res["F"]["CLIMB REPEATS"] <= .05)
        P(f"checks: { {k: v for k, v in R.items() if k != 'power'} }")
    if mode == "fresh": old, ct = J("old"), J("controls"); good = old["KA1"] and all(v for k, v in ct.items() if k != "power"); P(f"all checks passed beforehand: {good}"); R = report(Sky("fresh"), Sky("fresh", "3"), old, good)
    json.dump(R, open(os.path.join(HERE, f"fsk1_{mode}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"fsk1_{mode}.out"), "w").write("\n".join(OUT) + "\n")
