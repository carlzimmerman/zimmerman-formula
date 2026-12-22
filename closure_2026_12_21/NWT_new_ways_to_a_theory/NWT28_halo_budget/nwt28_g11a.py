#!/usr/bin/env python3
"""NWT28 G11a: KRR (line 73.68) and raw D7 (68.71) with M_200(M_b) from nwt28_budget.json, law on baryons only. Harness as nwt7_g11a.py loads it (FREECOLD's fc_model.py, read-only).
    nice -n 10 python3 -B nwt28_g11a.py  [MUTATE]  -> nwt28_g11a.json / .out / nwt28_vec.npz     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
S7 = os.path.join(HERE, "..", "NWT7_capped_cold", "nwt7_g11a.py"); t = open(S7).read()
exec(compile(t[:t.index("mode = sys.argv[1]")], os.path.abspath(__file__), "exec"))
J = json.load(open(os.path.join(HERE, "nwt28_budget.json"))); LB = np.array(J["lgMb"]); i0 = len(NS0["OUT"]); RES = dict(arms={}, edge={}, bins={}); VEC = {}
def ratio(b, Mb): return b if isinstance(b, float) else 10 ** float(np.interp(math.log10(Mb), LB, np.array(J["lgM200"][b]) - LB))
def M3_b(b, cf=1.0, lawon=True, gas=False):
    def M3(f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False):
        a0 = A0[f_]; M200 = ratio(b, Mb) * Mb; c, R200 = nfw_pars(M200, ZMOD); c = c * cf; mnc = float(m_nfw(c)); more = max(M200 / 6.41 - Mb, 0.0) if gas else 0.0
        def M(r):
            r = np.asarray(r, float); sh = m_nfw(np.minimum(r, R200) * c / R200) / mnc; src = Mb + more * sh
            return (law(src, r, a0) if lawon else src) + (M200 - Mb - more) * sh
        return M
    return M3
ARMS = [("law alone", None), ("(c) 6.41 M_b = LOWEST", (6.41,)), ("(c), concentration x 0.67", (6.41, 0.67)), ("(a) lowered, 2 sigma", ("rss",)), ("(a) lowered, concentration x 0.67", ("rss", 0.67)), ("(a) counting", ("a",)), ("(a), concentration x 0.67", ("a", 0.67)),
        ("(b) PD1", ("b",)), ("LOWEST from the table", ("low",)), ("ratio 8", (8.0,)), ("ratio 10", (10.0,)), ("ratio 15", (15.0,)), ("NEWTON + (c)", (6.41, 1.0, False)), ("NEWTON + (a) lowered, 2 sigma", ("rss", 1.0, False)), ("NEWTON + (a)", ("a", 1.0, False)), ("(a) + missing baryons as gas in the lump", ("a", 1.0, True, True))]
MUT = "MUTATE" in sys.argv[1:]                                           # budget (a) divided by 10: that arm alone, own output file
if MUT: J["lgM200"]["a10"] = (np.array(J["lgM200"]["a"]) - 1).tolist(); ARMS = [("MUTATE: (a) / 10", ("a10",))]
LAWREF = {"canonical": 127.03, "alt": 95.08}; REF = {"canonical": 199.11175882823207, "alt": 195.8266541520}
for f in FOOTS: gk = g_krr(vec(build(f, M3_BASE)))["chi2"]; check(f"K0|{f}", abs(gk / REF[f] - 1) <= 1e-9, f"{gk:.6f}", "form B's stored value, rel 1e-9")
for nm, a in ARMS:
    for f in FOOTS:
        m = vec(build(f, M3_arm("LAW") if a is None else M3_b(*a))); g = g_krr(m); gr = g_raw(m); VEC[f"{nm}|{f}"] = m
        RES["arms"].setdefault(nm, {})[f] = dict(krr=float(g["chi2"]), raw=float(gr["chi2"]), logA={q: g[q]["logA"] for q in GROUPS}, nsig={q: float(g[q]["nsig"]) for q in GROUPS})
        P(f"  {nm:42s} [{f:9s}] KRR {g['chi2']:9.2f} (law {g['chi2'] - LAWREF[f]:+9.2f}) raw {gr['chi2']:8.2f} | " + " ".join(f"{q} {g[q]['logA'] if g[q]['logA'] is not None else float('nan'):+.2f}" for q in GROUPS))
if MUT: json.dump(RES, open(os.path.join(HERE, "nwt28_g11a_MUTATE.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt28_g11a_MUTATE.out"), "w").write("\n".join(NS0["OUT"][i0:]) + "\n"); sys.exit(0)
for nm, vs in (("law alone", ((127.03, 84.61), (95.08, 85.09))), ("(c) 6.41 M_b = LOWEST", ((130.68, 70.56), (149.11, 70.39)))):
    for f, v in zip(FOOTS, vs): x = RES["arms"][nm][f]; check(f"{nm}|{f}", abs(x["krr"] - v[0]) < 0.02 and abs(x["raw"] - v[1]) < 0.02, f"{x['krr']:.3f}, {x['raw']:.3f} vs DCS1 {v}", "|d| < 0.02")
# ---- step 3: harness linear in enclosed mass, so budget (a)'s halo times s is law + s (a - law)
K = NS; IX = np.array(K["ALLIDX"]); d = np.array(K["dvec"]); COV = np.array(K["COV"]); from scipy.optimize import nnls
P("\nBudget (a)'s halo times s, all masses together, and lens bin by lens bin")
for f in FOOTS:
    m0 = VEC[f"law alone|{f}"]; dm = VEC[f"(a) counting|{f}"] - m0; W = np.linalg.inv(np.linalg.cholesky(COV[np.ix_(IX, IX)])); y, x = W @ (d - m0)[IX], W @ dm[IX]; A, Bq, C0 = float(x @ x), float(x @ y), float(y @ y); s0 = Bq / A
    chk = g_krr(m0 + 0.3 * dm)["chi2"]; check(f"quadratic|{f}", abs(chk - (C0 - 0.6 * Bq + 0.09 * A)) < 1e-6 * chk, f"{chk:.4f}", "harness = quadratic in s")
    top = lambda extra: (Bq + math.sqrt(max(Bq ** 2 + A * extra, 0))) / A
    RES["edge"][f] = dict(best=s0, chi2_best=C0 - Bq ** 2 / A, s_law=top(0.0), s_law9=top(9.0)); P(f"  [{f}] all: best s {s0:.3f} (chi2 {C0 - Bq ** 2 / A:.1f}); no worse than the law alone up to {top(0.0):.3f}; no worse by 9 up to {top(9.0):.3f}")
    Xb = np.zeros((len(IX), 4))
    for b in range(4):
        k = IX // 15 == b; Xb[k, b] = dm[IX][k]; Cb = np.linalg.inv(COV[np.ix_(IX[k], IX[k])]); r, e = (d - m0)[IX][k], dm[IX][k]; a_, b_, c_ = float(e @ Cb @ e), float(e @ Cb @ r), float(r @ Cb @ r); sb = max(b_ / a_, 0.0); sl = max(2 * b_ / a_, 0.0); s2 = sb + math.sqrt(max(4 / a_ - (sb - b_ / a_) ** 2 + (sb - b_ / a_) ** 2, 0))
        lgm = K["BINS"][b]["lmG_med"] + 0.095 + K["BINS"][b]["fe"] * 0.15; RES["bins"][f"{f}|{b + 1}"] = dict(lgMb=lgm, best=sb, s_law=sl, s_2sigma=s2, chi2_law=c_, chi2_best=c_ - 2 * sb * b_ + sb ** 2 * a_, chi2_full=c_ - 2 * b_ + a_)
        P(f"  [{f}] lens bin {b + 1} (lg M_b {lgm:.2f}, budget {ratio('a', 10 ** lgm):.0f} M_b): chi2 law {c_:.1f}, best {c_ - 2 * sb * b_ + sb ** 2 * a_:.1f} at s {sb:.3f}, whole lump {c_ - 2 * b_ + a_:.1f}; s at most {sl:.3f} (no worse than the law), {s2:.3f} (2 sigma) -> missing inside 300 kpc at least {100 * (1 - max(sl, s2)):.0f} per cent")
    sj, rn = nnls(W @ Xb, y); RES["edge"][f]["joint_bins"] = dict(s=sj.tolist(), chi2=rn ** 2); P(f"  [{f}] four free s together: {', '.join(f'{v:.3f}' for v in sj)}, chi2 {rn ** 2:.1f} (line 73.68)")
ok = all(v["pass_"] for v in NS0["CHECKS"].values()); RES["controls_ok"] = ok; P(f"controls: {'ALL PASS' if ok else 'SOME FAIL'}")
np.savez_compressed(os.path.join(HERE, "nwt28_vec.npz"), **{k.replace("/", "_"): v for k, v in VEC.items()}); json.dump(RES, open(os.path.join(HERE, "nwt28_g11a.json"), "w"), indent=0, default=float)
open(os.path.join(HERE, "nwt28_g11a.out"), "w").write("\n".join(NS0["OUT"][i0:]) + "\n"); sys.exit(0 if ok else 1)
