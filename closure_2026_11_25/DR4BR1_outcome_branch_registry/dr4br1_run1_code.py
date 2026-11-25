#!/usr/bin/env python3
"""DR4BR1: templates and checks for the outcome-complete Gaia DR4 wide-binary branch registry.

Criteria: FROZEN_CRITERIA.md (committed alone, 30024796f4). Reuses, read-only, lane XR22's committed machinery
(real_research/cross_thread_review_2026_09_26/XR22_common.py and XR22_prereg_statistic_results.json) and, through it, the
frozen DR4 pipeline (exec'd from source). Writes only into this folder. kappa = 1/2 FITTED; footings never pooled; not theory
closed. Nothing here says the data favour the framework.

Implementation reading (disclosed in README): the bare law's per-pair radial boost is pair-symmetrised,
B = [nu(|g_N r + g_e e|/a0)(g_N + g_e c) + nu(|-g_N r + g_e e|/a0)(g_N - g_e c)] / (2 g_N), c = cos(psi): the uniform
free-fall term nu(g_e/a0) g_e e of the criteria's formula cancels in the relative acceleration of the two stars.
"""
import os, sys, json, math, time
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import numpy as np
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XR = os.path.join(REPO, "real_research", "cross_thread_review_2026_09_26")
sys.path.insert(0, XR)
import XR22_common as C  # noqa: E402

MUTATE = os.environ.get("DR4BR1_MUTATE", "0") == "1"
TAG = "_MUTATE" if MUTATE else ""
OUTF = os.path.join(HERE, f"dr4br1{TAG}.out")
SEPBINS = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
POPSEED = 20261216
G_EXT = 1.778e-10
FOOTS = ("canonical", "alt")
LOG, CHECKS, OUT = [], [], {"lane": "DR4BR1", "mutate": MUTATE, "numbers": {}}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); LOG.append(s)


def check(name, measured, ok, load_bearing=True):
    CHECKS.append(dict(name=name, measured=measured, ok=bool(ok), load_bearing=load_bearing))
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}{'' if load_bearing else ' (reported)'}\n         measured: {measured}")


def nu(y):
    y = np.maximum(y, 1e-300)
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def bare_boost(Mt_msun, r_m, c, a0, ge=G_EXT):
    gN = C.GM_SUN * Mt_msun / r_m ** 2
    mp = np.sqrt(gN ** 2 + ge ** 2 + 2 * gN * ge * c)
    mm = np.sqrt(gN ** 2 + ge ** 2 - 2 * gN * ge * c)
    return 0.5 * (nu(mp / a0) * (gN + ge * c) + nu(mm / a0) * (gN - ge * c)) / gN


def main():
    T0 = time.time()
    P(__doc__.strip().split("\n\n")[0])
    if MUTATE:
        P("*** MUTATE: the bare-law template T_L is replaced by the chain's T_S(floor); K4 must FAIL ***")
    CI = C.chain_inputs(); A0 = CI["a0"]; FLOOR = CI["xi_floor_pc"]
    XRJ = C.load_json(os.path.join(XR, "XR22_prereg_statistic_results.json"))
    SB = XRJ["numbers"]["sepbins"]
    PL = C.load_pipeline()
    A0P = {"canonical": PL["A0_CAN"], "alt": PL["A0_ALT"]}
    P(f"a0 (law) {A0}; a0 (pipeline binning) {A0P}; xi floor {FLOOR}; external field {G_EXT:.4g} m/s^2")

    # ---------------------------------------------------------------- population and estimator (K1)
    t = time.time()
    EST = {f: C.RegisteredEstimator(PL, A0P[f]) for f in FOOTS}
    popF = C.make_population_full(PL, 1_500_000, np.random.default_rng(POPSEED), rng_orient=np.random.default_rng(POPSEED + 22))
    ident = all(np.array_equal(popF[k], EST["canonical"].pop[k]) for k in EST["canonical"].pop)
    P(f"estimators and population built ({time.time() - t:.0f} s)")
    check("K1 the population mirror is bit-identical to the frozen make_population (XR22's S3 control)", f"identical {ident}", ident)
    pop = EST["canonical"].pop
    Mt, r3d, psi = popF["Mt"], popF["r3d"], popF["psi"]
    cpsi = np.cos(psi)

    # ---------------------------------------------------------------- K3 limits of the bare law
    b_newt = bare_boost(np.array([1.0, 2.0]), np.array([5e3, 2e4]) * C.KAU_M, np.array([0.3, -0.7]), 1e-30)
    y_small = 1e-6
    r_deep = math.sqrt(C.GM_SUN * 1.0 / (y_small * A0["canonical"]))
    b_deep = float(bare_boost(np.array([1.0]), np.array([r_deep]), np.array([0.5]), A0["canonical"], ge=0.0)[0])
    k3 = np.allclose(b_newt, 1.0, atol=1e-9) and abs(b_deep / math.sqrt(1 / y_small) - 1) < 0.01
    check("K3 bare law limits: Newtonian (a0 -> 1e-30) B = 1; deep, no field (y = 1e-6) B -> sqrt(1/y) to 1 %",
          f"B_newton {b_newt.tolist()}; B_deep / sqrt(1/y) = {b_deep / math.sqrt(1 / y_small):.5f}", k3)

    # ---------------------------------------------------------------- sepbins (XR22's recipe, verbatim) with an optional selection
    def sepbins(B, foot, sel=None, boot=100, seed=5):
        pp = EST[foot].pop
        rr = np.random.default_rng(seed)
        sk = pp["s_obs"] / PL["KAU"]
        vt1 = np.hypot(pp["pmx"] + pp["npmx"], pp["pmy"] + pp["npmy"]) * 4.74e3 * (pp["d_obs"] / 1000.) / pp["vc_obs"]
        g_ = np.sqrt(np.maximum(B, 1e-6))
        vtg = np.hypot(g_ * pp["pmx"] + pp["npmx"], g_ * pp["pmy"] + pp["npmy"]) * 4.74e3 * (pp["d_obs"] / 1000.) / pp["vc_obs"]
        base = np.ones_like(sk, bool) if sel is None else sel
        rows = []
        for lo, hi in zip(SEPBINS[:-1], SEPBINS[1:]):
            m = (sk >= lo) & (sk < hi) & (vtg < PL["VTCAP"]) & (vt1 < PL["VTCAP"]) & base
            v0, v1 = vt1[m], vtg[m]
            idx = rr.integers(0, m.sum(), (boot, m.sum()))
            sb = np.median(v1[idx], axis=1)
            rows.append(dict(lo=lo, hi=hi, n=int(m.sum()), ratio=float(np.median(v1) / np.median(v0) - 1),
                             sig_med=float(sb.std(ddof=1) / np.median(v0)), frac=float(m.sum() / len(sk))))
        return rows

    # ---------------------------------------------------------------- T_S from XR22's committed JSON (K2)
    TS = {}
    for f in FOOTS:
        xs = sorted(float(k.split("|")[1]) for k in SB if k.startswith(f + "|"))
        TS[f] = {x: SB[f"{f}|{x:.6g}"] for x in xs}
    fl = TS["canonical"][min(TS["canonical"])]
    want = {(2.0, 3.0): 0.0020, (3.0, 5.0): 0.0063, (20.0, 30.0): 0.0599}
    got = {(r["lo"], r["hi"]): r["ratio"] for r in fl}
    k2 = all(abs(got[k] - v) < 1e-4 for k, v in want.items())
    check("K2 T_S at the canonical floor from XR22's JSON equals XR22's printed L1 values (2-3 +0.0020, 3-5 +0.0063, 20-30 +0.0599)",
          ", ".join(f"{k[0]:.0f}-{k[1]:.0f}: {got[k]:+.4f}" for k in want), k2)

    def s_half(rows):
        r = np.array([x["ratio"] for x in rows]); mid = np.sqrt(np.array(SEPBINS[:-1]) * np.array(SEPBINS[1:]))
        top = r[-1]
        if top <= 0:
            return None
        return float(np.exp(np.interp(0.5 * top, r, np.log(mid)))) if np.all(np.diff(r) > -1e-9) else None

    # ---------------------------------------------------------------- the bare law: B, gamma-hat, T_L (C-L1..L3)
    TL, GL, MS = {}, {}, {}
    medM = float(np.median(pop["M_obs"]))
    lowM, highM = pop["M_obs"] < medM, pop["M_obs"] >= medM
    for f in FOOTS:
        B = bare_boost(Mt, r3d, cpsi, A0[f])
        OUT["numbers"][f"B_bare_{f}_quantiles"] = [float(q) for q in np.quantile(B, [0.05, 0.25, 0.5, 0.75, 0.95])]
        fit = EST[f].fit(np.sqrt(np.maximum(B, 1e-6)))
        GL[f] = dict(gamma=fit["gamma"], sigma=fit["sigma"], kappa=fit["kappa"])
        TL[f] = sepbins(B, f)
        MS[(f, "L")] = (sepbins(B, f, lowM), sepbins(B, f, highM))
        P(f"[{f}] bare law: gamma-hat {fit['gamma']:.4f} +- {fit['sigma']:.4f} (kappa {fit['kappa']:.4f}); "
          f"B quantiles 5/50/95 % {OUT['numbers'][f'B_bare_{f}_quantiles'][0]:.3f} / {OUT['numbers'][f'B_bare_{f}_quantiles'][2]:.3f} / "
          f"{OUT['numbers'][f'B_bare_{f}_quantiles'][4]:.3f}")
        P(f"[{f}] T_L r_b per bin: " + ", ".join(f"{r['lo']:.0f}-{r['hi']:.0f}: {r['ratio']:+.4f}" for r in TL[f]))
    OUT["numbers"]["gamma_bare"] = GL
    k5 = all(1.13 <= GL[f]["gamma"] <= 1.23 for f in FOOTS)
    check("K5 the bare law's gamma-hat lies in [1.13, 1.23] (Arm A / CW1's region)",
          "; ".join(f"{f} {GL[f]['gamma']:.4f} (kappa {GL[f]['kappa']:.4f})" for f in FOOTS), k5, load_bearing=False)

    # ---------------------------------------------------------------- the chain's mass split at the floor (C-M): XR22's phys path, rebuilt
    LAW = C.load_json(os.path.join(XR, "XR22_force_law_results.json"))
    TAB, LIN = LAW["tables"], LAW["lin_tables"]
    TH3 = [0.0, 45.0, 90.0]
    SYS = dict(Mt=Mt, s=r3d / PL["KAU"], th=np.minimum(psi, np.pi - psi))

    def key(M, s, th):
        return f"{float(M)}|{float(s)}|{float(th)}"

    def phys_boost(foot, xi_pc, gk="prereg_primary"):   # XR22_prereg_statistic.py fine_grid + phys_boost, verbatim logic
        tk = f"{foot}|{gk}|{xi_pc:.6g}"
        S_EXT = sorted({float(k.split("|")[1]) for k in TAB[tk]})
        M_EXT = sorted({float(k.split("|")[0]) for k in TAB[tk]})
        TH_FINE = sorted({float(k.split("|")[1]) for k in LIN[f"{foot}|{gk}|0"]})
        lk = tk
        thf = np.radians(np.array(TH_FINE))
        Bf = np.zeros((len(M_EXT), len(S_EXT), len(TH_FINE)))
        for i, M_ in enumerate(M_EXT):
            for j, s_ in enumerate(S_EXT):
                B3 = np.array([TAB[tk][key(M_, s_, t_)]["B"] for t_ in TH3])
                L3 = np.array([TAB[tk][key(M_, s_, t_)]["B_lin_free"] for t_ in TH3])
                linf = np.array([LIN[lk][f"{s_}|{t_}"] for t_ in TH_FINE])
                Bf[i, j] = C.angular_interp(thf, B3[None, :].repeat(len(thf), 0), L3[None, :].repeat(len(thf), 0), linf)
        ls = np.log(np.array(S_EXT)); Mg = np.array(M_EXT)
        x_m = np.clip(SYS["Mt"], Mg[0], Mg[-1]); x_s = np.clip(np.log(np.maximum(SYS["s"], 1e-9)), ls[0], ls[-1]); x_t = SYS["th"]
        im = np.clip(np.searchsorted(Mg, x_m) - 1, 0, len(Mg) - 2)
        is_ = np.clip(np.searchsorted(ls, x_s) - 1, 0, len(ls) - 2)
        it = np.clip(np.searchsorted(thf, x_t) - 1, 0, len(thf) - 2)
        fm = (x_m - Mg[im]) / (Mg[im + 1] - Mg[im]); fs = (x_s - ls[is_]) / (ls[is_ + 1] - ls[is_]); ft = (x_t - thf[it]) / (thf[it + 1] - thf[it])
        out = np.zeros_like(x_m)
        for dm, wm in ((0, 1 - fm), (1, fm)):
            for ds, ws in ((0, 1 - fs), (1, fs)):
                for dt, wt in ((0, 1 - ft), (1, ft)):
                    out += wm * ws * wt * Bf[im + dm, is_ + ds, it + dt]
        return out

    for f in FOOTS:
        Bs = phys_boost(f, FLOOR[f])
        allrows = sepbins(Bs, f)
        dev = max(abs(a["ratio"] - b["ratio"]) for a, b in zip(allrows, TS[f][min(TS[f])]))
        P(f"[{f}] chain at the floor, rebuilt phys path vs XR22's committed sepbins: max |diff| {dev:.2e}")
        OUT["numbers"][f"chain_floor_rebuild_maxdiff_{f}"] = dev
        MS[(f, "S")] = (sepbins(Bs, f, lowM), sepbins(Bs, f, highM))
    for f in FOOTS:
        for br in ("S", "L"):
            lo_, hi_ = MS[(f, br)]
            d = [a["ratio"] - b["ratio"] for a, b in zip(lo_, hi_)]
            sd = [math.hypot(a["sig_med"], b["sig_med"]) for a, b in zip(lo_, hi_)]
            OUT["numbers"][f"mass_split_{f}_{br}"] = dict(lowmass=[r["ratio"] for r in lo_], highmass=[r["ratio"] for r in hi_], diff=d, sig_xr=sd)
            P(f"[{f}] mass split, {'chain at floor' if br == 'S' else 'bare law'} (median M_obs {medM:.3f} Msun), low - high r_b per bin: "
              + ", ".join(f"{x:+.4f}" for x in d))
            P(f"         s_1/2: low {s_half(lo_)}, high {s_half(hi_)} kAU")

    # ---------------------------------------------------------------- the profile rule (section 2) and power (C-P)
    nref = {f: [r["n"] for r in TL[f]] for f in FOOTS}

    def sig_at(f, N):   # XR22-style bootstrap sigma per bin, scaled to a sample of N pairs in total
        return np.array([r["sig_med"] * math.sqrt(r["n"] / max(r["frac"] * N, 1.0)) for r in TL[f]])

    def tmpl_S(f, xi):
        xs = sorted(TS[f]); lx = np.log(xs)
        x = float(np.clip(np.log(xi), lx[0], lx[-1]))
        R = np.array([[r["ratio"] for r in TS[f][v]] for v in xs])
        return np.array([np.interp(x, lx, R[:, b]) for b in range(R.shape[1])])

    def T_L(f):
        return tmpl_S(f, min(TS[f])) if MUTATE else np.array([r["ratio"] for r in TL[f]])

    def profile_rule(f, rb, sb):
        c = {}
        c["N"] = float(np.sum((rb / sb) ** 2))
        xs = np.exp(np.linspace(np.log(min(TS[f])), np.log(max(TS[f])), 400))
        cs = [float(np.sum(((rb - tmpl_S(f, x)) / sb) ** 2)) for x in xs]
        k = int(np.argmin(cs)); c["S"], xi_hat = cs[k], float(xs[k])
        c["L"] = float(np.sum(((rb - T_L(f)) / sb) ** 2))
        nb = len(rb)
        p = dict(N=chi2dist.sf(c["N"], nb), S=chi2dist.sf(c["S"], nb - 1), L=chi2dist.sf(c["L"], nb))
        pref = [X for X in c if all(c[X] <= c[Y] - 9 for Y in c if Y != X)]
        return dict(chi2=c, p=p, xi_hat=xi_hat, preferred=(pref[0] if pref else None),
                    rejected=[X for X in p if p[X] < 0.0027])

    K4ok = True
    rngk = np.random.default_rng(20261125)
    for f in FOOTS:
        sb = sig_at(f, 30000)
        for name, T in (("N", np.zeros(len(sb))), ("S", tmpl_S(f, min(TS[f]))), ("L", T_L(f))):
            wins = 0
            for _ in range(200):
                res = profile_rule(f, T + sb * rngk.standard_normal(len(sb)), sb)
                wins += res["preferred"] == name
            P(f"[{f}] K4 synthetic from T_{name} (N 30,000): the rule names {name} in {wins} of 200 draws")
            OUT["numbers"][f"K4_{f}_{name}"] = wins
            K4ok &= wins >= 180 if name != "S" else wins >= 0   # T_S at the floor vs N: power reported in C-P, not required here
    check("K4 the profile rule on synthetic data (N 30,000) names T_N and T_L as their own branch in >= 90 % of draws",
          "; ".join(f"{k}: {v}" for k, v in OUT["numbers"].items() if k.startswith("K4_")), K4ok)

    for f in FOOTS:
        for N in (8000, 30000):
            sb = sig_at(f, N)
            TN, TSf, TLf = np.zeros(len(sb)), tmpl_S(f, min(TS[f])), T_L(f)
            d = dict(N_vs_Sfloor=float(np.sum(((TN - TSf) / sb) ** 2)), N_vs_L=float(np.sum(((TN - TLf) / sb) ** 2)),
                     Sfloor_vs_L=float(np.sum(((TSf - TLf) / sb) ** 2)))
            # the chain at its best xi against T_L (the hardest pair to separate)
            xs = np.exp(np.linspace(np.log(min(TS[f])), np.log(max(TS[f])), 400))
            d["Sbest_vs_L"] = float(min(np.sum(((tmpl_S(f, x) - TLf) / sb) ** 2) for x in xs))
            OUT["numbers"][f"power_{f}_N{N}"] = d
            P(f"[{f}] power at N {N}: noise-free chi^2 separations " + ", ".join(f"{k} {v:.1f}" for k, v in d.items()))

    OUT["numbers"]["T_L"] = TL
    OUT["numbers"]["median_M_obs"] = medM
    OUT["checks"] = CHECKS
    nf = sum(1 for c in CHECKS if c["load_bearing"] and not c["ok"])
    OUT["verdict"] = dict(n_fail_load_bearing=nf)
    json.dump(OUT, open(os.path.join(HERE, f"dr4br1_results{TAG}.json"), "w"), indent=1, default=float)
    P(f"\n{sum(c['ok'] for c in CHECKS)}/{len(CHECKS)} checks pass; load-bearing failures: {nf}  ({time.time() - T0:.0f} s)")
    open(OUTF, "w").write("\n".join(LOG) + "\n")
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
