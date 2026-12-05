#!/usr/bin/env python3
"""LCT1 Part B: do SPARC residuals from the law correlate with galaxy properties beyond measurement errors?

Frozen: FROZEN_CRITERIA.md (77f1a671db) and DEPARTURES.md D2 (a59c306d5e). POST HOC and information only: changes no row
or gate word, adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.

Residuals per galaxy and footing (weighted mean of log10 g_obs - log10 g_pred over QX8's mask, QX8's weights):
  E0  form B: exact field (law + QX8's T) at Upsilon_disk 0.50 / bulge 0.70           PREDICTION given kappa
  A0  bare law: algebraic law (T = 0) at the same Upsilon                              PREDICTION given kappa
  EB  the grader (PD1's base): exact field at each galaxy's best Upsilon on QX8's grid FIT (one Upsilon per galaxy)
Statistic: Spearman rho, two-sided permutation p (20,000, seed 20261205); Holm at 0.05 over 33 tests per footing.
Known answers K1 (shuffled properties), K2 (planted 0.05 dex per sd), K3 (grader reproduces PD1's base rms).

Usage (repo root):  nice -n 17 python3 <this> [--mode real|K1|K2|all]   -> lct1_rar_residuals.out / .json
QX8 is imported read-only, with bytecode writing off so nothing is written outside this folder."""
import os, sys, io, math, json, contextlib, csv
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
QX8D = os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")
CFG393 = os.path.join(REPO, "campaign_fresh_gravity", "CFG393_group_catalogue_rar", "cfg393_match_table.csv")
sys.path.insert(0, QX8D)
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = _argv

A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}   # PD1's exact footing values
FOOTS = ("canonical", "alt")
LN10 = math.log(10.0)
SEED = 20261205
NPERM = 20000
UPS = Q8.UPS
I50 = int(np.where(UPS == 0.50)[0][0])
PD1_BASE = {"canonical": 0.05604648661757261, "alt": 0.055825899993940685}  # pd1.json P2_SPARC L0 all rms
PRINTED = {"canonical": 0.0563, "alt": 0.0558}                                # OWNER_DECISION_2026-11-09 line 25


def glaw(g, a0):
    g = np.asarray(g, float)
    return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))


def load():
    gals = Q8.load_sparc()
    lU, lN = np.log(UPS), np.log(Q8.NODES)
    pre = {}
    for f in FOOTS:
        pre[f] = []
        for i in range(len(gals)):
            T = np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"), allow_pickle=False)["T"]
            pre[f].append(np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])]))
    return gals, pre


def residuals(gals, pre, f):
    """Per galaxy: E0, A0, EB residuals, velocity-error term, best-U index, and grader sums for K3."""
    a0 = A0[f]; out = []; k3 = [0.0, 0.0]
    for q, Tf in zip(gals, pre[f]):
        OK, W = q["OK"], q["W"]
        lgl = np.log10(np.maximum(glaw(q["GB"], a0), 1e-300))
        lge = lgl + Tf
        lgo = np.log10(q["GO"])[:, None]
        rE = np.where(OK, lgo - lge, 0.0); rA = np.where(OK, lgo - lgl, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        ws = Wm.sum(0); wr2 = (Wm * rE * rE).sum(0)
        kb = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        k3[0] += wr2[kb]; k3[1] += ws[kb]
        rec = dict(name=q["name"], n50=int(OK[:, I50].sum()), kb=kb, U_best=float(UPS[kb]))
        for key, r, k in (("E0", rE, I50), ("A0", rA, I50), ("EB", rE, kb)):
            m = OK[:, k]
            rec[key] = float(np.sum(W[m] * r[m, k]) / np.sum(W[m])) if m.sum() >= 3 else float("nan")
        m = OK[:, I50]
        if m.sum() >= 3:
            w = W[m]; n = m.sum(); neff = w.sum() ** 2 / np.sum(w ** 2)
            rec["sig_v"] = float((2.0 / LN10) * math.sqrt(n / w.sum()) / math.sqrt(neff))
        else:
            rec["sig_v"] = float("nan")
        meta = q["meta"]
        sig_d = meta["eD"] / (meta["D"] * LN10) if meta["D"] > 0 else float("nan")
        inc = math.radians(meta["Inc"]); einc = math.radians(meta["eInc"])
        sig_i = 2.0 * einc / (math.tan(inc) * LN10) if 0 < inc < math.pi / 2 else (0.0 if abs(inc - math.pi / 2) < 1e-9 else float("nan"))
        rec["sig"] = float(math.sqrt(rec["sig_v"] ** 2 + sig_d ** 2 + sig_i ** 2))
        out.append(rec)
    return out, math.sqrt(k3[0] / k3[1])


def properties(gals):
    grp = {}
    with open(CFG393) as fh:
        for r in csv.DictReader(fh):
            grp[r["sparc_name"]] = r
    P = {k: [] for k in ("P1", "P2", "P3", "P4", "P5", "P6", "P7", "M1", "M2", "M3", "M4")}
    for q in gals:
        m = q["meta"]; nan = float("nan")
        P["P1"].append(math.log10(m["SBdisk"]) if m["SBdisk"] > 0 else nan)
        mg = 1.33 * m["MHI"]; ms = 0.5 * m["L36"]
        P["P2"].append(mg / (mg + ms) if (mg + ms) > 0 else nan)
        P["P3"].append(math.log10(m["Rdisk"]) if m["Rdisk"] > 0 else nan)
        P["P4"].append(math.log10(m["L36"]) if m["L36"] > 0 else nan)
        P["P5"].append(m["T"])
        g = grp.get(q["name"]); sat = nan; lmh = nan
        if g is not None and g["flag"] == "OK":
            try: lmh = float(g["logMh_lum"])
            except ValueError: lmh = nan
            if np.isfinite(lmh):
                if lmh < 12.5: sat = 0.0
                elif g["pgc"] != g["group_pgc1"]: sat = 1.0
        P["P6"].append(sat); P["P7"].append(lmh)
        P["M1"].append(m["Inc"]); P["M2"].append(math.log10(m["D"]) if m["D"] > 0 else nan)
        P["M3"].append(1.0 if int(round(m["fD"])) == 1 else 0.0); P["M4"].append(m["Q"])
    return {k: np.array(v, float) for k, v in P.items()}


def rank(x):
    o = np.argsort(x, kind="mergesort"); r = np.empty(len(x)); r[o] = np.arange(len(x))
    # average ties
    xs = x[o]; i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]: j += 1
        if j > i: r[o[i:j + 1]] = (i + j) / 2.0
        i = j + 1
    return r


def spearman_perm(x, y, rng):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    rx = rank(x[m]); ry = rank(y[m]); rx = (rx - rx.mean()) / rx.std(); ry = (ry - ry.mean()) / ry.std()
    rho = float(np.mean(rx * ry))
    perm = np.argsort(rng.random((NPERM, n)), axis=1)
    rp = (ry[perm] * rx[None, :]).mean(1)
    p = (1 + np.sum(np.abs(rp) >= abs(rho) - 1e-12)) / (1 + NPERM)
    return rho, float(p), n


def holm(ps, alpha=0.05):
    idx = np.argsort(ps); m = len(ps); sig = np.zeros(m, bool)
    for k, i in enumerate(idx):
        if ps[i] <= alpha / (m - k): sig[i] = True
        else: break
    return sig


def zscore_rank(x):
    m = np.isfinite(x); z = np.full(len(x), np.nan); r = rank(x[m]); z[m] = (r - r.mean()) / r.std() if r.std() > 0 else 0.0
    return z


def intrinsic(r, s_err, rng, nboot=1000):
    m = np.isfinite(r) & np.isfinite(s_err); r = r[m]; e = s_err[m]
    def nll(p, r, e):
        mu, ls = p; v = e ** 2 + math.exp(ls) ** 2
        return 0.5 * np.sum(np.log(v) + (r - mu) ** 2 / v)
    def fit(r, e):
        best = None
        for ls0 in (-5.0, -3.0, -2.0):
            o = minimize(nll, [np.median(r), ls0], args=(r, e), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
            if best is None or o.fun < best.fun: best = o
        return best.x[0], math.exp(best.x[1])
    mu, s = fit(r, e); bs = []
    for _ in range(nboot):
        i = rng.integers(0, len(r), len(r)); bs.append(fit(r[i], e[i])[1])
    lo, hi = np.percentile(bs, [16, 84])
    return dict(n=int(len(r)), mu=float(mu), s=float(s), s_lo=float(lo), s_hi=float(hi), median_sig=float(np.median(e)),
                rms=float(np.std(r)))


PHYS = ("P1", "P2", "P3", "P4", "P5", "P6", "P7"); MEAS = ("M1", "M2", "M3", "M4"); RES = ("E0", "A0", "EB")
NAMES = dict(P1="log SBdisk", P2="gas fraction", P3="log Rdisk", P4="log L36", P5="Hubble type", P6="satellite vs field",
             P7="group log M_h", M1="inclination", M2="log D", M3="Hubble-flow distance", M4="quality flag")


def family(R, P, rng, plant=None):
    rows = []
    for k in PHYS + MEAS:
        for res in RES:
            y = R[res].copy()
            if plant is not None and plant[0] == k: y = y + plant[1] * zscore_rank(P[k])
            rho, p, n = spearman_perm(P[k], y, rng)
            rows.append(dict(prop=k, res=res, rho=rho, p=p, n=n))
    sig = holm(np.array([r["p"] for r in rows]))
    for r, s in zip(rows, sig): r["holm"] = bool(s)
    return rows


def main():
    mode = sys.argv[sys.argv.index("--mode") + 1] if "--mode" in sys.argv else "all"
    gals, pre = load(); P = properties(gals); L = []; J = dict(n_files=len(gals))
    def say(s): L.append(s); print(s, flush=True)
    say("LCT1 Part B: SPARC residuals vs galaxy properties (POST HOC, information only). kappa = 1/2 FITTED; footings never pooled.")
    say(f"galaxies loaded by QX8's loader: {len(gals)}")
    for f in FOOTS:
        rng = np.random.default_rng(SEED)
        recs, rms = residuals(gals, pre, f)
        R = {k: np.array([r[k] for r in recs]) for k in RES}
        sig = np.array([r["sig"] for r in recs])
        keep = np.isfinite(R["E0"]) & np.isfinite(R["A0"]) & np.isfinite(R["EB"])
        for k in RES: R[k] = np.where(keep, R[k], np.nan)
        J[f] = dict(n_sample=int(keep.sum()), K3=dict(rms=rms, pd1_base=PD1_BASE[f], printed=PRINTED[f],
                    pass_=bool(abs(rms - PD1_BASE[f]) <= 5e-4 and abs(rms - PRINTED[f]) <= 5e-4)))
        say(f"[{f}] sample {keep.sum()} galaxies; K3 grader rms {rms:.5f} vs PD1 base {PD1_BASE[f]:.5f} / printed {PRINTED[f]}: "
            f"{'PASS' if J[f]['K3']['pass_'] else 'FAIL'}")
        say(f"[{f}] property coverage in sample: " + ", ".join(f"{k} {int(np.sum(np.isfinite(P[k]) & keep))}" for k in PHYS + MEAS))
        if mode in ("K1", "all"):
            rs = np.random.default_rng(SEED + 1)
            Ps = {k: P[k][rs.permutation(len(P[k]))] for k in P}
            rows = family(R, Ps, rng)
            nh = sum(r["holm"] for r in rows)
            J[f]["K1"] = dict(n_holm=nh, min_p=min(r["p"] for r in rows), pass_=nh == 0)
            say(f"[{f}] K1 shuffled properties: Holm-significant {nh} of {len(rows)} (min p {J[f]['K1']['min_p']:.4f}): {'PASS' if nh == 0 else 'FAIL'}")
        if mode in ("K2", "all"):
            k2 = {}
            for k in PHYS + MEAS:
                for res in ("E0", "A0"):
                    y = R[res] + 0.05 * zscore_rank(P[k])
                    rho, p, n = spearman_perm(P[k], y, rng)
                    k2[f"{k}_{res}"] = dict(rho=rho, p=p, n=n, recovered=bool(p < 0.05))
            J[f]["K2"] = k2
            say(f"[{f}] K2 planted 0.05 dex per sd, E0: " + ", ".join(f"{k} p {k2[k + '_E0']['p']:.4f}{'' if k2[k + '_E0']['recovered'] else ' NOT RECOVERED'}" for k in PHYS + MEAS))
        if mode in ("real", "all"):
            rows = family(R, P, rng)
            J[f]["tests"] = rows
            say(f"[{f}] family {len(rows)} tests; Holm at 0.05")
            for r in rows:
                say(f"   {r['prop']:3s} {NAMES[r['prop']]:22s} {r['res']}  n {r['n']:3d}  rho {r['rho']:+.3f}  p {r['p']:.4f}{'  HOLM' if r['holm'] else ''}")
            ints = {res: intrinsic(R[res], sig, np.random.default_rng(SEED + 2)) for res in RES}
            J[f]["intrinsic"] = ints
            for res in RES:
                d = ints[res]
                say(f"[{f}] intrinsic scatter {res}: n {d['n']}, mean {d['mu']:+.4f}, s {d['s']:.4f} [68 %: {d['s_lo']:.4f}, {d['s_hi']:.4f}], "
                    f"median sigma_i {d['median_sig']:.4f}, rms {d['rms']:.4f}")
            # P6 sign: medians
            for res in ("E0", "A0"):
                s1 = R[res][(P["P6"] == 1) & keep]; s0 = R[res][(P["P6"] == 0) & keep]
                J[f][f"P6_{res}"] = dict(n_sat=int(len(s1)), n_field=int(len(s0)), med_sat=float(np.median(s1)), med_field=float(np.median(s0)),
                                        diff=float(np.median(s1) - np.median(s0)))
                say(f"[{f}] P6 {res}: satellites n {len(s1)} median {np.median(s1):+.4f}; field n {len(s0)} median {np.median(s0):+.4f}; "
                    f"difference {np.median(s1) - np.median(s0):+.4f}")
            # sensitivity: Q <= 2 and Inc >= 30
            cut = keep & (P["M4"] <= 2) & (P["M1"] >= 30)
            Rc = {k: np.where(cut, R[k], np.nan) for k in RES}
            rows_c = family(Rc, P, np.random.default_rng(SEED + 3))
            J[f]["sensitivity_Q2_inc30"] = rows_c
            say(f"[{f}] sensitivity (Q <= 2, Inc >= 30; no word): n {int(cut.sum())}; Holm-significant: "
                + (", ".join(f"{r['prop']}/{r['res']} rho {r['rho']:+.3f}" for r in rows_c if r["holm"]) or "none"))
        J[f]["per_galaxy"] = [dict(name=r["name"], E0=r["E0"], A0=r["A0"], EB=r["EB"], U_best=r["U_best"], sig=r["sig"]) for r in recs]
    tag = "" if mode == "all" else f"_{mode}"
    J["properties"] = {k: [None if not np.isfinite(v) else float(v) for v in P[k]] for k in P}
    open(os.path.join(HERE, f"lct1_rar_residuals{tag}.out"), "w").write("\n".join(L) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.\n")
    json.dump(J, open(os.path.join(HERE, f"lct1_rar_residuals{tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
