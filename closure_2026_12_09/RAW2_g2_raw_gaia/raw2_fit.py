#!/usr/bin/env python3
"""RAW2 fits: one run = one footing x one run id (primary, S*, F*, K*, MUTATE). Each run fits the G2 sample
(gamma_inf, kappa free, f_trip and alpha profiled) and P1 (gamma = 1 fixed, kappa_P1 free). Checkpointed: a run whose
json exists is skipped; SIGTERM exits cleanly between runs.

python3 -I -B raw2_fit.py <stage_A_nss0.npz> <footing> <run id> [<run id> ...]
"""
import json
import os
import signal
import sys
import time

import numpy as np
from scipy.optimize import minimize_scalar, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import raw2_lib as L  # noqa: E402

OUTD = os.path.join(HERE, "runs")
os.makedirs(OUTD, exist_ok=True)
K = 64
ALPHAS = [0.0, 0.5, 1.0, 1.5, 2.0]
GGRID = np.round(np.arange(0.85, 1.4501, 0.01), 4)
PRIMARY = dict(config="primary", perspective=True, gtable=False, zp=0.0, beta=0.0, infl=1.0, sig_rv=40.0,
               dlam=0.0, mass_scatter=0.05, kick=dict(mu=5.03, sig=2.28, th_res=0.7, cR=1.0), companions=True,
               chance=True, alpha_fixed=None, kappa_fixed=None, rv_screen=False, unbound=False, registered=False)
SWEEP = {
    "S1m": dict(beta=-0.15), "S1p": dict(beta=0.15), "S2a": dict(mass_scatter=0.0), "S2b": dict(mass_scatter=0.10),
    "S3": dict(infl=1.3), "S4m": dict(zp=-0.04), "S4p": dict(zp=0.04), "S5m": dict(dlam=-0.3), "S5p": dict(dlam=0.3),
    "S6a": dict(kick=dict(mu=4.0)), "S6b": dict(kick=dict(mu=6.0)), "S7": dict(kick=dict(sig=1.5)),
    "S8a": dict(kick=dict(th_res=0.4)), "S8b": dict(kick=dict(th_res=1.2)), "S9a": dict(kick=dict(cR=0.5)),
    "S9b": dict(kick=dict(cR=2.0)), "S11a": dict(sig_rv=20.0), "S11b": dict(sig_rv=60.0),
}
FLIP = {
    "F1": dict(perspective=False), "F2": dict(gtable=True), "F3": dict(companions=False), "F4": dict(chance=False),
    "F5": dict(alpha_fixed=1.0), "F6": dict(kappa_fixed="P1"), "F7": dict(config="F7"), "F8": dict(config="F8"),
    "F9": dict(config="F9"), "F10": dict(rv_screen=True), "F11": dict(unbound=True), "F12": dict(config="F12"),
    "F13": dict(config="F13"), "F14": dict(registered=True),
}
CONTROLS = {  # planted truths (FROZEN_CRITERIA 6)
    "K1": dict(gamma=1.0, alpha=1.2, f=0.25, chance=True),
    "K2": dict(gamma="anchor", alpha=1.2, f=0.25, chance=True),
    "K3": dict(gamma=1.0, alpha=1.8, f=0.5, chance=True),
    "K4": dict(gamma=1.0, alpha=1.2, f=0.0, chance=False),
    "MUTATE": dict(gamma=1.0, alpha=1.2, f=0.25, chance=True, fit_companions=False),
}
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.update(flag=True))


def settings(run):
    s = json.loads(json.dumps(PRIMARY))
    mod = SWEEP.get(run) or FLIP.get(run) or {}
    for k, v in mod.items():
        if k == "kick":
            s["kick"].update(v)
        else:
            s[k] = v
    if s["config"] == "F7":
        s["ruwe_cut"] = 1.2
    elif s["config"] == "F8":
        s["ruwe_cut"] = 2.0
    else:
        s["ruwe_cut"] = 1.4
    return s


# ---------------------------------------------------------------- data
class Data:
    def __init__(self, r0):
        Z = np.load(r0)
        self.S = {k: Z[k] for k in Z.files}
        self.B = dict(np.load(os.path.join(HERE, "work", "build.npz")))
        C = np.load(os.path.join(HERE, "work", "r1_corr.npz"))
        self.csid, self.c1, self.c2 = C["source_id"], C["parallax_pmra_corr"], C["parallax_pmdec_corr"]
        self.o = np.argsort(self.csid)

    def corr(self, idx):
        sid = self.S["source_id"][idx]
        p = np.searchsorted(self.csid, sid, sorter=self.o)
        p = np.clip(p, 0, len(self.csid) - 1)
        hit = self.csid[self.o[p]] == sid
        c1 = np.where(hit, self.c1[self.o[p]], 0.0)
        c2 = np.where(hit, self.c2[self.o[p]], 0.0)
        return c1, c2

    def registered_pairs(self):
        import csv
        rows = list(csv.DictReader(open(os.path.join(HERE, "..", "..", "dr4_push_2026_11_05", "DP3_release_day",
                                                     "release_2026_12_02", "wide_binaries_dr4.csv"))))
        s1 = np.array([int(r["source_id1"]) for r in rows])
        s2 = np.array([int(r["source_id2"]) for r in rows])
        o = np.argsort(self.S["source_id"])
        p1 = o[np.searchsorted(self.S["source_id"], s1, sorter=o)]
        p2 = o[np.searchsorted(self.S["source_id"], s2, sorter=o)]
        ok = (self.S["source_id"][p1] == s1) & (self.S["source_id"][p2] == s2)
        return p1[ok], p2[ok], int((~ok).sum())


def pair_set(D, s, footing):
    S = D.S
    cfg = s["config"]
    if s["registered"]:
        a, b, miss = D.registered_pairs()
    else:
        a, b, miss = D.B[f"{cfg}_a"], D.B[f"{cfg}_b"], 0
    Q = L.pair_quantities(S, a, b, perspective=s["perspective"], zp=s["zp"], beta=s["beta"], s_err_infl=s["infl"])
    keep = np.isfinite(Q["vt"]) & (Q["M"] > 0.464) & (Q["M"] < 4.31)
    if s["rv_screen"]:
        rv1, rv2 = S["radial_velocity"][a].astype(float), S["radial_velocity"][b].astype(float)
        erv = np.hypot(S["radial_velocity_error"][a], S["radial_velocity_error"][b]).astype(float)
        both = np.isfinite(rv1) & np.isfinite(rv2)
        keep &= ~(both & (np.abs(rv1 - rv2) > np.maximum(3 * erv, 3 * Q["vc"])))
    a, b = a[keep], b[keep]
    Q = {k: v[keep] for k, v in Q.items()}
    ca, cb = D.corr(a), D.corr(b)
    Cov = L.pair_cov(S, a, b, Q, corr=(ca[0], ca[1], cb[0], cb[1]), infl=s["infl"], sig_rv_sys=s["sig_rv"],
                     gtable=s["gtable"])
    Q["cov"] = Cov
    Q["splx1"] = S["parallax_error"][a].astype(float) * s["infl"]
    Q["splx2"] = S["parallax_error"][b].astype(float) * s["infl"]
    Q["y"] = L.G_SI * Q["M"] * L.MSUN / (Q["s_au"] * L.AU) ** 2 / L.A0[footing]
    Q["a"], Q["b"] = a, b
    return Q, miss


def chance_counts(D, s, footing, dom, shifts=range(8)):
    """Mean over shifted skies of counts per (y bin, v~ bin) for the domain (s range in AU)."""
    S = D.S
    cfg = "primary" if s["registered"] else s["config"]
    nyb, nv = len(L.EDGES) - 1, len(L.VT_EDGES) - 1
    tot = np.zeros((nyb, nv))
    for k in shifts:
        a, b = D.B[f"{cfg}_sh{k}_a"], D.B[f"{cfg}_sh{k}_b"]
        Q = L.pair_quantities(S, a, b, ra_b=D.B[f"{cfg}_sh{k}_ra"], dec_b=D.B[f"{cfg}_sh{k}_dec"],
                              perspective=s["perspective"], zp=s["zp"], beta=s["beta"], s_err_infl=s["infl"])
        y = L.G_SI * Q["M"] * L.MSUN / (Q["s_au"] * L.AU) ** 2 / L.A0[footing]
        m = (Q["s_au"] >= dom[0]) & (Q["s_au"] < dom[1]) & np.isfinite(Q["vt"])
        tot += hist_data(np.log10(y[m]), Q["vt"][m])
    return tot / len(list(shifts)), None


def chance_sample(D, s, footing, dom, k=8):
    S = D.S
    a, b = D.B[f"primary_sh{k}_a"], D.B[f"primary_sh{k}_b"]
    Q = L.pair_quantities(S, a, b, ra_b=D.B[f"primary_sh{k}_ra"], dec_b=D.B[f"primary_sh{k}_dec"])
    y = L.G_SI * Q["M"] * L.MSUN / (Q["s_au"] * L.AU) ** 2 / L.A0[footing]
    m = (Q["s_au"] >= dom[0]) & (Q["s_au"] < dom[1]) & np.isfinite(Q["vt"])
    return np.log10(y[m]), Q["vt"][m]


def ybin_of(logy):
    j = np.searchsorted(L.EDGES, logy, side="right") - 1
    return np.where((logy >= L.EDGES[0]) & (logy < L.EDGES[-1]), j, -1)


def hist_data(logy, vt):
    j = ybin_of(logy)
    m = (j >= 0) & (vt < L.VTMAX)
    nv = len(L.VT_EDGES) - 1
    i = np.minimum((vt[m] / 0.1).astype(int), nv - 1)
    return np.bincount(j[m] * nv + i, minlength=(len(L.EDGES) - 1) * nv).reshape(len(L.EDGES) - 1, nv).astype(float)


def subset(Q, m):
    return {k: (v[m] if isinstance(v, np.ndarray) and len(v) == len(m) else v) for k, v in Q.items()}


def lam_mle(s_kau, lo=2.0, hi=30.0):
    x = s_kau[(s_kau >= lo) & (s_kau < hi)]

    def nll(lam):
        if abs(lam - 1) < 1e-6:
            lam += 1e-6
        norm = (hi ** (1 - lam) - lo ** (1 - lam)) / (1 - lam)
        return lam * np.log(x).sum() + len(x) * np.log(norm)
    return float(minimize_scalar(nll, bounds=(0.0, 3.0), method="bounded").x)


# ---------------------------------------------------------------- fit
def profile_fit(P, Ts, N, C, footing, gamma_grid, kappa_fixed=None, use_comp=True, unbound=False, ybin=None):
    """Ts: dict alpha -> templates. Returns per-alpha profile over gamma_grid, and the best (kappa, f)."""
    nyb = len(L.EDGES) - 1
    Lc = L.chol2(P["cov"])
    res = {}
    for al, T in Ts.items():
        prof, kap, ff = [], [], []
        for g in gamma_grid:
            if STOP["flag"]:
                raise SystemExit("SIGTERM")
            cache = {}

            def inner(kp):
                br = (0, 1, 2) if unbound else ((0, 1) if use_comp else (0,))
                H = L.template_hists(P, T, g, kp, footing, Lc, ybin, nyb, branches=br, unbound_sig=1.0)
                if not use_comp and not unbound:
                    v = L.neg2lnL(N, C, H[0])
                    cache[kp] = (v, 0.0, 0.0)
                    return v
                if unbound:
                    H0, H1, H2 = H
                    fun = lambda x: L.neg2lnL(N, C, (1 - x[0] - x[1]) * H0 + x[0] * H1 + x[1] * H2) \
                        + (1e6 if x[0] + x[1] > 1 else 0.0)
                    best = min((minimize(fun, x0, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3))
                                for x0 in ([0.1, 0.05], [0.4, 0.1])), key=lambda r: r.fun)
                    x = np.clip(best.x, 0, 1)
                    cache[kp] = (best.fun, float(x[0]), float(x[1]))
                    return best.fun
                H0, H1 = H
                r = minimize_scalar(lambda f: L.neg2lnL(N, C, (1 - f) * H0 + f * H1), bounds=(0.0, 1.0),
                                    method="bounded", options=dict(xatol=1e-3))
                cache[kp] = (r.fun, float(r.x), 0.0)
                return r.fun
            if kappa_fixed is not None:
                v = inner(kappa_fixed)
                kb = kappa_fixed
            else:
                r = minimize_scalar(inner, bounds=(0.85, 1.20), method="bounded", options=dict(xatol=2e-3))
                kb = float(r.x)
                v = inner(kb)
            prof.append(v)
            kap.append(kb)
            ff.append(cache[kb][1:])
        res[al] = dict(prof=np.array(prof), kappa=np.array(kap), f=np.array(ff))
    return res


def summarize(res, grid):
    als = list(res)
    P = np.array([res[a]["prof"] for a in als])
    prof = P.min(0)
    abest = np.array(als)[P.argmin(0)]
    i = int(np.argmin(prof))
    if 0 < i < len(grid) - 1:
        y0, y1, y2 = prof[i - 1], prof[i], prof[i + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den > 0 else 0.0
        ghat = float(grid[i] + np.clip(off, -1, 1) * (grid[1] - grid[0]))
    else:
        ghat = float(grid[i])
    d = prof - prof.min()
    # 1-sigma crossing by linear interpolation on each side
    lo, hi = grid[0], grid[-1]
    for j in range(i, 0, -1):
        if d[j - 1] >= 1.0:
            lo = grid[j - 1] + (1.0 - d[j - 1]) / (d[j] - d[j - 1]) * (grid[j] - grid[j - 1]) if d[j] != d[j - 1] else grid[j]
            break
    for j in range(i, len(grid) - 1):
        if d[j + 1] >= 1.0:
            hi = grid[j] + (1.0 - d[j]) / (d[j + 1] - d[j]) * (grid[j + 1] - grid[j]) if d[j + 1] != d[j] else grid[j]
            break
    ab = float(abest[i])
    return dict(gamma_hat=ghat, sigma_stat=float(0.5 * (hi - lo)), lo=float(lo), hi=float(hi), alpha=ab,
                kappa=float(res[ab]["kappa"][i]), f_trip=float(res[ab]["f"][i][0]), f_unbound=float(res[ab]["f"][i][1]),
                chi2_min=float(prof[i]), at_edge=bool(i in (0, len(grid) - 1)), profile=[float(x) for x in prof])


def run_one(D, footing, run, prim_cache):
    out_path = os.path.join(OUTD, f"{footing}_{run}.json")
    if os.path.exists(out_path):
        return
    t0 = time.time()
    ctrl = CONTROLS.get(run) or (dict(gamma=1.0, alpha=1.2, f=0.0, chance=True, p1=True) if run == "K5" else None)
    s = settings("primary" if ctrl else run)
    P_all, miss = pair_set(D, s, footing)
    s_kau = P_all["s_au"] / 1e3
    g2m = (P_all["s_au"] >= 2000) & (P_all["s_au"] < 30000)
    p1m = (P_all["s_au"] >= 1000) & (P_all["s_au"] < 2000)
    lam = lam_mle(s_kau[g2m & (P_all["vt"] < 1.5)]) + s["dlam"]
    kick = s["kick"]
    rng_seed = 20261209
    out = dict(run=run, footing=footing, settings=s, lam=lam, missing_registered=miss)
    alphas = [s["alpha_fixed"]] if s["alpha_fixed"] is not None else ALPHAS
    for sample, m, dom in (("G2", g2m, (2000, 30000)), ("P1", p1m, (1000, 2000))):
        if s["registered"] and sample == "P1":
            continue
        if run == "K5" and sample == "G2":
            continue
        P = subset(P_all, m)
        ybin = ybin_of(np.log10(P["y"]))
        ok = ybin >= 0
        P = subset(P, ok)
        ybin = ybin[ok]
        Ts = {}
        for al in alphas:
            rng = np.random.default_rng([rng_seed, int(al * 10), 1 if sample == "P1" else 0])
            Ts[al] = L.build_templates(P, al, lam, K, rng, kick=kick if s["companions"] or ctrl else None,
                                       mass_scatter=s["mass_scatter"], ruwe_cut=s["ruwe_cut"])
        if ctrl:
            # planted data from the SAME pairs, independent draws
            gt = L.ANCHOR[footing] if ctrl["gamma"] == "anchor" else ctrl["gamma"]
            rngp = np.random.default_rng([rng_seed, 777, 1 if sample == "P1" else 0])
            Tp = L.build_templates(P, ctrl["alpha"], lam, K, rngp, kick=kick, mass_scatter=s["mass_scatter"],
                                   ruwe_cut=s["ruwe_cut"])
            Lc = L.chol2(P["cov"])
            v0, w0 = L.mock_vt(P, Tp, gt, 1.0, footing, 0, Lc)
            v1, w1 = L.mock_vt(P, Tp, gt, 1.0, footing, 1, Lc)
            pick_k = rngp.uniform(0, 1, len(ybin)) < ctrl["f"]
            vt = np.full(len(ybin), np.nan)
            for i in range(len(ybin)):
                for vv, ww in ((v1, w1), (v0, w0)) if pick_k[i] else ((v0, w0),):
                    j = np.nonzero(ww[i])[0]
                    if len(j):
                        vt[i] = vv[i, j[0]]
                        break
            N = hist_data(np.log10(P["y"]), np.nan_to_num(vt, nan=99.0))
            if ctrl["chance"]:
                cy, cv = chance_sample(D, s, footing, dom)
                N += hist_data(cy, cv)
            C = chance_counts(D, s, footing, dom)[0] if ctrl["chance"] else np.zeros_like(N)
            use_comp = ctrl.get("fit_companions", True)
        else:
            N = hist_data(np.log10(P["y"]), P["vt"])
            C = chance_counts(D, s, footing, dom)[0] if s["chance"] else np.zeros_like(N)
            use_comp = s["companions"]
        kfix = None
        grid = GGRID
        if sample == "P1":
            grid = np.array([1.0])
        elif s["kappa_fixed"] == "P1":
            kfix = prim_cache["kappa_P1"]
        res = profile_fit(P, Ts, N, C, footing, grid, kappa_fixed=kfix, use_comp=use_comp, unbound=s["unbound"],
                          ybin=ybin)
        if sample == "P1":
            # kappa_P1 and its 1-sigma from a kappa profile at the best alpha / f
            best_al = min(res, key=lambda a: res[a]["prof"][0])
            kb = float(res[best_al]["kappa"][0])
            T = Ts[best_al]
            Lc = L.chol2(P["cov"])

            def kp_prof(kp):
                H0, H1 = L.template_hists(P, T, 1.0, kp, footing, Lc, ybin, len(L.EDGES) - 1,
                                          branches=(0, 1) if use_comp else (0, 0))
                r = minimize_scalar(lambda f: L.neg2lnL(N, C, (1 - f) * H0 + f * H1), bounds=(0, 1), method="bounded",
                                    options=dict(xatol=1e-3))
                return r.fun
            kk = np.round(np.arange(kb - 0.06, kb + 0.0601, 0.005), 4)
            pr = np.array([kp_prof(k) for k in kk])
            d = pr - pr.min()
            inside = kk[d <= 1.0]
            out["P1"] = dict(kappa_P1=kb, sigma_P1=float(0.5 * (inside.max() - inside.min())) if len(inside) else
                             np.nan, alpha=best_al, f_trip=float(res[best_al]["f"][0][0]), n_pairs=int(len(ybin)),
                             N_cells=float(N.sum()), chance_expected=float(C.sum()))
        else:
            sm = summarize(res, grid)
            sm.update(n_pairs=int(len(ybin)), N_cells=float(N.sum()), chance_expected=float(C.sum()),
                      per_alpha_min={str(a): float(res[a]["prof"].min()) for a in res})
            out["G2"] = sm
        print(f"[{footing} {run} {sample}] done {time.time()-t0:.0f}s", flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(out_path + ".tmp", "w"), indent=1)
    os.replace(out_path + ".tmp", out_path)


def main():
    r0, footing, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
    D = Data(r0)
    prim = {}
    pp = os.path.join(OUTD, f"{footing}_primary.json")
    if os.path.exists(pp):
        prim["kappa_P1"] = json.load(open(pp))["P1"]["kappa_P1"]
    for run in runs:
        if STOP["flag"]:
            break
        if run == "F6" and "kappa_P1" not in prim:
            print("F6 needs the primary first", flush=True)
            continue
        run_one(D, footing, run, prim)
        if run == "primary":
            prim["kappa_P1"] = json.load(open(pp))["P1"]["kappa_P1"]


if __name__ == "__main__":
    main()
