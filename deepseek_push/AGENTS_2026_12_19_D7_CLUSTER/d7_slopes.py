#!/usr/bin/env python3
"""D7 (cluster sign reversal) -- form-B a0_eff surface-brightness slope by environment.

Estimator: identical to R1/R3 (the record's form-B a0_eff):

    y = yN = gbar/a0,  R = gobs/g_B,  nu = (1 + sqrt(1 + 4/y))/2
    a0_eff/a0 = y * R * nu * (R * nu - 1)     (= (gobs^2 - gbar^2)/(gbar a0))

per galaxy, one point per rotation curve, then OLS of log10(a0_eff) on
log10(SBeff/[Lsun pc^-2]).

Note on footings: a0_eff is a data-only quantity; the two footings differ only in
the unit a0.  The script multiplies by a0 and checks that the two footings agree
to numerical precision, so the slopes below are footing-blind by construction and
no pooling of footings takes place.

Writes d7_results.json and prints the table used in D7_memo.md.
Information only; adopts nothing; moves no gate word.
"""
import csv
import json
import math
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip() or os.path.abspath(os.path.join(HERE, "..", ".."))
MST = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
MEM = os.path.join(HERE, "d7_membership.csv")
A0 = 9.360324825027975e-11
A0A = 1.1312035414413022e-10


def parse_master():
    out = {}
    for line in open(MST).read().splitlines():
        v = line.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(name=v[0], fD=int(v[4]), SBeff=float(v[10]), Q=int(v[17]),
                             D=float(v[2]))
        except ValueError:
            continue
    return out


def formb(y, R):
    nu = (1.0 + np.sqrt(1.0 + 4.0 / y)) / 2.0
    return y * R * nu * (R * nu - 1.0)


def ols(x, y, weights=None):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    if weights is None:
        XtX = np.linalg.inv(X.T @ X)
        b = XtX @ X.T @ y
        r = y - X @ b
        s2 = r @ r / (n - 2)
        se = np.sqrt(np.diag(XtX) * s2)
    else:
        W = np.diag(weights)
        XtX = np.linalg.inv(X.T @ W @ X)
        b = XtX @ X.T @ W @ y
        r = y - X @ b
        s2 = (r * weights @ r) / (n - 2)
        se = np.sqrt(np.diag(XtX) * s2)
    r2 = 1 - (r @ r) / np.sum((y - y.mean()) ** 2)
    return dict(slope=float(b[1]), se=float(se[1]), intercept=float(b[0]), r2=float(r2), n=int(n))


def boot(x, y, nboot=4000, seed=11):
    rng = np.random.default_rng(seed)
    n = len(x)
    out = []
    for _ in range(nboot):
        i = rng.integers(0, n, n)
        out.append(ols(x[i], y[i])["slope"])
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def theil(x, y):
    n = len(x)
    s = [(y[j] - y[i]) / (x[j] - x[i]) for i in range(n) for j in range(i + 1, n) if x[j] != x[i]]
    return float(np.median(s))


def load():
    mst = parse_master()
    d = json.load(open(DATA))
    can = [r for r in d["canonical"] if r["set"] == "SPARC"]
    alt = [r for r in d["alt"] if r["set"] == "SPARC"]
    mem = {r["name"]: r for r in csv.DictReader(open(MEM))}
    names = [r["name"] for r in can]
    ae_c = np.array([A0 * formb(r["yN"], r["R"]) for r in can])
    ae_a = np.array([A0A * formb(r["yN"], r["R"]) for r in alt])
    foot = float(np.max(np.abs(ae_c - ae_a) / ae_c))
    x = np.log10(np.array([mst[n]["SBeff"] for n in names]))
    y = np.log10(ae_c)
    q = np.array([mst[n]["Q"] for n in names])
    cls = np.array([mem[n]["env_class"] for n in names])
    return names, x, y, q, cls, foot


def main():
    names, x, y, q, cls, foot = load()
    res = {"estimator": "form-B a0_eff = gobs*(gobs-gbar)/gbar; slope = dlog10(a0_eff)/dlog10(SBeff)",
           "n_rows": len(names), "footing_max_rel_diff_a0eff": foot}

    def S(mask, label):
        mask = np.asarray(mask, bool)
        n = int(mask.sum())
        if n < 3:
            return dict(label=label, n=n, slope=None, se=None)
        f = ols(x[mask], y[mask])
        lo, hi = boot(x[mask], y[mask])
        f.update(label=label, boot95=[lo, hi], theil_sen=theil(x[mask], y[mask]),
                 sigma=float(f["slope"] / f["se"]),
                 sigma3_floor=float(3 * f["se"]))
        return f

    masks = {
        "all_153": np.ones(len(names), bool),
        "uma_cluster": cls == "uma_cluster",
        "uma_cluster_Q1": (cls == "uma_cluster") & (q == 1),
        "uma_complex": (cls == "uma_cluster") | (cls == "uma_cloud"),
        "virgo": cls == "virgo",
        "fornax": cls == "fornax",
        "a1367_outskirt": cls == "a1367_outskirt",
        "coma_outskirt": cls == "coma_outskirt",
        "cluster_outskirts": (cls == "a1367_outskirt") | (cls == "coma_outskirt"),
        "group": cls == "group",
        "group_Q1": (cls == "group") & (q == 1),
        "field": cls == "field",
        "field_Q1": (cls == "field") & (q == 1),
        "non_uma_fd4_only": cls != "uma_cluster",       # matches R1 'exclude UMa' (n=127)
        "non_uma": (cls != "uma_cluster") & (cls != "uma_cloud"),
        "non_uma_Q1": (cls != "uma_cluster") & (cls != "uma_cloud") & (q == 1),
        "dense_all": (cls == "uma_cluster") | (cls == "a1367_outskirt") | (cls == "coma_outskirt"),
    }
    res["subsamples"] = [S(m, k) for k, m in masks.items()]
    by = {r["label"]: r for r in res["subsamples"]}

    # --- SBeff-window control: same SBeff range, different environment ------
    lo, hi = float(x[masks["uma_cluster"]].min()), float(x[masks["uma_cluster"]].max())
    res["sbeff_window_control"] = dict(
        window_logSBeff=[lo, hi],
        field_in_window=S(masks["field"] & (x >= lo) & (x <= hi), "field_in_uma_window"),
        group_in_window=S(masks["group"] & (x >= lo) & (x <= hi), "group_in_uma_window"))

    # --- contrast: UMa slope minus everything else -------------------------
    a, b = by["uma_cluster"], by["non_uma"]
    dif = a["slope"] - b["slope"]
    ed = math.hypot(a["se"], b["se"])
    res["contrast_uma_minus_nonuma"] = dict(diff=float(dif), se=float(ed), sigma=float(dif / ed))

    # --- joint model: common slope + UMa level offset ----------------------
    def joint(dum, extra=None, sub=None):
        xx, yy = (x, y) if sub is None else (x[sub], y[sub])
        cols = [np.ones(len(xx)), xx, dum if sub is None else dum[sub]]
        if extra is not None:
            cols.append(extra if sub is None else extra[sub])
        X = np.column_stack(cols)
        bb, *_ = np.linalg.lstsq(X, yy, rcond=None)
        r = yy - X @ bb
        s2 = r @ r / (len(yy) - X.shape[1])
        cov = np.linalg.inv(X.T @ X) * s2
        return bb, np.sqrt(np.diag(cov))

    dum = (cls == "uma_cluster").astype(float)
    bb, ss = joint(dum)
    res["joint_common_slope_with_uma_offset"] = dict(
        slope=float(bb[1]), se_slope=float(ss[1]), uma_offset_dex=float(bb[2]), se_uma=float(ss[2]),
        sigma_offset=float(bb[2] / ss[2]))

    # --- leave-one-out inside UMa -----------------------------------------
    loo = []
    uma = np.where(dum == 1)[0]
    for i in uma:
        m = np.ones(len(names), bool)
        m[i] = False
        loo.append((names[i], float(ols(x[m & (dum == 1)], y[m & (dum == 1)])["slope"])))
    loo.sort(key=lambda t: t[1])
    res["uma_leave_one_out"] = dict(min=loo[0], max=loo[-1],
                                    top=[(n, round(s, 4)) for n, s in loo[:3] + loo[-3:]])

    # --- permutation: how unusual is the UMa slope among random 26-subsets --
    rng = np.random.default_rng(7)
    obs = by["uma_cluster"]["slope"]
    cnt = 0
    N = 20000
    for _ in range(N):
        i = rng.choice(len(names), len(uma), replace=False)
        m = np.zeros(len(names), bool)
        m[i] = True
        if ols(x[m], y[m])["slope"] <= obs:
            cnt += 1
    res["uma_permutation"] = dict(p_slope_le_obs=cnt / N, n_draws=N)

    # --- what n would a 3-sigma reversal need, at the UMa slope/scatter -----
    s0, se0 = by["uma_cluster"]["slope"], by["uma_cluster"]["se"]
    res["replication_power"] = dict(
        uma_slope=s0, uma_se=se0, uma_sigma=s0 / se0,
        drei_sigma_floor_at_n26=3 * se0,
        n_required_for_3sigma=float(len(uma) * (3 * se0 / abs(s0)) ** 2))

    json.dump(res, open(os.path.join(HERE, "d7_results.json"), "w"), indent=1)

    # per-galaxy product
    with open(os.path.join(HERE, "d7_pergalaxy.csv"), "w") as fh:
        fh.write("name,env_class,Q,log10_SBeff,log10_a0eff,a0_eff_m_s2\n")
        for i, n in enumerate(names):
            fh.write("%s,%s,%d,%.4f,%.4f,%.6e\n" % (n, cls[i], q[i], x[i], y[i], 10 ** y[i]))

    print("rows %d ; footing max rel diff of a0_eff %.1e" % (len(names), foot))
    print("%-18s %4s %9s %8s %7s %9s %s" % ("sample", "n", "slope", "se", "sig", "theil", "boot95"))
    for r in res["subsamples"]:
        if r["slope"] is None:
            print("%-18s %4d   (not computable)" % (r["label"], r["n"]))
            continue
        print("%-18s %4d %+9.4f %8.4f %+7.2f %+9.4f  [%+.3f,%+.3f]" % (
            r["label"], r["n"], r["slope"], r["se"], r["sigma"], r["theil_sen"],
            r["boot95"][0], r["boot95"][1]))
    print("contrast UMa - nonUMa: %+.4f +- %.4f (%+.2f sigma)" % (
        dif, ed, dif / ed))
    j = res["joint_common_slope_with_uma_offset"]
    print("joint common slope %.4f +- %.4f ; UMa offset %+.4f +- %.4f dex (%+.2f sigma)" % (
        j["slope"], j["se_slope"], j["uma_offset_dex"], j["se_uma"], j["sigma_offset"]))
    w = res["sbeff_window_control"]
    print("SBeff window [%.2f,%.2f]: field %+.4f+-%.4f (n=%d) ; group %+.4f+-%.4f (n=%d)" % (
        w["window_logSBeff"][0], w["window_logSBeff"][1],
        w["field_in_window"]["slope"], w["field_in_window"]["se"], w["field_in_window"]["n"],
        w["group_in_window"]["slope"], w["group_in_window"]["se"], w["group_in_window"]["n"]))
    print("UMa LOO slope range: %.4f (%s) .. %.4f (%s)" % (
        loo[0][1], loo[0][0], loo[-1][1], loo[-1][0]))
    print("permutation p(slope<=obs | random 26) = %.4f" % (cnt / N))
    print("3-sigma floor at n=26: %.3f ; n required for 3 sigma: %.0f" % (3 * se0, res["replication_power"]["n_required_for_3sigma"]))


if __name__ == "__main__":
    main()
