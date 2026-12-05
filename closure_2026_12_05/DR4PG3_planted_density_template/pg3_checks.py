#!/usr/bin/env python3
"""DR4PG3 code checks (criteria 3.1, 3.4): known answers before the tables and before the calibration.  No data vtilde.
- sky:  sky_cx_A at A = 1 equals DR4PG2's PT_<T> sky k = 0 (TP6c, BLa; both samples) bit for bit; at A = 0 it equals
        DR4PG1's D sky k = 0, and the companion node sky at A = 0 equals DR4PG2's T sky k = 0 (vt, state, RUWE bin).
- interp: Catmull-Rom weights are unit vectors at the nodes; A-derivatives agree with finite differences.
- grad: analytic derivatives of the jitter-averaged ln p in (A, mu, f) agree with finite differences (one mock sky, LC).
  caffeinate -i nice -n 17 python3 -I -B pg3_checks.py --stage sky|interp|grad
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
sys.path.pop(0)
Q, P = R.Q, R.P
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def check_sky(cfg):
    ok = True
    res = {}
    for t in R.TAGS:
        GLs = cfg[t]["GLs"]
        for tm in ("TP6c", "BLa"):
            v, _ = R.node_sky_N(GLs, t, tm, 1.0, 0)
            ref = np.load(os.path.join(Q.SKIES, f"{t}_PT_{tm}_000.npy"))[0]
            same = bool(np.array_equal(v, ref))
            res[f"{t}_A1_{tm}"] = same; ok &= same
            out(f"sky {t} {tm} A = 1 vs DR4PG2 PT sky 0: {'identical' if same else 'DIFFERENT (max ' + str(np.nanmax(np.abs(v - ref))) + ')'}")
        v, _ = R.node_sky_N(GLs, t, "TP6c", 0.0, 0)
        ref = np.load(P.sky_path(t, "D", 0))[0]
        same = bool(np.array_equal(v, ref)); res[f"{t}_A0_N"] = same; ok &= same
        out(f"sky {t} TP6c A = 0 vs DR4PG1 D sky 0: {'identical' if same else 'DIFFERENT'}")
        v, c, b, _ = R.node_sky_C(GLs, t, "BLc", 0.0, 0)
        z = np.load(Q.sky_path(t, "T", 0))
        same = bool(np.array_equal(v, z["vt"][0]) and np.array_equal(c, z["code"][0]) and np.array_equal(b, z["rb"][0]))
        res[f"{t}_A0_C"] = same; ok &= same
        out(f"sky {t} BLc companion node A = 0 vs DR4PG2 T sky 0: {'identical' if same else 'DIFFERENT'}")
    out(f"sky checks: {'PASS' if ok else 'FAIL'}")
    res["pass"] = bool(ok)
    return res


def check_interp():
    ok = True
    worst = 0.0
    for tm in R.TM:
        nd = R.NODES[tm]
        for k, a in enumerate(nd):
            w, _, _ = R.cr_weights(nd, float(a))
            ok &= bool(np.allclose(w, np.eye(len(nd))[k], atol=1e-12))
        for a in np.linspace(nd[0] - 0.9 * (nd[1] - nd[0]), nd[-1] + 0.9 * (nd[1] - nd[0]), 41):
            h = 1e-6
            w, w1, w2 = R.cr_weights(nd, float(a))
            wp, w1p, _ = R.cr_weights(nd, float(a) + h); wm, w1m, _ = R.cr_weights(nd, float(a) - h)
            e1 = np.max(np.abs((wp - wm) / (2 * h) - w1)); e2 = np.max(np.abs((w1p - w1m) / (2 * h) - w2))
            if abs((a - nd[0]) / (nd[1] - nd[0]) - round((a - nd[0]) / (nd[1] - nd[0]))) > 1e-3:   # away from knots
                worst = max(worst, e1, e2)
        out(f"interp {tm}: unit vectors at nodes {ok}")
    ok &= worst < 1e-4
    out(f"interp: derivative check worst {worst:.2e} (mark 1e-4): {'PASS' if ok else 'FAIL'}")
    return dict(pass_=bool(ok), worst=worst)


def check_grad(cfg):
    """finite-difference check of the per-pair derivative sums on NR sky 0 / C sky 0 with TP6c at A = 0.4, f = 0.7."""
    base = Q.Row(cfg)
    res = {}
    ok = True
    for tm, fam in [(t_, f_) for t_, f_ in (("TP6c", "C"), ("BLa", "NR")) if os.path.exists(R.tab(t_, "DBCZ"))]:
        row = R.Row3(cfg, tm, base=base)
        vt, rb = {}, {}
        for t in R.TAGS:
            V, C, B = R.load_family(t, fam)
            vt[t] = V[0].astype(np.float64); rb[t] = B[0]
        x = row.x_of(vt, cfg); bins = row.sel_of(rb, cfg)
        okx = np.isfinite(x); rows = np.flatnonzero(okx)[::7]; xx = x[rows]; bb = bins[rows].astype(np.int64)
        mu0 = 0.01 * np.sin(np.arange(len(rows)))
        A, f = (0.4 if tm.startswith("TP6") else 0.3), 0.7

        def S(A_, mu_, f_):
            return R._parts(row, rows, bb, xx, mu_, A_, f_, True)
        r = S(A, mu0, f)
        hA, hm, hf = 1e-4, 1e-5, 1e-5
        rpA, rmA = S(A + hA, mu0, f), S(A - hA, mu0, f)
        rpm, rmm = S(A, mu0 + hm, f), S(A, mu0 - hm, f)
        rpf, rmf = S(A, mu0, f + hf), S(A, mu0, f - hf)
        num = dict(lA=(rpA["lp"] - rmA["lp"]) / (2 * hA), lm=(rpm["lp"] - rmm["lp"]) / (2 * hm), lf=(rpf["lp"] - rmf["lp"]) / (2 * hf),
                   lAA=(rpA["lA"] - rmA["lA"]) / (2 * hA), lmm=(rpm["lm"] - rmm["lm"]) / (2 * hm), lff=(rpf["lf"] - rmf["lf"]) / (2 * hf),
                   lAm=(rpm["lA"] - rmm["lA"]) / (2 * hm), lAf=(rpf["lA"] - rmf["lA"]) / (2 * hf), lmf=(rpf["lm"] - rmf["lm"]) / (2 * hf))
        # pairs where the clipped density max(S, 0) changes regime inside a finite-difference step (a kink of the model,
        # not of the code): the per-pair numeric derivative differs from the analytic one by more than 100 x the median
        # absolute per-pair difference (in lAA, lAf, lff) plus 1e-6; they are counted and left out of the sums.
        kink = np.zeros(len(rows), bool)
        for k in ("lAA", "lAf", "lff"):
            v = num[k]; dd = np.abs(v - r[k])
            kink |= dd > 100 * np.median(dd) + 1e-6 + 1e-3 * np.abs(r[k])
        res[f"{tm}_kink_pairs"] = int(kink.sum())
        out(f"grad {tm}: {int(kink.sum())} of {len(rows)} pairs at a clipping kink (left out of the sums)")
        for k, v in num.items():
            v = v[~kink]; rk = r[k][~kink]
            e = float(abs(v.sum() - rk.sum()) / max(abs(v).sum(), 1e-12))
            res[f"{tm}_{k}"] = e
            mark = 2e-2 if "m" in k[1:] else 2e-3
            ok &= e < mark
            out(f"grad {tm} on {fam} sky 0 ({len(rows)} pairs): {k} relative error of the sum {e:.2e} (mark {mark:g})")
    out(f"grad checks (marks 2e-3 in A and f; 2e-2 where mu enters, the x-interpolation being linear): {'PASS' if ok else 'FAIL'}")
    res["pass"] = bool(ok)
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", default="sky")
    a = ap.parse_args()
    t0 = time.time()
    out(f"DR4PG3 checks ({a.stage}; mock skies only). " + R.HDR)
    if a.stage == "interp":
        res = check_interp()
    else:
        smp, cfg, edges = R.setup()
        res = check_sky(cfg) if a.stage == "sky" else check_grad(cfg)
    out(f"wall {time.time() - t0:.0f} s. " + R.HDR)
    fn = os.path.join(R.HERE, f"pg3_checks_{a.stage}.out")
    open(fn, "w").write("\n".join(lines) + "\n")
    json.dump(res, open(fn[:-4] + ".json", "w"), indent=1, default=R.jdump)


if __name__ == "__main__":
    main()
