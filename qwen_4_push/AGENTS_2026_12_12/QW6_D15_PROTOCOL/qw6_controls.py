#!/usr/bin/env python3
"""QW6 controls: C1 known answer (frozen CFG943 A0), C2 generator identity, C3 veto calibration (DP2 A-D),
C4 determinism, C5 stored-sample statistics, C6 scale-boost anisotropy invariance, C7 degenerate input.
Each control must PASS.  MOCK only.
Run: python3 -B qw6_controls.py [--K 20]
"""
import sys
sys.dont_write_bytecode = True
import os, json, subprocess, argparse
import numpy as np
import qw6_common as C

OUT = []


def P(s=""):
    OUT.append(s); print(s, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=20)
    ap.add_argument("--pool", type=int, default=800_000)
    a = ap.parse_args()
    P("QW6 controls — each must PASS.  MOCK only.  kappa = 1/2 FITTED.")
    res = {}
    # C1 known answer
    P("")
    P("## C1 known answer: E0 on a pure-generator T_N f=0 sky, N = 30,000 (CFG943 A0 = 1.0037)")
    r = subprocess.run([sys.executable, "-B", os.path.join(C.HERE, "qw6_run.py"), "--stage", "known",
                        "--K", str(a.K), "--pool", str(a.pool), "--out", "blind_known.json"],
                       cwd=C.HERE, capture_output=True, text=True)
    if r.returncode != 0:
        P(r.stdout[-1500:]); P(r.stderr[-1500:]); res["C1"] = False
    else:
        d = json.load(open(os.path.join(C.HERE, "blind_known.json")))
        v = np.array([x["gamma"] for x in d["records"]])
        tol = max(3 * 0.0168 / np.sqrt(a.K), 0.005)
        ok = abs(v.mean() - 1.0037) <= tol
        res["C1"] = bool(ok)
        P(f"  mean {v.mean():.4f} +- {v.std(ddof=1)/np.sqrt(len(v)):.4f} (sd {v.std(ddof=1):.4f}) vs 1.0037, "
          f"tol {tol:.4f}: {'PASS' if ok else 'FAIL'}")
    # C2 generator identity
    P("")
    P("## C2 generator identity: the lane copy vs the frozen make_population on a shared seed")
    n = 5000
    w = C.W.make_population(n, np.random.default_rng(4242))
    g = C.gen_population(n, np.random.default_rng(4242))
    ok = True
    for k in w:
        same = np.array_equal(np.asarray(w[k]), np.asarray(g[k]))
        ok &= same
        if not same:
            P(f"  field {k}: MISMATCH")
    res["C2"] = bool(ok)
    P(f"  10 frozen fields byte-identical: {'PASS' if ok else 'FAIL'}")
    # matched mock for C3/C5
    stored = C.load_stored()
    pool, cand, cached = C.load_or_build_pool(a.pool, stored)
    rng = np.random.default_rng([2026, 1212, 7416, 0, 0, 0])
    idx = C.draw_from_lists(cand[0], cand[1], cand[2], np.arange(stored["N"]), rng)
    c = C.subset(pool, idx)
    # C3 veto calibration
    P("")
    P("## C3 veto calibration vs DP2 A-D Dphys (fractions of all pairs removed)")
    dp2 = {0.05: 0.026, 0.10: 0.051, 0.20: 0.102}
    ok3 = True
    for ft, ref in dp2.items():
        tp = C.triple_params(c, np.random.default_rng([2026, 1212, 7000, int(ft * 100)]))
        is_t = np.zeros(len(c["pmx"]), bool)
        is_t[np.random.default_rng([2026, 1212, 7001]).permutation(len(c["pmx"]))[:int(round(ft * len(c["pmx"])))]] = True
        S, det = C.epoch_signal(c, tp, is_t)
        rem = float(det.mean())
        good = abs(rem - ref) <= 0.01
        ok3 &= good
        P(f"  f {ft:.2f}: removed {rem:.4f} vs DP2 {ref:.3f} (tol 0.01): {'PASS' if good else 'FAIL'}")
    res["C3"] = bool(ok3)
    # C5 sample statistics
    P("")
    P("## C5 stored-sample statistics: mock vs stored deciles")
    ok5 = True
    for nm, mk, st_, tol, scale in (("s", c["s_obs"], stored["s"], 0.02, 1.0), ("M_tot", c["M_obs"], stored["Mt"], 0.10, 1.0),
                                    ("d", c["d_obs"], stored["d"], 0.10, 1.0)):
        q = np.arange(10, 100, 10)
        mq, sq = np.percentile(mk, q) / scale, np.percentile(st_, q) / scale
        rel = np.max(np.abs(mq / sq - 1))
        good = rel <= tol
        ok5 &= good
        P(f"  {nm:6s} deciles mock {np.round(mq,3).tolist()} vs stored {np.round(sq,3).tolist()}; "
          f"max rel {rel:.3f} (tol {tol}): {'PASS' if good else 'FAIL'}")
    res["C5"] = bool(ok5)
    # C6 scale-boost anisotropy invariance (model grid)
    P("")
    P("## C6 scale-boost invariance of A_b (model grid, f=0): A(gamma=1.1614) vs A(gamma=1.0)")
    z = C.load_model_grid()
    ok6 = True
    g0 = int(np.argmin(abs(z["Gnodes"] - 1.0))); g1 = int(np.argmin(abs(z["Gnodes"] - 1.1614)))
    for fi, foot in enumerate(C.FOOTINGS):
        d = z["A"][0, g1, fi, :] - z["A"][0, g0, fi, :]
        mx = float(np.nanmax(np.abs(d)))
        good = mx <= 0.003
        ok6 &= good
        P(f"  {foot:9s}: A(1.1614) {np.round(z['A'][0,g1,fi],4).tolist()}")
        P(f"  {foot:9s}: A(1.0)     {np.round(z['A'][0,g0,fi],4).tolist()}")
        P(f"  {foot:9s}: max|diff| {mx:.4f} (<= 0.003): {'PASS' if good else 'FAIL'}")
    res["C6"] = bool(ok6)
    # C4 determinism
    P("")
    P("## C4 determinism: one mock twice")
    model = {foot: C.interp_model_grid(z, fi) for fi, foot in enumerate(C.FOOTINGS)}
    rs = []
    for j in range(2):
        r1 = C.bin_stats  # noqa  (placeholder to keep the import used)
        # call the runner's one_mock through a subprocess-free import
        import qw6_run as R
        rec = R.one_mock(stored, pool, cand, [2026, 1212, 7416, 0, 1, 3], 7416, "canonical", "T_N", 0.05, model)
        rs.append((rec["gamma"], rec["f"], rec["sigma"]))
    ok4 = rs[0] == rs[1]
    res["C4"] = bool(ok4)
    P(f"  run1 {rs[0]}, run2 {rs[1]}: {'PASS' if ok4 else 'FAIL'}")
    # C7 degenerate input
    P("")
    P("## C7 degenerate input: an all-NaN bin set is rejected, not fitted")
    stat = dict(L=np.full(8, np.nan), A=np.full(8, np.nan), sL=np.full(8, np.nan), sA=np.full(8, np.nan),
                rho=np.zeros(8), cnt=np.zeros(8, int))
    Lf, Af, LEf, AEf = model["canonical"]
    fit = C.joint_fit(stat, Lf, Af, LEf, AEf)
    ok7 = (fit["ok"] is False)
    res["C7"] = bool(ok7)
    P(f"  joint_fit returns ok={fit['ok']} (must be False): {'PASS' if ok7 else 'FAIL'}")
    P("")
    P("CONTROLS: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in res.items()))
    allok = all(res.values())
    P(f"CONTROLS {'ALL PASS' if allok else 'FAILED — the lane is void'}")
    P("")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    os.makedirs(os.path.join(C.HERE, "twins"), exist_ok=True)
    json.dump(res, open(os.path.join(C.HERE, "twins/controls_results.json"), "w"), indent=1)
    open(os.path.join(C.HERE, "QW6_CONTROLS.out"), "w").write("\n".join(OUT) + "\n")
    raise SystemExit(0 if allok else 1)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
