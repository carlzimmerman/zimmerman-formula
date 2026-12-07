#!/usr/bin/env python3
"""QMD1: SPARC G10a / G10b on QUMOND's exact field. Criteria: QMD1_CRITERIA.md (4ee6008c2a), committed alone first.
QUMOND: lap Phi_N = 4 pi G rho; lap Phi = div[nu(|grad Phi_N|/a0) grad Phi_N], nu the standing law's.
Reuses QX8's grid, components and loader, QX4's finite-volume operator (aqual.py) and SPD1's grader, all read-only.
kappa = 1/2 FITTED; not theory closed. Footings never pooled.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/QMD1_qumond_sparc_exact_field/qmd1.py checks
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/QMD1_qumond_sparc_exact_field/qmd1.py solve --workers 4
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/QMD1_qumond_sparc_exact_field/qmd1.py grade [--mutate]
"""
import os, sys, json, time
import numpy as np
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "SPD1_sparc_primary_distances"))
import qx8 as Q8                                                   # noqa: E402  (read-only)
import spd1 as SP                                                  # noqa: E402  (read-only: grade_set, fmt, sline)
A = Q8.A
PARTS = os.path.join(HERE, "parts")
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
NODES = Q8.NODES


def nu_face(x, mu_one):
    """Face coefficient for the QUMOND source operator: the standing law's nu(|g_N|/a0); nu = 1 if mu_one."""
    if mu_one:
        return np.ones_like(x)
    x = np.maximum(x, 1e-30)
    return 0.5 + np.sqrt(0.25 + 1.0 / x)


def qumond(g, M, a0, lu=None, nu_one=False):
    """Returns (Phi, Phi_N). Two linear solves with the same Laplacian; the source operator uses nu on each face."""
    b = 4 * np.pi * A.G * M.ravel()
    if lu is None:
        lu = spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc())
    PhiN = lu.solve(b).reshape(g.nr, g.nt)
    old = A.mu_fn
    try:
        A.mu_fn = nu_face                                          # aqual.assemble looks mu_fn up at call time
        Snu = A.assemble(g, PhiN, a0, nu_one)
    finally:
        A.mu_fn = old
    Phi = lu.solve(Snu @ PhiN.ravel()).reshape(g.nr, g.nt)
    return Phi, PhiN


def qumond_T(q, g, comp, a0, U_list):
    R = q["R"]; lu = spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc())
    Ts, nneg = [], 0
    for U in U_list:
        M = comp["Mg"] + U * comp["Md"] + 1.4 * U * comp["Mb"]
        Phi, _ = qumond(g, M, a0, lu)
        gx = Q8.vc2(g, Phi, R) / R
        gN = (comp["v2"]["gas"] + U * comp["v2"]["disk"] + 1.4 * U * comp["v2"]["bul"]) / R
        ok = (gx > 0) & (gN > 0)
        Ts.append(np.where(ok, np.log10(np.where(ok, gx, 1.0) / np.where(ok, Q8.nu(gN / a0) * gN, 1.0)), 0.0))
        nneg += int((~ok).sum())
    return np.array(Ts), nneg


def solve_one(task):
    foot, gi, ladder = task
    out = os.path.join(PARTS, foot, f"{gi:03d}.npz")
    if os.path.exists(out):
        return out
    q = Q8.load_sparc()[gi]; a0 = A.a0_kpc(FOOT[foot]); t0 = time.time()
    g = Q8.grid_for(q, Q8.GRID); comp = Q8.components(q, g, Q8.Dep(g))
    T, nneg = qumond_T(q, g, comp, a0, NODES)
    rec = dict(T=T, nneg=nneg, dt=time.time() - t0)
    if ladder:
        gL = Q8.grid_for(q, Q8.LADDER); compL = Q8.components(q, gL, Q8.Dep(gL))
        rec["T_ladder"] = qumond_T(q, gL, compL, a0, NODES)[0]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.savez(out + ".tmp.npz", **{k: np.asarray(v) for k, v in rec.items()}); os.replace(out + ".tmp.npz", out)
    return out


def checks():
    a0c = A.a0_kpc(FOOT["canonical"]); g = A.Grid(0.01, 3000.0, *Q8.GRID, p=2.0)
    Mp, bp = 1e9, 1.0
    rho_pl = lambda R, z: 3 * Mp / (4 * np.pi * bp ** 3) * (1 + (R * R + z * z) / bp ** 2) ** -2.5
    Mpl = g.deposit(rho_pl)
    Phi1, PhiN = qumond(g, Mpl, a0c, nu_one=True)
    kq1 = float(np.max(np.abs(Phi1 - PhiN)) / np.max(np.abs(PhiN)))
    Phi, _ = qumond(g, Mpl, a0c)
    r = np.array([1.0, 3.0, 10.0, 30.0]); gN = A.G * Mp * r / (r * r + bp * bp) ** 1.5
    kq2 = float(np.max(np.abs(A.radial_g(g, Phi, r, g.nt // 2) / (Q8.nu(gN / a0c) * gN) - 1)))
    Mk, ak = 1e9, 2.0; hk = 0.02 * ak
    rho_kz = lambda R, z: Mk * ak / (2 * np.pi * (R * R + ak * ak) ** 1.5) * np.exp(-0.5 * (z / hk) ** 2) / (np.sqrt(2 * np.pi) * hk)
    PhiK, _ = qumond(g, g.deposit(rho_kz), a0c)
    r2 = np.array([1.0, 2.0, 4.0, 8.0, 16.0])
    gR = A.G * Mk * r2 / (r2 * r2 + ak * ak) ** 1.5; gmag = A.G * Mk / (r2 * r2 + ak * ak)
    kq3 = float(np.max(np.abs(A.midplane_vc(g, PhiK, r2) / np.sqrt(Q8.nu(gmag / a0c) * gR * r2) - 1)))
    # the AQUAL solver on the same Kuzmin disc, for the record (QX8's KA3 value)
    PhiA, _, _ = A.solve(g, g.deposit(rho_kz), a0c)
    ka3 = float(np.max(np.abs(A.midplane_vc(g, PhiA, r2) / np.sqrt(Q8.nu(gmag / a0c) * gR * r2) - 1)))
    res = dict(KQ1=kq1, KQ1_ok=kq1 <= 1e-10, KQ2=kq2, KQ2_ok=kq2 <= 1e-3, KQ3=kq3, KQ3_ok=kq3 <= 0.02, KA3_aqual_same_disc=ka3)
    for k, v in res.items():
        print(f"{k}: {v}", flush=True)
    json.dump(res, open(os.path.join(HERE, "qmd1_checks.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "qmd1_checks.out"), "w").write("\n".join(f"{k}: {v}" for k, v in res.items()) + "\n")
    return res


def run_solve(workers):
    from multiprocessing import Pool
    G = Q8.load_sparc(); n = len(G); sub = set(Q8.subset_idx(n))
    T = [(f, i, i in sub) for f in FOOT for i in range(n)]; T.sort(key=lambda t: -len(G[t[1]]["R"]))
    t0 = time.time()
    with Pool(workers) as p:
        for k, _ in enumerate(p.imap_unordered(solve_one, T), 1):
            if k % 10 == 0 or k == len(T):
                print(f"{k}/{len(T)} parts [{time.time() - t0:.0f} s]", flush=True)
    print("ALLDONE", flush=True)


def run_grade(mutate):
    tag = "_MUTATE" if mutate else ""
    OUT = []; P = lambda s="": (print(s, flush=True), OUT.append(str(s)))
    P(f"QMD1 SPARC on QUMOND's exact field{' -- MUTATE' if mutate else ''}. kappa = 1/2 FITTED; not theory closed; footings never pooled.")
    ck = json.load(open(os.path.join(HERE, "qmd1_checks.json")))
    G = Q8.load_sparc(); n = len(G); sub = Q8.subset_idx(n)
    q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))
    RES = dict(lane="QMD1", criteria="4ee6008c2a", mutate=mutate, checks=ck, footings={}); ok_all = True
    if not mutate:
        P(f"KQ1 Newton limit max rel |dPhi| {ck['KQ1']:.1e} (1e-10) -> {'PASS' if ck['KQ1_ok'] else 'FAIL'}")
        P(f"KQ2 Plummer max rel {ck['KQ2']:.2e} (1e-3) -> {'PASS' if ck['KQ2_ok'] else 'FAIL'}")
        P(f"KQ3 Kuzmin max rel {ck['KQ3']:.4f} (0.02) -> {'PASS' if ck['KQ3_ok'] else 'FAIL'}  [AQUAL same disc {ck['KA3_aqual_same_disc']:.4f}]")
    for foot, a0 in FOOT.items():
        F = {}; P(f"\n=== {foot} (a0 {a0:.4e})")
        TQ = [np.load(os.path.join(PARTS, foot, f"{i:03d}.npz"))["T"] for i in range(n)]
        TA = [np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"))["T"] for i in range(n)]
        if mutate:
            # M1: nu = 1 gives Phi = Phi_N exactly (KQ1), so the prediction is g_N: T = -log10 nu(g_N/a0) relative to the law
            TN = []
            for q, Tn in zip(G, TQ):
                gNn = np.array([(q["GB"][:, np.argmin(np.abs(Q8.UPS - U))]) for U in NODES])
                TN.append(-np.log10(Q8.nu(np.maximum(gNn, 1e-300) / a0)))           # GB is SI, as a0
            rN = SP.grade_set(G, TN, a0, range(n), False, np.random.default_rng(SP.SEED))
            m1 = not SP.sline(rN["S_ex"])
            rM = SP.grade_set(G, TQ, a0, range(n), True, np.random.default_rng(SP.SEED))
            m2 = abs(rM["t_ex"]) > SP.LINE_T
            P(f"M1 nu = 1 (Newton): rms {rN['S_ex']['rms']:.4f} @ U {rN['S_ex']['U_median']:.2f} -> {'BITES' if m1 else 'DOES NOT BITE'}")
            P(f"M2 planted g_obs x1.5 at Vflat<100: t {rM['t_ex']:+.3f} -> {'BITES' if m2 else 'DOES NOT BITE'}")
            F.update(M1=m1, M2=m2); ok_all &= m1 and m2; RES["footings"][foot] = F; continue
        # KQ5
        rA = SP.grade_set(G, TA, a0, range(n), False, np.random.default_rng(SP.SEED))
        kq5 = abs(rA["t_ex"] - q11["footings"][foot]["tilt_exact"]) <= 1e-9 and abs(rA["S_ex"]["rms"] - q11["footings"][foot]["S_exact"]["rms"]) <= 1e-9
        P(f"KQ5 grader on AQUAL parts: t {rA['t_ex']:+.6f}, S {rA['S_ex']['rms']:.6f} (QX11/QX8) -> {'PASS' if kq5 else 'FAIL'}")
        # KQ4
        d4 = [float(np.max(np.abs(np.load(os.path.join(PARTS, foot, f"{i:03d}.npz"))["T_ladder"] - TQ[i]))) for i in sub]
        kq4 = max(d4) <= 0.005
        P(f"KQ4 ladder 240x72 vs 160x48 on {len(sub)} galaxies: max |dT_Q| {max(d4):.4f} (0.005) -> {'PASS' if kq4 else 'FAIL'}")
        ok = ck["KQ1_ok"] and ck["KQ2_ok"] and ck["KQ3_ok"] and kq4 and kq5
        r = SP.grade_set(G, TQ, a0, range(n), False, np.random.default_rng(SP.SEED))
        P(SP.fmt("QUMOND, all 175", r)); P(SP.fmt("AQUAL (QX8 parts), all 175", rA))
        wa = "PASSES" if SP.sline(r["S_ex"]) else "FAILS"; wb = "PASSES" if abs(r["t_ex"]) <= SP.LINE_T else "FAILS"
        aa = "PASSES" if SP.sline(rA["S_ex"]) else "FAILS"; ab = "PASSES" if abs(rA["t_ex"]) <= SP.LINE_T else "FAILS"
        res_ = "RESOLVED" if r["sd_ex"] < SP.LINE_T / 2 else "NOT RESOLVED"
        if ok:
            P(f"  G10a ON QUMOND {wa} (AQUAL {aa}: {'SAME' if wa == aa else 'DIFFERENT'}); G10b ON QUMOND {wb}, {res_} (AQUAL {ab}: {'SAME' if wb == ab else 'DIFFERENT'})")
        else:
            P("  GRADER FAILED (a control failed): no word")
        # information: T by SB bin, U by Vflat bin
        i50 = int(np.where(Q8.UPS == 0.50)[0][0]); lU, lN = np.log(Q8.UPS), np.log(NODES)
        info = []
        for lo, hi in ((0, 50), (50, 200), (200, 1000), (1000, 1e9)):
            s = [k for k in range(n) if lo <= G[k]["SBd"][0] < hi]
            mq, ma = [], []
            for k in s:
                OK = G[k]["OK"][:, i50]
                if OK.any():
                    for TT, L in ((TQ[k], mq), (TA[k], ma)):
                        Tf = np.array([np.interp(np.log(0.5), lN, TT[:, j]) for j in range(TT.shape[1])])
                        L.append(float(np.min(Tf[OK])))
            info.append(dict(lo=lo, hi=hi, n=len(s), min_T_Q=float(np.median(mq)), min_T_A=float(np.median(ma))))
            P(f"  SBdisk(R_1) [{lo:g},{hi:g}): {len(s):3d} galaxies, median per-galaxy min T at U 0.5: QUMOND {np.median(mq):+.4f}, AQUAL {np.median(ma):+.4f}")
        F = dict(QUMOND=r, AQUAL=rA, KQ4=max(d4), KQ5=kq5, controls_ok=ok, G10a=wa, G10b=wb, resolved=res_, SB_bins=info)
        RES["footings"][foot] = F
    if mutate:
        RES["mutate_bites"] = ok_all; P(f"\nMUTATE overall: {'BITES' if ok_all else 'DOES NOT BITE'}")
    P("kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, f"qmd1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"qmd1{tag}.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "checks":
        checks()
    elif c == "solve":
        run_solve(int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4)
    else:
        run_grade("--mutate" in sys.argv)
