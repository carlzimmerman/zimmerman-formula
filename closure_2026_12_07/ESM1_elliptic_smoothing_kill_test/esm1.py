#!/usr/bin/env python3
"""ESM1: Neon's elliptic smoothing of g_N inside nu, on SPARC's exact thin-disc field. Criteria: ESM1_CRITERIA.md,
committed alone first. Form N: lap Phi_N = 4 pi G rho; (1 - l^2 lap) Phi_bar = Phi_N; lap Phi = div[nu(|grad Phi_bar|/a0)
grad Phi_N]. Form P (information): lap Phi = lap Phi_N + div[(nu(|grad Phi_bar|/a0) - 1) grad Phi_bar].
Reuses QX8's grid / components / loader, QX4's operator (aqual.py), QMD1's nu_face and SPD1's grader, all read-only.
kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/ESM1_elliptic_smoothing_kill_test/esm1.py checks
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/ESM1_elliptic_smoothing_kill_test/esm1.py solve --workers 2
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/ESM1_elliptic_smoothing_kill_test/esm1.py grade [--mutate]
"""
import os, sys, json, time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "SPD1_sparc_primary_distances"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "QMD1_qumond_sparc_exact_field"))
import qx8 as Q8                                                   # noqa: E402  (read-only)
import spd1 as SP                                                  # noqa: E402  (read-only: grade_set, fmt, sline)
import qmd1 as QM                                                  # noqa: E402  (read-only: nu_face, parts)
A = Q8.A
PARTS = os.path.join(HERE, "parts")
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
NODES = Q8.NODES
LS = [0.0, 0.2, 0.4, 0.7, 1.0, 1.5]
LINE_K = 0.020
U_K = 0.50
MUT_L, MUT_DIV = 0.7, 4.0


def volumes(g):
    dcos = np.cos(g.tf[:-1]) - np.cos(g.tf[1:])
    return (2 * np.pi / 3) * (g.rf[1:] ** 3 - g.rf[:-1] ** 3)[:, None] * dcos[None, :]


class Smoother:
    """(V - l^2 L) Phi_bar = V Phi_N with L the integrated Newton Laplacian of aqual.assemble (same boundaries)."""
    def __init__(self, g, L):
        self.g, self.L, self.V = g, L, volumes(g).ravel(); self.lu = {}

    def __call__(self, Phi, l):
        if l == 0:
            return Phi.copy()
        if l not in self.lu:
            self.lu[l] = spla.splu((sps.diags(self.V) - l * l * self.L).tocsc())
        return self.lu[l].solve(self.V * Phi.ravel()).reshape(Phi.shape)


def nu_div(div):
    def f(x, mu_one):
        return QM.nu_face(x / div, mu_one)
    return f


def face_op(g, Phi_arg, a0, fn, mu_one=False):
    """Face-flux operator with coefficient fn(|grad Phi_arg| / a0) on each face."""
    old = A.mu_fn
    try:
        A.mu_fn = fn
        return A.assemble(g, Phi_arg, a0, mu_one)
    finally:
        A.mu_fn = old


def esm_phi(g, lu, PhiN, Phib, a0, form="N", div=1.0):
    fn = nu_div(div)
    if form == "N":
        S = face_op(g, Phib, a0, fn)
        return lu.solve(S @ PhiN.ravel()).reshape(PhiN.shape)
    # form P: Phi = Phi_N + lap^-1 div[(nu - 1) grad Phi_bar]
    S = face_op(g, Phib, a0, fn); S1 = face_op(g, Phib, a0, fn, mu_one=True)
    return PhiN + lu.solve((S - S1) @ Phib.ravel()).reshape(PhiN.shape)


def T_of(q, comp, g, Phi, U, a0):
    R = q["R"]
    gx = Q8.vc2(g, Phi, R) / R
    gN = (comp["v2"]["gas"] + U * comp["v2"]["disk"] + 1.4 * U * comp["v2"]["bul"]) / R
    ok = (gx > 0) & (gN > 0)
    return np.where(ok, np.log10(np.where(ok, gx, 1.0) / np.where(ok, Q8.nu(gN / a0) * gN, 1.0)), 0.0), int((~ok).sum())


def galaxy_T(q, g, comp, ls, forms=("N", "P"), div=1.0):
    """Returns {(foot, form, l): T array (nodes x radii)} for every footing."""
    L = A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True)
    lu = spla.splu(L.tocsc()); sm = Smoother(g, L)
    b = lambda M: lu.solve(4 * np.pi * A.G * M.ravel()).reshape(g.nr, g.nt)
    Pc = {k: b(comp[k]) for k in ("Mg", "Md", "Mb")}
    out = {}; nneg = 0
    for l in ls:
        Pb = {k: sm(Pc[k], l) for k in Pc}
        for foot, a0si in FOOT.items():
            a0 = A.a0_kpc(a0si)
            for form in forms:
                if l == 0 and form == "P":
                    continue
                Ts = []
                for U in NODES:
                    PhiN = Pc["Mg"] + U * Pc["Md"] + 1.4 * U * Pc["Mb"]
                    Phib = Pb["Mg"] + U * Pb["Md"] + 1.4 * U * Pb["Mb"]
                    T, nn = T_of(q, comp, g, esm_phi(g, lu, PhiN, Phib, a0, form, div), U, a0)
                    Ts.append(T); nneg += nn
                out[(foot, form, l)] = np.array(Ts)
    return out, nneg


def key(foot, form, l):
    return f"{foot}|{form}|{l:.1f}"


def solve_one(task):
    gi, ladder = task
    out = os.path.join(PARTS, f"{gi:03d}.npz")
    if os.path.exists(out):
        return out
    q = Q8.load_sparc()[gi]; t0 = time.time()
    g = Q8.grid_for(q, Q8.GRID); comp = Q8.components(q, g, Q8.Dep(g))
    T, nneg = galaxy_T(q, g, comp, LS)
    rec = {key(*k): v for k, v in T.items()}; rec["nneg"] = nneg
    Tm, _ = galaxy_T(q, g, comp, [MUT_L], forms=("N",), div=MUT_DIV)
    rec.update({"MUT|" + key(*k): v for k, v in Tm.items()})
    if ladder:
        gL = Q8.grid_for(q, Q8.LADDER); compL = Q8.components(q, gL, Q8.Dep(gL))
        TL, _ = galaxy_T(q, gL, compL, LS, forms=("N",))
        rec.update({"LAD|" + key(*k): v for k, v in TL.items()})
    rec["dt"] = time.time() - t0
    os.makedirs(PARTS, exist_ok=True)
    np.savez(out + ".tmp.npz", **{k: np.asarray(v) for k, v in rec.items()}); os.replace(out + ".tmp.npz", out)
    return out


def run_solve(workers):
    from multiprocessing import Pool
    G = Q8.load_sparc(); n = len(G); sub = set(Q8.subset_idx(n))
    T = [(i, i in sub) for i in range(n)]; T.sort(key=lambda t: -(len(G[t[0]]["R"]) * (3 if t[1] else 1)))
    t0 = time.time()
    with Pool(workers) as p:
        for k, _ in enumerate(p.imap_unordered(solve_one, T), 1):
            if k % 10 == 0 or k == len(T):
                print(f"{k}/{len(T)} parts [{time.time() - t0:.0f} s]", flush=True)
    print("ALLDONE", flush=True)


# ------------------------------------------------------------------ controls KE2-KE4 and the sheet information
def checks():
    a0c = A.a0_kpc(FOOT["canonical"]); g = A.Grid(0.01, 3000.0, *Q8.GRID, p=2.0)
    L = A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True); lu = spla.splu(L.tocsc()); sm = Smoother(g, L)
    res = {}
    # KE2 manufactured solution: Phi_bar = Plummer potential, Phi_N = Phi_bar - l^2 4 pi G rho
    Mp, bp = 1e9, 1.0
    rc, tc = g.rc[:, None], g.tc[None, :]
    rr = np.broadcast_to(rc, (g.nr, g.nt))
    PhiP = -A.G * Mp / np.sqrt(rr ** 2 + bp ** 2)
    PhiP = PhiP + A.G * Mp / np.sqrt(g.rf[-1] ** 2 + bp ** 2)          # zero at r_max (only gradients enter)
    rhoP = 3 * Mp / (4 * np.pi * bp ** 3) * (1 + rr ** 2 / bp ** 2) ** -2.5
    r = np.array([0.5, 1.0, 3.0, 10.0]); gP = A.G * Mp * r / (r * r + bp * bp) ** 1.5
    e2 = []
    for l in (0.4, 1.0):
        Pb = sm(PhiP - l * l * 4 * np.pi * A.G * rhoP, l)
        for j in (g.nt - 1, g.nt // 2):
            e2.append(float(np.max(np.abs(A.radial_g(g, Pb, r, j) / gP - 1))))
    res["KE2"] = max(e2); res["KE2_ok"] = res["KE2"] <= 2e-3
    # KE3 / KE4 Kuzmin (QMD1 KQ3 set-up)
    Mk, ak = 1e9, 2.0; hk = 0.02 * ak
    rho_kz = lambda R, z: Mk * ak / (2 * np.pi * (R * R + ak * ak) ** 1.5) * np.exp(-0.5 * (z / hk) ** 2) / (np.sqrt(2 * np.pi) * hk)
    MK = g.deposit(rho_kz)
    PhiN = lu.solve(4 * np.pi * A.G * MK.ravel()).reshape(g.nr, g.nt)
    r2 = np.array([1.0, 2.0, 4.0, 8.0, 16.0])
    gR = A.G * Mk * r2 / (r2 * r2 + ak * ak) ** 1.5; gmag = A.G * Mk / (r2 * r2 + ak * ak)
    Phi0 = esm_phi(g, lu, PhiN, PhiN, a0c)
    res["KE3"] = float(np.max(np.abs(A.midplane_vc(g, Phi0, r2) / np.sqrt(Q8.nu(gmag / a0c) * gR * r2) - 1)))
    res["KE3_ok"] = res["KE3"] <= 0.02
    Pb1 = sm(PhiN, 1.0); Phi1 = esm_phi(g, lu, PhiN, Pb1, a0c)
    r4 = np.array([16.0, 32.0])
    res["KE4"] = float(np.max(np.abs(A.midplane_vc(g, Phi1, r4) / A.midplane_vc(g, Phi0, r4) - 1)))
    res["KE4_ok"] = res["KE4"] <= 0.005
    # information: |a_bar_z| / |g_Nz| on the Kuzmin disc at z = h, 3h above R = 2 kpc (theta faces near the plane)
    info = {}
    for l in LS[1:]:
        Pb = sm(PhiN, l); row = []
        for zz in (hk, 3 * hk):
            Rq = 2.0; rq = np.hypot(Rq, zz); tq = np.arccos(zz / rq)
            i = int(np.argmin(np.abs(g.rc - rq)))
            gzN = np.gradient(PhiN[i], g.tc) / g.rc[i]; gzB = np.gradient(Pb[i], g.tc) / g.rc[i]
            row.append(float(np.interp(tq, g.tc, gzB) / np.interp(tq, g.tc, gzN)))
        info[f"{l:.1f}"] = dict(z_h=row[0], z_3h=row[1], sheet_h=float(1 - np.exp(-hk / l)), sheet_3h=float(1 - np.exp(-3 * hk / l)))
    res["sheet_info"] = info
    for k, v in res.items():
        print(f"{k}: {v}", flush=True)
    json.dump(res, open(os.path.join(HERE, "esm1_checks.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "esm1_checks.out"), "w").write("\n".join(f"{k}: {v}" for k, v in res.items()) + "\n")
    return res


# ------------------------------------------------------------------ grading
def interp_U(T, U):
    lN = np.log(NODES)
    return np.array([np.interp(np.log(U), lN, T[:, j]) for j in range(T.shape[1])])


def subset_H(G):
    order = sorted(range(len(G)), key=lambda k: (-G[k]["meta"]["SBdisk"], G[k]["name"]))
    return sorted(order[:int(np.ceil(len(G) / 3))])


def kill_row(G, P, foot, l, H, tagT="N", pre=""):
    i50 = int(np.where(Q8.UPS == U_K)[0][0])
    pts, gal, per, bul = [], 0, [], []
    for k in H:
        q = G[k]; R = q["R"]; sel = (R < 1.5 * l) & q["OK"][:, i50]
        if not sel.any():
            continue
        d = 0.5 * (interp_U(P[k][pre + key(foot, tagT, l)], U_K) - interp_U(P[k][key(foot, "N", 0.0)], U_K))[sel]
        pts += list(d); gal += 1; per.append(float(np.median(d)))
    out = dict(n_pts=len(pts), n_gal=gal)
    if len(pts) < 20 or gal < 5:
        out.update(K=None, word="KILL ROW NOT EVALUABLE"); return out
    K = float(np.median(pts))
    out.update(K=K, K_galeq=float(np.median(per)), K_max_gal=float(np.max(per)),
               word="KILLED AT THE INNER CURVES" if K >= LINE_K else "SURVIVES THE INNER CURVES")
    return out


def kill_info(G, P, foot, l, a0):
    """Bulge subset at the same radii, and data residuals at each galaxy's own l = 0 best U (information)."""
    i50 = int(np.where(Q8.UPS == U_K)[0][0]); B = [k for k in range(len(G)) if np.any(G[k]["Vbul"] > 0)]
    db = []
    for k in B:
        q = G[k]; sel = (q["R"] < 1.5 * l) & q["OK"][:, i50]
        if sel.any():
            db += list((0.5 * (interp_U(P[k][key(foot, "N", l)], U_K) - interp_U(P[k][key(foot, "N", 0.0)], U_K)))[sel])
    rl, r0 = [], []
    for k in subset_H(G):
        q = G[k]; T0 = P[k][key(foot, "N", 0.0)]
        lgl = np.log10(np.maximum(SP.nu(q["GB"], a0) * q["GB"], 1e-300))
        Tf0 = np.array([np.interp(np.log(Q8.UPS), np.log(NODES), T0[:, j]) for j in range(T0.shape[1])])
        iu = Q8.fit_one(q, lgl + Tf0)[2]; U = Q8.UPS[iu]
        sel = (q["R"] < 1.5 * l) & q["OK"][:, iu]
        if not sel.any():
            continue
        lgO = np.log10(q["GO"])[sel]; base = lgl[sel, iu]
        rl += list(0.5 * (base + interp_U(P[k][key(foot, "N", l)], U)[sel] - lgO))
        r0 += list(0.5 * (base + interp_U(T0, U)[sel] - lgO))
    f = lambda a: float(np.median(a)) if len(a) else None
    return dict(bulge_n=len(db), bulge_median=f(db), data_resid_l=f(rl), data_resid_0=f(r0), n_resid=len(rl))


def run_grade(mutate):
    tag = "_MUTATE" if mutate else ""
    OUT = []; P_ = lambda s="": (print(s, flush=True), OUT.append(str(s)))
    P_(f"ESM1 Neon's elliptic smoothing of g_N inside nu, SPARC exact field{' -- MUTATE' if mutate else ''}. kappa = 1/2 FITTED; not theory closed; footings never pooled.")
    ck = json.load(open(os.path.join(HERE, "esm1_checks.json")))
    d1 = json.load(open(os.path.join(HERE, "esm1_ke2_diag.json")))                 # departure D1 (DEPARTURES.md)
    ck["KE2_frozen"] = ck["KE2"]; ck["KE2_frozen_ok"] = ck["KE2_ok"]
    ck["KE2"] = d1["240x72"]["KE2_as_frozen"]; ck["KE2_added_160"] = d1["160x48"]["smoother_added"]
    ck["KE2_ok"] = ck["KE2"] <= 2e-3 and ck["KE2_added_160"] <= 2e-3
    G = Q8.load_sparc(); n = len(G); sub = Q8.subset_idx(n); H = subset_H(G)
    P = [dict(np.load(os.path.join(PARTS, f"{i:03d}.npz"))) for i in range(n)]
    qm = json.load(open(os.path.join(REPO, "closure_2026_12_07", "QMD1_qumond_sparc_exact_field", "qmd1.json")))
    RES = dict(lane="ESM1", mutate=mutate, checks=ck, H=[G[k]["name"] for k in H], footings={}); ok_all = True
    P_(f"subset H (top SBdisk tercile): {len(H)} galaxies, SBdisk >= {min(G[k]['meta']['SBdisk'] for k in H):.1f} L/pc^2")
    if not mutate:
        P_(f"KE2 smoothing operator (Plummer manufactured), via D1: 240x72 max rel {ck['KE2']:.2e}, 160x48 smoother's added "
           f"error {ck['KE2_added_160']:.2e} (2e-3) -> {'PASS' if ck['KE2_ok'] else 'FAIL'}  [as frozen, 160x48: {ck['KE2_frozen']:.2e} -> "
           f"{'PASS' if ck['KE2_frozen_ok'] else 'FAIL'}]")
        P_(f"KE3 Kuzmin at l = 0 max rel {ck['KE3']:.4f} (0.02) -> {'PASS' if ck['KE3_ok'] else 'FAIL'}")
        P_(f"KE4 far field at l = 1.0, R 16/32 max |dv/v| {ck['KE4']:.2e} (0.005) -> {'PASS' if ck['KE4_ok'] else 'FAIL'}")
        P_("sheet information |a_bar_z|/|g_Nz| at R 2 kpc, z = h, 3h (h 0.04 kpc) vs vertical-sheet 1 - exp(-z/l):")
        for l, v in ck["sheet_info"].items():
            P_(f"   l {l}: {v['z_h']:.3f} / {v['z_3h']:.3f}   (sheet {v['sheet_h']:.3f} / {v['sheet_3h']:.3f})")
    for foot, a0 in FOOT.items():
        P_(f"\n=== {foot} (a0 {a0:.4e})"); F = {}
        if mutate:
            rM = kill_row(G, P, foot, MUT_L, H, pre="MUT|")
            m1 = rM["word"] == "KILLED AT THE INNER CURVES"
            TM = [P[i][key(foot, "N", MUT_L)] for i in range(n)]
            r2 = SP.grade_set(G, TM, a0, range(n), True, np.random.default_rng(SP.SEED))
            m2 = abs(r2["t_ex"]) > SP.LINE_T
            P_(f"M1 nu argument / {MUT_DIV:g} at l {MUT_L}: K {rM['K']:+.4f} ({rM['n_pts']} pts) -> {rM['word']} -> {'BITES' if m1 else 'DOES NOT BITE'}")
            P_(f"M2 g_obs x1.5 at Vflat < 100, l {MUT_L}: t {r2['t_ex']:+.3f} -> {'BITES' if m2 else 'DOES NOT BITE'}")
            F.update(M1=m1, M1_K=rM["K"], M2=m2, M2_t=r2["t_ex"]); ok_all &= m1 and m2
            RES["footings"][foot] = F; continue
        TQ = [np.load(os.path.join(QM.PARTS, foot, f"{i:03d}.npz"))["T"] for i in range(n)]
        ke1 = max(float(np.max(np.abs(P[i][key(foot, "N", 0.0)] - TQ[i]))) for i in range(n))
        r0 = SP.grade_set(G, TQ, a0, range(n), False, np.random.default_rng(SP.SEED))
        ke6 = abs(r0["t_ex"] - qm["footings"][foot]["QUMOND"]["t_ex"]) <= 1e-9 and abs(r0["S_ex"]["rms"] - qm["footings"][foot]["QUMOND"]["S_ex"]["rms"]) <= 1e-9
        P_(f"KE1 l = 0 vs QMD1 parts: max |dT| {ke1:.2e} (1e-6) -> {'PASS' if ke1 <= 1e-6 else 'FAIL'}")
        P_(f"KE6 grader on QMD1 parts: t {r0['t_ex']:+.6f}, S {r0['S_ex']['rms']:.6f} -> {'PASS' if ke6 else 'FAIL'}")
        allok = ke1 <= 1e-6 and ke6 and ck["KE2_ok"] and ck["KE3_ok"] and ck["KE4_ok"]
        F.update(KE1=ke1, KE6=ke6, controls_ok=allok, rows={})
        clean = []; g10b_any = False
        for l in LS:
            T = [P[i][key(foot, "N", l)] for i in range(n)]
            r = SP.grade_set(G, T, a0, range(n), False, np.random.default_rng(SP.SEED))
            lad = max(float(np.max(np.abs(P[i]["LAD|" + key(foot, "N", l)] - P[i][key(foot, "N", l)]))) for i in sub)
            wa = "G10a PASSES" if SP.sline(r["S_ex"]) else "G10a FAILS"
            wb = ("G10b PASSES" if abs(r["t_ex"]) <= SP.LINE_T else "G10b FAILS") + (", RESOLVED" if r["sd_ex"] < SP.LINE_T / 2 else ", NOT RESOLVED")
            row = dict(l=l, S=r["S_ex"], t=r["t_ex"], sd=r["sd_ex"], medU_lo=r["medU_lo_ex"], medU_hi=r["medU_hi_ex"], ladder=lad,
                       ladder_ok=lad <= 0.005, G10a=wa, G10b=wb)
            P_(f"\n l = {l:.1f} kpc  [ladder max |dT| {lad:.4f} -> {'PASS' if lad <= 0.005 else 'FAIL'}]")
            P_(SP.fmt(f"form N, l {l:.1f}", r))
            if l > 0:
                kr = kill_row(G, P, foot, l, H); ki = kill_info(G, P, foot, l, a0); row.update(kill=kr, kill_info=ki)
                Ks = "n/a" if kr["K"] is None else f"{kr['K']:+.4f}"
                P_(f"  KILL ROW: K {Ks} dex in V (line +{LINE_K:.3f}; {kr['n_pts']} pts, {kr['n_gal']} galaxies)"
                   + ("" if kr["K"] is None else f"; galaxy-equal {kr['K_galeq']:+.4f}, max galaxy {kr['K_max_gal']:+.4f}"))
                P_(f"     beside: bulge subset {ki['bulge_median'] if ki['bulge_median'] is None else round(ki['bulge_median'], 4)} ({ki['bulge_n']} pts); "
                   f"data residual log V_pred/V_obs at own U: l {ki['data_resid_l'] if ki['data_resid_l'] is None else round(ki['data_resid_l'], 4)}"
                   f" vs l=0 {ki['data_resid_0'] if ki['data_resid_0'] is None else round(ki['data_resid_0'], 4)} ({ki['n_resid']} pts)")
                Tp = [P[i][key(foot, "P", l)] for i in range(n)]
                rp = SP.grade_set(G, Tp, a0, range(n), False, np.random.default_rng(SP.SEED))
                kp = kill_row(G, P, foot, l, H, tagT="P")
                row["formP"] = dict(S=rp["S_ex"], t=rp["t_ex"], K=kp["K"])
                P_(f"  form P (information): S {rp['S_ex']['rms']:.4f} @ U {rp['S_ex']['U_median']:.2f}, t {rp['t_ex']:+.3f}, K "
                   + ("n/a" if kp["K"] is None else f"{kp['K']:+.4f}"))
                if allok and lad <= 0.005:
                    words = f"{kr['word']} / {wb} / {wa} (via D1)"
                    if wb.startswith("G10b PASSES"):
                        g10b_any = True
                    if wb.startswith("G10b PASSES") and wa == "G10a PASSES" and kr["word"] == "SURVIVES THE INNER CURVES":
                        clean.append(l)
                else:
                    words = "GRADER FAILED (a control failed): no word"
                row["words"] = words; P_(f"  WORDS l {l:.1f} {foot}: {words}")
            F["rows"][f"{l:.1f}"] = row
        if not allok:
            summ = "GRADER FAILED"
        elif foot == "canonical":
            summ = (f"ESM RESCUES G10b at l = {clean[0]:.1f}" if clean else ("ESM KILLED" if g10b_any else "ESM DOES NOT MOVE G10b"))
        else:
            summ = ("ALT KEPT at l = " + ", ".join(f"{x:.1f}" for x in clean)) if clean else "ESM BREAKS ALT"
        F["summary"] = summ; P_(f"\n SUMMARY {foot}: {summ}")
        RES["footings"][foot] = F
    if mutate:
        RES["mutate_bites"] = ok_all; P_(f"\nMUTATE overall: {'BITES' if ok_all else 'DOES NOT BITE'}")
    P_("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    json.dump(RES, open(os.path.join(HERE, f"esm1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"esm1{tag}.out"), "w").write("\n".join(OUT) + "\n")
    if mutate:
        sys.exit(1 if ok_all else 0)


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "checks":
        checks()
    elif c == "solve":
        run_solve(int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 2)
    else:
        run_grade("--mutate" in sys.argv)
