#!/usr/bin/env python3
"""MIN1: the vertical-field norm (BM95) as the cause of QX8's exact-field deficit, and modified inertia's circular-orbit
law as a control. Criteria MIN1_CRITERIA.md (f02ab9ea88; origin c3ad7ebe5e), committed alone first.
QX8's loader, components, grid, solver and parts read-only; SPD1's grader read-only. kappa = 1/2 FITTED; not theory
closed. Footings never pooled. Adopts nothing.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/MIN1_vertical_norm_and_modified_inertia/min1.py solve --workers 4
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/MIN1_vertical_norm_and_modified_inertia/min1.py grade [--mutate]
"""
import os, sys, json, math, time
import numpy as np
import scipy.sparse.linalg as spla
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "SPD1_sparc_primary_distances"))
import qx8 as Q8                                                   # noqa: E402  (read-only)
import spd1 as SP                                                  # noqa: E402  (read-only)
A = Q8.A
PARTS = os.path.join(HERE, "parts")
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
KQ1_IDX = (0, 60, 120)
NODES, UPS = Q8.NODES, Q8.UPS
lU, lN = np.log(UPS), np.log(NODES)
I50 = int(np.where(UPS == 0.50)[0][0])
SB_CLASSES = ((0, 50), (50, 200), (200, 1000), (1000, 1e9))
LINE_REPRO = 0.030


# ------------------------------------------------------------------ Newtonian pieces on QX8's components
def sig_disk(q):
    R = q["R"]; Rd = max(q["meta"]["Rdisk"], 0.05)
    SB = np.asarray(q["SBd"], float) * 1e6; pos = SB > 0
    if pos.sum() < 2:
        return None
    lR, lS = R[pos], np.log(SB[pos])
    def Sig(Rx):                                                    # QX8 components() verbatim logic
        inner = np.interp(Rx, lR, lS, left=lS[0], right=lS[-1]); out = lS[-1] - (Rx - lR[-1]) / Rd
        v = np.where(Rx <= lR[-1], inner, out)
        return np.where(Rx <= lR[-1] + 6 * Rd, np.exp(v), 0.0)
    return Sig


def gz_at(g, Phi, R, z):
    """|dPhi/dz| at (R, z) from cell-centred Phi on (ln r, theta): bilinear on the cell centres."""
    dPx = np.gradient(Phi, g.xc, axis=0); dPt = np.gradient(Phi, g.tc, axis=1)
    rc = g.rc[:, None]; th = g.tc[None, :]
    gz = np.cos(th) * dPx / rc - np.sin(th) / rc * dPt
    it = RegularGridInterpolator((g.xc, g.tc), gz, bounds_error=False, fill_value=None)
    r = np.sqrt(R * R + z * z); t = np.arctan2(R, z)
    return np.abs(it(np.column_stack([np.log(r), t])))


def pieces(q, nrnt):
    g = Q8.grid_for(q, nrnt); dep = Q8.Dep(g); comp = Q8.components(q, g, dep)
    R = q["R"]; Rl = R[-1]; zd = float(comp["zd"])
    # KQ4a: recover the NNLS gas weights from QX8's own M_gas on QX8's annulus basis
    edges = np.concatenate([[0.0], np.sqrt(R[:-1] * R[1:]), [1.1 * Rl]]); ZG = Q8.ZG; Mann = []
    for k in range(len(edges) - 1):
        a, b = edges[k], edges[k + 1]
        Mann.append(dep(lambda Rx, z, a=a, b=b: ((Rx >= a) & (Rx < b)) / (np.pi * (b * b - a * a)) / (2 * ZG * np.cosh(np.clip(z / ZG, -50, 50)) ** 2)))
    Bm = np.array(Mann).reshape(len(Mann), -1).T
    if np.any(comp["Mg"] > 0):
        w = np.linalg.lstsq(Bm, comp["Mg"].ravel(), rcond=None)[0]
        wres = float(np.max(np.abs(Bm @ w - comp["Mg"].ravel())) / np.max(np.abs(comp["Mg"])))
    else:
        w = np.zeros(len(Mann)); wres = 0.0
    kann = np.clip(np.searchsorted(edges, R, side="right") - 1, 0, len(Mann) - 1)
    Sg = w[kann] / (np.pi * (edges[kann + 1] ** 2 - edges[kann] ** 2))
    # KQ4b: disc Sigma reproduces QX8's M_disk
    Sig = sig_disk(q)
    if Sig is not None:
        Sd = Sig(R); Md2 = dep(lambda Rx, z: Sig(Rx) * np.exp(-np.abs(z) / zd) / (2 * zd))
        mdres = float(np.max(np.abs(Md2 - comp["Md"])) / max(np.max(np.abs(comp["Md"])), 1e-300))
    else:
        Sd = np.zeros(len(R)); mdres = 0.0
    lu = spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc())
    ns = lambda M: lu.solve(4 * np.pi * A.G * M.ravel()).reshape(g.nr, g.nt)
    gz = {k: gz_at(g, ns(comp[M]), R, zd) for k, M in (("gas", "Mg"), ("disk", "Md"), ("bul", "Mb"))}
    # row Z needs the signed sum; store signed components (all point away from the plane for positive mass)
    return dict(v2g=comp["v2"]["gas"], v2d=comp["v2"]["disk"], v2b=comp["v2"]["bul"], Sg=Sg, Sd=Sd,
                gzg=gz["gas"], gzd=gz["disk"], gzb=gz["bul"], zd=zd, wres=wres, mdres=mdres), (g, comp)


def solve_one(task):
    gi, ladder = task
    out = os.path.join(PARTS, f"{gi:03d}.npz")
    if os.path.exists(out):
        return out
    q = Q8.load_sparc()[gi]; t0 = time.time()
    rec, (g, comp) = pieces(q, Q8.GRID)
    if gi in KQ1_IDX:
        for foot, a0 in FOOT.items():
            rec[f"Tex_{foot}"] = Q8.exact_T(q, g, comp, A.a0_kpc(a0), NODES)[0]
    if ladder:
        recL, _ = pieces(q, Q8.LADDER)
        rec.update({k + "_L": v for k, v in recL.items()})
    rec["dt"] = time.time() - t0
    os.makedirs(PARTS, exist_ok=True)
    np.savez(out + ".tmp.npz", **{k: np.asarray(v) for k, v in rec.items()}); os.replace(out + ".tmp.npz", out)
    return out


def run_solve(workers):
    from multiprocessing import Pool
    G = Q8.load_sparc(); n = len(G); sub = set(Q8.subset_idx(n))
    T = sorted([(i, i in sub) for i in range(n)], key=lambda t: -len(G[t[0]]["R"]) - (1000 if t[1] else 0))
    t0 = time.time()
    with Pool(workers) as p:
        for k, _ in enumerate(p.imap_unordered(solve_one, T), 1):
            if k % 20 == 0 or k == len(T):
                print(f"{k}/{len(T)} parts [{time.time() - t0:.0f} s]", flush=True)
    print("ALLDONE", flush=True)


# ------------------------------------------------------------------ T_BM
def T_bm(q, pt, a0k, row, T0, suf=""):
    R = q["R"]; out = []
    for j, U in enumerate(NODES):
        gNR = (pt["v2g" + suf] + U * pt["v2d" + suf] + 1.4 * U * pt["v2b" + suf]) / R
        if row == "S":
            gz = 2 * np.pi * A.G * (pt["Sg" + suf] + U * pt["Sd" + suf])
        else:
            gz = pt["gzg" + suf] + U * pt["gzd" + suf] + 1.4 * U * pt["gzb" + suf]
        ok = (gNR > 0) & (T0[j] != 0)
        gs = np.where(ok, gNR, 1.0)
        out.append(np.where(ok, np.log10(Q8.nu(np.sqrt(gs ** 2 + gz ** 2) / a0k) / Q8.nu(gs / a0k)), 0.0))
    return np.array(out)


def T_dep(q, pt, a0k):
    """MI on QX8's deposited g_NR vs MI on the catalogue g_NR (information, KB2)."""
    R = q["R"]; out = []
    for U in NODES:
        gd = (pt["v2g"] + U * pt["v2d"] + 1.4 * U * pt["v2b"]) / R
        gc = (np.sign(q["Vgas"]) * q["Vgas"] ** 2 + U * q["Vdisk"] ** 2 + 1.4 * U * q["Vbul"] ** 2) / R
        ok = (gd > 0) & (gc > 0)
        d_, c_ = np.where(ok, gd, 1.0), np.where(ok, gc, 1.0)
        out.append(np.where(ok, np.log10(Q8.nu(d_ / a0k) * d_ / (Q8.nu(c_ / a0k) * c_)), 0.0))
    return np.array(out)


def at50(Tn):
    return np.array([np.interp(np.log(0.50), lN, Tn[:, j]) for j in range(Tn.shape[1])])


def share(G, T0s, TBs):
    allr, rem, cls = [], [], {f"[{lo:g},{hi:g})": [] for lo, hi in SB_CLASSES}
    for q, T0, TB in zip(G, T0s, TBs):
        OK = q["OK"][:, I50]; t, b = at50(T0), at50(TB); s = OK & (t < -0.01)
        allr += list(b[s] / t[s]); rem += list(t[s] - b[s])
        for lo, hi in SB_CLASSES:
            if lo <= q["SBd"][0] < hi:
                cls[f"[{lo:g},{hi:g})"] += list(b[s] / t[s])
    return dict(s=float(np.median(allr)), n=len(allr), p25=float(np.percentile(allr, 25)), p75=float(np.percentile(allr, 75)),
                remainder=float(np.median(rem)), by_SB={k: (float(np.median(v)) if v else None, len(v)) for k, v in cls.items()})


def share_word(s):
    if s > 1.25: return "OVERSHOOTS"
    if s >= 0.80: return "VERTICAL NORM EXPLAINS MOST"
    if s >= 0.30: return "VERTICAL NORM EXPLAINS PART"
    return "VERTICAL NORM EXPLAINS LITTLE"


# ------------------------------------------------------------------ BM95 controls
def kuzmin_mn():
    a0c = A.a0_kpc(FOOT["canonical"]); g = A.Grid(0.01, 3000.0, *Q8.GRID, p=2.0)
    nu = lambda y: Q8.nu(y)
    Mk, ak = 1e9, 2.0; hk = 0.02 * ak
    rho_kz = lambda R, z: Mk * ak / (2 * np.pi * (R * R + ak * ak) ** 1.5) * np.exp(-0.5 * (z / hk) ** 2) / (np.sqrt(2 * np.pi) * hk)
    Phi, res, _ = A.solve(g, g.deposit(rho_kz), a0c)
    r2 = np.array([1.0, 2.0, 4.0, 8.0, 16.0])
    gR = A.G * Mk * r2 / (r2 * r2 + ak * ak) ** 1.5; gmag = A.G * Mk / (r2 * r2 + ak * ak)
    vex = A.midplane_vc(g, Phi, r2)
    bm = float(np.max(np.abs(vex / np.sqrt(nu(gmag / a0c) * gR * r2) - 1)))
    alg = float(np.max(np.abs(vex / np.sqrt(nu(gR / a0c) * gR * r2) - 1)))
    Sig = Mk * ak / (2 * np.pi * (r2 * r2 + ak * ak) ** 1.5); gz0 = A.G * Mk * ak / (r2 * r2 + ak * ak) ** 1.5
    sid = float(np.max(np.abs(2 * np.pi * A.G * Sig / gz0 - 1)))
    rowS = float(np.max(np.abs(np.sqrt(gR ** 2 + (2 * np.pi * A.G * Sig) ** 2) / gmag - 1)))
    K = dict(bm=bm, alg=alg, sigma_identity=sid, rowS_vs_gmag=rowS, res=float(res))
    # Miyamoto-Nagai b/a = 0.05 (information)
    M, a, b = 1e9, 2.0, 0.10
    def rho_mn(R, z):
        zb = np.sqrt(z * z + b * b)
        return b * b * M / (4 * np.pi) * (a * R * R + (a + 3 * zb) * (a + zb) ** 2) / ((R * R + (a + zb) ** 2) ** 2.5 * zb ** 3)
    Mmn = Q8.Dep(g)(rho_mn); Phi2, res2, _ = A.solve(g, Mmn, a0c)
    vex2 = A.midplane_vc(g, Phi2, r2)
    gR2 = A.G * M * r2 / (r2 * r2 + (a + b) ** 2) ** 1.5
    SigMN = np.array([2 * quad(lambda z: rho_mn(np.array(R), np.array(z)), 0, 50 * b, limit=400, points=[b, 3 * b])[0]
                      + 2 * quad(lambda z: rho_mn(np.array(R), np.array(z)), 50 * b, np.inf, limit=200)[0] for R in r2])
    zb = np.sqrt(b * b + b * b); gzb = A.G * M * (a + zb) * b / zb / (r2 * r2 + (a + zb) ** 2) ** 1.5
    vS = np.sqrt(nu(np.sqrt(gR2 ** 2 + (2 * np.pi * A.G * SigMN) ** 2) / a0c) * gR2 * r2)
    vZ = np.sqrt(nu(np.sqrt(gR2 ** 2 + gzb ** 2) / a0c) * gR2 * r2)
    vA = np.sqrt(nu(gR2 / a0c) * gR2 * r2)
    K["MN"] = dict(R=r2.tolist(), alg=(vex2 / vA - 1).tolist(), rowS=(vex2 / vS - 1).tolist(), rowZ=(vex2 / vZ - 1).tolist(), res=float(res2),
                   logT_exact=(2 * np.log10(vex2 / vA)).tolist(), logT_S=(2 * np.log10(vS / vA)).tolist(), logT_Z=(2 * np.log10(vZ / vA)).tolist())
    return K


# ------------------------------------------------------------------ grade
def run_grade(mutate):
    tag = "_MUTATE" if mutate else ""
    OUT = []; P = lambda s="": (print(s, flush=True), OUT.append(str(s)))
    P(f"MIN1 vertical-field norm (BM95) vs QX8's exact field; MI circular-orbit control{' -- MUTATE' if mutate else ''}. "
      "kappa = 1/2 FITTED; not theory closed; footings never pooled. Adopts nothing.")
    G = Q8.load_sparc(); n = len(G); sub = Q8.subset_idx(n)
    q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))
    PT = [dict(np.load(os.path.join(PARTS, f"{i:03d}.npz"))) for i in range(n)]
    RES = dict(lane="MIN1", criteria="f02ab9ea88 (origin c3ad7ebe5e)", mutate=mutate, footings={}); ok_mut = True
    if not mutate:
        K = kuzmin_mn(); RES["KM"] = K
        km1 = K["bm"] <= 0.02 and K["alg"] > 0.02 and K["sigma_identity"] <= 1e-10
        P(f"KM1 Kuzmin (QX8 KA3 set-up): exact vs g_BM max rel {K['bm']:.4f} (<= 0.02); vs radial-only algebraic {K['alg']:.4f} (> 0.02); "
          f"2 pi G Sigma = g_z(0+) to {K['sigma_identity']:.1e}; row S |g_N| vs analytic {K['rowS_vs_gmag']:.1e} -> {'PASS' if km1 else 'FAIL'}")
        mn = K["MN"]
        P("KM2 Miyamoto-Nagai b/a 0.05 (info), V_exact/V_model - 1 at R " + ", ".join(f"{r:g}" for r in mn["R"]) + " kpc:")
        for k in ("alg", "rowS", "rowZ"):
            P(f"    {k:<5}: " + ", ".join(f"{v:+.4f}" for v in mn[k]))
        P("    log10(g/g_alg): exact " + ", ".join(f"{v:+.4f}" for v in mn["logT_exact"]) + " | row S " + ", ".join(f"{v:+.4f}" for v in mn["logT_S"])
          + " | row Z " + ", ".join(f"{v:+.4f}" for v in mn["logT_Z"]))
        wr = max(float(p["wres"]) for p in PT); mr = max(float(p["mdres"]) for p in PT)
        kq4 = wr <= 1e-8 and mr <= 1e-12
        P(f"KQ4 gas weights recovered max rel {wr:.1e} (1e-8); disc Sigma deposit vs QX8 M_disk max rel {mr:.1e} (1e-12) -> {'PASS' if kq4 else 'FAIL'}")
        RES["KQ4"] = dict(wres=wr, mdres=mr, ok=kq4)
    for foot, a0 in FOOT.items():
        a0k = A.a0_kpc(a0); F = {}
        P(f"\n=== {foot} (a0 {a0:.4e})")
        T0 = [np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"))["T"] for i in range(n)]
        TS = [T_bm(G[i], PT[i], a0k, "S", T0[i]) for i in range(n)]
        TZ = [T_bm(G[i], PT[i], a0k, "Z", T0[i]) for i in range(n)]
        if mutate:
            r = SP.grade_set(G, TS, a0, range(n), True, np.random.default_rng(SP.SEED))
            b1 = abs(r["t_ex"]) > SP.LINE_T
            sh = share(G, T0, [0.5 * t for t in T0]); b2 = abs(sh["s"] - 0.50) <= 0.01
            P(f"MUTATE g_obs x1.5 slow on row S: t {r['t_ex']:+.3f} -> {'BITES' if b1 else 'DOES NOT BITE'}; planted T_BM = 0.5 T: share {sh['s']:.4f} -> {'READS 0.50' if b2 else 'WRONG'}")
            rz = SP.grade_set(G, TZ, a0, range(n), True, np.random.default_rng(SP.SEED)); bz = abs(rz["t_ex"]) > SP.LINE_T
            P(f"MUTATE g_obs x1.5 slow on row Z (beside, for D1): t {rz['t_ex']:+.3f} -> {'BITES' if bz else 'DOES NOT BITE'}")
            ok_mut &= b1 and b2 and bz; RES["footings"][foot] = dict(t=r["t_ex"], bites=b1, t_Z=rz["t_ex"], bites_Z=bz, planted_share=sh["s"]); continue
        # KQ1 / KQ2 / KB1
        kq1 = max(float(np.max(np.abs(PT[i][f"Tex_{foot}"] - T0[i]))) for i in KQ1_IDX)
        P(f"KQ1 rebuilt components + exact_T vs QX8 parts (galaxies {KQ1_IDX}): max |dT| {kq1:.1e} (1e-6) -> {'PASS' if kq1 <= 1e-6 else 'FAIL'}")
        r0 = SP.grade_set(G, T0, a0, range(n), False, np.random.default_rng(SP.SEED))
        q = q11["footings"][foot]
        kq2 = abs(r0["t_ex"] - q["tilt_exact"]) <= 1e-9 and abs(r0["S_ex"]["rms"] - q["S_exact"]["rms"]) <= 1e-9
        P(f"KQ2 exact field (QX8 parts): t {r0['t_ex']:+.6f} (QX11 {q['tilt_exact']:+.6f}), S {r0['S_ex']['rms']:.6f} -> {'PASS' if kq2 else 'FAIL'}")
        rM = SP.grade_set(G, [np.zeros_like(t) for t in T0], a0, range(n), False, np.random.default_rng(SP.SEED))
        kb1 = (abs(rM["t_ex"] - q["tilt_law"]) <= 1e-9 and abs(rM["S_ex"]["rms"] - q["S_law"]["rms"]) <= 1e-9
               and abs(rM["S_ex"]["U_median"] - q["S_law"]["U_median"]) <= 1e-9)
        P(f"KB1 = KQ3 MI circular orbits (= algebraic law on catalogue g_NR): t {rM['t_ex']:+.6f} (QX11 law {q['tilt_law']:+.6f}), "
          f"S {rM['S_ex']['rms']:.6f} @ U {rM['S_ex']['U_median']:.2f} (QX11 {q['S_law']['rms']:.6f} @ {q['S_law']['U_median']:.2f}) -> {'PASS' if kb1 else 'FAIL'}")
        kl = None
        if foot == "canonical":
            kl = {}
            for row in ("S", "Z"):
                kl[row] = max(float(np.max(np.abs(T_bm(G[i], PT[i], a0k, row, T0[i], "_L") - T_bm(G[i], PT[i], a0k, row, T0[i])))) for i in sub)
            P(f"KL ladder 240x72 vs 160x48 on {len(sub)} galaxies: max |dT_BM| row S {kl['S']:.4f}, row Z {kl['Z']:.4f} (0.005) -> "
              f"{'PASS' if max(kl.values()) <= 0.005 else 'FAIL'}")
            RES["KL"] = kl
        okA = kq1 <= 1e-6 and RES["KQ4"]["ok"] and RES["KM"]["bm"] <= 0.02 and RES["KM"]["alg"] > 0.02 and (kl is None or max(kl.values()) <= 0.005)
        if foot == "alt":
            okA = okA and max(RES["KL"].values()) <= 0.005
        P(SP.fmt("exact field (QX8)", r0)); P(SP.fmt("MI circular = algebraic (KB1)", rM))
        F.update(KQ1=kq1, KQ2=kq2, KB1=kb1, exact=r0, MI_circular=rM)
        for row, TB in (("S", TS), ("Z", TZ)):
            sh = share(G, T0, TB); r = SP.grade_set(G, TB, a0, range(n), False, np.random.default_rng(SP.SEED))
            sw = share_word(sh["s"]); neon = "CONSISTENT" if 0.85 <= sh["s"] <= 1.05 else "NOT CONSISTENT"
            rep = abs(r["t_ex"] - r0["t_ex"]) <= LINE_REPRO
            gap9 = round(abs(r["t_ex"] - r0["t_ex"]), 9); repD1 = gap9 <= LINE_REPRO      # D1(b)
            okD1 = (kq1 <= 1e-6 and RES["KQ4"]["ok"] and RES["KM"]["bm"] <= 0.02 and RES["KM"]["alg"] > 0.02
                    and RES["KL"][row] <= 0.005)                                           # D1(a): KL per row
            P(f"--- row {row} ({'2 pi G Sigma_disc' if row == 'S' else '|dPhi_N/dz| at z = z_d'})")
            P(f"  share s = median T_BM/T over {sh['n']} points (T < -0.01, U 0.50): {sh['s']:.3f} [IQR {sh['p25']:.3f}, {sh['p75']:.3f}]; "
              f"median remainder T - T_BM {sh['remainder']:+.4f}")
            P("  by SBdisk(R_1) class: " + "; ".join(f"{k} {v[0]:.3f} (n {v[1]})" if v[0] is not None else f"{k} - (n 0)" for k, v in sh["by_SB"].items()))
            P(SP.fmt(f"g_BM row {row}", r))
            g10b = "PASSES" if round(abs(r["t_ex"]), 9) <= SP.LINE_T else "FAILS"; g10a = "PASSES" if SP.sline(r["S_ex"]) else "FAILS"
            if okA:
                P(f"  FROZEN SHARE: {sw}; Neon's ~95 % {neon}")
                P(f"  FROZEN TILT: g_BM {'REPRODUCES' if rep else 'DOES NOT REPRODUCE'} THE EXACT TILT")
            else:
                P("  FROZEN WORDS: GRADER FAILED (KL guards all of part A as frozen)")
            if okD1:
                P(f"  VIA D1 (POST RESULT), row trusted (own ladder {RES['KL'][row]:.4f}): SHARE {sw}; Neon's ~95 % {neon}")
                P(f"  VIA D1: g_BM {'REPRODUCES' if repD1 else 'DOES NOT REPRODUCE'} THE EXACT TILT (|{r['t_ex']:+.3f} - {r0['t_ex']:+.3f}| = "
                  f"{gap9:.3f} vs {LINE_REPRO}{', AT THE LINE' if gap9 == LINE_REPRO else ''}; unrounded float word: "
                  f"{'REPRODUCES' if rep else 'DOES NOT REPRODUCE'}); G10b on g_BM {g10b}; G10a on g_BM {g10a}")
            else:
                P(f"  VIA D1 (POST RESULT): row NOT TRUSTED (own ladder {RES['KL'][row]:.4f} > 0.005); numbers above are information only")
            F[f"row_{row}"] = dict(share=sh, grade=r, share_word=sw, neon95=neon, reproduces_frozen=rep, frozen_ok=okA,
                                   D1=dict(trusted=okD1, gap=gap9, reproduces=repD1, G10b=g10b, G10a=g10a))
        # KB2 information
        lr = []
        for i in range(n):
            gd = (PT[i]["v2g"] + 0.5 * PT[i]["v2d"] + 0.7 * PT[i]["v2b"]) / G[i]["R"]
            gc = (np.sign(G[i]["Vgas"]) * G[i]["Vgas"] ** 2 + 0.5 * G[i]["Vdisk"] ** 2 + 0.7 * G[i]["Vbul"] ** 2) / G[i]["R"]
            m = G[i]["OK"][:, I50] & (gd > 0) & (gc > 0); lr += list(np.abs(np.log10(gd[m] / gc[m])))
        rD = SP.grade_set(G, [T_dep(G[i], PT[i], a0k) for i in range(n)], a0, range(n), False, np.random.default_rng(SP.SEED))
        P(f"KB2 (info) |log10 g_NR,dep / g_NR,cat| at U 0.50: median {np.median(lr):.4f}, 90th pct {np.percentile(lr, 90):.4f}, max {np.max(lr):.2f}; graded g_NR = catalogue")
        wd = max((float(np.max(np.abs(at50(T_dep(G[i], PT[i], a0k))[G[i]["OK"][:, I50]]))) if G[i]["OK"][:, I50].any() else 0.0, G[i]["name"]) for i in range(n))
        P(f"    largest |T_dep| at U 0.50: {wd[0]:.2f} dex in {wd[1]} (one point where the deposited g_NR nears zero; it dominates the rms below)")
        P(SP.fmt("MI on QX8's deposited g_NR (info)", rD))
        F["KB2"] = dict(median=float(np.median(lr)), p90=float(np.percentile(lr, 90)), grade=rD)
        RES["footings"][foot] = F
    if mutate:
        RES["mutate_bites"] = ok_mut; P(f"\nMUTATE overall: {'BITES' if ok_mut else 'DOES NOT BITE'}")
    P("kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, f"min1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"min1{tag}.out"), "w").write("\n".join(OUT) + "\n")
    if mutate:
        sys.exit(0 if ok_mut else 1)


if __name__ == "__main__":
    if sys.argv[1] == "solve":
        run_solve(int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4)
    else:
        run_grade("--mutate" in sys.argv)
