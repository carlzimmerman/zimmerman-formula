#!/usr/bin/env python3
"""EFT1: outer SPARC residuals against the uniform external field (log e_N) and a tidal proxy (sum GM/d^3).

Frozen: FROZEN_CRITERIA.md (3a0d417fd9); departures in DEPARTURES.md. POST HOC, information only; adopts nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled.

Modes (repo root):
  nice -n 17 python3 -B <this> --mode ka        -> eft1_ka.out             (known answers K0, K1; no environment slope)
  nice -n 17 python3 -B <this> --mode forecast  -> eft1_forecast.out/json  (Z, F1, F2, F3, tide plant; K2-K4; shuffled U only)
  nice -n 17 python3 -B <this> --mode data      -> eft1_data.out/json      (the one data run)
QX8 and LCT1 are imported read-only with bytecode writing off."""
import os, sys, io, math, json, contextlib, csv
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LCT1D = os.path.join(REPO, "closure_2026_12_05", "LCT1_tests_that_split_the_law_from_lcdm")
FCG1J = os.path.join(REPO, "closure_2026_12_05", "FCG1_frame_convention_sparc_group_members", "fcg1.json")
sys.path.insert(0, HERE); sys.path.insert(0, LCT1D)
import eft1_env as E
with contextlib.redirect_stdout(io.StringIO()):
    import lct1_rar_residuals as L1
Q8 = L1.Q8
A0 = L1.A0; FOOTS = L1.FOOTS; UPS = L1.UPS; I50 = L1.I50; LN10 = math.log(10.0)
SEED = 20261205; NBOOT = 2000; NPERM = 5000; NREAL = 1000
LOGE_GRID = np.arange(-5.0, 0.5001, 0.025)          # log10 e_N in Chae's units (a0 = 1.2e-10)
MU = np.linspace(-1.0, 1.0, 2001)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz


def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-14)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def g_law_efe(x, e):
    """U320 / FRD1 g_law (simple kernel), in units of a0: x = g_N / a0 (array), e = kernel external field / a0 (scalar)."""
    x = np.atleast_1d(np.asarray(x, float))
    if e == 0.0:
        return nu(x) * x
    gm = np.sqrt(x[:, None] ** 2 + e * e + 2 * x[:, None] * e * MU[None, :])
    return TRAPZ(nu(gm) * (x[:, None] + e * MU[None, :]), MU, axis=1) / 2.0


_INV = {}
def invert(xa):
    if xa in _INV: return _INV[xa]
    _INV[xa] = _invert(xa); return _INV[xa]


def _invert(xa):
    if xa == 0: return 0.0
    lo, hi = 1e-14, max(xa, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < xa: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)


# ------------------------------------------------------------------ per-galaxy blocks
def outer_sets(q, f):
    """indices of the PRIMARY outer third and the sensitivity set (g_bar < 0.1 a0), on valid points at Upsilon 0.50."""
    m = q["OK"][:, I50]; idx = np.where(m)[0]; n = len(idx)
    prim = idx[-max(3, int(math.ceil(n / 3))):] if n >= 6 else np.array([], int)
    sens = idx[(q["GB"][idx, I50] < 0.1 * A0[f])]
    sens = sens if len(sens) >= 3 else np.array([], int)
    return prim, sens


def galaxy_block(q, Tf, f):
    a0 = A0[f]; W = q["W"]; OK = q["OK"]
    lgl = np.log10(np.maximum(L1.glaw(q["GB"], a0), 1e-300)); lge = lgl + Tf; lgo = np.log10(q["GO"])[:, None]
    # LCT1's full-curve values (K0) and the best-Upsilon index (EB)
    rE = np.where(OK, lgo - lge, 0.0); rA = np.where(OK, lgo - lgl, 0.0); Wm = np.where(OK, W[:, None], 0.0)
    kb = int(np.argmin((Wm * rE * rE).sum(0) / np.maximum(Wm.sum(0), 1e-300)))
    full = {}
    for key, r, k in (("E0", rE, I50), ("A0", rA, I50), ("EB", rE, kb)):
        mm = OK[:, k]; full[key] = float(np.sum(W[mm] * r[mm, k]) / np.sum(W[mm])) if mm.sum() >= 3 else float("nan")
    out = dict(full=full, kb=kb)
    for lab, ix in zip(("prim", "sens"), outer_sets(q, f)):
        if len(ix) == 0:
            out[lab] = None; continue
        w = W[ix]; ok_b = OK[ix, kb]
        d = dict(idx=ix, w=w,
                 A0=float(np.sum(w * rA[ix, I50]) / w.sum()), E0=float(np.sum(w * rE[ix, I50]) / w.sum()),
                 EB=float(np.sum(w[ok_b] * rE[ix[ok_b], kb]) / w[ok_b].sum()) if ok_b.sum() >= 1 else float("nan"),
                 gint=float(np.sum(w * np.log10(q["GB"][ix, I50] / a0)) / w.sum()))
        x = q["GB"][ix, I50] / a0; liso = np.log10(nu(x) * x)
        # P1 deficit on the log-e grid, two readings of Chae's number
        dN = np.empty(len(LOGE_GRID)); dA = np.empty(len(LOGE_GRID))
        for j, le in enumerate(LOGE_GRID):
            eN = 10 ** le * E.A0_CHAE / a0
            dN[j] = np.sum(w * (np.log10(g_law_efe(x, eN)) - liso)) / w.sum()
            eA = invert(eN)
            dA[j] = np.sum(w * (np.log10(g_law_efe(x, eA)) - liso)) / w.sum()
        d["dgrid_N"] = dN; d["dgrid_A"] = dA; d["x"] = x; d["liso"] = liso
        out[lab] = d
    return out


def sweep_deficit(q, blk, f, mem):
    """form B SWEEP (FCG1 L-ACT, primary cell): Newtonian beyond R_A for members graded INSIDE; A0 base."""
    if blk is None: return float("nan")
    m = mem.get(q["name"])
    if m is None or not m["inside"]: return 0.0
    ix, w = blk["idx"], blk["w"]; R = q["R"][ix]; x = blk["x"]
    dl = np.where(R > m["RA"], np.log10(x) - blk["liso"], 0.0)
    return float(np.sum(w * dl) / w.sum())


# ------------------------------------------------------------------ statistics
def ols(y, X):
    return np.linalg.lstsq(X, y, rcond=None)[0]


def zrank(v):
    r = np.argsort(np.argsort(v, kind="mergesort"), kind="mergesort").astype(float)
    # average ties
    vs = np.sort(v); o = np.argsort(v, kind="mergesort"); rr = np.empty(len(v)); i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and vs[j + 1] == vs[i]: j += 1
        rr[o[i:j + 1]] = (i + j) / 2.0; i = j + 1
    return (rr - rr.mean()) / rr.std() if rr.std() > 0 else rr * 0


def design(cols, rank=False):
    C = [zrank(c) if rank else c for c in cols]
    return np.column_stack([np.ones(len(cols[0]))] + C)


def tertile_groups(lD):
    q = np.quantile(lD, [1 / 3, 2 / 3]); lab = np.digitize(lD, q)
    return [np.where(lab == k)[0] for k in range(3)]


def perm_within(groups, n, rng):
    return rng.permutation(n)            # D3: free joint permutation (groups ignored)


def bootstrap(y, X, col, rng, nb=NBOOT):
    n = len(y); bs = np.empty(nb)
    for b in range(nb):
        i = rng.integers(0, n, n); bs[b] = ols(y[i], X[i])[col]
    return float(np.std(bs)), np.percentile(bs, [2.5, 97.5])


# ------------------------------------------------------------------ assemble
def assemble():
    with contextlib.redirect_stdout(io.StringIO()):
        gals, pre = L1.load()
    meta = {q["name"]: q["meta"] for q in gals}
    names = [q["name"] for q in gals]
    C = E.chae(); K, H0 = E.kt_env(names, meta); eps = E.perside()
    mem = {f: {m["name"]: m for m in json.load(open(FCG1J))["members"][f]} for f in FOOTS}
    B = {}
    for f in FOOTS:
        B[f] = [galaxy_block(q, pre[f][i], f) for i, q in enumerate(gals)]
        for i, q in enumerate(gals):
            for lab in ("prim", "sens"):
                if B[f][i][lab] is not None:
                    B[f][i][lab]["dB"] = sweep_deficit(q, B[f][i][lab], f, mem[f])
    info = []
    for i, q in enumerate(gals):
        nm = q["name"]; m = meta[nm]; c = C.get(nm); k = K[nm]
        und = (m["Q"] <= 2) and (m["Inc"] >= 30) and not (nm in eps and eps[nm][1] > 0.10)
        info.append(dict(name=nm, Q=m["Q"], Inc=m["Inc"], lD=math.log10(m["D"]), und=und,
                         U=c["U_max"] if c else float("nan"), eU=c["eU_max"] if c else float("nan"),
                         Uno=c["U_no"] if c else float("nan"),
                         Ukt=(k["U_kt"] - math.log10(E.A0_CHAE)) if k["kt"] else float("nan"),
                         T=k["T_kt"] if k["kt"] else float("nan"), member=k["member"]))
    return gals, pre, B, info, H0


def sample(info, B, f, which, und, outer="prim"):
    """returns list of galaxy indices for sample A / C / K (full or undisturbed)."""
    S = []
    for i, g in enumerate(info):
        if B[f][i][outer] is None: continue
        if und and not g["und"]: continue
        if which == "A" and not (np.isfinite(g["U"]) and np.isfinite(g["T"])): continue
        if which == "C" and not np.isfinite(g["U"]): continue
        if which == "K" and not (np.isfinite(g["Ukt"]) and np.isfinite(g["T"])): continue
        S.append(i)
    return np.array(S, int)


def arrays(info, B, f, S, which, outer="prim", resid="A0", reading="N"):
    blk = [B[f][i][outer] for i in S]
    y = np.array([b[resid] for b in blk]); gint = np.array([b["gint"] for b in blk])
    Ukey = "Ukt" if which == "K" else "U"
    U = np.array([info[i][Ukey] for i in S]); T = np.array([info[i]["T"] for i in S])
    eU = np.array([info[i]["eU"] for i in S]); Uno = np.array([info[i]["Uno"] for i in S])
    Q = np.array([info[i]["Q"] for i in S]); inc = np.array([info[i]["Inc"] for i in S]) / 90.0
    lD = np.array([info[i]["lD"] for i in S])
    dg = np.array([b["dgrid_" + reading] for b in blk]); dB = np.array([b["dB"] for b in blk])
    return dict(y=y, U=U, T=T, eU=eU, Uno=Uno, gint=gint, Q=Q, inc=inc, lD=lD, dg=dg, dB=dB, n=len(S))


def delta_of(dg, logE):
    """per-galaxy deficit at per-galaxy log e (Chae units), interpolated on the grid."""
    return np.array([np.interp(le, LOGE_GRID, dg[i]) for i, le in enumerate(logE)])


def cols_of(a, which, U=None, T=None):
    U = a["U"] if U is None else U; T = a["T"] if T is None else T
    if which == "C":
        return [U, a["gint"], a["Q"], a["inc"], a["lD"]]
    return [U, T, a["gint"], a["Q"], a["inc"], a["lD"]]


def forecast(a, which, rng):
    n = a["n"]; groups = tertile_groups(a["lD"]); hasT = which != "C"
    d_real = delta_of(a["dg"], a["U"])
    bpred = ols(d_real, design(cols_of(a, which)))[1]
    sd_delta = float(np.std(d_real))
    res = {k: [] for k in ("b0", "bF1", "dF1", "idF1", "bF2", "bF3", "s0", "sF1", "cT0", "cTp", "dcT", "bTleak")}
    sdT = float(np.std(a["T"])) if hasT else float("nan")
    for r in range(NREAL):
        p = perm_within(groups, n, rng)
        Up = a["U"][p]; Tp = a["T"][p] if hasT else None
        X = design(cols_of(a, which, Up, Tp))
        b0 = ols(a["y"], X); res["b0"].append(b0[1])
        dP = delta_of(a["dg"], Up)
        res["bF1"].append(ols(a["y"] + dP, X)[1]); res["dF1"].append(res["bF1"][-1] - b0[1])
        res["idF1"].append(abs(res["dF1"][-1] - ols(dP, X)[1]))
        mu = a["U"].mean(); Ut = mu + math.sqrt(0.5) * (Up - mu); Uo = Ut + rng.normal(0, math.sqrt(0.5) * np.std(a["U"]), n)
        res["bF2"].append(ols(a["y"] + delta_of(a["dg"], Ut), design(cols_of(a, which, Uo, Tp)))[1])
        if np.all(np.isfinite(a["Uno"])) and which != "K":
            res["bF3"].append(ols(a["y"] + delta_of(a["dg"], a["Uno"][p]), X)[1])
        Xd = np.column_stack([np.ones(n), dP])
        res["s0"].append(ols(a["y"], Xd)[1]); res["sF1"].append(ols(a["y"] + dP, Xd)[1])
        if hasT:
            res["cT0"].append(b0[2])
            beta_T = sd_delta
            cp = ols(a["y"] + beta_T * (Tp - Tp.mean()) / sdT, X)
            res["cTp"].append(cp[2]); res["dcT"].append(cp[2] - b0[2]); res["bTleak"].append(cp[1] - b0[1])
    R = {k: np.array(v) for k, v in res.items()}
    sd0 = float(np.std(R["b0"])); out = dict(n=n, b_pred=float(bpred), sd_delta=sd_delta, mean_delta=float(np.mean(d_real)),
                                             b0_mean=float(R["b0"].mean()), b0_sd=sd0)
    for k in ("bF1", "bF2", "bF3"):
        if len(R[k]): out[k + "_mean"] = float(R[k].mean()); out["S_" + k[1:]] = float((R[k].mean() - R["b0"].mean()) / sd0)
    out["s0_mean"] = float(R["s0"].mean()); out["s0_sd"] = float(np.std(R["s0"])); out["sF1_mean"] = float(R["sF1"].mean())
    out["S_direct"] = float((R["sF1"].mean() - R["s0"].mean()) / np.std(R["s0"]))
    lam = float(max(0.0, 1 - np.mean(a["eU"] ** 2) / np.var(a["U"]))) if np.all(np.isfinite(a["eU"])) else float("nan")
    out["lambda_table"] = lam; out["b_dilute_table"] = lam * bpred if lam == lam else float("nan")
    out["K2_pass"] = bool(abs(out["b0_mean"]) < 3 * sd0 / math.sqrt(NREAL))
    out["dF1_mean"] = float(R["dF1"].mean())
    out["K3_identity_max"] = float(R["idF1"].max()); out["K3_pass"] = bool(out["K3_identity_max"] <= 1e-10)  # D4
    out["S_real"] = float(abs(bpred) / sd0); out["b_BL_real"] = float(out["b0_mean"] + bpred)            # D4
    if hasT:
        sdc = float(np.std(R["cT0"])); out["cT0_sd"] = sdc; out["cT_target"] = sd_delta / sdT
        out["cTp_mean"] = float(R["cTp"].mean()); out["S_T"] = float((R["cTp"].mean() - R["cT0"].mean()) / sdc)
        out["leak_b_in_sd0"] = float(R["bTleak"].mean() / sd0)
        out["dcT_mean"] = float(R["dcT"].mean())
        out["K4_pass"] = bool(abs(out["dcT_mean"] - out["cT_target"]) <= 0.10 * abs(out["cT_target"]))  # D3
        r = np.corrcoef(a["U"], a["T"])[0, 1]; out["corr_UT"] = float(r)
        Xo = np.column_stack(cols_of(a, which)); vif = []
        for j in (0, 1):
            others = np.column_stack([np.ones(n)] + [Xo[:, k] for k in range(Xo.shape[1]) if k != j])
            fit = others @ ols(Xo[:, j], others); r2 = 1 - np.var(Xo[:, j] - fit) / np.var(Xo[:, j]); vif.append(1 / (1 - r2))
        out["VIF_U"], out["VIF_T"] = float(vif[0]), float(vif[1])
    return out


def word(b, sb, bBL, S, bZ=0.0):
    if not (abs(S) >= 2) or np.sign(S) != np.sign(bBL - bZ): return "NO POWER"
    z0 = (b - bZ) / sb; z1 = (b - bBL) / sb   # D3: no-effect line from the forecast
    b = b - bZ; bBL = bBL - bZ
    if abs(z0) < 2 and abs(z1) < 2: return "NO POWER"
    if np.sign(b) != np.sign(bBL) and abs(z0) >= 2: return "OPPOSITE SIGN"
    if abs(z1) < 2 and abs(z0) >= 2: return "UNIFORM-FIELD SLOPE AS THE BARE LAW PREDICTS"
    if abs(z0) < 2 and abs(z1) >= 2: return "NO UNIFORM-FIELD SLOPE"
    return "BETWEEN" if abs(b) < abs(bBL) else "STEEPER THAN THE BARE LAW PREDICTS"


def tword(c, sc, ST):
    if not (ST >= 2): return "PROXY TOO WEAK"
    return "LOADS" if abs(c / sc) >= 2 else "DOES NOT LOAD"


def main():
    mode = sys.argv[sys.argv.index("--mode") + 1]
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    P(f"EFT1 --mode {mode}. POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
    gals, pre, B, info, H0 = assemble()
    J = dict(mode=mode, criteria="3a0d417fd9")
    if mode == "ka":
        lct = json.load(open(os.path.join(LCT1D, "lct1_rar_residuals_real.json")))
        ok = True
        for f in FOOTS:
            ref = {r["name"]: r for r in lct[f]["per_galaxy"]}; mx = 0.0; nn = 0
            for i, q in enumerate(gals):
                r = ref.get(q["name"])
                if r is None: continue
                for k in ("E0", "A0", "EB"):
                    a, b = B[f][i]["full"][k], r[k]
                    if np.isfinite(a) or np.isfinite(b):
                        mx = max(mx, abs(a - b) if (np.isfinite(a) and np.isfinite(b)) else 1.0); nn += 1
            P(f"K0 [{f}] full-curve E0 / A0 / EB vs LCT1 per_galaxy: {nn} values, max |diff| {mx:.2e} (line 1e-10) -> {'PASS' if mx <= 1e-10 else 'FAIL'}")
            ok &= mx <= 1e-10
            x = np.logspace(-3, 2, 50); d0 = float(np.max(np.abs(g_law_efe(x, 0.0) / (nu(x) * x) - 1)))
            dmax = max(float(np.nanmax(B[f][i][lab]["dgrid_N"])) for i in range(len(gals)) for lab in ("prim", "sens") if B[f][i][lab] is not None)
            Lr = 10.0 * (-1.0 / (2 * 100.0 * math.sqrt(0.25 + 0.1))) / float(nu(10.0)); lim = float(g_law_efe(np.array([0.001]), 10.0)[0] / 0.001 / (nu(10.0) * (1 + Lr / 3)) - 1)  # D2
            P(f"K1 [{f}] e=0 vs isolated max rel diff {d0:.1e} (1e-12); max deficit on grid {dmax:+.2e} (must be <= 0); "
              f"g/g_N / [nu(10)(1+L/3)] - 1 at e=10, x=0.001 (D2): {lim:+.5f} (|.| <= 0.002)")
            ok &= d0 <= 1e-12 and dmax <= 1e-15 and abs(lim) <= 0.002
        for f in FOOTS:
            for w in ("A", "C", "K"):
                for u in (False, True):
                    S = sample(info, B, f, w, u)
                    P(f"  sample {w} {'undisturbed' if u else 'full'} [{f}]: {len(S)} galaxies; members {int(np.nansum([info[i]['member'] for i in S]))}; "
                      f"sensitivity-outer available {sum(B[f][i]['sens'] is not None for i in S)}")
        P(f"KNOWN ANSWERS K0-K1: {'PASS' if ok else 'FAIL'}"); J["pass"] = bool(ok)
        open(os.path.join(HERE, "eft1_ka.out"), "w").write("\n".join(L) + "\n"); return
    if mode == "forecast":
        J["forecast"] = {}
        for f in FOOTS:
            for w in ("A", "C", "K"):
                for u in (False, True):
                    S = sample(info, B, f, w, u); a = arrays(info, B, f, S, w)
                    rng = np.random.default_rng(SEED)
                    o = forecast(a, w, rng); key = f"{f}|{w}|{'und' if u else 'full'}"; J["forecast"][key] = o
                    P(f"[{key}] N {o['n']}; P1 deficit mean {o['mean_delta']:+.4f} sd {o['sd_delta']:.4f} dex; b_pred {o['b_pred']:+.4f}; "
                      f"Z: b0 {o['b0_mean']:+.4f} +- {o['b0_sd']:.4f}; F1 {o['bF1_mean']:+.4f} (paired {o['dF1_mean']:+.4f}; S {o['S_F1']:.2f}); F2 {o['bF2_mean']:+.4f} (S {o['S_F2']:.2f})"
                      + (f"; F3 {o['bF3_mean']:+.4f} (S {o['S_F3']:.2f})" if 'bF3_mean' in o else "")
                      + f"; lambda_table {o['lambda_table']:.2f} -> diluted slope {o['b_dilute_table']:+.4f}"
                      f"\n    D4: b_BL = {o['b_BL_real']:+.4f}, |S| = {o['S_real']:.2f}; K3 identity max {o['K3_identity_max']:.1e}")
                    P(f"    direct: s0 {o['s0_mean']:+.3f} +- {o['s0_sd']:.3f}; F1 s {o['sF1_mean']:+.3f}; S_direct {o['S_direct']:.2f}; "
                      f"K2 {'PASS' if o['K2_pass'] else 'FAIL'}; K3 {'PASS' if o['K3_pass'] else 'FAIL'}"
                      + (f"; tide: target c_T {o['cT_target']:+.4f}, recovered (paired) {o['dcT_mean']:+.4f}, S_T {o['S_T']:.2f}, leak into b {o['leak_b_in_sd0']:+.2f} sd0; "
                         f"corr(U,T) {o['corr_UT']:+.2f}, VIF U {o['VIF_U']:.2f} T {o['VIF_T']:.2f}; K4 {'PASS' if o['K4_pass'] else 'FAIL'}" if w != "C" else ""))
        json.dump(J, open(os.path.join(HERE, "eft1_forecast.json"), "w"), indent=1)
        open(os.path.join(HERE, "eft1_forecast.out"), "w").write("\n".join(L) + "\n"); return
    if mode == "data":
        FC = json.load(open(os.path.join(HERE, "eft1_forecast.json")))["forecast"]
        J["data"] = {}; J["per_galaxy"] = {}
        for f in FOOTS:
            for w in ("A", "C", "K"):
                for u in (False, True):
                    key = f"{f}|{w}|{'und' if u else 'full'}"; fc = FC[key]; S = sample(info, B, f, w, u)
                    a = arrays(info, B, f, S, w); X = design(cols_of(a, w)); n = a["n"]
                    rng = np.random.default_rng(SEED)
                    coef = ols(a["y"], X); sb, ci = bootstrap(a["y"], X, 1, rng)
                    groups = tertile_groups(a["lD"]); bp = np.empty(NPERM)
                    for k in range(NPERM):
                        p = perm_within(groups, n, rng); bp[k] = ols(a["y"], design(cols_of(a, w, a["U"][p], a["T"][p] if w != "C" else None)))[1]
                    pperm = float((1 + np.sum(np.abs(bp) >= abs(coef[1]) - 1e-15)) / (1 + NPERM))
                    W_ = word(coef[1], sb, fc["b_BL_real"], -fc["S_real"] if fc["b_pred"] < 0 else fc["S_real"], fc["b0_mean"])  # D4
                    o = dict(n=n, b=float(coef[1]), sb=sb, ci=list(ci), p_perm=pperm, word=W_, b_BL=fc["b_BL_real"], S=fc["S_real"], bZ=fc["b0_mean"], s0=fc["s0_mean"], sBL=fc["sF1_mean"])
                    d_real = delta_of(a["dg"], a["U"]); o["b_sweep"] = float(ols(a["dB"], X)[1]); o["n_sweep_moved"] = int(np.sum(a["dB"] < 0))
                    Xd = np.column_stack([np.ones(n), d_real]); s = ols(a["y"], Xd)[1]; ss, sci = bootstrap(a["y"], Xd, 1, rng)
                    o.update(s=float(s), ss=ss, word_direct=word(s, ss, fc["sF1_mean"], fc["S_direct"], fc["s0_mean"]))
                    Xd2 = np.column_stack([d_real] + cols_of(a, w)[1:]); Xd2 = np.column_stack([np.ones(n), Xd2])
                    o["s_cov"] = float(ols(a["y"], Xd2)[1]); o["ss_cov"] = bootstrap(a["y"], Xd2, 1, rng)[0]
                    if w != "C":
                        sc = bootstrap(a["y"], X, 2, rng)[0]; o.update(cT=float(coef[2]), scT=sc, tword=tword(coef[2], sc, fc["S_T"]))
                    # sensitivities (no word)
                    sens = {}
                    Xr = design(cols_of(a, w), rank=True); yr = zrank(a["y"]); br = ols(yr, Xr)[1]
                    sens["rank"] = (float(br), bootstrap(yr, Xr, 1, rng, 500)[0])
                    for res in ("E0", "EB"):
                        ar = arrays(info, B, f, S, w, resid=res); sens[res] = (float(ols(ar["y"], X)[1]), bootstrap(ar["y"], X, 1, rng, 500)[0])
                    Ss = sample(info, B, f, w, u, outer="sens")
                    if len(Ss) >= 12:
                        as_ = arrays(info, B, f, Ss, w, outer="sens"); Xs = design(cols_of(as_, w))
                        sens["outer_gbar_lt_0.1a0"] = (float(ols(as_["y"], Xs)[1]), bootstrap(as_["y"], Xs, 1, rng, 500)[0], int(len(Ss)),
                                                     float(ols(delta_of(as_["dg"], as_["U"]), Xs)[1]))
                    if w != "K":
                        Xn = design(cols_of(a, w, a["Uno"])); sens["noclu"] = (float(ols(a["y"], Xn)[1]), bootstrap(a["y"], Xn, 1, rng, 500)[0])
                        aA = arrays(info, B, f, S, w, reading="A"); sens["b_pred_actual_number_reading"] = float(ols(delta_of(aA["dg"], aA["U"]), X)[1])
                    o["sens"] = sens; J["data"][key] = o
                    if w == "A" and not u:
                        J["per_galaxy"][f] = [dict(name=info[i]["name"], r=float(a["y"][j]), U=float(a["U"][j]), T=float(a["T"][j]), delta=float(d_real[j]),
                                                   dB=float(a["dB"][j])) for j, i in enumerate(S)]
                    P(f"[{key}] N {n}: b = {o['b']:+.4f} +- {sb:.4f} (95 % {ci[0]:+.4f} .. {ci[1]:+.4f}; perm p {pperm:.3f}); no-effect line {o['bZ']:+.4f}, b_BL {o['b_BL']:+.4f}, S {o['S']:.2f} -> **{W_}**")
                    P(f"    form B SWEEP projected slope {o['b_sweep']:+.4f} ({o['n_sweep_moved']} moved); direct s = {o['s']:+.3f} +- {ss:.3f} (no-effect {o['s0']:+.3f}, bare law {o['sBL']:+.3f}) -> {o['word_direct']}; "
                      f"with covariates {o['s_cov']:+.3f} +- {o['ss_cov']:.3f}"
                      + (f"; tide c_T {o['cT']:+.4f} +- {o['scT']:.4f} -> {o['tword']}" if w != "C" else ""))
                    P("    sensitivities (no word): " + "; ".join(f"{k} {v[0]:+.4f}" + (f" +- {v[1]:.4f}" if isinstance(v, tuple) else "")
                                                       + (f" (N {v[2]}, b_pred {v[3]:+.4f})" if isinstance(v, tuple) and len(v) == 4 else "")
                                                       if isinstance(v, tuple) else f"{k} {v:+.4f}" for k, v in sens.items()))
        json.dump(J, open(os.path.join(HERE, "eft1_data.json"), "w"), indent=1)
        open(os.path.join(HERE, "eft1_data.out"), "w").write("\n".join(L) + "\n"); return


if __name__ == "__main__":
    main()
