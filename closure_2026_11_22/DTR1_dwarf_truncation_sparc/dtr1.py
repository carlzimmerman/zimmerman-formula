#!/usr/bin/env python3
"""DTR1 (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt; AMENDMENTS.md A1): does the dwarf charge shortfall (CLA2's D < 1)
truncate the law inside SPARC's last measured point?  Readings R (rearranged) and P (as delivered), both footings.
PD1's SPARC machinery (QX8 loading, exact-field term, Upsilon refit, pooled statistic, share table) transcribed from
closure_2026_11_09/PD1_phantom_is_dust/pd1.py; CLA2's `analyse` / `rowval` executed read-only from cla2_grade.py's prefix
(as cla2_posthoc_P1.py does).
    python3 -I -B dtr1.py          -> dtr1.json / dtr1.out
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 FITTED; not theory closed; adopts nothing."""
import os, sys, json, math, io, contextlib, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
CL6 = os.path.join(REPO, "closure_2026_11_06"); CLA2 = os.path.join(REPO, "closure_2026_11_21", "CLA2_clumpy_assembly_clean")
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]; T0 = time.time()
L = []
def P(s=""): print(s, flush=True); L.append(str(s))
G, MS, PC = 6.6743e-11, 1.98892e30, 3.0857e16; MPC = 1e6 * PC; KPC = 1e3 * PC; G_KPC = 4.3009172706e-6
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}; FOOTS = ("canonical", "alt")
def glaw(g, a0): g = np.asarray(g, float); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))
def X(x): return np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5
def Xinv(v): return math.sqrt((v + 0.5) ** 2 - 0.25)
def Mph(r, Mb, a0):
    if r <= 0: return 0.0
    y = G * Mb / r ** 2 / a0; return Mb * (math.sqrt(0.25 + 1.0 / y) - 0.5)
# ---------------- PD1's background + shell solver + share table (transcribed, for KA1)
class BG:
    def __init__(s, OB, OD, h, OR_h2=4.15e-5):
        s.OB, s.OD, s.h = OB, OD, h; s.R = OD / OB; s.Om = (OB + OD) / h ** 2; s.Orr = OR_h2 / h ** 2; s.OL = 1 - s.Om - s.Orr
        s.H0s = 100 * h * 1e3 / MPC; s.RHOC = 3 * s.H0s ** 2 / (8 * math.pi * G); s.RHO_M0 = s.Om * s.RHOC; s.RHO_D0 = OD / h ** 2 * s.RHOC
    def Hs(s, a): return s.H0s * math.sqrt(s.Orr / a ** 4 + s.Om / a ** 3 + s.OL)
    def shell(s, xL, dM, a0, a_end=1.0):
        AI = 1 / 1001.0
        def rhs(t, y):
            a, r, v = y; acc = -(4 * math.pi * G / 3) * (s.RHO_M0 / a ** 3 + 2 * s.Orr * s.RHOC / a ** 4 - 2 * s.OL * s.RHOC) * r; gN = G * dM / r ** 2
            acc -= (float(glaw(gN, a0)) if a0 > 0 else gN); return [a * s.Hs(a), v, acc]
        def turn(t, y): return y[2]
        turn.terminal, turn.direction = True, -1
        def end(t, y): return y[0] - a_end
        end.terminal = True
        r0 = xL * AI; so = solve_ivp(rhs, (0, 3e18), [AI, r0, s.Hs(AI) * r0], events=(turn, end), rtol=1e-9, atol=[1e-12, r0 * 1e-12, 1e-6], method="DOP853")
        if so.t_events[0].size: return "early", so.y_events[0][0]
        return "late", so.y_events[1][0] if so.t_events[1].size else so.y[:, -1]
    def r_ta(s, dM, a0, a_end=1.0):
        lo, hi = math.log(1e-6 * MPC), math.log(1e3 * MPC)
        for _ in range(60):
            mid = 0.5 * (lo + hi); kind, st = s.shell(math.exp(mid), dM, a0, a_end)
            if kind == "early": lo = mid
            else: hi = mid
            if hi - lo < 1e-7: break
        kind, st = s.shell(math.exp(hi), dM, a0, a_end); return float(st[1]), math.exp(hi)
Q15 = json.load(open(os.path.join(CL6, "QX15_cmb_primary_likelihood", "qx15.json")))
def footing_bg(f): th = Q15["footings"][f]["main"]["theta"]; return BG(th["omega_b"], th["omega_d"], float(Q15["footings"][f]["main"]["h"]))
LM = np.arange(7.0, 15.001, 0.25)
def share_table(B, a0, z):
    aE = 1 / (1 + z); rows = []
    for m in LM:
        Mb = 10 ** m * MS; rms, xL = B.r_ta(Mb * (1 + B.R), 0.0, aE)
        sh = B.RHO_D0 * 4 * math.pi / 3 * xL ** 3 + B.R * Mb; mp = Mph(rms, Mb, a0)
        rt = brentq(lambda r: Mph(r, Mb, a0) - sh, 1e-6 * KPC, rms) if mp > sh else rms
        rows.append(dict(logMb=float(m), R_trunc_kpc=rt / KPC, R_ms_Mpc=rms / MPC, leftover_over_Mb=max(0.0, sh - mp) / Mb))
    return rows
def interp(tab, key, m): return float(10 ** np.interp(m, [r["logMb"] for r in tab], np.log10(np.maximum([r[key] for r in tab], 1e-300))))
def halo_of(tab, Mb_sun):
    """PD1's halo_of (trunc on): R_trunc (m), R_ms (m), leftover (kg)."""
    m = math.log10(Mb_sun); rms = interp(tab, "R_ms_Mpc", m) * MPC
    rt = interp(tab, "R_trunc_kpc", m) * KPC; lm = np.array([r["logMb"] for r in tab]); lv = np.array([r["leftover_over_Mb"] for r in tab])
    j = int(np.clip(np.searchsorted(lm, m), 1, len(lm) - 1)); left = (interp(tab, "leftover_over_Mb", m) * Mb_sun * MS) if (lv[j - 1] > 0 and lv[j] > 0) else 0.0
    return rt, rms, left
def m_left(r, left, rms): return left * min(r, rms) / rms if left > 0 else 0.0
# ---------------- SPARC (QX8 loader, PD1's precomputed exact-field term)
sys.path.insert(0, os.path.join(CL6, "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = a_
GALS = Q8.load_sparc(); lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
PRE = {f: [np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])]) for T in (np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))] for f in FOOTS}
for q in GALS: q["lMcat"] = math.log10(max(0.5 * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"], 1e-6) * 1e9)
def fit(q, Tf, ge):
    """PD1's per-galaxy fit: best Upsilon column; returns wr2, wr, ws, column, residual vector at that column."""
    lgp = np.log10(np.maximum(ge, 1e-300)) + Tf; OK, W = q["OK"], q["W"]; r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
    wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0); k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
    return dict(wr2=float(wr2[k]), wr=float(wr[k]), ws=float(ws[k]), col=k, res=r[:, k], ok=OK[:, k])
def pooled(rows):
    wr2 = sum(r["wr2"] for r in rows); wr = sum(r["wr"] for r in rows); ws = sum(r["ws"] for r in rows)
    return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws)) if ws > 0 else dict(rms=float("nan"), mean=float("nan"))
def grms(r): return math.sqrt(r["wr2"] / r["ws"])
LAWONLY = {f: [fit(q, Tf, glaw(q["GB"], A0[f])) for q, Tf in zip(GALS, PRE[f])] for f in FOOTS}
# ---------------- CLA2 prefix (read-only execution, as cla2_posthoc_P1.py)
_a = sys.argv; sys.argv = ["x"]; CG = {"__file__": os.path.join(CLA2, "cla2_grade.py"), "__name__": "lib"}
src = open(os.path.join(CLA2, "cla2_grade.py")).read(); cut = src.index("# ---------------- KA4")
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], CG["__file__"], "exec"), CG)
sys.argv = _a
DRAWS, load, analyse, rowval, PASSED, LAM = CG["DRAWS"], CG["load"], CG["analyse"], CG["rowval"], CG["PASSED"], CG["LAM"]
XS = CG["XS"]
PJ = json.load(open(os.path.join(CLA2, "cla2_posthoc_P1.json")))
def runset(lM, which):
    out = []
    if which == "GP":
        for s in PASSED[lM]: out.append((s, analyse(load("H", lM, s, 44, 1, LAM(lM, s)), 0.0)))
        return out
    for s, v in sorted(DRAWS[f"{lM:g}"].items(), key=lambda t: int(t[0])):
        its = v.get("prod_iters", [])
        if not its: continue
        it = next((i for i in its if i["pass"]), its[0])
        if it["N_rta"] < 1000: continue
        out.append((int(s), analyse(load("H", lM, int(s), 44, 1, it["lam"]), 0.0)))
    return out
RUNS = {(lM, w): runset(lM, w) for lM in (9.4, 10.45) for w in ("GP", "P1SET")}
def delivered(A, Mb_sun, r_kpc, mult=1.0):
    """C(<r) in Msun for a galaxy of M_b, self-similar in y = r / r_ta (A1: r_ta,gal = r_ta,j (M_b / M_b,j)^(1/3))."""
    rta_g = A["rta"] * (Mb_sun / 10 ** A["lMb"]) ** (1 / 3)
    rr = np.asarray(r_kpc, float) * A["rta"] / rta_g
    j = np.searchsorted(A["rs"], rr, side="left"); Cr = np.where(j > 0, A["Mp"][np.maximum(j - 1, 0)], 0.0)   # sum of m over r < rr (CLA2's step)
    return mult * Mb_sun * XS * Cr / A["Cta"], 2.8 * A["eps"] * rta_g / A["rta"]
# ---------------- D tables
GROUP = {"dwarf": 9.4, "control": 10.45}; SAMPLE = {"dwarf": (9.0, 9.8), "control": (10.3, 10.7)}
def Dvals(f, k, grp):
    lM = GROUP[grp]; pj = PJ[f"{f}|{lM}|z0.0|k{k}"]
    gp = [A["cells"][(f, k)]["D"] for _, A in RUNS[(lM, "GP")]]; p1 = [A["cells"][(f, k)]["D"] for _, A in RUNS[(lM, "P1SET")]]
    return dict(fit_target=pj["D_at_target"], slope=pj["slope"], target=lM, D_gp=float(np.median(gp)), D_low=float(min(p1)), D_high=float(max(p1)), n_gp=len(gp), n_p1=len(p1))
def D_at(dv, choice, lMb):
    if choice == "fit": return dv["fit_target"] * 10 ** (dv["slope"] * (lMb - dv["target"]))
    if isinstance(choice, float): return choice
    return dv[choice]
# ---------------- readings
def reading_R(q, f, Tf, D, k):
    a0 = A0[f]; Mb = 10 ** q["lMcat"]; Rk, dem, _ = rowval(f, 0.0, k, q["lMcat"]); rM = math.sqrt(G * Mb * MS / a0) / KPC
    if D >= 1.0: rt = math.inf
    else: rt = Xinv(D * dem) * rM
    g = q["GB"]; Rm = q["Rm"][:, None] / KPC
    if math.isfinite(rt): ge = np.where(Rm < rt, glaw(g, a0), g + G * D * dem * Mb * MS / (Rm * KPC) ** 2)
    else: ge = glaw(g, a0)
    return fit(q, Tf, ge), rt, Rk, (Rm[:, 0] >= rt)
def reading_P(q, f, Tf, A, mult, gi):
    a0 = A0[f]; Mb = 10 ** q["lMcat"]; Rk, dem, _ = rowval(f, 0.0, 2, q["lMcat"])
    Rkpc = q["R"]; C, rfl = delivered(A, Mb, Rkpc, mult); g = q["GB"]; ph = glaw(g, a0) - g; pc = G * C[:, None] * MS / (q["Rm"][:, None]) ** 2
    graded = (Rkpc >= rfl)[:, None]; ge = np.where(graded, g + np.minimum(ph, pc), glaw(g, a0))
    k0 = LAWONLY[f][gi]["col"]; short = (Rkpc >= rfl) & (pc[:, 0] < ph[:, k0]) & q["OK"][:, k0]
    rt_meas = float(Rkpc[short].min()) if short.any() else math.inf
    rM = math.sqrt(G * Mb * MS / a0) / KPC; rg = np.geomspace(rfl, max(Rk, rfl * 1.0001), 400); Cg, _ = delivered(A, Mb, rg, mult)
    sh = Cg < X(rg / rM) * Mb; rt_cont = float(rg[sh].min()) if sh.any() else math.inf
    return fit(q, Tf, ge), rt_meas, rt_cont, rfl, short
def grade(rows, sample_idx, f):
    """rows: per galaxy dict(fitr, lawonly, rt, Rlast, beyond mask). Words per section 4."""
    sel = [rows[i] for i in sample_idx]; n = len(sel); tr = [r for r in sel if r["rt"] < r["Rlast"]]
    ft = len(tr) / n if n else float("nan")
    d_all = pooled([r["fitr"] for r in sel])["rms"] - pooled([r["law"] for r in sel])["rms"]
    d_sub = (pooled([r["fitr"] for r in tr])["rms"] - pooled([r["law"] for r in tr])["rms"]) if tr else 0.0
    bey = np.concatenate([r["fitr"]["res"][r["beyond"] & r["fitr"]["ok"]] for r in tr]) if tr else np.array([])
    med = float(np.median(bey)) if bey.size else 0.0
    if ft <= 0.10 and d_all <= 0.005: w = "INVISIBLE IN ROTATION CURVES"
    elif d_sub <= 0.010 and abs(med) <= 0.03: w = "VISIBLE BUT CONSISTENT"
    elif d_sub > 0.010 and med > 0.03: w = "SPARC EXCLUDES THE DWARF SHORTFALL"
    else: w = "VISIBLE, NOT DECIDED"
    ratio = np.array([r["rt"] / r["Rlast"] for r in sel])
    pct = [float(np.percentile(ratio, p)) if np.isfinite(ratio).all() else float(np.percentile(np.where(np.isfinite(ratio), ratio, 1e9), p)) for p in (16, 50, 84)]
    gal = [dict(name=r["name"], lMb=r["lMb"], Q=r["Q"], rt=r["rt"], Rlast=r["Rlast"], d_rms=grms(r["fitr"]) - grms(r["law"]),
                med_beyond=float(np.median(r["fitr"]["res"][r["beyond"] & r["fitr"]["ok"]])) if (r["beyond"] & r["fitr"]["ok"]).any() else None) for r in tr]
    return dict(word=w, n=n, n_trunc=len(tr), f_t=ft, delta_all=d_all, delta_sub=d_sub, med_beyond=med, n_beyond_pts=int(bey.size),
                rt_over_Rlast_16_50_84=pct, rms_law=pooled([r["law"] for r in sel])["rms"], rms_reading=pooled([r["fitr"] for r in sel])["rms"], truncated=gal)
ORDER = ["INVISIBLE IN ROTATION CURVES", "VISIBLE BUT CONSISTENT", "VISIBLE, NOT DECIDED", "SPARC EXCLUDES THE DWARF SHORTFALL"]
def worse(a, b): return a if ORDER.index(a) >= ORDER.index(b) else b
def line(tag, g):
    s = (f"{tag}: {g['word']}; n {g['n']}, truncated inside R_last {g['n_trunc']} (f_t {g['f_t']:.3f}); r_t/R_last 16/50/84 "
         + "/".join("inf" if v > 1e8 else f"{v:.2f}" for v in g["rt_over_Rlast_16_50_84"])
         + f"; rms law {g['rms_law']:.4f} -> {g['rms_reading']:.4f} (delta_all {g['delta_all']:+.4f}); delta_sub {g['delta_sub']:+.4f}, med_beyond {g['med_beyond']:+.3f} ({g['n_beyond_pts']} pts)")
    return s
def base_row(i, q, f): return dict(name=q["name"], lMb=q["lMcat"], Q=q["meta"]["Q"], Rlast=float(q["R"][-1]), law=LAWONLY[f][i])
# ---------------- run
RES = dict(lane="DTR1", criteria_sha256=SHA, amendments=["A1 (pre-number)"], note="TEST lane; adopts nothing; kappa = 1/2 FITTED; not theory closed")
P(f"DTR1; criteria sha256 {SHA}; A1 pre-number; SPARC galaxies {len(GALS)}")
IDX = {grp: [i for i, q in enumerate(GALS) if lo <= q["lMcat"] <= hi] for grp, (lo, hi) in SAMPLE.items()}
IDXQ = {grp: [i for i in IDX[grp] if GALS[i]["meta"]["Q"] <= 2] for grp in IDX}
RLAST = {grp: [float(GALS[i]["R"][-1]) for i in IDX[grp]] for grp in IDX}
for grp in IDX: P(f"sample {grp}: n {len(IDX[grp])} (Q<=2: {len(IDXQ[grp])}); R_last kpc 16/50/84 " + "/".join(f"{np.percentile(RLAST[grp], p):.1f}" for p in (16, 50, 84)) + f", max {max(RLAST[grp]):.1f}")
KA = {}
for f in FOOTS:
    a0 = A0[f]; R = RES.setdefault(f, {}); P(f"\n===== {f} (a0 {a0:.4e}) =====")
    # KA1 / KA2
    tab = share_table(footing_bg(f), a0, 0.0); rows = []; rts = []; inside = []
    for q, Tf in zip(GALS, PRE[f]):
        R_ = q["R"]; VB2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
        Mbs = max(float(np.max(np.clip(VB2 * R_ / G_KPC, 0, None))), 1e3); rt, rms_, left = halo_of(tab, Mbs); g = q["GB"]
        gt = G * Mbs * MS / rt ** 2; ph_t = float(glaw(gt, a0)) - gt; ins = (q["Rm"] < rt)[:, None]
        ge = np.where(ins, glaw(g, a0), g + ph_t * (rt / q["Rm"][:, None]) ** 2) + (np.array([G * m_left(r_, left, rms_) / r_ ** 2 for r_ in q["Rm"]])[:, None] if left > 0 else 0.0)
        rows.append(fit(q, Tf, ge)); rts.append(rt / KPC); inside.append(rt / KPC < R_[-1])
    k1 = pooled(rows)["rms"]; k2 = pooled(LAWONLY[f])["rms"]; med = float(np.median(rts))
    ref1, refm, ref2 = {"canonical": (0.0563, 186.1, 0.0560), "alt": (0.0558, 169.4, 0.0558)}[f]
    KA[f] = dict(KA1=dict(rms=k1, median_Rtrunc_kpc=med, frac_inside=float(np.mean(inside)), pass_=bool(abs(k1 - ref1) <= 2e-4 and abs(med / refm - 1) <= 0.01 and not any(inside))),
                 KA2=dict(rms=k2, pass_=bool(abs(k2 - ref2) <= 2e-4)))
    P(f"KA1 PD1 share truncation: rms {k1:.4f} (ref {ref1}), median R_trunc {med:.1f} kpc (ref {refm}), inside R_last {100*np.mean(inside):.0f} % -> {'PASS' if KA[f]['KA1']['pass_'] else 'FAIL'}")
    P(f"KA2 law-only rms {k2:.4f} (ref {ref2}) -> {'PASS' if KA[f]['KA2']['pass_'] else 'FAIL'}")
    # KA3
    mx = 0.0
    for i, q in enumerate(GALS):
        for k in (2, 3):
            Rk, dem, _ = rowval(f, 0.0, k, q["lMcat"]); rM = math.sqrt(G * 10 ** q["lMcat"] * MS / a0) / KPC; mx = max(mx, abs(Xinv(dem) * rM / Rk - 1))
    mxs = 0.0; mxn = 0.0
    for grp in ("dwarf", "control"):
        for i in IDX[grp]:
            q = GALS[i]
            for k in (2, 3):
                Rk, dem, _ = rowval(f, 0.0, k, q["lMcat"]); rM = math.sqrt(G * 10 ** q["lMcat"] * MS / a0) / KPC; mxs = max(mxs, abs(Xinv(dem) * rM / Rk - 1))
    for lg in (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5):
        for k in (2, 3):
            Rk, dem, _ = rowval(f, 0.0, k, lg); rM = math.sqrt(G * 10 ** lg * MS / a0) / KPC; mxn = max(mxn, abs(Xinv(dem) * rM / Rk - 1))
    KA[f]["KA3"] = dict(max_dev=mx, pass_=bool(mx <= 1e-3), max_dev_samples=mxs, max_dev_grid_nodes=mxn, A2_posthoc_pass=bool(mxn <= 1e-3 and mxs <= 0.01))
    P(f"KA3 R at D = 1: max |r_t/R_k - 1| over all 175 {mx:.2e} -> {'PASS' if mx <= 1e-3 else 'FAIL'} (as frozen); POST HOC A2: grid nodes {mxn:.1e}, dwarf+control samples {mxs:.2e} -> {'PASS' if KA[f]['KA3']['A2_posthoc_pass'] else 'FAIL'}")
    # KA4
    mx = 0.0
    for lM in (9.4, 10.45):
        for s, A in RUNS[(lM, "GP")]:
            for k in (2, 3):
                Rk, dem, _ = rowval(f, 0.0, k, A["lMb"]); C, _ = delivered(A, 10 ** A["lMb"], [Rk]); Dm = C[0] / 10 ** A["lMb"] / dem
                mx = max(mx, abs(Dm / A["cells"][(f, k)]["D"] - 1))
    KA[f]["KA4"] = dict(max_rel=mx, pass_=bool(mx <= 1e-6)); P(f"KA4 P profile at own mass vs CLA2 D (GP runs): max rel {mx:.2e} -> {'PASS' if mx <= 1e-6 else 'FAIL'}")
    KA[f]["all"] = all(v["pass_"] for v in KA[f].values() if isinstance(v, dict))
    KA[f]["all_A2"] = all((v.get("A2_posthoc_pass", v["pass_"])) for v in KA[f].values() if isinstance(v, dict))
    # D tables
    DV = {(grp, k): Dvals(f, k, grp) for grp in GROUP for k in (2, 3)}; R["D_tables"] = {f"{g_}|k{k}": v for (g_, k), v in DV.items()}
    for (grp, k), dv in DV.items():
        P(f"D {grp} k {k}: fit {dv['fit_target']:.3f} at {dv['target']} slope {dv['slope']:+.2f}; GP median {dv['D_gp']:.3f} (n {dv['n_gp']}); P1SET range {dv['D_low']:.3f}-{dv['D_high']:.3f} (n {dv['n_p1']})")
    # reading R
    R["R"] = {}
    for grp in GROUP:
        for choice in ("fit", "D_gp", "D_low", "D_high", 0.3, 0.1):
            wk = {}
            for k in (2, 3):
                rows = {}
                for i in IDX[grp]:
                    q = GALS[i]; D = D_at(DV[(grp, k)], choice, q["lMcat"]); fr, rt, Rk, bey = reading_R(q, f, PRE[f][i], D, k)
                    rows[i] = dict(base_row(i, q, f), fitr=fr, rt=rt, beyond=bey, D=D, Rk=Rk)
                full = [rows.get(i) for i in range(len(GALS))]
                g_ = grade(full, IDX[grp], f); g_["Rk_median_kpc"] = float(np.median([rows[i]["Rk"] for i in IDX[grp]])); g_["D_median"] = float(np.median([rows[i]["D"] for i in IDX[grp]]))
                g_["Q2"] = grade(full, IDXQ[grp], f) if IDXQ[grp] else None
                wk[k] = g_; P(line(f"R {grp} D={choice} k{k} (median D {g_['D_median']:.3f}, R_k {g_['Rk_median_kpc']:.1f} kpc)", g_))
                for t in g_["truncated"]:
                    P(f"    {t['name']:12s} logMb {t['lMb']:.2f} Q{t['Q']:.0f} r_t {t['rt']:.1f} R_last {t['Rlast']:.1f} kpc; d_rms {t['d_rms']:+.4f}; med_beyond " + ("n/a" if t["med_beyond"] is None else f"{t['med_beyond']:+.3f}"))
            R["R"][f"{grp}|{choice}"] = dict(k2=wk[2], k3=wk[3], word=worse(wk[2]["word"], wk[3]["word"]))
    # reading P
    R["P"] = {}
    for grp in GROUP:
        lM = GROUP[grp]
        for which, mult in (("GP", 1.0), ("P1SET", 1.0), ("GP", 0.3)):
            runs = RUNS[(lM, which)]; per = {}
            for i in IDX[grp]:
                q = GALS[i]; per[i] = [reading_P(q, f, PRE[f][i], A, mult, i) for _, A in runs]
            perrun = []
            for j in range(len(runs)):
                full = [None] * len(GALS)
                for i in IDX[grp]:
                    fr, rtm, rtc, rfl, short = per[i][j]; full[i] = dict(base_row(i, GALS[i], f), fitr=fr, rt=rtm, beyond=short, rtc=rtc, rfl=rfl)
                perrun.append(grade(full, IDX[grp], f))
            tag = f"P {grp} {which} x{mult}"
            if which == "GP":
                full = [None] * len(GALS)
                for i in IDX[grp]:
                    o = sorted(range(len(runs)), key=lambda j: per[i][j][1]); j = o[(len(runs) - 1) // 2]
                    fr, rtm, rtc, rfl, short = per[i][j]; full[i] = dict(base_row(i, GALS[i], f), fitr=fr, rt=rtm, beyond=short, rtc=rtc, rfl=rfl, run=runs[j][0])
                g_ = grade(full, IDX[grp], f); g_["Q2"] = grade(full, IDXQ[grp], f) if IDXQ[grp] else None
                g_["r_floor_median_kpc"] = float(np.median([full[i]["rfl"] for i in IDX[grp]]))
                g_["frac_pts_below_floor"] = float(np.mean(np.concatenate([GALS[i]["R"] < full[i]["rfl"] for i in IDX[grp]])))
                rc = np.array([full[i]["rtc"] for i in IDX[grp]]); rl = np.array([full[i]["Rlast"] for i in IDX[grp]])
                g_["rt_cont_over_Rlast_16_50_84"] = [float(np.percentile(np.where(np.isfinite(rc / rl), rc / rl, 1e9), p)) for p in (16, 50, 84)]
                g_["frac_cont_inside_Rlast"] = float(np.mean(rc < rl))
                g_["per_run_words"] = [p_["word"] for p_ in perrun]; R["P"][f"{grp}|{which}|x{mult}"] = g_
                P(line(tag + f" (r_floor median {g_['r_floor_median_kpc']:.1f} kpc; {100*g_['frac_pts_below_floor']:.0f} % of points below it)", g_))
                P(f"    continuous r_t^P/R_last 16/50/84 " + "/".join("inf" if v > 1e8 else f"{v:.2f}" for v in g_["rt_cont_over_Rlast_16_50_84"]) + f"; inside R_last {g_['frac_cont_inside_Rlast']:.3f}; per-run words {g_['per_run_words']}")
                for t in g_["truncated"]:
                    P(f"    {t['name']:12s} logMb {t['lMb']:.2f} Q{t['Q']:.0f} first short pt {t['rt']:.1f} R_last {t['Rlast']:.1f} kpc; d_rms {t['d_rms']:+.4f}; med_short " + ("n/a" if t["med_beyond"] is None else f"{t['med_beyond']:+.3f}"))
            else:
                ws_ = [p_["word"] for p_ in perrun]; R["P"][f"{grp}|{which}|x{mult}"] = dict(per_run=[{k_: v for k_, v in p_.items() if k_ != "truncated"} for p_ in perrun], words=ws_)
                P(f"{tag}: per-run words " + ", ".join(f"{ORDER.index(w)}" for w in ws_) + " (0 INVISIBLE, 1 CONSISTENT, 2 NOT DECIDED, 3 EXCLUDES); f_t per run " + ", ".join(f"{p_['f_t']:.2f}" for p_ in perrun)
                  + "; delta_all " + ", ".join(f"{p_['delta_all']:+.3f}" for p_ in perrun))
    # words
    wR = R["R"]["dwarf|fit"]["word"]; wP = R["P"]["dwarf|GP|x1.0"]["word"]
    m1 = R["R"]["dwarf|0.3"]["k2"]["word"] != ORDER[0] and R["R"]["dwarf|0.3"]["k3"]["word"] != ORDER[0]; m2 = R["P"]["dwarf|GP|x0.3"]["word"] != ORDER[0]
    R["MUTATE"] = dict(M1_bites=m1, M2_bites=m2)
    fR = ("NO VERDICT" if not KA[f]["all"] else (wR if m1 else "NO POWER")); fP = ("NO VERDICT" if not KA[f]["all"] else (wP if m2 else "NO POWER"))
    aR = ("NO VERDICT" if not KA[f]["all_A2"] else (wR if m1 else "NO POWER")); aP = ("NO VERDICT" if not KA[f]["all_A2"] else (wP if m2 else "NO POWER"))
    R["words"] = dict(R=fR, P=fP, R_under_A2=aR, P_under_A2=aP, control_R=R["R"]["control|fit"]["word"], control_P=R["P"]["control|GP|x1.0"]["word"])
    P(f"[{f}] words under POST HOC A2 (KA3 at grid nodes + samples): R {aR}; P {aP}")
    P(f"MUTATE M1 (R, D 0.3) bites: {m1}; M2 (P, x0.3) bites: {m2}")
    P(f"[{f}] WORDS: R {fR}; P {fP}; control R {R['words']['control_R']}, control P {R['words']['control_P']}  [{time.time()-T0:.0f} s]")
RES["known_answers"] = KA; RES["seconds"] = time.time() - T0
P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.")
json.dump(RES, open(os.path.join(HERE, "dtr1.json"), "w"), indent=1, default=lambda o: (None if (isinstance(o, float) and not math.isfinite(o)) else (bool(o) if isinstance(o, np.bool_) else float(o))))
open(os.path.join(HERE, "dtr1.out"), "w").write("\n".join(L) + "\n")
