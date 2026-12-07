# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA12 (CRITERIA.md): second repair of the self-interacting dark medium (DS) grader, then DS on SPARC half A if trusted.
Physics inputs exactly as PA7 / PA8 / PA10 (pa10.py imported read-only; it imports pa8, pa7, pa5 read-only).
Three fixes (DIAGNOSIS.md): (1) Jeans matching solved by 2-D cell bracketing (both residuals change sign in a cell)
plus multi-start Newton, lowest-rho0 valid root adopted; (2) radial grid 1e-3 to 1000 kpc and the matching radius r1
required inside r200; (3) joint gate G* = T2.SPARC (free Upsilon, unchanged) AND rms at fixed Upsilon 0.5 <= 0.0660.
    python3 -I -B pa12.py CONTROLS|TRUST|Z|MC|ALL|MUTATE      (stages cached in cache/)
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
ARG = sys.argv[1] if len(sys.argv) > 1 else "ALL"
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(HERE, "..", "PA10_self_interacting_grader_repair"))
import pa10 as P10                                  # read-only (changes directory on import; changed back below)
os.chdir(HERE)
P7 = P10.P7; P5 = P7.P5; GK = P7.GK; UPS = P7.UPS; I50 = P7.I50; NM = P10.NM; GAL = P10.GAL; FEET = P7.FEET; Q8 = P7.Q8
BAN = P5.BANNER; LINE = 0.0660; SETS = P10.SETS; ROWS = P10.ROWS
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)

# ---------------------------------------------------------------- fix 2: radial grid (24 points per decade, as PA10)
P10.RG = np.geomspace(1e-3, 1000.0, 145); P10.LRG = np.log(P10.RG); P10.DL = P10.LRG[1] - P10.LRG[0]
RG, LRG = P10.RG, P10.LRG
at_lr, r1_of, integ_at = P10.at_lr, P10.r1_of, P10.integ_at
I10 = int(np.searchsorted(RG, 0.01))

# ---------------------------------------------------------------- fix 1: the Jeans matching solver
SR_FAST = np.geomspace(0.08, 3.0, 32); OFF_FAST = np.arange(-4.0, 22.001, 0.25); K_FAST = 6
SR_DENSE = np.geomspace(0.04, 4.0, 96); OFF_DENSE = np.arange(-6.0, 26.001, 0.05)
def grid_eval(lMo, lrho, PHB, s0, w, Vs, SR, OFF):
    n = lMo.shape[0]; NC, NR = len(SR), len(OFF)
    LS = np.log(Vs)[:, None] + np.log(SR)[None, :]
    lr1 = np.zeros((n, NC)); core = np.zeros((n, NC), bool)
    for j in range(NC): lr1[:, j], core[:, j] = r1_of(LS[:, j], lrho, s0, w)
    ci = np.repeat(np.arange(n), NC)
    base = at_lr(lrho, lr1.ravel()) + at_lr(PHB, lr1.ravel()) / np.exp(2 * LS.ravel())
    lr0T = np.repeat(base, NR) + np.tile(OFF, n * NC); lsT = np.repeat(LS.ravel(), NR); lr1T = np.repeat(lr1.ravel(), NR); cT = np.repeat(ci, NR)
    lM = np.empty(len(lr0T)); lrh = np.empty(len(lr0T))
    for b in range(0, len(lr0T), 50000):
        sl = slice(b, b + 50000); lM[sl], lrh[sl], _ = integ_at(lr0T[sl], lsT[sl], PHB[cT[sl]], lr1T[sl])
    tM = np.repeat(at_lr(lMo, lr1.ravel()), NR); tR = np.repeat(at_lr(lrho, lr1.ravel()), NR); sh = (n, NC, NR)
    return (lM - tM).reshape(sh), (lrh - tR).reshape(sh), lr0T.reshape(sh), LS, core
def resid(x, y, lMo, lrho, PHB, s0, w):
    l1, c = r1_of(y, lrho, s0, w); A, B, _ = integ_at(x, y, PHB, l1)
    return A - at_lr(lMo, l1), B - at_lr(lrho, l1), c
def newton(x, y, lMo, lrho, PHB, s0, w, iters=40, tol=1e-8):
    for it in range(iters):
        F1, F2, c = resid(x, y, lMo, lrho, PHB, s0, w); h = 1e-5
        nrm = np.maximum(np.abs(F1), np.abs(F2)); act = np.isfinite(nrm) & (nrm > tol)
        if not act.any(): break
        A1, A2, _ = resid(x + h, y, lMo, lrho, PHB, s0, w); B1, B2, _ = resid(x, y + h, lMo, lrho, PHB, s0, w)
        J11, J21, J12, J22 = (A1 - F1) / h, (A2 - F2) / h, (B1 - F1) / h, (B2 - F2) / h
        det = J11 * J22 - J12 * J21; det = np.where(np.abs(det) < 1e-30, 1e-30, det)
        dx = -(J22 * F1 - J12 * F2) / det; dy = -(-J21 * F1 + J11 * F2) / det
        sc = np.minimum(1.0, 0.3 / np.maximum(np.maximum(np.abs(dx), np.abs(dy)), 1e-300))
        x = np.where(act, x + sc * dx, x); y = np.where(act, y + sc * dy, y)
    F1, F2, c = resid(x, y, lMo, lrho, PHB, s0, w)
    return x, y, np.maximum(np.abs(F1), np.abs(F2)), c
def solve12(Mout, lrho, PHB, s0, w, Vs, lr200, SR=SR_FAST, OFF=OFF_FAST, K=K_FAST, dmax=5.0):
    """Returns lr0, ls (nan if unsolved), status (0 no core, 1 solved, 2 candidate cells but no valid root, 3 no candidate cell),
    reason (0 none, 1 converged root rejected: r1 > r200, 2 rejected: sigma span or sub-grid central mass, 3 no converged root), minF."""
    n = Mout.shape[0]; lMo = np.log(Mout)
    Fm, Fd, L0, LS, core = grid_eval(lMo, lrho, PHB, s0, w, Vs, SR, OFF)
    a = [Fm[:, :-1, :-1], Fm[:, 1:, :-1], Fm[:, :-1, 1:], Fm[:, 1:, 1:]]; b = [Fd[:, :-1, :-1], Fd[:, 1:, :-1], Fd[:, :-1, 1:], Fd[:, 1:, 1:]]
    m = ((np.minimum.reduce(a) <= 0) & (np.maximum.reduce(a) >= 0) & (np.minimum.reduce(b) <= 0) & (np.maximum.reduce(b) >= 0)
         & (np.maximum.reduce([np.abs(v) for v in b]) < dmax) & (core[:, :-1] & core[:, 1:])[:, :, None] & np.isfinite(np.minimum.reduce(a)))
    cx = 0.25 * (L0[:, :-1, :-1] + L0[:, 1:, :-1] + L0[:, :-1, 1:] + L0[:, 1:, 1:]); cy = 0.5 * (LS[:, :-1] + LS[:, 1:])[:, :, None] + 0 * cx
    ci, xs, ys = [], [], []
    for i in range(n):
        if not m[i].any(): continue
        xx, yy = cx[i][m[i]], cy[i][m[i]]; o = np.argsort(xx)[:K]; ci += [i] * len(o); xs += list(xx[o]); ys += list(yy[o])
    ci = np.array(ci, int); ox = np.full(n, np.nan); oy = np.full(n, np.nan); reason = np.zeros(n, int); minF = np.full(n, np.inf)
    if len(ci):
        x, y, F, c = newton(np.array(xs), np.array(ys), lMo[ci], lrho[ci], PHB[ci], s0, w)
        lr1n, _ = r1_of(y, lrho[ci], s0, w); _, _, Mf = integ_at(x, y, PHB[ci], lr1n, full=True)
        Mr1 = np.exp(at_lr(np.log(np.maximum(Mf, 1e-300)), lr1n)); srat = np.exp(y) / Vs[ci]
        conv = (F < 1e-6) & c; in200 = lr1n <= lr200[ci]; sane = (srat >= 0.04) & (srat <= 4.0) & (Mf[:, I10] < 0.01 * Mr1)
        good = conv & in200 & sane
        for k in range(len(ci)):
            i = ci[k]; minF[i] = min(minF[i], F[k]) if np.isfinite(F[k]) else minF[i]
            if good[k] and not (ox[i] <= x[k]): ox[i] = x[k]; oy[i] = y[k]
            elif conv[k] and not good[k]: reason[i] = 1 if not in200[k] else max(reason[i], 2) if reason[i] != 1 else 1
    found = np.isfinite(ox); anycore = core.any(1); ncand = m.reshape(n, -1).sum(1)
    status = np.where(~anycore, 0, np.where(found, 1, np.where(ncand > 0, 2, 3)))
    reason = np.where(status >= 2, np.where(reason > 0, reason, 3), 0)
    return ox, oy, status, reason, minF

def job12(a):
    """Copy of PA10's job with solve12 in place of PA10's solve (fallback rule unchanged: unsolved -> the D halo)."""
    nm, s0, w, sh, cw, resp, dls, Ulist, src, gfac, lMs_, lcs_ = a
    q = GAL[nm]; sq = GAL[src]; Ul = np.asarray(Ulist, float); R = q["R"]; nU = len(Ul); nd = len(dls); DL = P10.DL
    Mtab = np.maximum(R[None, :] * P7.vb2(q, Ul[:, None]) / GK, 0.0)
    Mbg = np.array([np.where(RG < R[0], Mt[0] * (RG / R[0]) ** 3, np.interp(RG, R, Mt)) for Mt in Mtab])
    PHB1 = np.concatenate([np.zeros((nU, 1)), np.cumsum(0.5 * DL * (GK * Mbg[:, 1:] / RG[1:] + GK * Mbg[:, :-1] / RG[:-1]), 1)], 1)
    lM = np.concatenate([P7.lm200_of_ms(P7.lms_of(sq, Ul), sh, cw) + dM + lMs_ for dM, dc in dls])
    lc = np.concatenate([np.log10(P7.c_rel(P7.lm200_of_ms(P7.lms_of(sq, Ul), sh, cw) + dM + lMs_, cw)) + dc + lcs_ for dM, dc in dls])
    Mbg_ = np.tile(Mbg, (nd, 1)); PHB = np.tile(PHB1, (nd, 1)); Mbt = np.tile(Mtab[:, -1], nd)
    if resp == "none":
        Mout = P7.nfw_M(RG[None, :], lM[:, None], lc[:, None]); MR = P7.nfw_M(R[None, :], lM[:, None], lc[:, None])
    else:
        Mout = P7.ac_M(RG[None, :] + 0 * Mbg_, Mbg_, Mbt[:, None], lM[:, None], lc[:, None])
        MR = P7.ac_M(R[None, :] + 0 * lM[:, None], np.tile(Mtab, (nd, 1)), Mbt[:, None], lM[:, None], lc[:, None])
    lrho = np.log(np.maximum(np.gradient(Mout, LRG, axis=1) / (4 * math.pi * RG ** 3), 1e-300))
    Vs = np.sqrt(GK * np.max((Mout + Mbg_) / RG, 1)); lr200 = np.log(P7.r200(10 ** lM))
    if s0 > 0: x, y, status, reason, minF = solve12(Mout, lrho, PHB, s0, w, Vs, lr200)
    else: x = y = np.full(len(lM), np.nan); status = np.zeros(len(lM), int); reason = status.copy(); minF = np.zeros(len(lM))
    ok = status == 1; Mfin = MR.copy()
    if ok.any():
        lr1, _ = r1_of(y[ok], lrho[ok], s0, w); _, _, Mi = integ_at(x[ok], y[ok], PHB[ok], lr1, full=True)
        MiR = np.exp(np.array([np.interp(np.log(R), LRG, np.log(np.maximum(mm, 1e-300))) for mm in Mi]))
        Mfin[ok] = np.where(np.log(R)[None, :] < lr1[:, None], MiR, MR[ok])
    f = lambda M: (GK * M / R[None, :] ** 2 * P7.ACC * gfac).reshape(nd, nU, -1).transpose(0, 2, 1)
    return dict(g=f(Mfin), gD=f(MR), ok=(status != 2) & (status != 3), status=status.reshape(nd, nU), reason=reason.reshape(nd, nU),
                minF=minF.reshape(nd, nU), core=(status != 0).reshape(nd, nU))
P10.job = job12                                     # PA10's J / mock_recover now run through the repaired solver
def Jw(a): return P10.J(*a)

# ---------------------------------------------------------------- fix 3: the joint gate G*
def fixed_row(q, lgp):
    qf = dict(q); qf["OK"] = q["OK"][:, I50:I50 + 1]; return P5.fit_mean(qf, lgp[:, I50:I50 + 1])
def fixed_rms(rows):
    return float(math.sqrt(sum(float(r[0]) for r in rows) / sum(float(r[1]) for r in rows)))
def gstar_from_rows(rows_free, rows_fixed):
    o = P5.pool(rows_free); fx = fixed_rms(rows_fixed)
    return dict(rms=o["rms"], U=o["U"], gate_free=o["gate"], rms_fixed=fx, gate=bool(o["gate"] and fx <= LINE),
                word=("PASSES" if (o["gate"] and fx <= LINE) else "FAILS"), word_free_only=("PASSES" if o["gate"] else "FAILS"))
def gstar(names, gd, mask=None):
    rf, rx = [], []
    for nm in names:
        q = GAL[nm]
        if mask is not None:
            q = dict(q); q["OK"] = q["OK"] & mask[nm][:, None]
            if not q["OK"].any(): continue
        lgp = np.log10(np.maximum(q["GB"] + gd[nm], 1e-300)); rf.append(P5.fit_mean(q, lgp)); rx.append(fixed_row(q, lgp))
    return gstar_from_rows(rf, rx)
def gstar_formB(names, f, mask=None):
    SP = {it["name"]: it for it in P5.sparc_set(f)}; a0 = Q8.FOOT[f]; rf, rx = [], []
    for nm in names:
        q = GAL[nm]
        if mask is not None:
            q = dict(q); q["OK"] = q["OK"] & mask[nm][:, None]
            if not q["OK"].any(): continue
        lgp = np.log10(np.maximum(Q8.nu(q["GB"] / a0) * q["GB"], 1e-300)) + SP[nm]["Tf"]; rf.append(P5.fit_mean(q, lgp)); rx.append(fixed_row(q, lgp))
    return gstar_from_rows(rf, rx)

# ---------------------------------------------------------------- stages
def stage(name, fn):
    p = os.path.join(CACHE, f"{name}.json")
    if os.path.exists(p): r = json.load(open(p)); r.pop("banner", None); return r
    st = os.statvfs(HERE); assert st.f_bavail * st.f_frsize / 1e9 > 60, "disk"
    t = time.time(); r = fn(); r["_sec"] = round(time.time() - t, 1); json.dump({"banner": BAN, **r}, open(p, "w"), indent=1); return r
def conv(res):
    st = np.concatenate([r["status"].ravel() for r in res]); rs = np.concatenate([r["reason"].ravel() for r in res])
    bad = (st >= 2)
    return dict(n=int(st.size), frac_solved=float(1 - bad.mean()), n_unsolved=int(bad.sum()), n_nocore=int((st == 0).sum()),
                unsolved_r1_beyond_r200=int(((rs == 1) & bad).sum()), unsolved_rejected_other=int(((rs == 2) & bad).sum()),
                unsolved_no_converged_root=int(((rs == 3) & bad).sum()), gal_with_unsolved=int(sum((r["status"] >= 2).any() for r in res)),
                unsolved_gals=sorted({nm for nm, r in zip(NM, res) if (r["status"] >= 2).any()}))

# controls run in workers
def s1_case(a):
    nm, s, sh, cw, resp, ui, mutate = a
    q = GAL[nm]; Ul = np.array([UPS[ui]]); R = q["R"]; DL = P10.DL; s0, w = SETS[s]
    Mtab = np.maximum(R[None, :] * P7.vb2(q, Ul[:, None]) / GK, 0.0)
    Mbg = np.array([np.where(RG < R[0], Mt[0] * (RG / R[0]) ** 3, np.interp(RG, R, Mt)) for Mt in Mtab])
    PHB = np.concatenate([np.zeros((1, 1)), np.cumsum(0.5 * DL * (GK * Mbg[:, 1:] / RG[1:] + GK * Mbg[:, :-1] / RG[:-1]), 1)], 1)
    lM = P7.lm200_of_ms(P7.lms_of(q, Ul), sh, cw); lc = np.log10(P7.c_rel(lM, cw))
    Mout = P7.nfw_M(RG[None, :], lM[:, None], lc[:, None]) if resp == "none" else P7.ac_M(RG[None, :] + 0 * Mbg, Mbg, Mtab[:, -1][:, None], lM[:, None], lc[:, None])
    lrho = np.log(np.maximum(np.gradient(Mout, LRG, axis=1) / (4 * math.pi * RG ** 3), 1e-300))
    Vs = np.sqrt(GK * np.max((Mout + Mbg) / RG, 1)); lr200 = np.log(P7.r200(10 ** lM))
    off = np.arange(-4.0, 0.001, 0.25) if mutate else OFF_FAST
    xf, yf, sf, _, _ = solve12(Mout, lrho, PHB, s0, w, Vs, lr200, OFF=off)
    xd, yd, sd, _, _ = solve12(Mout, lrho, PHB, s0, w, Vs, lr200, SR=SR_DENSE, OFF=OFF_DENSE, K=10 ** 6)
    agree = bool((sf[0] == 1 and sd[0] == 1 and abs(xf[0] - xd[0]) < 1e-4) or (sf[0] != 1 and sd[0] != 1))
    out = dict(case=[nm, s, sh, cw, resp, float(UPS[ui])], fast=int(sf[0]), dense=int(sd[0]), agree=agree)
    if not mutate and sf[0] == 1:                    # S2: independent ODE integration at the adopted root
        from scipy.integrate import solve_ivp
        lr1, _ = r1_of(yf, lrho, s0, w); r1 = math.exp(lr1[0]); rho0 = math.exp(xf[0]); s2 = math.exp(2 * yf[0])
        rf = np.geomspace(1e-3, r1, 4000); Mb = np.interp(np.log(rf), LRG, Mbg[0])
        PB = np.concatenate([[0], np.cumsum(0.5 * np.diff(np.log(rf)) * (GK * Mb[1:] / rf[1:] + GK * Mb[:-1] / rf[:-1]))])
        pb = lambda r: float(np.interp(math.log(r), np.log(rf), PB))
        def fo(lr, u):
            r = math.exp(lr); return [4 * math.pi * r ** 3 * rho0 * math.exp(-(u[1] + pb(r)) / s2), GK * u[0] / r]
        sol = solve_ivp(fo, [math.log(1e-3), lr1[0]], [4 * math.pi / 3 * 1e-9 * rho0, 0.0], rtol=1e-10, atol=1e-12, method="DOP853")
        M1, P1 = sol.y[:, -1]
        out["S2"] = max(abs(math.log(M1) - at_lr(np.log(Mout), lr1)[0]), abs((xf[0] - (P1 + pb(r1)) / s2) - at_lr(lrho, lr1)[0]))
    return out
def mock_w(a): inj, sd = a; return P10.mock_recover("DS2", "M", "Du", "none", inj, sd)

OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

if __name__ == "__main__":
    POOL = Pool(8)
    P(BAN); P(f"PA12 half A, {len(NM)} galaxies; halo rows use no a0. Radial grid {RG[0]:.0e}-{RG[-1]:.0f} kpc, {len(RG)} points.")
    def run(args): return POOL.map(Jw, args, chunksize=1)
    def rowargs(s, sh, cw, resp, dls, **kw):
        s0w = SETS[s] if isinstance(s, str) else s
        return [(nm, s0w, sh, cw, resp, dls[i] if isinstance(dls, dict) else dls, kw.get("Ul"), kw.get("src"), 1.0, kw.get("dlm", 0.0), kw.get("dlc", 0.0)) for i, nm in enumerate(NM)]
    def gd(res, di=0): return {nm: r["g"][di] for nm, r in zip(NM, res)}

    def s_controls(mutate=False):
        rng = np.random.default_rng(12); jobs = []
        for k in range(160):
            s, sh, cw, resp = ROWS[rng.integers(len(ROWS))]; jobs.append((NM[rng.integers(len(NM))], s, sh, cw, resp, int(rng.integers(len(UPS))), mutate))
        r = POOL.map(s1_case, jobs, chunksize=1); nag = sum(x["agree"] for x in r)
        out = dict(S1_agree=nag, S1_n=len(r), S1_pass=bool(nag >= 159), S1_disagree=[x for x in r if not x["agree"]])
        if not mutate:
            s2 = [x["S2"] for x in r if "S2" in x][:40]
            out.update(S2_n=len(s2), S2_worst=float(max(s2)), S2_pass=bool(len(s2) >= 40 and max(s2) <= 0.01))
        return out
    if ARG == "MUTATE":
        M = stage("MUTATE", lambda: s_controls(True)); P(f"MUTATE (offset window -4..0): S1 agree {M['S1_agree']}/{M['S1_n']} pass {M['S1_pass']} (must be False)")
        open("pa12_MUTATE.out", "w").write("\n".join(OUT) + "\n"); sys.exit(0)
    C = stage("CONTROLS", s_controls)
    P(f"S1 fast vs exhaustive solver: agree {C['S1_agree']}/{C['S1_n']} pass {C['S1_pass']}; S2 independent ODE at adopted roots: n {C['S2_n']} worst |F| {C['S2_worst']:.4f} pass {C['S2_pass']}")
    if ARG == "CONTROLS": sys.exit(0)

    def s_trust():
        r = {}
        for resp in ("none", "AC"):
            res = run(rowargs((0.0, None), "M", "DM", resp, [(0.0, 0.0)]))
            r[f"T1_{resp}"] = abs(P7.grade(NM, gd(res))["rms"] - P7.grade(NM, {nm: x["gD"][0] for nm, x in zip(NM, res)})["rms"])
        r["T1"] = bool(max(r["T1_none"], r["T1_AC"]) < 1e-6)
        r["T3"] = {}
        for (inj, sd), m in zip(((0.10, 9100), (0.20, 9200), (0.30, 9300)), POOL.map(mock_w, [(0.10, 9100), (0.20, 9200), (0.30, 9300)], chunksize=1)):
            m["pass"] = bool(abs(m["deconvolved"] - m["injected_realised"]) <= 0.03); m["combined_se"] = float(math.hypot(m["boot_se_raw"], m["boot_se_injected"]))
            r["T3"][str(inj)] = m; P(f"T3 {inj}: {m}")
        r["T3_all"] = all(v["pass"] for v in r["T3"].values())
        model = run(rowargs("DS2", "M", "Du", "none", [(0.0, 0.0)]))
        r["T45_model_conv"] = {k: v for k, v in conv(model).items() if k != "unsolved_gals"}
        for lab, dlm in (("T4_planted_pass", 0.0), ("T5_planted_fail", 0.5)):
            gen = run(rowargs("DS2", "M", "Du", "none", [(0.0, 0.0)], Ul=[0.5], dlm=dlm))
            rng = np.random.default_rng(9400); rf, rx = [], []
            for nm, gq, mq in zip(NM, gen, model):
                q = dict(GAL[nm]); gt = gq["g"][0][:, 0]
                V = np.sqrt((q["GB"][:, I50] + gt) * q["Rm"]) / 1e3; V = np.abs(V + rng.normal(0, 1, len(V)) * q["eV"])
                q["GO"] = (V * 1e3) ** 2 / q["Rm"]; q["OK"] = q["OK"] & (V > 0)[:, None]
                lgp = np.log10(np.maximum(q["GB"] + mq["g"][0], 1e-300)); rf.append(P5.fit_mean(q, lgp)); rx.append(fixed_row(q, lgp))
            r[lab] = gstar_from_rows(rf, rx); r[lab]["gen_conv"] = {k: v for k, v in conv(gen).items() if k != "unsolved_gals"}; P(f"{lab}: {r[lab]}")
        r["T4"] = r["T4_planted_pass"]["word"] == "PASSES"; r["T5"] = r["T5_planted_fail"]["word"] == "FAILS"
        return r
    TR = stage("TRUST", s_trust)
    P(f"T1 {TR['T1']} ({TR['T1_none']:.1e}, {TR['T1_AC']:.1e}); T3 {TR['T3_all']}; T4 {TR['T4']} {TR['T4_planted_pass']}; T5 {TR['T5']} {TR['T5_planted_fail']}")
    if ARG == "TRUST": sys.exit(0)

    MASK = {f: P7.subset_mask(NM, f) for f in FEET}
    def s_Z():
        r = {}
        for s, sh, cw, resp in ROWS:
            res = run(rowargs(s, sh, cw, resp, [(0.0, 0.0)])); k = f"{s}|{sh}-{cw}|{resp}"
            r[k] = dict(Z=gstar(NM, gd(res)), conv=conv(res), Zsub={f: gstar(NM, gd(res), MASK[f]) for f in FEET},
                        D_same=P7.grade(NM, {nm: x["gD"][0] for nm, x in zip(NM, res)})["rms"])
            print(k, r[k]["conv"]["frac_solved"], flush=True)
        base = r["DS2|M-Du|none"]["Z"]["rms"]
        for lab, s, kw in (("sigma_x10", (30.0, 200.0), {}), ("c_plus_0.3", "DS2", dict(dlc=0.3)), ("abundance_plus_0.3", "DS2", dict(dlm=0.3))):
            res = run(rowargs(s, "M", "Du", "none", [(0.0, 0.0)], **kw)); t = P7.grade(NM, gd(res))
            o = dict(banner=BAN, rms=t["rms"], U=t["U"], base=base, rel_move=abs(t["rms"] / base - 1), bites=bool(abs(t["rms"] / base - 1) >= 0.05),
                     conv={k: v for k, v in conv(res).items() if k != "unsolved_gals"})
            json.dump(o, open(f"twin_{lab}.json", "w"), indent=1); r[f"T6_{lab}"] = o
        r["T6"] = all(r[f"T6_{l}"]["bites"] for l in ("sigma_x10", "c_plus_0.3", "abundance_plus_0.3"))
        return r
    Z = stage("Z", s_Z)
    T2row = {f"{s}|{sh}-{cw}|{resp}": Z[f"{s}|{sh}-{cw}|{resp}"]["conv"]["frac_solved"] >= 0.99 for s, sh, cw, resp in ROWS}
    trusted = bool(C["S1_pass"] and C["S2_pass"] and TR["T1"] and any(T2row.values()) and TR["T3_all"] and TR["T4"] and TR["T5"] and Z["T6"])
    P(f"T6 {Z['T6']}: " + "; ".join(f"{l} {Z['T6_'+l]['rms']:.4f} vs {Z['T6_'+l]['base']:.4f} ({100*Z['T6_'+l]['rel_move']:.1f} %)" for l in ("sigma_x10", "c_plus_0.3", "abundance_plus_0.3")))
    P(f"T2 per row (>= 99 % solved): {sum(T2row.values())} of {len(T2row)} rows pass")
    P(f"trusted (S1, S2, T1, T2 on at least one row, T3, T4, T5, T6): {trusted}")
    FB = {f: gstar_formB(NM, f) for f in FEET}; FBs = {f: gstar_formB(NM, f, MASK[f]) for f in FEET}
    for f in FEET: P(f"form B half A {f}: free {FB[f]['rms']:.6f} U {FB[f]['U']:.2f}, fixed-Upsilon {FB[f]['rms_fixed']:.4f} -> G* {FB[f]['word']} (T2.SPARC alone {FB[f]['word_free_only']}); subset {FBs[f]['rms']:.4f} / fixed {FBs[f]['rms_fixed']:.4f}")
    MC = None
    if trusted and ARG in ("MC", "ALL"):
        def s_MC():
            r = {}; DLS = P7.draws(NM, 20, 7000)
            for s, sh, cw, resp in ROWS:
                k = f"{s}|{sh}-{cw}|{resp}"
                if not T2row[k]: continue
                res = run(rowargs(s, sh, cw, resp, {gi: [(DLS[d][0][gi], DLS[d][1][gi]) for d in range(20)] for gi in range(len(NM))}))
                gs = [gstar(NM, gd(res, di)) for di in range(20)]
                rm = np.array([g["rms"] for g in gs]); rx = np.array([g["rms_fixed"] for g in gs]); um = np.array([g["U"] for g in gs])
                r[k] = dict(rms_med=float(np.median(rm)), p16=float(np.percentile(rm, 16)), p84=float(np.percentile(rm, 84)), U_med=float(np.median(um)),
                            fixed_med=float(np.median(rx)), frac_pass=float(np.mean([g["gate"] for g in gs])),
                            word=("PASSES" if (np.median(rm) <= LINE and 0.5 <= np.median(um) <= 0.8 and np.median(rx) <= LINE) else "FAILS"),
                            conv={kk: v for kk, v in conv(res).items() if kk != "unsolved_gals"})
                print("MC", k, r[k], flush=True)
            return r
        MC = stage("MC", s_MC)
    P("row | T2 solved % (unsolved: r1>r200 / other rejected / no root) | Z rms U | fixed-U rms | Z word G* | MC med [16,84] U fixed | MC pass frac | MC word | subset rms | D same row")
    words = {}
    for s, sh, cw, resp in ROWS:
        k = f"{s}|{sh}-{cw}|{resp}"; z = Z[k]; c = z["conv"]; m = MC.get(k) if MC else None
        ev = T2row[k] and (m is None or m["conv"]["frac_solved"] >= 0.99)
        wz = z["Z"]["word"] if (trusted and ev) else "NOT EVALUABLE"; wm = (m["word"] if (m and ev) else "NOT EVALUABLE")
        words[k] = (wz, wm)
        ms = f"{m['rms_med']:.4f} [{m['p16']:.4f},{m['p84']:.4f}] {m['U_med']:.2f} {m['fixed_med']:.4f} | {m['frac_pass']:.2f} | {wm}" if m else f"not run | - | {wm}"
        P(f"{k} | {100*c['frac_solved']:.2f} ({c['unsolved_r1_beyond_r200']}/{c['unsolved_rejected_other']}/{c['unsolved_no_converged_root']}) | {z['Z']['rms']:.4f} {z['Z']['U']:.2f} | "
          f"{z['Z']['rms_fixed']:.4f} | {wz} | {ms} | {z['Zsub']['canonical']['rms']:.4f} | {z['D_same']:.4f}")
    if not trusted: cls = "NOT EVALUABLE (grader not trusted)"
    elif not any(T2row.values()): cls = "NOT EVALUABLE (no row passes T2)"
    elif any(w == ("PASSES", "PASSES") for w in words.values()): cls = "DS PASSES ON HALF A"
    elif all(w[0] == "NOT EVALUABLE" for w in words.values()): cls = "NOT EVALUABLE"
    else: cls = "NO REGISTERED DS ROW PASSES ON HALF A"
    P(f"CLASS WORD (both footings; halo rows use no a0): {cls}")
    json.dump(dict(banner=BAN, CONTROLS=C, TRUST=TR, Z=Z, MC=MC, formB=FB, formB_sub=FBs, T2row=T2row, trusted=trusted, words=words, class_word=cls),
              open("pa12_A.json", "w"), indent=1)
    open("pa12_A.out", "w").write("\n".join(OUT) + "\n")
