# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA10: repaired DS (self-interacting dark medium) grader.  Physics inputs exactly as PA7 / PA8 (pa8.py and pa7.py
imported read-only).  Repair: bracketing table solve of the Jeans matching (mass condition: first crossing in rho0 per
sigma0 column; density condition: sign change along sigma0, lowest-rho0 root), then a Newton polish; no bracket -> NFW
fallback, counted.  One process.  Stages cached in cache/.
    python3 -I -B pa10.py DIAG|TRUST|Z|MC|ALL
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ARG = sys.argv[1] if len(sys.argv) > 1 else "ALL"
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(HERE, "..", "PA8_self_interacting_halo_regrade"))
import pa8 as P8                                    # read-only (imports pa7 read-only)
os.chdir(HERE)
P7 = P8.P7; P5 = P7.P5; GK = P7.GK; UPS = P7.UPS; I50 = P7.I50; NM = P8.NM; GAL = P8.GAL; FEET = P7.FEET
BAN = P5.BANNER; LINE = 0.0660
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
SETS = P8.SETS; ROWS = P8.ROWS
RG = np.geomspace(1e-3, 100.0, 120); LRG = np.log(RG); DL = LRG[1] - LRG[0]
NS, NR = 16, 24                                     # sigma0 columns, rho0 rows of the bracketing table
LS_SPAN = np.log(np.geomspace(0.15, 1.5, NS)); LR_SPAN = np.linspace(-1.0, 9.0, NR)

def at_lr(arr, lr):
    t = (lr - LRG[0]) / DL; k = np.clip(np.floor(t).astype(int), 0, len(RG) - 2); f = np.clip(t - k, 0, 1)
    i = np.arange(len(lr)) // (len(lr) // arr.shape[0]); return arr[i, k] * (1 - f) + arr[i, k + 1] * f
def r1_of(ls, lrho, s0, w):
    if s0 <= 0: return np.full(len(ls), LRG[0]), np.zeros(len(ls), bool)
    s = np.exp(ls); thr = -np.log(P7.TAGE * 4 / math.sqrt(math.pi) * s * 1e3 * P7.sig_eff(s, s0, w)) - np.log(P7.SMU)
    above = lrho >= thr[:, None]; core = above[:, 0]
    last = len(RG) - 1 - np.argmax(above[:, ::-1], axis=1); j = np.clip(last, 0, len(RG) - 2); i_ = np.arange(len(ls))
    a, b = lrho[i_, j] - thr, lrho[i_, j + 1] - thr; f = np.clip(a / np.where(a - b == 0, 1, a - b), 0, 1)
    return np.where(core, LRG[j] + f * DL, LRG[0]), core
def integ_at(lr0, ls, PHB, lr1, full=False):
    """Heun in ln r; returns ln M and ln rho at lr1 (and full M if asked)."""
    rho0 = np.exp(lr0); s2 = np.exp(2 * ls); n = len(lr0)
    PHI = np.zeros(n); M = 4 * math.pi / 3 * RG[0] ** 3 * rho0; Mf = np.zeros((n, len(RG))) if full else None
    lM = np.full(n, np.nan); lrh = np.full(n, np.nan); Mprev, Rprev = M.copy(), np.log(rho0) - PHB[:, 0] / s2
    if full: Mf[:, 0] = M
    for i in range(len(RG) - 1):
        r0, r1 = RG[i], RG[i + 1]
        dP0 = GK * M / r0; dM0 = 4 * math.pi * r0 ** 3 * rho0 * np.exp(-(PHI + PHB[:, i]) / s2)
        Pp = PHI + DL * dP0; Mp = M + DL * dM0
        dP1 = GK * Mp / r1; dM1 = 4 * math.pi * r1 ** 3 * rho0 * np.exp(-(Pp + PHB[:, i + 1]) / s2)
        PHI = PHI + 0.5 * DL * (dP0 + dP1); M = M + 0.5 * DL * (dM0 + dM1)
        lrnow = np.log(rho0) - (PHI + PHB[:, i + 1]) / s2
        inb = (lr1 >= LRG[i]) & (lr1 < LRG[i + 1]); f = (lr1 - LRG[i]) / DL
        lM = np.where(inb, np.log(np.maximum(Mprev, 1e-300)) * (1 - f) + np.log(np.maximum(M, 1e-300)) * f, lM)
        lrh = np.where(inb, Rprev * (1 - f) + lrnow * f, lrh)
        Mprev, Rprev = M, lrnow
        if full: Mf[:, i + 1] = M
    return lM, lrh, Mf

def solve(Mout, lrho, PHB, s0, w, Vs):
    """Bracketing table + Newton polish. Returns M_iso full grid, lr1, lr0, ok (solution found), core, nobracket."""
    n = Mout.shape[0]; lMo = np.log(Mout)
    LS = np.log(Vs)[:, None] + LS_SPAN[None, :]                                   # (n, NS)
    lr1c = np.zeros((n, NS)); corec = np.zeros((n, NS), bool)
    for j in range(NS): lr1c[:, j], corec[:, j] = r1_of(LS[:, j], lrho, s0, w)
    core = corec.any(1)
    # table over (sigma column, rho row)
    idx = np.repeat(np.arange(n), NS * NR); lsT = np.repeat(LS.ravel(), NR); lr1T = np.repeat(lr1c.ravel(), NR)
    boltz = at_lr(PHB, lr1c.ravel()) / np.exp(2 * LS.ravel())                       # baryon Boltzmann factor at r1
    lr0T = ((at_lr(lrho, lr1c.ravel()) + boltz).repeat(NR) + np.tile(LR_SPAN, n * NS))
    lM, lrh = np.empty(len(idx)), np.empty(len(idx))
    for b0 in range(0, len(idx), 60000):
        sl = slice(b0, b0 + 60000); lM[sl], lrh[sl], _ = integ_at(lr0T[sl], lsT[sl], PHB[idx[sl]], lr1T[sl])
    Fm = (lM - np.repeat(at_lr(lMo, lr1c.ravel()), NR)).reshape(n, NS, NR)
    Fd = (lrh - np.repeat(at_lr(lrho, lr1c.ravel()), NR)).reshape(n, NS, NR); L0 = lr0T.reshape(n, NS, NR)
    up = (Fm[:, :, :-1] < 0) & (Fm[:, :, 1:] >= 0); has = up.any(2); k = np.argmax(up, 2)  # first crossing (cored)
    ii, jj = np.meshgrid(np.arange(n), np.arange(NS), indexing="ij")
    a, b = Fm[ii, jj, k], Fm[ii, jj, k + 1]; f = np.clip(-a / np.where(b - a == 0, 1, b - a), 0, 1)
    lr0s = L0[ii, jj, k] * (1 - f) + L0[ii, jj, k + 1] * f; ds = Fd[ii, jj, k] * (1 - f) + Fd[ii, jj, k + 1] * f
    ds = np.where(has & corec, ds, np.nan)
    sc = np.isfinite(ds[:, :-1]) & np.isfinite(ds[:, 1:]) & (np.sign(ds[:, :-1]) != np.sign(ds[:, 1:]))
    lrcand = np.where(sc, 0.5 * (lr0s[:, :-1] + lr0s[:, 1:]), np.inf); m = np.argmin(lrcand, 1); found = np.isfinite(lrcand[np.arange(n), m])
    i_ = np.arange(n); a, b = ds[i_, m], ds[i_, m + 1]; f = np.clip(-a / np.where(b - a == 0, 1, b - a), 0, 1)
    f = np.where(found, f, 0.0); ls = LS[i_, m] * (1 - f) + LS[i_, m + 1] * f; lr0 = np.where(found, lr0s[i_, m] * (1 - f) + lr0s[i_, m + 1] * f, 0.0)
    lr0_start = lr0.copy()
    for it in range(12):                                                            # Newton polish (r1 updated each step)
        def res(x, y):
            l1, _ = r1_of(y, lrho, s0, w); A, B, _ = integ_at(x, y, PHB, l1); return A - at_lr(lMo, l1), B - at_lr(lrho, l1)
        F1, F2 = res(lr0, ls); h = 1e-4
        if np.all(np.maximum(np.abs(F1), np.abs(F2))[found] < 1e-6): break
        A1, A2 = res(lr0 + h, ls); B1, B2 = res(lr0, ls + h)
        J11, J21, J12, J22 = (A1 - F1) / h, (A2 - F2) / h, (B1 - F1) / h, (B2 - F2) / h
        det = J11 * J22 - J12 * J21; det = np.where(np.abs(det) < 1e-30, 1e-30, det)
        lr0 = np.where(found, lr0 + np.clip(-(J22 * F1 - J12 * F2) / det, -0.3, 0.3), lr0)
        ls = np.where(found, ls + np.clip(-(-J21 * F1 + J11 * F2) / det, -0.3, 0.3), ls)
    lr1, c_ = r1_of(ls, lrho, s0, w); A, B, Mf = integ_at(lr0, ls, PHB, lr1, full=True)
    F = np.maximum(np.abs(A - at_lr(lMo, lr1)), np.abs(B - at_lr(lrho, lr1)))
    ok = found & np.isfinite(F) & (F < 1e-4) & (np.abs(lr0 - lr0_start) < 0.5)
    return Mf, lr1, lr0, ok, core

def job(a):
    """(name, s0, w, sh, cw, resp, dls, Ulist, src, gfac, lMshift, lcshift) -> dict with g (nd, Npts, nU)."""
    nm, s0, w, sh, cw, resp, dls, Ulist, src, gfac, lMs_, lcs_ = a
    q = GAL[nm]; sq = GAL[src]; Ul = np.asarray(Ulist, float); R = q["R"]; nU = len(Ul); nd = len(dls)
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
    Vs = np.sqrt(GK * np.max((Mout + Mbg_) / RG, 1))
    Mi, lr1, lr0, ok, core = solve(Mout, lrho, PHB, s0, w, Vs)
    MiR = np.exp(np.array([np.interp(np.log(R), LRG, np.log(np.maximum(m, 1e-300))) for m in Mi]))
    use = (core & ok)[:, None] & (np.log(R)[None, :] < lr1[:, None]); Mfin = np.where(use, MiR, MR)
    f = lambda M: (GK * M / R[None, :] ** 2 * P7.ACC * gfac).reshape(nd, nU, -1).transpose(0, 2, 1)
    return dict(g=f(Mfin), gD=f(MR), ok=(ok | ~core).reshape(nd, nU), core=core.reshape(nd, nU))

def J(nm, s, sh="M", cw="Du", resp="none", dls=((0.0, 0.0),), Ul=None, src=None, gfac=1.0, dlm=0.0, dlc=0.0):
    s0, w = SETS[s] if isinstance(s, str) else s
    return job((nm, s0, w, sh, cw, resp, list(dls), UPS if Ul is None else Ul, src or nm, gfac, dlm, dlc))

def stage(name, fn):
    p = os.path.join(CACHE, f"{name}.json")
    if os.path.exists(p): r = json.load(open(p)); r.pop("banner", None); return r
    st = os.statvfs(HERE); assert st.f_bavail * st.f_frsize / 1e9 > 158, "disk"
    t = time.time(); r = fn(); r["_sec"] = round(time.time() - t, 1); json.dump({"banner": BAN, **r}, open(p, "w"), indent=1); return r

def mock_recover(s, sh, cw, resp, inj, seed, noise=True, weights="ivar"):
    """Mock at Upsilon 0.5 from the DS model with injected log M200 scatter inj (c drawn 0.11, kept at truth in the fit);
    1-D fit of d log M200 on a 0.02 grid; returns raw spread, per-galaxy errors (Delta chi2 = 1) and deconvolved spread."""
    rng = np.random.default_rng(seed); dM = rng.normal(0, inj, len(NM)); dc = rng.normal(0, 0.11, len(NM))
    grid = np.round(np.arange(-1.2, 1.2001, 0.02), 2); fits = []; errs = []; tru = []
    for i, nm in enumerate(NM):
        q = GAL[nm]; gt = J(nm, s, sh, cw, resp, [(dM[i], dc[i])], [0.5])["g"][0][:, 0]
        V = np.sqrt((q["GB"][:, I50] + gt) * q["Rm"]) / 1e3
        if noise: V = np.abs(V + rng.normal(0, 1, len(V)) * q["eV"])
        ok = q["OK"][:, I50] & (V > 0); GO = (V * 1e3) ** 2 / q["Rm"]
        sl = 2 * q["eV"] / np.maximum(V, 1e-9) / math.log(10)
        Wt = 1.0 / sl ** 2 if weights == "ivar" else q["W"]
        gf = J(nm, s, sh, cw, resp, [(d, dc[i]) for d in grid], [0.5])["g"][:, :, 0]
        chi = np.array([np.sum(Wt[ok] * (np.log10(GO[ok]) - np.log10(q["GB"][ok, I50] + gf[j][ok])) ** 2) for j in range(len(grid))])
        j = int(np.argmin(chi))
        if not (0 < j < len(grid) - 1): continue
        inside = grid[chi <= chi[j] + 1.0]; e = max(0.5 * (inside.max() - inside.min()), 0.01) if noise else 0.0
        fits.append(grid[j]); errs.append(e); tru.append(dM[i])
    fits, errs, tru = map(np.array, (fits, errs, tru)); raw_all = float(np.std(fits))
    if noise: keep = errs <= 0.15; fits, errs, tru = fits[keep], errs[keep], tru[keep]
    raw = float(np.std(fits))
    dec = float(math.sqrt(max(raw ** 2 - np.mean(errs ** 2), 0.0)))
    bs = [np.std(fits[k]) for k in (np.random.default_rng(1).integers(0, len(fits), (200, len(fits))))]
    bt = [np.std(tru[k]) for k in (np.random.default_rng(2).integers(0, len(tru), (200, len(tru))))]
    return dict(raw_all=raw_all, boot_se_injected=float(np.std(bt)), n=int(len(fits)), injected_realised=float(np.std(tru)), raw=raw, mean_err2=float(np.mean(errs ** 2)), deconvolved=dec,
                boot_se_raw=float(np.std(bs)), fit_minus_truth_std=float(np.std(fits - tru)))

OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

if __name__ == "__main__":
    P(BAN)
    if ARG == "DIAG":                                # mocks only: why PA8's mock over-returned scatter
        def s_diag():
            r = {}
            for lab, kw in (("noise_on_grader_weights", dict(noise=True, weights="grader")), ("noise_off", dict(noise=False)),
                            ("noise_on_ivar", dict(noise=True))):
                r[lab] = mock_recover("DS2", "M", "Du", "none", 0.20, 9000, **kw); P(f"{lab}: {r[lab]}")
            return r
        stage("DIAG", s_diag); sys.exit(0)

    MASK = P8.MASK
    def rowjob(s, sh, cw, resp, dls, **kw):
        return [J(nm, s, sh, cw, resp, dls[i] if isinstance(dls, dict) else dls, **kw) for i, nm in enumerate(NM)]
    def gd(res, di=0): return {nm: r["g"][di] for nm, r in zip(NM, res)}
    def conv(res): 
        pts = sum(r["ok"].size for r in res); bad = sum(int((~r["ok"]).sum()) for r in res)
        return dict(frac_solved=1 - bad / pts, n_fallback=bad, gal_with_fallback=int(sum((~r["ok"]).any() for r in res)))
    def s_trust():
        r = {}
        for resp in ("none", "AC"):
            res = rowjob((0.0, None), "M", "DM", resp, [(0.0, 0.0)])
            r[f"T1_{resp}"] = abs(P7.grade(NM, gd(res))["rms"] - P7.grade(NM, {nm: x["gD"][0] for nm, x in zip(NM, res)})["rms"])
        r["T1"] = bool(max(r["T1_none"], r["T1_AC"]) < 1e-6)
        r["T3"] = {}
        for inj, sd in ((0.10, 9100), (0.20, 9200), (0.30, 9300)):
            m = mock_recover("DS2", "M", "Du", "none", inj, sd); m["pass"] = bool(abs(m["deconvolved"] - m["injected_realised"]) <= 0.03)
            m["combined_se"] = float(math.hypot(m["boot_se_raw"], m["boot_se_injected"])); r["T3"][str(inj)] = m; P(f"T3 {inj}: {m}")
        for lab, dlm in (("T4_planted_pass", 0.0), ("T5_planted_fail", 0.5)):
            rng = np.random.default_rng(9400); rows = []
            for nm in NM:
                q = dict(GAL[nm]); gt = J(nm, "DS2", "M", "Du", "none", Ul=[0.5], dlm=dlm)["g"][0][:, 0]
                V = np.sqrt((q["GB"][:, I50] + gt) * q["Rm"]) / 1e3; V = np.abs(V + rng.normal(0, 1, len(V)) * q["eV"])
                q["GO"] = (V * 1e3) ** 2 / q["Rm"]; q["OK"] = q["OK"] & (V > 0)[:, None]
                rows.append(P5.fit_mean(q, np.log10(np.maximum(q["GB"] + J(nm, "DS2", "M", "Du", "none")["g"][0], 1e-300))))
            o = P5.pool(rows); r[lab] = dict(rms=o["rms"], U=o["U"], word=P7.word(o)); P(f"{lab}: {r[lab]}")
        r["T4"] = r["T4_planted_pass"]["word"] == "PASSES"; r["T5"] = r["T5_planted_fail"]["word"] == "FAILS"
        r["T3_all"] = all(v["pass"] for v in r["T3"].values())
        return r
    TR = stage("TRUST", s_trust)
    if ARG == "TRUST": sys.exit(0)
    def s_Z():
        r = {}
        for s, sh, cw, resp in ROWS:
            res = rowjob(s, sh, cw, resp, [(0.0, 0.0)]); g = P7.grade(NM, gd(res)); k = f"{s}|{sh}-{cw}|{resp}"
            r[k] = dict(Z=g, conv=conv(res), Zsub={f: P7.grade(NM, gd(res), MASK[f]) for f in FEET})
        base = r["DS2|M-Du|none"]["Z"]["rms"]
        for lab, kw in (("sigma_x10", dict(s=(30.0, 200.0))), ("c_plus_0.3", dict(s="DS2", dlc=0.3)), ("abundance_plus_0.3", dict(s="DS2", dlm=0.3))):
            sx = kw.pop("s"); res = [J(nm, sx, "M", "Du", "none", **kw) for nm in NM]; t = P7.grade(NM, gd(res))
            o = dict(banner=BAN, rms=t["rms"], U=t["U"], base=base, rel_move=abs(t["rms"] / base - 1), bites=bool(abs(t["rms"] / base - 1) >= 0.05))
            json.dump(o, open(f"twin_{lab}.json", "w"), indent=1); r[f"T6_{lab}"] = o
        r["T6"] = all(r[f"T6_{l}"]["bites"] for l in ("sigma_x10", "c_plus_0.3", "abundance_plus_0.3"))
        return r
    Z = stage("Z", s_Z)
    for s, sh, cw, resp in ROWS:   # printed from the stage's values, so a cached re-run writes the same pa10_A.out
        k = f"{s}|{sh}-{cw}|{resp}"; P(f"{k} {Z[k]['Z']['rms']:.4f} {Z[k]['Z']['U']} {Z[k]['conv']}")
    trusted = TR["T1"] and TR["T3_all"] and TR["T4"] and TR["T5"] and Z["T6"]
    P(f"trust: T1 {TR['T1']} T3 {TR['T3_all']} T4 {TR['T4']} T5 {TR['T5']} T6 {Z['T6']} -> {trusted}")
    if trusted and ARG in ("MC", "ALL"):
        def s_MC():
            r = {}; DLS = P7.draws(NM, 20, 7000)
            for s, sh, cw, resp in ROWS:
                res = [J(nm, s, sh, cw, resp, [(DLS[k][0][gi], DLS[k][1][gi]) for k in range(20)]) for gi, nm in enumerate(NM)]
                r[f"{s}|{sh}-{cw}|{resp}"] = dict(MC=P7.mc_summary([P7.grade(NM, gd(res, di)) for di in range(20)]), conv=conv(res))
                P(f"MC {s}|{sh}-{cw}|{resp} {r[f'{s}|{sh}-{cw}|{resp}']}")
            return r
        MC = stage("MC", s_MC)
    else: MC = None
    FB = {f: P7.formB(NM, f) for f in FEET}
    json.dump(dict(banner=BAN, TRUST=TR, Z=Z, MC=MC, formB=FB, trusted=trusted), open("pa10_A.json", "w"), indent=1)
    open("pa10_A.out", "w").write("\n".join(OUT) + "\n")
