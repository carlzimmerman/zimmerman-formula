# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA8 (CRITERIA.md): DS (self-interacting dark medium) on SPARC half A with one radial path shared with D, computed on
all 91 Upsilon values; cored branch adopted.  PA7's pa7.py imported read-only (grader = PA5's).  Stages cached.
    python3 -I -B pa8.py Z|MC|INFO|ALL      -> cache/<stage>.json, pa8_A.json / pa8_A.out
kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0], "A"] + sys.argv[1:]
sys.path.insert(0, os.path.join(HERE, "..", "PA7_forward_halo_compiler_sparc"))
import pa7 as P7                                   # read-only import; writes nothing on import
os.chdir(HERE)
STAGE = sys.argv[2] if len(sys.argv) > 2 else "ALL"
P5 = P7.P5; Q8 = P7.Q8; FEET = P7.FEET; LINE = 0.0660; GK = P7.GK; UPS = P7.UPS; I50 = P7.I50
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
BAN = P5.BANNER
NM = P7.names_of("A"); GAL = P7.GAL
SETS = {"DS1": (1.0, None), "DS2": (3.0, 200.0)}
ROWS = [(s, sh, cw, resp) for s in SETS for sh, cw in P7.COMBOS for resp in ("none", "AC")]
RG = np.geomspace(1e-3, 100.0, 250); LRG = np.log(RG); DL = LRG[1] - LRG[0]

def interp_ln(arr, lr):
    t = (lr - LRG[0]) / DL; k = np.clip(np.floor(t).astype(int), 0, len(RG) - 2); f = np.clip(t - k, 0, 1)
    i = np.arange(arr.shape[0]); return arr[i, k] * (1 - f) + arr[i, k + 1] * f
def integ(lr0, ls, PHB):
    rho0 = np.exp(lr0); s2 = np.exp(2 * ls); n = len(lr0)
    PHI = np.zeros((n, len(RG))); M = np.zeros((n, len(RG))); M[:, 0] = 4 * math.pi / 3 * RG[0] ** 3 * rho0
    for i in range(len(RG) - 1):
        r0, r1 = RG[i], RG[i + 1]
        dP0 = GK * M[:, i] / r0; dM0 = 4 * math.pi * r0 ** 3 * rho0 * np.exp(-(PHI[:, i] + PHB[:, i]) / s2)
        Pp = PHI[:, i] + DL * dP0; Mp = M[:, i] + DL * dM0
        dP1 = GK * Mp / r1; dM1 = 4 * math.pi * r1 ** 3 * rho0 * np.exp(-(Pp + PHB[:, i + 1]) / s2)
        PHI[:, i + 1] = PHI[:, i] + 0.5 * DL * (dP0 + dP1); M[:, i + 1] = M[:, i] + 0.5 * DL * (dM0 + dM1)
    return M, rho0[:, None] * np.exp(-(PHI + PHB) / s2[:, None])
def r1_of(ls, lrho, s0, w):
    s = np.exp(ls); thr = -np.log(P7.TAGE * 4 / math.sqrt(math.pi) * s * 1e3 * P7.sig_eff(s, s0, w)) - np.log(P7.SMU) if s0 > 0 else np.full_like(ls, np.inf)
    above = lrho >= thr[:, None]; core = above[:, 0]
    last = len(RG) - 1 - np.argmax(above[:, ::-1], axis=1); j = np.clip(last, 0, len(RG) - 2); i_ = np.arange(len(ls))
    a, b = lrho[i_, j] - thr, lrho[i_, j + 1] - thr; f = np.clip(a / np.where(a - b == 0, 1, a - b), 0, 1)
    return np.where(core, LRG[j] + f * DL, LRG[0]), core
def solve(Mout, lrho, PHB, s0, w, start):
    n = Mout.shape[0]; ls = np.log(0.7 * np.sqrt(GK * Mout[:, 150] / RG[150]))
    lr1, core = r1_of(ls, lrho, s0, w); lr0 = interp_ln(lrho, lr1) + start
    def res(a, b, lr1):
        Mi, ri = integ(a, b, PHB)
        return (np.log(np.maximum(interp_ln(Mi, lr1), 1e-300)) - np.log(interp_ln(Mout, lr1)),
                np.log(np.maximum(interp_ln(ri, lr1), 1e-300)) - interp_ln(lrho, lr1))
    for it in range(40):
        lr1, core = r1_of(ls, lrho, s0, w)
        if not core.any(): break
        F1, F2 = res(lr0, ls, lr1); h = 1e-4
        if np.all(np.maximum(np.abs(F1), np.abs(F2))[core] < 1e-6): break
        A1, A2 = res(lr0 + h, ls, lr1); B1, B2 = res(lr0, ls + h, lr1)
        J11, J21, J12, J22 = (A1 - F1) / h, (A2 - F2) / h, (B1 - F1) / h, (B2 - F2) / h
        det = J11 * J22 - J12 * J21; det = np.where(np.abs(det) < 1e-30, 1e-30, det)
        d0 = np.clip(-(J22 * F1 - J12 * F2) / det, -0.5, 0.5); d1 = np.clip(-(-J21 * F1 + J11 * F2) / det, -0.5, 0.5)
        lr0 = np.where(core, lr0 + d0, lr0); ls = np.where(core, ls + d1, ls)
    lr1, core = r1_of(ls, lrho, s0, w); F1, F2 = res(lr0, ls, lr1)
    ok = (~core) | (np.isfinite(F1) & np.isfinite(F2) & (np.maximum(np.abs(F1), np.abs(F2)) < 1e-4))
    Mi, _ = integ(lr0, ls, PHB)
    return Mi, lr1, lr0, ok, core

def job(a):
    """a = (name, s0, w, sh, cw, resp, dls [(dM, dc)], Ulist, src_name, lMfix, gfac). Returns per-draw g (nd, Npts, nU)."""
    nm, s0, w, sh, cw, resp, dls, Ulist, src, lMfix, gfac = a
    q = GAL[nm]; sq = GAL[src]; Ul = np.asarray(Ulist, float); R = q["R"]; nU = len(Ul); nd = len(dls)
    Mtab = np.maximum(R[None, :] * P7.vb2(q, Ul[:, None]) / GK, 0.0)                       # (nU, Npts)
    Mbg = np.array([np.where(RG < R[0], Mt[0] * (RG / R[0]) ** 3, np.interp(RG, R, Mt)) for Mt in Mtab])   # (nU, NG)
    Mbd = np.array([np.where(R < R[0], Mt[0], Mt) for Mt in Mtab])
    PHB1 = np.concatenate([np.zeros((nU, 1)), np.cumsum(0.5 * DL * (GK * Mbg[:, 1:] / RG[1:] + GK * Mbg[:, :-1] / RG[:-1]), 1)], 1)
    lMs = []; lcs = []
    for dM, dc in dls:
        lM = (np.full(nU, lMfix) if lMfix is not None else P7.lm200_of_ms(P7.lms_of(sq, Ul), sh, cw)) + dM
        lMs.append(lM); lcs.append(np.log10(P7.c_rel(lM, cw)) + dc)
    lM = np.concatenate(lMs); lc = np.concatenate(lcs); Mbg_ = np.tile(Mbg, (nd, 1)); PHB = np.tile(PHB1, (nd, 1)); Mbt = np.tile(Mtab[:, -1], nd)
    if resp == "none":
        Mout = P7.nfw_M(RG[None, :], lM[:, None], lc[:, None]); MR = P7.nfw_M(R[None, :], lM[:, None], lc[:, None])
    else:
        Mout = P7.ac_M(RG[None, :] + 0 * Mbg_, Mbg_, Mbt[:, None], lM[:, None], lc[:, None])
        MR = P7.ac_M(R[None, :] + 0 * lM[:, None], np.tile(Mbd, (nd, 1)), Mbt[:, None], lM[:, None], lc[:, None])
    lrho = np.log(np.maximum(np.gradient(Mout, LRG, axis=1) / (4 * math.pi * RG ** 3), 1e-300))
    out = {}
    for lab, st in (("lo", 1.0), ("hi", 5.0)):
        Mi, lr1, lr0, ok, core = solve(Mout, lrho, PHB, s0, w, st)
        MiR = np.exp(np.array([np.interp(np.log(R), LRG, np.log(np.maximum(m, 1e-300))) for m in Mi]))
        Mfin = np.where((core & ok)[:, None] & (np.log(R)[None, :] < lr1[:, None]), MiR, MR)
        out[lab] = (Mfin, lr0, ok, core)
    lo, hi = out["lo"], out["hi"]
    use_hi = (~lo[2] & hi[2]) | (lo[2] & hi[2] & (hi[1] < lo[1]))                         # adopted: lower rho0 among converged
    okA = lo[2] | hi[2]; MA = np.where(use_hi[:, None], hi[0], lo[0]); MA = np.where(okA[:, None], MA, MR)
    distinct = lo[2] & hi[2] & lo[3] & (np.abs(hi[1] - lo[1]) > 0.1)
    Mhb = np.where((distinct & (hi[1] > lo[1]))[:, None], hi[0], np.where(distinct[:, None], lo[0], MA))   # higher-density branch where distinct
    f = lambda M: (GK * M / R[None, :] ** 2 * P7.ACC * gfac).reshape(nd, nU, -1).transpose(0, 2, 1)
    return dict(g=f(MA), ghb=f(Mhb), ok=okA.reshape(nd, nU), core=lo[3].reshape(nd, nU), distinct=distinct.reshape(nd, nU), gD=f(MR))

def run(jobs):
    with Pool(6) as p: return p.map(job, jobs, chunksize=1)
def grade_set(gdict, names): return P7.grade(names, gdict)
def stage(name, fn):
    p = os.path.join(CACHE, f"{name}.json")
    if os.path.exists(p): return json.load(open(p))
    st = os.statvfs(HERE); assert st.f_bavail * st.f_frsize / 1e9 > 158, "disk"
    t = time.time(); r = fn(); r["_sec"] = round(time.time() - t, 1); json.dump({"banner": BAN, **r}, open(p, "w"), indent=1); return r
def jumps(gd):
    return float(max(np.max(np.abs(np.diff(np.log10(np.maximum(g, 1e-300)), axis=1))) for g in gd.values()))
MASK = {f: P7.subset_mask(NM, f) for f in FEET}
def row_grades(res, di, key="g"):
    gd = {nm: r[key][di] for nm, r in zip(NM, res)}; bad = [nm for nm, r in zip(NM, res) if not r["ok"][di].all()]
    good = [nm for nm in NM if nm not in bad]
    return gd, bad, P7.grade(NM, gd), (P7.grade(good, gd) if good else None)

if __name__ == "__main__":
    OUT = []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    P(BAN); P(f"PA8 half A, {len(NM)} galaxies; halo rows use no a0.")

    def s_Z():
        r = {}
        fbA = {f: P7.formB(NM, f)["rms"] for f in FEET}; fbF = {f: P7.formB([q["name"] for q in P7.ALL], f)["rms"] for f in FEET}
        r["KA1"] = dict(full=fbF, A=fbA, ok=bool(abs(fbF["canonical"] - 0.056047) < 1e-6 and abs(fbF["alt"] - 0.055826) < 1e-6
                                                 and abs(fbA["canonical"] - 0.050746) < 1e-6 and abs(fbA["alt"] - 0.051658) < 1e-6))
        P7D = json.load(open(os.path.join(HERE, "..", "PA7_forward_halo_compiler_sparc", "cache", "A_D.json")))
        ka2 = {}
        for sh, cw in P7.COMBOS:
            res = run([(nm, 0.0, None, sh, cw, "none", [(0.0, 0.0)], UPS, nm, None, 1.0) for nm in NM])
            rm = P7.grade(NM, {nm: x["gD"][0] for nm, x in zip(NM, res)})["rms"]; ka2[f"{sh}-{cw}"] = (rm, P7D[f"D|{sh}-{cw}|none"]["Z"]["rms"])
            if sh == "M" and cw == "DM": r["KA3_none"] = P7.grade(NM, {nm: x["g"][0] for nm, x in zip(NM, res)})["rms"] - rm
        r["KA2"] = dict(cells=ka2, ok=bool(all(abs(a - b) < 1e-6 for a, b in ka2.values())))
        res = run([(nm, 0.0, None, "M", "DM", "AC", [(0.0, 0.0)], UPS, nm, None, 1.0) for nm in NM])
        r["KA3_AC"] = P7.grade(NM, {nm: x["g"][0] for nm, x in zip(NM, res)})["rms"] - P7.grade(NM, {nm: x["gD"][0] for nm, x in zip(NM, res)})["rms"]
        r["KA3_ok"] = bool(abs(r["KA3_none"]) < 1e-6 and abs(r["KA3_AC"]) < 1e-6)
        for s, sh, cw, resp in ROWS:
            s0, w = SETS[s]; res = run([(nm, s0, w, sh, cw, resp, [(0.0, 0.0)], UPS, nm, None, 1.0) for nm in NM])
            gd, bad, g, gx = row_grades(res, 0); _, _, ghb, _ = row_grades(res, 0, "ghb")
            k = f"{s}|{sh}-{cw}|{resp}"
            r[k] = dict(Z=g, Z_excl=gx, n_bad=len(bad), frac_bad=len(bad) / len(NM), Zsub={f: P7.grade(NM, gd, MASK[f]) for f in FEET},
                        high_branch=ghb, n_distinct=int(sum(x["distinct"][0].sum() for x in res)), n_cored=int(sum(x["core"][0].sum() for x in res)),
                        max_jump_dex=jumps(gd), D_same_row=P7.grade(NM, {nm: x["gD"][0] for nm, x in zip(NM, res)})["rms"])
            print(k, round(g["rms"], 4), g["U"], len(bad), r[k]["n_distinct"], round(r[k]["max_jump_dex"], 3), flush=True)
        return r
    Z = stage("Z", s_Z)
    if STAGE == "Z": sys.exit(0)

    def s_MC():
        r = {}; DLS = P7.draws(NM, 20, 7000)
        for s, sh, cw, resp in ROWS:
            s0, w = SETS[s]
            res = run([(nm, s0, w, sh, cw, resp, [(DLS[k][0][gi], DLS[k][1][gi]) for k in range(20)], UPS, nm, None, 1.0) for gi, nm in enumerate(NM)])
            gs = []; gx = []; nb = 0
            for di in range(20):
                gd, bad, g, gxx = row_grades(res, di); gs.append(g); nb += len(bad)
                if gxx: gx.append(gxx)
            k = f"{s}|{sh}-{cw}|{resp}"; r[k] = dict(MC=P7.mc_summary(gs), MC_excl=P7.mc_summary(gx), n_bad=nb, frac_bad=nb / (20 * len(NM)))
            print(k, r[k]["MC"]["rms_med"], nb, flush=True)
        return r
    MC = stage("MC", s_MC)
    if STAGE == "MC": sys.exit(0)

    def s_INFO():
        r = {}
        base = Z["DS2|M-Du|none"]["Z"]; perm = np.random.default_rng(11).permutation(len(NM))
        for lab, mod in (("shuffle", lambda nm, i: (nm, 3.0, 1.0, NM[perm[i]])), ("sigma_x100", lambda nm, i: (nm, 300.0, 1.0, nm)), ("units_G_1e3", lambda nm, i: (nm, 3.0, 1e3, nm))):
            res = run([(nm, mod(nm, i)[1], 200.0, "M", "Du", "none", [(0.0, 0.0)], UPS, mod(nm, i)[3], None, mod(nm, i)[2]) for i, nm in enumerate(NM)])
            t = P7.grade(NM, {nm: x["g"][0] for nm, x in zip(NM, res)})
            r[f"twin_{lab}"] = dict(rms=t["rms"], word=P7.word(t), bites=bool(abs(t["rms"] / base["rms"] - 1) >= 0.10 or P7.word(t) != P7.word(base)))
        # oracle: M200 from Vflat through NFW Vmax, then the DS core (zero scatter, none)
        for s in SETS:
            for cw in ("DM", "Du"):
                lc = np.log10(P7.c_rel(P7.LMG, cw)); c = 10 ** lc; V200 = np.sqrt(GK * 10 ** P7.LMG / P7.r200(10 ** P7.LMG)); vmax = V200 * np.sqrt(0.2162166 * c / P7.mfun(c))
                jobs = []
                for nm in NM:
                    q = GAL[nm]; vf = q["meta"]["Vflat"] if q["meta"]["Vflat"] > 0 else float(q["Vobs"][-1])
                    jobs.append((nm, SETS[s][0], SETS[s][1], "M", cw, "none", [(0.0, 0.0)], UPS, nm, float(np.interp(np.log10(vf), np.log10(vmax), P7.LMG)), 1.0))
                res = run(jobs); o = P7.grade(NM, {nm: x["g"][0] for nm, x in zip(NM, res)}); r[f"oracle_{s}_{cw}"] = dict(rms=o["rms"], U=o["U"], word=P7.word(o))
        # mock (KA4): DS2 M-Du none, truth Upsilon 0.50
        rng = np.random.default_rng(9000); dM = rng.normal(0, 0.20, len(NM)); dc = rng.normal(0, 0.11, len(NM))
        res0 = run([(nm, 3.0, 200.0, "M", "Du", "none", [(0.0, 0.0)], UPS, nm, None, 1.0) for nm in NM])
        rows = []
        for nm, x in zip(NM, res0):
            q = dict(GAL[nm]); q["GO"] = q["GB"][:, I50] + x["g"][0][:, I50]; rows.append(P5.fit_mean(q, np.log10(np.maximum(q["GB"] + x["g"][0], 1e-300))))
        o = P5.pool(rows); r["KA4i"] = dict(rms=o["rms"], U=o["U"], ok=bool(o["rms"] < 1e-6 and o["U"] == 0.5))
        grid = np.round(np.arange(-1.0, 1.0001, 0.05), 2)
        rt = run([(nm, 3.0, 200.0, "M", "Du", "none", [(dM[i], dc[i])], [0.5], nm, None, 1.0) for i, nm in enumerate(NM)])
        rf = run([(nm, 3.0, 200.0, "M", "Du", "none", [(d, dc[i]) for d in grid], [0.5], nm, None, 1.0) for i, nm in enumerate(NM)])
        rec = []
        for i, nm in enumerate(NM):
            q = GAL[nm]; gt = rt[i]["g"][0][:, 0]; V = np.sqrt((q["GB"][:, I50] + gt) * q["Rm"]) / 1e3
            V = np.abs(V + rng.normal(0, 1, len(V)) * q["eV"]); GO = (V * 1e3) ** 2 / q["Rm"]; ok = q["OK"][:, I50] & (V > 0); W = q["W"]
            chi = [np.sum(W[ok] * (np.log10(GO[ok]) - np.log10(q["GB"][ok, I50] + rf[i]["g"][j][ok, 0])) ** 2) for j in range(len(grid))]
            j = int(np.argmin(chi))
            if 0 < j < len(grid) - 1: rec.append((grid[j], dM[i]))
        rec = np.array(rec); sd = float(np.std(rec[:, 0]))
        r["KA4ii"] = dict(n=len(rec), std_recovered=sd, std_injected_same_gals=float(np.std(rec[:, 1])), ok=bool(0.15 <= sd <= 0.25))
        return r
    INF = stage("INFO", s_INFO)
    FB = {f: P7.formB(NM, f) for f in FEET}; FBs = {f: P7.formB(NM, f, MASK[f]) for f in FEET}
    P(f"KA1 {Z['KA1']}"); P(f"KA2 {Z['KA2']}"); P(f"KA3 none {Z['KA3_none']:.2e} AC {Z['KA3_AC']:.2e} ok {Z['KA3_ok']}")
    P(f"KA4 (i) {INF['KA4i']}; (ii) {INF['KA4ii']}")
    for k in ("twin_shuffle", "twin_sigma_x100", "twin_units_G_1e3"): P(f"{k} {INF[k]}")
    for f in FEET: P(f"form B half A {f}: {FB[f]['rms']:.6f} U {FB[f]['U']:.2f}; subset {FBs[f]['rms']:.4f}")
    P("row | Z rms/U [excl] | MC med [16,84] U | unconv Z, MC % | distinct hi-branch, hi-branch Z rms | max jump dex | subset can/alt | words")
    for s, sh, cw, resp in ROWS:
        k = f"{s}|{sh}-{cw}|{resp}"; z = Z[k]; m = MC[k]; ev = z["frac_bad"] <= 0.02 and m["frac_bad"] <= 0.02
        wz = (("PASSES" if z["Z"]["gate"] else "FAILS") if ev else "NOT EVALUABLE"); wm = (m["MC"]["word"] if ev else "NOT EVALUABLE")
        P(f"{k} | {z['Z']['rms']:.4f}/{z['Z']['U']:.2f} [{z['Z_excl']['rms']:.4f}] | {m['MC']['rms_med']:.4f} [{m['MC']['p16']:.4f},{m['MC']['p84']:.4f}] {m['MC']['U_med']:.2f} | "
          f"{100*z['frac_bad']:.1f}, {100*m['frac_bad']:.1f} | {z['n_distinct']}, {z['high_branch']['rms']:.4f} | {z['max_jump_dex']:.3f} | "
          f"{z['Zsub']['canonical']['rms']:.4f}/{z['Zsub']['alt']['rms']:.4f} | {wz}, {wm}")
    for k, v in INF.items():
        if k.startswith("oracle"): P(f"{k} {v}")
    json.dump(dict(banner=BAN, Z=Z, MC=MC, INFO=INF, formB=FB, formB_sub=FBs), open("pa8_A.json", "w"), indent=1)
    open("pa8_A.out", "w").write("\n".join(OUT) + "\n")
