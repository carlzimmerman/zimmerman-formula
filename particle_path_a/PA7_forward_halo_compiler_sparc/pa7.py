# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA7 (CRITERIA.md): forward halo compiler for the dark medium (D = NFW, DS = Jeans core with baryon potential),
graded by PA6's T2.SPARC through PA5's grader (read-only import).  Stages resumable (cache/*.json).
    python3 -I -B pa7.py [A|B]      -> pa7_<half>.out / pa7_<half>.json
Units kpc, Msun, km/s; accelerations in m/s^2 as the grader's.  kappa = 1/2 FITTED.  Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
sys.path.insert(0, os.path.join(HERE, "..", "PA5_pauli_limited_fermion_medium"))
import pa5 as P5                                   # read-only import
Q8 = P5.Q8; FEET = P5.FEET; LINE = 0.0660
HALF = sys.argv[1] if len(sys.argv) > 1 else "A"
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)

GK = 4.30091e-6; KPC_S = Q8.KPC_S; ACC = 1e6 / KPC_S          # (km/s)^2/kpc -> m/s^2
H = 0.674; RHOC = 277.5 * H ** 2                               # Msun/kpc^3
UPS = Q8.UPS; NODES = Q8.NODES; HELD = Q8.HELD; I50 = int(np.where(UPS == 0.50)[0][0])
SMU = 1.98847e30 / KPC_S ** 3                                  # Msun/kpc^3 -> kg/m^3
TAGE = 10e9 * 3.15576e7; CM2G = 0.1                            # s; cm^2/g -> m^2/kg
SIGLM, SIGLC = 0.20, 0.11; NDRAW = {"D": 50, "DS": 20}
DSSETS = {"DS1": (1.0, None), "DS2": (3.0, 200.0)}           # sigma0/m (cm^2/g), w (km/s) or None

# ------------------------------------------------------------------ galaxies
ALL = P5.Q.GALS
def half(n): return "A" if P5.half(n) == 0 else "B"
def names_of(h):
    if h == "A": return [q["name"] for q in ALL if half(q["name"]) == "A"]
    lst = [l.strip() for l in open(os.path.join(HERE, "HALF_B_LIST.md")) if l.startswith("ROW ")]
    assert lst, "half B list not committed"
    return [q["name"] for q in ALL if half(q["name"]) == "B"]
GAL = {q["name"]: q for q in ALL}

# ------------------------------------------------------------------ NFW and relations
def mfun(x): return np.log1p(x) - x / (1 + x)
def r200(M): return (3 * M / (4 * math.pi * 200 * RHOC)) ** (1 / 3)
def c_rel(lM, which):
    if which == "DM": return 10 ** (0.905 - 0.101 * (lM - np.log10(1e12 / H)))
    return 5.71 * (10 ** lM / (2e12 / H)) ** -0.084
def lms_moster(lM):
    M = 10 ** lM; M1 = 10 ** 11.590
    return np.log10(M * 2 * 0.0351 / ((M / M1) ** -1.376 + (M / M1) ** 0.608))
def lms_behroozi(lMvir):
    le, lM1, al, de, ga = -1.777, 11.514, -1.412, 3.508, 0.316
    f = lambda x: -np.log10(10 ** (al * x) + 1) + de * np.log10(1 + np.exp(x)) ** ga / (1 + np.exp(10 ** -x))
    return le + lM1 + f(lMvir - lM1) - f(0.0)
LMG = np.linspace(8.0, 15.5, 3001)
def mvir_of_m200(lM, cw):
    M = 10 ** lM; c = c_rel(lM, cw); rs = r200(M) / c; rhos = M / (4 * math.pi * rs ** 3 * mfun(c))
    lo = np.full_like(M, 0.3); hi = np.full_like(M, 30.0)              # rvir / r200 bracket
    for _ in range(80):
        mid = 0.5 * (lo + hi); r = mid * r200(M); dens = 3 * 4 * math.pi * rhos * rs ** 3 * mfun(r / rs) / (4 * math.pi * r ** 3)
        big = dens > 97.0 * RHOC; lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
    r = 0.5 * (lo + hi) * r200(M); return np.log10(4 * math.pi * rhos * rs ** 3 * mfun(r / rs))
SHMR_TAB = {}
for cw in ("DM", "Du"):
    SHMR_TAB[("M", cw)] = lms_moster(LMG)
    SHMR_TAB[("B", cw)] = lms_behroozi(mvir_of_m200(LMG, cw))
for k, v in SHMR_TAB.items(): assert np.all(np.diff(v) > 0), k
def lm200_of_ms(lms, sh, cw): return np.interp(lms, SHMR_TAB[(sh, cw)], LMG)
COMBOS = [("M", "DM"), ("M", "Du"), ("B", "DM"), ("B", "Du")]

def nfw_M(r, lM, lc):
    M = 10 ** lM; c = 10 ** lc; rs = r200(M) / c
    return M * mfun(r / rs) / mfun(c)

# ------------------------------------------------------------------ baryons
def vb2(q, U): return np.sign(q["Vgas"]) * q["Vgas"] ** 2 + U * q["Vdisk"] ** 2 + 1.4 * U * q["Vbul"] ** 2
def mb_tab(q, U): return np.maximum(q["R"] * vb2(q, U) / GK, 0.0)
def mb_at(q, U, r):
    R = q["R"]; Mt = mb_tab(q, U); out = np.interp(r, R, Mt)
    return np.where(r < R[0], Mt[0] * (r / R[0]) ** 3, out)
def lms_of(q, U): return np.log10(np.maximum(U * q["meta"]["L36"] * 1e9, 1.0))

# ------------------------------------------------------------------ adiabatic contraction (Blumenthal)
def ac_M(rf, Mbf, Mbtot, lM, lc):
    """rf, Mbf arrays (...); lM, lc broadcastable; returns contracted dark mass at rf."""
    fb = Mbtot / 10 ** lM
    lo = np.log(rf / 30.0) + 0 * fb; hi = np.log(rf * 30.0) + 0 * fb
    for _ in range(70):
        mid = 0.5 * (lo + hi); ri = np.exp(mid); Mi = nfw_M(ri, lM, lc)
        F = ri * Mi * (1 + fb) - rf * (Mbf + Mi); lo = np.where(F < 0, mid, lo); hi = np.where(F < 0, hi, mid)
    return nfw_M(np.exp(0.5 * (lo + hi)), lM, lc)

# ------------------------------------------------------------------ D: halo mass at data radii for one galaxy
def d_halo_M(q, lM, lc, resp, U):
    R = q["R"]
    if resp == "none": return nfw_M(R, lM, lc)
    return ac_M(R, mb_at(q, U, R), mb_tab(q, U)[-1], lM, lc)

# ------------------------------------------------------------------ Jeans core solver (vectorised over cases)
RG = np.geomspace(1e-3, 300.0, 400); LRG = np.log(RG); DL = LRG[1] - LRG[0]
def interp_ln(arr, lr):
    """arr (n, 400) values; lr (n,) ln r -> linear interp in ln r."""
    t = (lr - LRG[0]) / DL; k = np.clip(np.floor(t).astype(int), 0, len(RG) - 2); f = np.clip(t - k, 0, 1)
    i = np.arange(arr.shape[0]); return arr[i, k] * (1 - f) + arr[i, k + 1] * f
def integ_iso(lr0, ls0, PHB):
    rho0 = np.exp(lr0)[:, None]; s2 = np.exp(2 * ls0)[:, None]
    n = len(lr0); PHI = np.zeros((n, len(RG))); M = np.zeros((n, len(RG)))
    M[:, 0] = 4 * math.pi / 3 * RG[0] ** 3 * rho0[:, 0]
    for i in range(len(RG) - 1):
        r0, r1 = RG[i], RG[i + 1]
        dP0 = GK * M[:, i] / r0; dM0 = 4 * math.pi * r0 ** 3 * rho0[:, 0] * np.exp(-(PHI[:, i] + PHB[:, i]) / s2[:, 0])
        Pp = PHI[:, i] + DL * dP0; Mp = M[:, i] + DL * dM0
        dP1 = GK * Mp / r1; dM1 = 4 * math.pi * r1 ** 3 * rho0[:, 0] * np.exp(-(Pp + PHB[:, i + 1]) / s2[:, 0])
        PHI[:, i + 1] = PHI[:, i] + 0.5 * DL * (dP0 + dP1); M[:, i + 1] = M[:, i] + 0.5 * DL * (dM0 + dM1)
    rho = rho0 * np.exp(-(PHI + PHB) / s2)
    return M, rho
def sig_eff(s_kms, s0, w):
    if w is None: return s0 * CM2G + 0 * s_kms
    v = 4 / math.sqrt(math.pi) * s_kms; return s0 * CM2G / (1 + (v / w) ** 2) ** 2
def jeans_solve(Mout, PHB, s0, w):
    """Mout, PHB (n, 400). Returns (M_final (n,400), lr1 (n,), ok (n,), core (n,))."""
    n = Mout.shape[0]
    rhoout = np.gradient(Mout, LRG, axis=1) / (4 * math.pi * RG ** 3); lrho = np.log(np.maximum(rhoout, 1e-300))
    ls = np.log(0.7 * np.sqrt(GK * Mout[:, 200] / RG[200])); lr0 = None
    ok = np.zeros(n, bool); core = np.zeros(n, bool); lr1 = np.full(n, LRG[0])
    for outer in range(8):
        s = np.exp(ls); thr = -np.log(TAGE * 4 / math.sqrt(math.pi) * s * 1e3 * sig_eff(s, s0, w)) - np.log(SMU)
        above = lrho >= thr[:, None]
        core = above[:, 0]
        last = len(RG) - 1 - np.argmax(above[:, ::-1], axis=1)       # largest index with rho >= thr
        j = np.clip(last, 0, len(RG) - 2); i_ = np.arange(n)
        a, b = lrho[i_, j] - thr, lrho[i_, j + 1] - thr; f = np.clip(a / np.where(a - b == 0, 1, a - b), 0, 1)
        lr1 = np.where(core, LRG[j] + f * DL, LRG[0])
        lMt = np.log(interp_ln(Mout, lr1)); lrt = interp_ln(lrho, lr1)
        if lr0 is None: lr0 = lrt + 1.0
        for it in range(25):
            def res(a_, b_):
                Mi, ri = integ_iso(a_, b_, PHB)
                return np.log(np.maximum(interp_ln(Mi, lr1), 1e-300)) - lMt, np.log(np.maximum(interp_ln(ri, lr1), 1e-300)) - lrt
            F1, F2 = res(lr0, ls); h = 1e-4
            A1, A2 = res(lr0 + h, ls); B1, B2 = res(lr0, ls + h)
            J11, J21, J12, J22 = (A1 - F1) / h, (A2 - F2) / h, (B1 - F1) / h, (B2 - F2) / h
            det = J11 * J22 - J12 * J21; det = np.where(np.abs(det) < 1e-30, 1e-30, det)
            d0 = -(J22 * F1 - J12 * F2) / det; d1 = -(-J21 * F1 + J11 * F2) / det
            d0 = np.clip(d0, -0.5, 0.5); d1 = np.clip(d1, -0.5, 0.5)
            lr0 = np.where(core, lr0 + d0, lr0); ls = np.where(core, ls + d1, ls)
            if np.all(np.maximum(np.abs(F1), np.abs(F2))[core] < 1e-5): break
        F1, F2 = res(lr0, ls); ok = (~core) | (np.maximum(np.abs(F1), np.abs(F2)) < 1e-4)
    Mi, _ = integ_iso(lr0, ls, PHB)
    Mfin = np.where((core & ok)[:, None] & (LRG[None, :] < lr1[:, None]), Mi, Mout)
    return Mfin, lr1, ok, core

# ------------------------------------------------------------------ halo log-acceleration arrays (Npts, 91) per galaxy
WMAT = np.zeros((len(UPS), len(NODES)))
for k, u in enumerate(UPS):
    x = np.log(u); j = min(np.searchsorted(np.log(NODES), x, side="right") - 1, len(NODES) - 2)
    t = (x - np.log(NODES[j])) / (np.log(NODES[j + 1]) - np.log(NODES[j])); WMAT[k, j] = 1 - t; WMAT[k, j + 1] = t
def draws(names, nd, seed0):
    out = []
    for k in range(nd):
        rng = np.random.default_rng(seed0 + k); out.append((rng.normal(0, SIGLM, len(names)), rng.normal(0, SIGLC, len(names))))
    return out
def gh_from_M(q, M):
    M = np.asarray(M); R = q["R"].reshape((-1,) + (1,) * (M.ndim - 1)); return GK * M / R ** 2 * ACC

def d_rows(names, sh, cw, resp, dl=None, mshift=0.0, gfac=1.0, perm=None):
    """D halo, one realisation: dl = (dlogM array, dlogc array) or None. Returns {name: g_halo (Npts,91)}."""
    out = {}
    for gi, nm in enumerate(names):
        q = GAL[nm]; src = GAL[names[perm[gi]]] if perm is not None else q
        dM, dc = (dl[0][gi], dl[1][gi]) if dl is not None else (0.0, 0.0)
        if resp == "none":
            lM = lm200_of_ms(lms_of(src, UPS), sh, cw) + dM + mshift; lc = np.log10(c_rel(lM, cw)) + dc
            g = gh_from_M(q, nfw_M(q["R"][:, None], lM[None, :], lc[None, :])) * gfac
        elif resp == "ACdirect":
            lM = lm200_of_ms(lms_of(src, UPS), sh, cw) + dM + mshift; lc = np.log10(c_rel(lM, cw)) + dc
            R = q["R"][:, None]; Mb = np.stack([mb_at(q, U, q["R"]) for U in UPS], 1); Mbt = np.array([mb_tab(q, U)[-1] for U in UPS])
            g = gh_from_M(q, ac_M(R + 0 * Mb, Mb, Mbt[None, :], lM[None, :], lc[None, :])) * gfac
        else:
            lgn = []
            for U in NODES:
                lM = lm200_of_ms(lms_of(src, U), sh, cw) + dM + mshift; lc = np.log10(c_rel(lM, cw)) + dc
                lgn.append(np.log10(np.maximum(gh_from_M(q, d_halo_M(q, lM, lc, "AC", U)) * gfac, 1e-300)))
            g = 10 ** (np.array(lgn).T @ WMAT.T)
        out[nm] = g
    return out

def ds_batch(args):
    """One DS batch: (names, sh, cw, resp, set, Ulist, dls) -> {key: g at data radii} with diagnostics."""
    names, sh, cw, resp, sset, Ulist, dls = args
    s0, w = DSSETS[sset] if isinstance(sset, str) else sset
    cases = []
    for di, dl in enumerate(dls):
        for gi, nm in enumerate(names):
            for U in Ulist: cases.append((di, gi, nm, U, (dl[0][gi], dl[1][gi]) if dl is not None else (0.0, 0.0)))
    out = {}; nok = 0; ncore = 0; n = len(cases)
    for b0 in range(0, n, 3000):
        cs = cases[b0:b0 + 3000]; Mout = np.zeros((len(cs), len(RG))); PHB = np.zeros_like(Mout)
        for k, (di, gi, nm, U, (dM, dc)) in enumerate(cs):
            q = GAL[nm]; lM = float(lm200_of_ms(lms_of(q, U), sh, cw)) + dM; lc = float(np.log10(c_rel(lM, cw))) + dc
            Mb = mb_at(q, U, RG)
            PHB[k] = np.concatenate([[0.0], np.cumsum(0.5 * DL * (GK * Mb[1:] / RG[1:] + GK * Mb[:-1] / RG[:-1]))])
            Mout[k] = nfw_M(RG, lM, lc) if resp == "none" else ac_M(RG, Mb, mb_tab(q, U)[-1], lM, lc)
        Mf, lr1, ok, core = jeans_solve(Mout, PHB, s0, w)
        nok += int((~ok).sum()); ncore += int(core.sum())
        for k, (di, gi, nm, U, _) in enumerate(cs):
            q = GAL[nm]; Mfin = Mf[k] if ok[k] else Mout[k]
            out[(di, nm, float(U))] = (gh_from_M(q, np.exp(np.interp(np.log(q["R"]), LRG, np.log(np.maximum(Mfin, 1e-300))))), float(np.exp(lr1[k])))
    return out, nok, ncore, n

def ds_rows(res, names, di, Ulist):
    o = {}
    for nm in names:
        lgn = np.array([np.log10(np.maximum(res[(di, nm, float(U))][0], 1e-300)) for U in Ulist]).T
        o[nm] = 10 ** (lgn @ WMAT.T)
    return o

# ------------------------------------------------------------------ grading (P5.fit_mean / P5.pool imported)
def grade(names, ghal, mask=None):
    rows = []
    for nm in names:
        q = GAL[nm]
        if mask is not None:
            q = dict(q); q["OK"] = q["OK"] & mask[nm][:, None]
            if not q["OK"].any(): continue
        g = q["GB"] + (ghal[nm] if ghal is not None else 0.0)
        rows.append(P5.fit_mean(q, np.log10(np.maximum(g, 1e-300))))
    return P5.pool(rows)
def formB(names, f, mask=None):
    SP = {it["name"]: it for it in P5.sparc_set(f)}; a0 = Q8.FOOT[f]; rows = []
    for nm in names:
        q = GAL[nm]
        if mask is not None:
            q = dict(q); q["OK"] = q["OK"] & mask[nm][:, None]
            if not q["OK"].any(): continue
        rows.append(P5.fit_mean(q, np.log10(np.maximum(Q8.nu(q["GB"] / a0) * q["GB"], 1e-300)) + SP[nm]["Tf"]))
    return P5.pool(rows)
def subset_mask(names, f): return {nm: GAL[nm]["GB"][:, I50] < 0.1 * Q8.FOOT[f] for nm in names}
def mc_summary(gs):
    r = np.array([g["rms"] for g in gs]); u = np.array([g["U"] for g in gs])
    rm, um = float(np.median(r)), float(np.median(u))
    return dict(rms_med=rm, U_med=um, p16=float(np.percentile(r, 16)), p84=float(np.percentile(r, 84)),
                frac_pass=float(np.mean([g["gate"] for g in gs])), word="PASSES" if (rm <= LINE and 0.5 <= um <= 0.8) else "FAILS")
def word(g): return "PASSES" if g["gate"] else "FAILS"

def stage(name, fn):
    p = os.path.join(CACHE, f"{HALF}_{name}.json")
    if os.path.exists(p): return json.load(open(p))
    st = os.statvfs(HERE); assert st.f_bavail * st.f_frsize / 1e9 > 158, "disk"
    t = time.time(); r = fn(); r["_sec"] = round(time.time() - t, 1); json.dump(r, open(p, "w"), indent=1); return r

OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

if __name__ == "__main__":
    NM = names_of(HALF); P(P5.BANNER); P(f"PA7 half {HALF}: {len(NM)} galaxies. Halo rows use no a0 (same on both footings).")
    MASK = {f: subset_mask(NM, f) for f in FEET}

    def s_ka():
        r = {}
        fb = {f: formB([q["name"] for q in ALL], f)["rms"] for f in FEET}
        r["KA1"] = dict(rms=fb, ok=bool(abs(fb["canonical"] - 0.056047) < 1e-6 and abs(fb["alt"] - 0.055826) < 1e-6))
        errs = []
        for lM in (9.0, 10.5, 12.0, 13.5):
            for lc in (0.5, 1.0, 1.4):
                M = 10 ** lM; c = 10 ** lc; rs = r200(M) / c; rhos = M / (4 * math.pi * rs ** 3 * mfun(c))
                x = np.geomspace(1e-8, c, 200001); rr = x * rs; rho = rhos / (x * (1 + x) ** 2)
                Mint = np.trapz(4 * math.pi * rr ** 3 * rho, np.log(rr)) + 2 * math.pi * rhos * rs ** 3 * 1e-16
                rf = np.geomspace(0.1, 10, 400001) * rs; v = np.sqrt(GK * nfw_M(rf, lM, lc) / rf); V200 = math.sqrt(GK * M / r200(M))
                vf = V200 * math.sqrt(0.2162166 * c / mfun(c)); errs += [abs(Mint / M - 1), abs(v.max() / vf - 1)]
        r["KA2"] = dict(max_rel_err=float(max(errs)), ok=bool(max(errs) < 1e-6))
        return r
    KA = stage("ka", s_ka)
    P(f"KA1 form B law-only full sample: {KA['KA1']['rms']} -> {KA['KA1']['ok']}"); P(f"KA2 NFW identities max rel err {KA['KA2']['max_rel_err']:.2e} -> {KA['KA2']['ok']}")

    def s_formB():
        return {f: dict(all=formB(NM, f), sub=formB(NM, f, MASK[f])) for f in FEET}
    FB = stage("formB", s_formB)
    for f in FEET: P(f"form B law-only half {HALF} {f}: rms {FB[f]['all']['rms']:.6f} U {FB[f]['all']['U']:.2f} {word(FB[f]['all'])}; subset g_b<0.1a0 rms {FB[f]['sub']['rms']:.4f}")
    P(f"Newtonian baryons alone half {HALF}: {grade(NM, None)['rms']:.4f}")

    def s_D():
        r = {}
        DL50 = draws(NM, NDRAW["D"], 7000)
        for sh, cw in COMBOS:
            for resp in ("none", "AC"):
                k = f"D|{sh}-{cw}|{resp}"; gz = d_rows(NM, sh, cw, resp)
                z = grade(NM, gz); zs = {f: grade(NM, gz, MASK[f]) for f in FEET}
                mcs = [grade(NM, d_rows(NM, sh, cw, resp, dl=dl)) for dl in DL50]
                r[k] = dict(Z=z, Zsub=zs, MC=mc_summary(mcs))
                print(k, z["rms"], r[k]["MC"]["rms_med"], flush=True)
        # AC interpolation check (Z, M-DM and B-DM): nodes vs direct at HELD
        mx = 0.0
        for sh, cw in COMBOS:
            gz = d_rows(NM, sh, cw, "AC")
            for U in HELD:
                iu = int(np.where(UPS == U)[0][0])
                for nm in NM:
                    q = GAL[nm]; lM = lm200_of_ms(lms_of(q, U), sh, cw); lc = np.log10(c_rel(lM, cw))
                    gd = gh_from_M(q, d_halo_M(q, lM, lc, "AC", U)); mx = max(mx, float(np.max(np.abs(np.log10(gd) - np.log10(gz[nm][:, iu])))))
        r["AC_interp_maxdex"] = mx
        return r
    DR = stage("D", s_D)

    def s_DS():
        dls = [None] + draws(NM, NDRAW["DS"], 7000)
        jobs = []; keys = []
        for sset in DSSETS:
            for sh, cw in COMBOS:
                for resp in ("none", "AC"):
                    jobs.append((NM, sh, cw, resp, sset, list(NODES), dls)); keys.append((sset, sh, cw, resp))
        jobs.append((NM, "M", "DM", "none", "DS1", list(HELD), [None])); keys.append(("held", "M", "DM", "none"))
        jobs.append((NM, "M", "DM", "AC", "DS2", list(HELD), [None])); keys.append(("held2", "M", "DM", "AC"))
        jobs.append((NM, "M", "DM", "none", (1e-8, None), list(NODES), [None])); keys.append(("ka3", "M", "DM", "none"))
        jobs.append((NM, "M", "DM", "AC", (1e-8, None), list(NODES), [None])); keys.append(("ka3", "M", "DM", "AC"))
        with Pool(5) as pool: outs = pool.map(ds_batch, jobs, chunksize=1)
        r = {}; RS = dict(zip(keys, outs))
        for (sset, sh, cw, resp), (res, nbad, ncore, n) in RS.items():
            if sset in ("held", "held2", "ka3"): continue
            gz = ds_rows(res, NM, 0, NODES)
            z = grade(NM, gz); zs = {f: grade(NM, gz, MASK[f]) for f in FEET}
            mcs = [grade(NM, ds_rows(res, NM, di, NODES)) for di in range(1, NDRAW["DS"] + 1)]
            r1 = [res[(0, nm, 0.6)][1] for nm in NM]
            r[f"{sset}|{sh}-{cw}|{resp}"] = dict(Z=z, Zsub=zs, MC=mc_summary(mcs), unconverged=nbad, cases=n, cored=ncore,
                                                 frac_bad=nbad / n, r1_med_kpc_U06=float(np.median(r1)), NE=bool(nbad / n > 0.02))
        # interpolation check
        mx = 0.0
        for hk, sset, resp in (("held", "DS1", "none"), ("held2", "DS2", "AC")):
            gz = ds_rows(RS[(sset, "M", "DM", resp)][0], NM, 0, NODES); held = RS[(hk, "M", "DM", resp)][0]
            for U in HELD:
                iu = int(np.where(UPS == U)[0][0])
                for nm in NM: mx = max(mx, float(np.max(np.abs(np.log10(held[(0, nm, float(U))][0]) - np.log10(gz[nm][:, iu])))))
        r["DS_interp_maxdex"] = mx
        for resp in ("none", "AC"):
            gz = ds_rows(RS[("ka3", "M", "DM", resp)][0], NM, 0, NODES); r[f"KA3_{resp}"] = grade(NM, gz)["rms"]
        return r
    DSR = stage("DS", s_DS)

    def s_info():
        r = {}
        # twins (D, M-DM, none, Z)
        base = grade(NM, d_rows(NM, "M", "DM", "none"))
        perm = np.random.default_rng(11).permutation(len(NM))
        for k, kw in (("shuffle", dict(perm=perm)), ("Mx2", dict(mshift=math.log10(2))), ("units_G_1e3", dict(gfac=1e3))):
            t = grade(NM, d_rows(NM, "M", "DM", "none", **kw))
            r[f"twin_{k}"] = dict(rms=t["rms"], word=word(t), bites=bool(abs(t["rms"] / base["rms"] - 1) >= 0.10 or word(t) != word(base)))
        # oracle (Vflat -> M200 with NFW Vmax), per c relation
        for cw in ("DM", "Du"):
            lc = np.log10(c_rel(LMG, cw)); c = 10 ** lc; V200 = np.sqrt(GK * 10 ** LMG / r200(10 ** LMG)); vmax = V200 * np.sqrt(0.2162166 * c / mfun(c))
            gh = {}
            for nm in NM:
                q = GAL[nm]; vf = q["meta"]["Vflat"] if q["meta"]["Vflat"] > 0 else float(q["Vobs"][-1])
                lM = float(np.interp(np.log10(vf), np.log10(vmax), LMG)); g = gh_from_M(q, nfw_M(q["R"], lM, float(np.log10(c_rel(lM, cw)))))
                gh[nm] = np.repeat(g[:, None], len(UPS), 1)
            o = grade(NM, gh); r[f"oracle_{cw}"] = dict(rms=o["rms"], U=o["U"], word=word(o))
        # per-galaxy fitted D (none, c-DM)
        rows = []; lMg = np.arange(9.0, 13.5001, 0.05); dcg = np.arange(-0.5, 0.5001, 0.05)
        for nm in NM:
            q = GAL[nm]; best = None
            for lM in lMg:
                for dc in dcg:
                    g = gh_from_M(q, nfw_M(q["R"], lM, float(np.log10(c_rel(lM, "DM"))) + dc))
                    fm = P5.fit_mean(q, np.log10(q["GB"] + g[:, None]))
                    if best is None or fm[0] / max(fm[1], 1e-300) < best[0] / max(best[1], 1e-300): best = fm
            rows.append(best)
        o = P5.pool(rows); r["fitted_D"] = dict(rms=o["rms"], U=o["U"])
        # mock recovery (KA4), D M-DM none, truth Upsilon 0.50
        rng = np.random.default_rng(9000); dM = rng.normal(0, SIGLM, len(NM)); dc = rng.normal(0, SIGLC, len(NM))
        gz0 = d_rows(NM, "M", "DM", "none"); mock = {}
        for gi, nm in enumerate(NM):
            q = GAL[nm]; mock[nm] = dict(q); mock[nm]["GO"] = q["GB"][:, I50] + gz0[nm][:, I50]
        rows = [P5.fit_mean(mock[nm], np.log10(np.maximum(mock[nm]["GB"] + gz0[nm], 1e-300))) for nm in NM]
        o = P5.pool(rows); r["KA4i"] = dict(rms=o["rms"], U=o["U"], ok=bool(o["rms"] < 1e-6 and o["U"] == 0.5))
        rec = []; grid = np.arange(-1.0, 1.0001, 0.01)
        for gi, nm in enumerate(NM):
            q = GAL[nm]; lM0 = float(lm200_of_ms(lms_of(q, 0.5), "M", "DM")); lMt = lM0 + dM[gi]; lct = float(np.log10(c_rel(lMt, "DM"))) + dc[gi]
            V = np.sqrt((q["GB"][:, I50] + gh_from_M(q, nfw_M(q["R"], lMt, lct))) * q["Rm"]) / 1e3
            V = np.abs(V + rng.normal(0, 1, len(V)) * q["eV"]); GO = (V * 1e3) ** 2 / q["Rm"]
            ok = q["OK"][:, I50] & (V > 0); W = q["W"]
            chi = [np.sum(W[ok] * (np.log10(GO[ok]) - np.log10(q["GB"][ok, I50] + gh_from_M(q, nfw_M(q["R"], lM0 + d, lct))[ok])) ** 2) for d in grid]
            j = int(np.argmin(chi))
            if 0 < j < len(grid) - 1: rec.append((grid[j], dM[gi]))
        rec = np.array(rec); sd = float(np.std(rec[:, 0])) if rec.ndim == 2 else float("nan")
        r["KA4ii"] = dict(n=len(rec), std_recovered=sd, std_injected_same_gals=float(np.std(rec[:, 1])),
                          std_fit_minus_truth=float(np.std(rec[:, 0] - rec[:, 1])), ok=bool(0.15 <= sd <= 0.25))
        # F information: Pauli ceiling vs D halo at innermost data radius
        for xi in (0.345, 0.2):
            m = P5.MAB / xi ** 3; nb = 0
            for nm in NM:
                q = GAL[nm]; lM = float(lm200_of_ms(lms_of(q, 0.5), "M", "DM")); c = c_rel(lM, "DM"); rs = r200(10 ** lM) / c
                rhos = 10 ** lM / (4 * math.pi * rs ** 3 * mfun(c)); x = q["R"][0] / rs; rho = rhos / (x * (1 + x) ** 2)
                nb += int(rho > P5.rho_max_kpc(q["Vobs"][0] / math.sqrt(2), m))
            r[f"F_ceiling_binding_xi{xi}"] = dict(m_eV=m, n_binding=nb, n=len(NM))
        return r
    INF = stage("info", s_info)

    def s_D1():                                   # DEPARTURES.md D1: information only, POST HOC
        r = {}; DL50 = draws(NM, NDRAW["D"], 7000)
        for sh, cw in COMBOS:
            gz = d_rows(NM, sh, cw, "ACdirect"); z = grade(NM, gz); zs = {f: grade(NM, gz, MASK[f]) for f in FEET}
            r[f"D|{sh}-{cw}|ACdirect"] = dict(Z=z, Zsub=zs, MC=mc_summary([grade(NM, d_rows(NM, sh, cw, "ACdirect", dl=dl)) for dl in DL50]))
        return r
    D1 = stage("D1", s_D1)
    json.dump(dict(KA=KA, FB=FB, D=DR, DS=DSR, info=INF, D1_POST_HOC=D1), open(f"pa7_{HALF}.json", "w"), indent=1)
    P("done; tables in pa7_%s.json" % HALF)
    open(f"pa7_{HALF}.out", "w").write("\n".join(OUT) + "\n")
