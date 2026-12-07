# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA13 (FROZEN_CRITERIA.md): cold-born two-state dark medium, exothermic chi2 chi2 -> chi1 chi1 with recoil kick,
graded on SPARC half A through PA7's initial halos and PA7 / PA5's grader (read-only imports); information rows on the
record's ellipticals, X-COP clusters and groups (QX5 tables, read-only).
    nice -n 15 python3 -I -B pa13.py            -> pa13.out, pa13.json, pa13_twins.json (this folder only)
Units kpc, Msun, km/s; accelerations m/s^2 as the grader's.  kappa = 1/2 and 5.41 FITTED.  Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def run_prefix(path, marker, name):                       # PA9's read-only loader
    src = open(path).read(); cut = src.index(marker)
    ns = {"__file__": path, "__name__": name}; saved = sys.argv; sys.argv = [path]
    try: exec(compile(src[:cut], path, "exec"), ns)
    finally: sys.argv = saved
    return ns

_cwd = os.getcwd(); _argv = sys.argv; sys.argv = ["pa7.py", "A"]
sys.path.insert(0, os.path.join(REPO, "particle_path_a", "PA7_forward_halo_compiler_sparc"))
import pa7 as P7                                          # read-only import (PA5 grader inside)
sys.argv = _argv; os.chdir(_cwd)
P5, Q8 = P7.P5, P7.Q8
QX5 = run_prefix(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"), "XC, SP, EL, LE, GR = ", "qx5_exec")

GK, ACC, SMU, UPS, I50, LINE = P7.GK, P7.ACC, P7.SMU, P7.UPS, P7.I50, P7.LINE
CKMS = 299792.458; TAGE = 10e9 * 3.15576e7; CM2G = 0.1
B0 = dict(s0=150.0, w=180.0, vk=450.0, vth=10.0)        # sigma0/m cm^2/g, w, v_kick, v_th km/s (unverified inputs)
FEET = P7.FEET; NM = P7.names_of("A"); GAL = P7.GAL; COMBOS = P7.COMBOS; NDRAW = 20; RMAX = 300.0
PA7J = json.load(open(os.path.join(REPO, "particle_path_a", "PA7_forward_halo_compiler_sparc", "pa7_A.json")))

# ------------------------------------------------------------------ physics (section 2)
def sig_m(v, p):
    """sigma(v)/m in m^2/kg at relative speed v (km/s)."""
    w = p["w"]; s = p["s0"] * CM2G / (1 + (v / w) ** 4) if w is not None else p["s0"] * CM2G + 0 * v
    return np.where(v > p["vth"], s, 0.0)
def f_esc(V, u, vesc):
    V = np.maximum(V, 1e-12); mu = (vesc ** 2 - V ** 2 - u ** 2) / (2 * V * u)
    return np.clip((1 - mu) / 2, 0.0, 1.0)
def deplete(rho0_msun_kpc3, sig1d, vesc, p):
    """returns (rho_f / rho0, k, f_esc) for the frozen rate equation."""
    vrel = 4 / math.sqrt(math.pi) * sig1d
    k = sig_m(vrel, p) * vrel * 1e3 * rho0_msun_kpc3 * SMU * TAGE
    u = np.sqrt(p["vk"] ** 2 + (vrel / 2) ** 2); fe = f_esc(math.sqrt(1.5) * sig1d, u, vesc)
    return 1 - fe * k / (1 + k), k, fe

def cumtrapz_out(y, lr):
    """integral from each grid point to the last, of y d(ln r)."""
    seg = 0.5 * (y[..., 1:] + y[..., :-1]) * np.diff(lr)
    c = np.concatenate([np.cumsum(seg[..., ::-1], -1)[..., ::-1], np.zeros(y.shape[:-1] + (1,))], -1)
    return c
def cumtrapz_in(y, lr):
    seg = 0.5 * (y[..., 1:] + y[..., :-1]) * np.diff(lr)
    return np.concatenate([np.zeros(y.shape[:-1] + (1,)), np.cumsum(seg, -1)], -1)

def mb_grid(q, rg):
    """baryon mass (91, len(rg)) from rotmod at every Upsilon (PA7's mb_at, vectorised)."""
    R = q["R"]; out = np.zeros((len(UPS), len(rg)))
    for j, U in enumerate(UPS):
        Mt = P7.mb_tab(q, U); m = np.interp(rg, R, Mt); out[j] = np.where(rg < R[0], Mt[0] * (rg / R[0]) ** 3, m)
    return out

def halo_g(q, lM, lc, p, rg, mb=None, info=False):
    """B0 halo acceleration at the data radii, (Npts, 91). lM, lc arrays (91,)."""
    lr = np.log(rg); M = 10 ** lM; c = 10 ** lc; rs = P7.r200(M) / c; rhos = M / (4 * math.pi * rs ** 3 * P7.mfun(c))
    x = rg[None, :] / rs[:, None]; rho0 = rhos[:, None] / (x * (1 + x) ** 2)
    Mn = P7.nfw_M(rg[None, :], lM[:, None], lc[:, None])
    if mb is None: mb = mb_grid(q, rg)
    phib = -GK * mb[:, -1:] / rg[-1] - cumtrapz_out(GK * mb / rg[None, :], lr)
    phin = -4 * math.pi * GK * (rhos * rs ** 3)[:, None] * np.log1p(x) / rg[None, :]
    vesc = np.sqrt(-2 * (phib + phin))
    sig2 = cumtrapz_out(rho0 * GK * (Mn + mb) / rg[None, :], lr) / rho0
    sig1 = np.sqrt(np.maximum(sig2, 0.0))
    fr, k, fe = deplete(rho0, sig1, vesc, p)
    rhof = rho0 * fr                                                                   # D1: integrate rho_f directly
    Mfg = 4 * math.pi / 3 * rg[0] ** 3 * rhof[:, :1] + cumtrapz_in(4 * math.pi * rg[None, :] ** 3 * rhof, lr)
    Mng = 4 * math.pi / 3 * rg[0] ** 3 * rho0[:, :1] + cumtrapz_in(4 * math.pi * rg[None, :] ** 3 * rho0, lr)
    ratio = Mfg / Mng
    R = q["R"]; lR = np.log(R)
    Rt = np.array([np.interp(lR, lr, ratio[j]) for j in range(len(UPS))]).T            # (Npts, 91)
    Mf = P7.nfw_M(R[:, None], lM[None, :], lc[None, :]) * Rt
    g = GK * Mf / R[:, None] ** 2 * ACC
    if not info: return g
    j = I50; Mn5 = Mn[j]; Mf5 = Mn5 * ratio[j]
    ev = lambda r: float(1 - np.interp(np.log(r), lr, Mf5) / np.interp(np.log(r), lr, Mn5))
    i1 = int(np.argmin(abs(rg - 1.0)))
    return g, dict(evac_1kpc=ev(1.0), evac_rs=ev(float(rs[j])), rs_kpc=float(rs[j]), k_1kpc=float(k[j, i1]),
                   fesc_1kpc=float(fe[j, i1]), vesc_1kpc=float(vesc[j, i1]), sig_1kpc=float(sig1[j, i1]),
                   min_Mf_over_Mn=float(np.min(Mf5[1:] / Mn5[1:])))

def lm_lc(q, sh, cw, dM=0.0, dc=0.0, mshift=0.0):
    lM = P7.lm200_of_ms(P7.lms_of(q, UPS), sh, cw) + dM + mshift; lc = np.log10(P7.c_rel(lM, cw)) + dc
    return lM, lc

RG = np.geomspace(1e-3, RMAX, 3200); RG8 = np.geomspace(1e-3, RMAX, 6400)          # D2
MB = {nm: mb_grid(GAL[nm], RG) for nm in NM}
def rows(p, sh, cw, dl=None, rg=RG, mshift=0.0, info=False):
    out = {}; inf = []
    for gi, nm in enumerate(NM):
        q = GAL[nm]; dM, dc = (dl[0][gi], dl[1][gi]) if dl is not None else (0.0, 0.0)
        lM, lc = lm_lc(q, sh, cw, dM, dc, mshift)
        r = halo_g(q, lM, lc, p, rg, MB[nm] if rg is RG else None, info)
        if info: out[nm], d = r; d["name"] = nm; inf.append(d)
        else: out[nm] = r
    return (out, inf) if info else out
def word(g): return "PASSES" if g["gate"] else "FAILS"
def grade(gd, mask=None): return P7.grade(NM, gd, mask)

# ---------------------------------------------------------------- D3: PA12's joint gate G* (pa12.py 120-146, origin b5e208a1e3, copied verbatim)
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
def mc_gstar(gs):
    r = np.array([g["rms"] for g in gs]); u = np.array([g["U"] for g in gs]); x = np.array([g["rms_fixed"] for g in gs])
    rm, um, xm = float(np.median(r)), float(np.median(u)), float(np.median(x))
    return dict(rms_med=rm, U_med=um, fixed_med=xm, p16=float(np.percentile(r, 16)), p84=float(np.percentile(r, 84)),
                fixed_p16=float(np.percentile(x, 16)), fixed_p84=float(np.percentile(x, 84)), frac_pass=float(np.mean([g["gate"] for g in gs])),
                word="PASSES" if (rm <= LINE and 0.5 <= um <= 0.8 and xm <= LINE) else "FAILS",
                word_free_only="PASSES" if (rm <= LINE and 0.5 <= um <= 0.8) else "FAILS")

if __name__ == "__main__":
    t0 = time.time(); RES = {}
    P(P5.BANNER); P(f"PA13 half A: {len(NM)} galaxies. Benchmark B0 {B0} (unverified inputs). Halo rows use no a0.")
    st = os.statvfs(HERE); P(f"disk free {st.f_bavail * st.f_frsize / 1e9:.0f} GB")

    # ---------------- trust checks K2-K4 (no real data)
    rng = np.random.default_rng(13)
    FE, KK = np.meshgrid([0.0, 0.3, 0.7, 1.0], np.geomspace(1e-3, 1e3, 13)); FE, KK = FE.ravel(), KK.ravel()
    n = 20000; dt = 1.0 / n                                   # units rho0 = 1, time 1, (sigma/m) v rho0 t = k
    f = lambda y: np.stack([-KK * y[0] ** 2, (1 - FE) * KK * y[0] ** 2])
    y = np.stack([np.ones_like(KK), np.zeros_like(KK)])
    for _ in range(n):
        a = f(y); b = f(y + 0.5 * dt * a); c_ = f(y + 0.5 * dt * b); d = f(y + dt * c_); y = y + dt / 6 * (a + 2 * b + 2 * c_ + d)
    errs = np.abs((y[0] + y[1]) / (1 - FE * KK / (1 + KK)) - 1)
    K2 = dict(max_rel_err=float(errs.max()), ok=bool(errs.max() < 1e-6))
    trip = [(V, u, ve) for V in (0.0, 30.0, 150.0) for u, ve in ((450.0, 300.0), (450.0, 600.0), (200.0, 260.0), (100.0, 400.0))]
    d3 = []
    for V, u, ve in trip:
        nvec = rng.normal(size=(1000000, 3)); nvec /= np.linalg.norm(nvec, axis=1)[:, None]
        sp = np.linalg.norm(np.array([V, 0, 0])[None, :] + u * nvec, axis=1); d3.append(abs(float(np.mean(sp > ve)) - float(f_esc(np.array(V), u, ve))))
    K3 = dict(max_abs_err=float(max(d3)), ok=bool(max(d3) < 2e-3))
    Mh, a = 1e10, 2.0; mbh = (Mh * RG ** 2 / (RG + a) ** 2)[None, :]
    phi = -GK * Mh / RMAX - cumtrapz_out(GK * mbh / RG[None, :], np.log(RG)); phi_ex = -GK * Mh / (RG + a)
    # tail beyond RMAX for Hernquist is not a point mass at RMAX exactly; compare the potential difference to RMAX
    dphi = (phi - phi[:, -1:])[0]; dphi_ex = phi_ex - phi_ex[-1]
    e4a = float(np.max(np.abs(dphi[:-50] / dphi_ex[:-50] - 1)))
    V0 = 150.0; rhoS = V0 ** 2 / (4 * math.pi * GK * RG ** 2); MS_ = V0 ** 2 * RG / GK
    s2 = cumtrapz_out(rhoS * GK * MS_ / RG, np.log(RG)) / rhoS; sel = (RG > 0.1) & (RG < 30)
    s2_ex = V0 ** 2 / 2 * (1 - (RG / RMAX) ** 2)                                  # finite-RMAX SIS
    e4b = float(np.max(np.abs(s2[sel] / s2_ex[sel] - 1)))
    K4 = dict(hernquist_rel_err=e4a, sis_rel_err=e4b, ok=bool(e4a < 1e-3 and e4b < 1e-3))
    P(f"K2 rate equation closed form vs RK4: max rel err {K2['max_rel_err']:.2e} -> {K2['ok']}")
    P(f"K3 f_esc vs 1e6 isotropic kicks (12 triples): max abs err {K3['max_abs_err']:.2e} -> {K3['ok']}")
    P(f"K4 Hernquist potential {e4a:.2e}, SIS Jeans {e4b:.2e} -> {K4['ok']}")

    # ---------------- K1: sigma x 0 = PA7 D
    S0 = dict(B0, s0=0.0); K1 = {}
    for sh, cw in COMBOS:
        r = grade(rows(S0, sh, cw))["rms"]; ref = PA7J["D"][f"D|{sh}-{cw}|none"]["Z"]["rms"]
        K1[f"{sh}-{cw}"] = dict(rms=r, pa7=ref, diff=abs(r - ref))
    K1ok = all(v["diff"] < 1e-6 for v in K1.values())
    P("K1 sigma x 0 vs PA7 D (Z): " + ", ".join(f"{k} {v['rms']:.6f} vs {v['pa7']:.6f}" for k, v in K1.items()) + f" -> {K1ok}")

    # ---------------- K5 grid convergence
    g4 = rows(B0, "M", "DM"); g8 = rows(B0, "M", "DM", rg=RG8)
    k5 = max(float(np.max(np.abs(np.log10(np.maximum(g4[nm], 1e-300)) - np.log10(np.maximum(g8[nm], 1e-300))))) for nm in NM)
    neg = sum(int(np.any(g4[nm] <= 0)) for nm in NM)
    K5 = dict(max_dex=k5, ok=bool(k5 <= 0.002), n_gal_nonpositive_g=neg)
    P(f"K5 grid 3200 vs 6400 (D2): max {k5:.2e} dex -> {K5['ok']} (galaxies with any g_halo <= 0: {neg})")

    # ---------------- K6 / K7 planted pass / fail (mock = B0 model itself, M-DM, Z, Upsilon 0.50)
    def mock_grade(gen):
        rngm = np.random.default_rng(9400); rws = []; rwx = []
        for nm in NM:
            q = GAL[nm]; m = dict(q)
            V = np.sqrt(np.maximum(q["GB"][:, I50] + gen[nm][:, I50], 0) * q["Rm"]) / 1e3
            V = np.abs(V + rngm.normal(0, 1, len(V)) * q["eV"]); m["GO"] = np.maximum((V * 1e3) ** 2 / q["Rm"], 1e-300)
            m["OK"] = q["OK"] & (V > 0)[:, None]
            lgp = np.log10(np.maximum(q["GB"] + g4[nm], 1e-300)); rws.append(P5.fit_mean(m, lgp)); rwx.append(fixed_row(m, lgp))
        return gstar_from_rows(rws, rwx)                                                # D3: graded by G*
    k6 = mock_grade(g4); k7 = mock_grade(rows(B0, "M", "DM", mshift=0.5))
    K6 = dict(rms=k6["rms"], U=k6["U"], rms_fixed=k6["rms_fixed"], free_only=k6["word_free_only"], ok=bool(k6["gate"]))
    K7 = dict(rms=k7["rms"], U=k7["U"], rms_fixed=k7["rms_fixed"], free_only=k7["word_free_only"], ok=bool(not k7["gate"]))
    P(f"K6 planted pass (G*, D3): free {k6['rms']:.4f} U {k6['U']:.2f}, fixed-Upsilon {k6['rms_fixed']:.4f} -> G* {word(k6)} (T2.SPARC alone {k6['word_free_only']}) -> {K6['ok']}")
    P(f"K7 planted fail (+0.5 dex halo mass; G*, D3): free {k7['rms']:.4f} U {k7['U']:.2f}, fixed-Upsilon {k7['rms_fixed']:.4f} -> G* {word(k7)} (T2.SPARC alone {k7['word_free_only']}) -> {K7['ok']}")
    fail_trusted = K1ok and K2["ok"] and K3["ok"] and K4["ok"] and K5["ok"] and K6["ok"]
    pass_trusted = fail_trusted and K7["ok"]
    P(f"trust: a FAIL word {'can' if fail_trusted else 'CANNOT'} be read; a PASS word {'can' if pass_trusted else 'CANNOT'} be read")
    RES["trust"] = dict(K1=K1, K1ok=K1ok, K2=K2, K3=K3, K4=K4, K5=K5, K6=K6, K7=K7, fail_trusted=fail_trusted, pass_trusted=pass_trusted)

    # ---------------- form B beside (per footing)
    MASK = {f: P7.subset_mask(NM, f) for f in FEET}
    FB = {f: dict(all=gstar_formB(NM, f), sub=gstar_formB(NM, f, MASK[f])) for f in FEET}
    for f in FEET: P(f"form B law-only half A {f}: free {FB[f]['all']['rms']:.6f} U {FB[f]['all']['U']:.2f}, fixed-Upsilon {FB[f]['all']['rms_fixed']:.4f} -> G* {word(FB[f]['all'])} (T2.SPARC alone {FB[f]['all']['word_free_only']}); subset g_b<0.1a0 {FB[f]['sub']['rms']:.4f}")
    RES["formB"] = FB

    # ---------------- gate rows
    DLS = P7.draws(NM, NDRAW, 7000); ROWS = {}
    P("row (G*, D3) | Z free rms / U / fixed-U rms | word Z (T2 alone) | MC median free rms [16, 84] / U / fixed-U | frac pass | word MC (T2 alone) | subset canonical / alt (Z)")
    for sh, cw in COMBOS:
        gz = rows(B0, sh, cw); z = gstar(NM, gz); zs = {f: gstar(NM, gz, MASK[f]) for f in FEET}
        mcs = [gstar(NM, rows(B0, sh, cw, dl=dl)) for dl in DLS]; mc = mc_gstar(mcs)
        wz = word(z) if (fail_trusted and (not z["gate"] or pass_trusted)) else "NOT EVALUABLE"
        wm = mc["word"] if (fail_trusted and (mc["word"] == "FAILS" or pass_trusted)) else "NOT EVALUABLE"
        ROWS[f"{sh}-{cw}"] = dict(Z=z, Zsub=zs, MC=mc, word_Z=wz, word_MC=wm)
        P(f"B0 {sh}-{cw} | {z['rms']:.4f} / {z['U']:.2f} / {z['rms_fixed']:.4f} | {wz} ({z['word_free_only']}) | {mc['rms_med']:.4f} [{mc['p16']:.4f}, {mc['p84']:.4f}] / {mc['U_med']:.2f} / {mc['fixed_med']:.4f} | {mc['frac_pass']:.2f} | {wm} ({mc['word_free_only']}) | {zs['canonical']['rms']:.4f} / {zs['alt']['rms']:.4f}")
    RES["rows"] = ROWS
    anyp = any(r["word_Z"] == "PASSES" or r["word_MC"] == "PASSES" for r in ROWS.values())
    alln = all(r["word_Z"] == "NOT EVALUABLE" and r["word_MC"] == "NOT EVALUABLE" for r in ROWS.values())
    LW = "NOT EVALUABLE (grader not trusted)" if alln else ("A ROW PASSES ON HALF A" if anyp else "NO REGISTERED ROW PASSES ON HALF A")
    RES["lane_word_SPARC"] = {f: LW for f in FEET}
    for f in FEET: P(f"SPARC class word, {f} footing: {LW}")

    # ---------------- twins
    TW = {}; base = ROWS["M-DM"]["Z"]
    for k, p in (("W_w_inf", dict(B0, w=None)), ("V_vkick_50", dict(B0, vk=50.0)), ("S_sigma_x0", S0)):
        t = grade(rows(p, "M", "DM")); TW[k] = dict(rms=t["rms"], U=t["U"], word=word(t), rel=t["rms"] / base["rms"] - 1,
                                                  bites=bool(abs(t["rms"] / base["rms"] - 1) >= 0.05 or word(t) != word(base)))
        P(f"twin {k}: rms {t['rms']:.4f} U {t['U']:.2f} ({TW[k]['rel']:+.1%}) {'bites' if TW[k]['bites'] else 'DOES NOT BITE'}")
    RES["twins"] = TW; json.dump({"banner": P5.BANNER, **TW}, open(os.path.join(HERE, "pa13_twins.json"), "w"), indent=1)

    # ---------------- outside claims (information)
    _, inf = rows(B0, "M", "DM", info=True)
    e1 = np.array([d["evac_1kpc"] for d in inf]); es = np.array([d["evac_rs"] for d in inf])
    CL = dict(evac_1kpc=dict(median=float(np.median(e1)), min=float(e1.min()), max=float(e1.max())),
              evac_rs=dict(median=float(np.median(es)), min=float(es.min()), max=float(es.max())),
              k_1kpc_median=float(np.median([d["k_1kpc"] for d in inf])), fesc_1kpc_median=float(np.median([d["fesc_1kpc"] for d in inf])),
              vesc_1kpc_median=float(np.median([d["vesc_1kpc"] for d in inf])), sig_1kpc_median=float(np.median([d["sig_1kpc"] for d in inf])),
              n_fesc1_at_1kpc=int(sum(d["fesc_1kpc"] >= 0.999 for d in inf)), per_galaxy=inf)
    P(f"claim check (M-DM, Z, Upsilon 0.50): evacuation of M(<1 kpc) median {CL['evac_1kpc']['median']:.3f} [{CL['evac_1kpc']['min']:.3f}, {CL['evac_1kpc']['max']:.3f}]; "
      f"of M(<r_s) median {CL['evac_rs']['median']:.3f} [{CL['evac_rs']['min']:.3f}, {CL['evac_rs']['max']:.3f}] (claim 0.94-0.98)")
    P(f"  at 1 kpc: median k {CL['k_1kpc_median']:.3g}, f_esc {CL['fesc_1kpc_median']:.3f} ({CL['n_fesc1_at_1kpc']} of {len(NM)} at 1), v_esc {CL['vesc_1kpc_median']:.0f} km/s, sigma_1D {CL['sig_1kpc_median']:.0f} km/s")
    P(f"  residual scatter claim 0.005-0.048 dex; graded rms of the 4 Z rows: " + ", ".join(f"{k} {v['Z']['rms']:.4f}" for k, v in ROWS.items()))
    RES["claims"] = CL

    # ---------------- hot systems (information) and Bullet
    def hot_info(r, Mobs_fn, Mb_arr, rmax):
        r = np.asarray(r, float); Mo = np.array([Mobs_fn(x) for x in r]); Md = Mo - np.asarray(Mb_arr, float)
        h = 1e-3; dMd = np.array([(Mobs_fn(x * (1 + h)) - Mobs_fn(x * (1 - h))) / (2 * h * x) for x in r])
        out = []
        for i, x in enumerate(r):
            frac_b = (np.asarray(Mb_arr)[i] / Mo[i]) if Mo[i] > 0 else 0.0
            rho = max(dMd[i] * (1 - frac_b), 0.0) / (4 * math.pi * x ** 2)          # dark share of local density
            lg = np.geomspace(x, rmax, 2000); Mg = np.array([Mobs_fn(y) for y in lg])
            phi = -GK * Mobs_fn(rmax) / rmax - np.trapz(GK * Mg / lg, np.log(lg))
            sig = math.sqrt(GK * Mo[i] / x) / math.sqrt(2)
            fr, k, fe = deplete(np.array(rho), np.array(sig), np.array(math.sqrt(-2 * phi)), B0)
            out.append(dict(r_kpc=float(x), sig=sig, vesc=math.sqrt(-2 * phi), k=float(k), fesc=float(fe), depletion=float(1 - fr)))
        return out
    HOT = {"EL": {}, "XC": {}, "GR": {}}
    for e in QX5["ellipticals"]():
        HOT["EL"][e["name"]] = hot_info([m * e["Re"] for m in (2, 4, 8)], e["Mtot"], [e["Mbar"](m * e["Re"]) for m in (2, 4, 8)], 3000.0)
    xc = QX5["xcop"](); names = sorted({p["name"] for p in xc})
    for nmx in names:
        pts = sorted([p for p in xc if p["name"] == nmx], key=lambda p: p["r_kpc"]); hr, hM = pts[0]["hr"], pts[0]["hM"]
        ok = (hr > 0) & (hM > 0); lhr, lhM = np.log(hr[ok]), np.log(hM[ok]); o = np.argsort(lhr); lhr, lhM = lhr[o], lhM[o]
        Mf = lambda y, lhr=lhr, lhM=lhM: float(np.exp(np.interp(math.log(y), lhr, lhM))) if y <= math.exp(lhr[-1]) else float(np.exp(lhM[-1]))
        HOT["XC"][nmx] = hot_info([p["r_kpc"] for p in pts], Mf, [p["M_b"] for p in pts], 20000.0)
    for gp in QX5["groups"]():
        r1, r2, M1, M2 = gp["R25"], gp["R5"], gp["M25"], gp["M5"]; sl = math.log(M2 / M1) / math.log(r2 / r1)
        Mf = lambda y, r1=r1, M1=M1, r2=r2, M2=M2, sl=sl: M1 * (y / r1) ** sl if y <= r2 else M2
        HOT["GR"][gp["name"]] = hot_info([r1, r2], Mf, [gp["g25"] if "g25" in gp else gp["pts"][0]["M_gas"], gp["g5"]], 20000.0)
    for cls, lab in (("EL", "ellipticals (2/4/8 Re)"), ("XC", "X-COP clusters"), ("GR", "groups (R2500, R500)")):
        dep = np.array([d["depletion"] for v in HOT[cls].values() for d in v]); fe = np.array([d["fesc"] for v in HOT[cls].values() for d in v])
        ve = np.array([d["vesc"] for v in HOT[cls].values() for d in v])
        red = bool(dep.max() < 0.05)
        P(f"{lab}: {len(HOT[cls])} systems, {len(dep)} radii; depletion median {np.median(dep):.3g} max {dep.max():.3g}; f_esc max {fe.max():.3g}; v_esc {ve.min():.0f}-{ve.max():.0f} km/s"
          + (" -> reduces to D here; word NOT EVALUABLE (no forward halo compiler)" if red else " -> word NOT EVALUABLE (no forward halo compiler)"))
        HOT[cls + "_summary"] = dict(dep_median=float(np.median(dep)), dep_max=float(dep.max()), fesc_max=float(fe.max()), reduces_to_D=red)
    RES["hot"] = HOT
    BU = {str(v): float(sig_m(np.array(v), B0) / CM2G) for v in (3000.0, 4700.0)}
    P(f"Bullet: NOT EVALUABLE (no table in the record); information sigma/m at v_rel 3000 / 4700 km/s: {BU['3000.0']:.3g} / {BU['4700.0']:.3g} cm^2/g")
    RES["bullet"] = BU
    P("Faint gas-rich UDGs: NOT EVALUABLE (owner's standing rule). Solar System, wide binaries, KiDS, CMB, BBN, relic abundance, chi2 survival: not graded.")
    RES["sec"] = round(time.time() - t0, 1); P(f"run time {RES['sec']} s")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump({"banner": P5.BANNER, **RES}, open(os.path.join(HERE, "pa13.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "pa13.out"), "w").write("\n".join(OUT) + "\n")
