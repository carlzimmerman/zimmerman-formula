#!/usr/bin/env python3
"""CCC1 (FROZEN_CRITERIA.md, committed alone first): gates, threshold, the X-COP fit, SLACS, SPARC/G10a and the KiDS RAR.
Model: M = M_b nu(G M_b/(r^2 a0)) + g eta M_b,tot r^2/(r + s r_M)^2 (primary, additive); bracket L: law on (M_b + g M_c).
Gate g = 1 iff v_Phi = sqrt(-Phi_b(0)) > v_th, v_th = the largest v_Phi over the galaxy controls; bracket GM on M_b,tot.
    nice -n 15 python3 -I -B ccc1_main.py          -> ccc1_main.json / ccc1_main.out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource, io, contextlib, csv
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
TRAP = getattr(np, "trapezoid", None) or np.trapz
from scipy.optimize import minimize, minimize_scalar, brentq
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0 = time.time(); OUT = []
RES = dict(lane="CCC1 main", criteria="0a4372ee08", checks={}, gate={}, fit={}, slacs={}, xcop={}, g10a={}, kids_rar={}, mutate={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")
def P(s=""): print(s, flush=True); OUT.append(str(s))
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
    json.dump(RES, open(os.path.join(HERE, "ccc1_main.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "ccc1_main.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

G = 6.6743e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FEET = ("canonical", "alt")
def nu(y): y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def f_law(g, a0): g = np.maximum(np.asarray(g, float), 0.0); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * g)
def rM_kpc(Mbt_msun, a0): return math.sqrt(G * Mbt_msun * MSUN / a0) / KPC
def hern(r, a): r = np.asarray(r, float); return r * r / (r + a) ** 2                     # M_c(<r) / M_c
def hern_cyl(R, a):                                                                        # projected M_c(<R) / M_c, closed form
    s = np.asarray(R, float) / a; out = np.empty_like(s)
    lo = s < 1 - 1e-6; hi = s > 1 + 1e-6; mid = ~(lo | hi)
    X = np.empty_like(s); X[lo] = np.arccosh(1 / s[lo]) / np.sqrt(1 - s[lo] ** 2); X[hi] = np.arccos(1 / s[hi]) / np.sqrt(s[hi] ** 2 - 1)
    out[lo | hi] = s[lo | hi] ** 2 * (X[lo | hi] - 1) / (1 - s[lo | hi] ** 2); out[mid] = 1.0 / 3.0
    return out
def phi0_sq(r, M):                                                                         # -Phi(0)/G for enclosed M(r) on r (any units)
    r = np.asarray(r, float); M = np.asarray(M, float)
    return M[0] / (2 * r[0]) + TRAP(M / r ** 2, r) + M[-1] / r[-1]

# ================================================================ SLACS (SLX1's own loader, read-only exec)
SLX = os.path.join(REPO, "closure_2026_12_11", "SLX1_strong_lens_fdm", "slx1.py"); st = open(SLX).read()
cut = st.index("RES = {}\nfor foot in FOOTS:")
NS = {"__file__": SLX, "__name__": "slx1_lib"}
os.environ.pop("MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()) as _buf:
    exec(compile(st[:cut], SLX, "exec"), NS)
S = NS["S"]; boost = NS["boost"]; lensM = NS["lensM"]; M3D = NS["M3D"]; M2D = NS["M2D"]; cyl = NS["cyl"]; word = NS["word"]; Fk = NS["Fk"]
P(f"CCC1 main. SLACS: SLX1 loader, N = {len(S)}; SLX1 K0 a-d {[NS['K'][k] for k in ('K0a', 'K0b', 'K0c', 'K0d')]}")
chk("K0_SLX1_internal", all(NS["K"][k] for k in ("K0a", "K0b", "K0c", "K0d")))
REF_FB = {("canonical", "Chabrier"): 0.5367, ("alt", "Chabrier"): 0.5588, ("canonical", "Salpeter"): 0.8571, ("alt", "Salpeter"): 0.8836}
BCACHE = {}
for f in FEET:
    for imf in ("Chabrier", "Salpeter"):
        fk, ek = Fk(imf); Bv = np.array([boost(lensM(d, imf), d["Re_V"], A0[f], d["RE"] * KPC, "B") for d in S]); BCACHE[(f, imf)] = Bv
        med = float(np.median(np.array([d[fk] for d in S]) * Bv)); chk(f"K0_SLACS|{f}|{imf}", abs(med - REF_FB[(f, imf)]) <= 0.002, median_FB=med, ref=REF_FB[(f, imf)])
def slacs_vphi(d, imf):
    Re = d["Re_V"]; rr = np.geomspace(1e-5 * Re, 3000.0, 6000); Ms = lensM(d, imf) / MSUN
    return math.sqrt(G * MSUN / KPC * phi0_sq(rr, Ms * M3D(rr / Re))) / 1e3          # km/s
VS = {imf: np.array([slacs_vphi(d, imf) for d in S]) for imf in ("Chabrier", "Salpeter")}
LMS = {imf: np.array([math.log10(lensM(d, imf) / MSUN) for d in S]) for imf in ("Chabrier", "Salpeter")}
bet, alp = np.polyfit(LMS["Chabrier"], np.log10(VS["Chabrier"]), 1); rsd = float(np.std(np.log10(VS["Chabrier"]) - (alp + bet * LMS["Chabrier"])))
P(f"SLACS v_Phi (km/s) Chabrier median {np.median(VS['Chabrier']):.0f} [{VS['Chabrier'].min():.0f}, {VS['Chabrier'].max():.0f}]; Salpeter median {np.median(VS['Salpeter']):.0f}; "
  f"line log v = {alp:.4f} + {bet:.4f} log M*  rms {rsd:.4f} dex")

# K-Phi and K-cyl
aH = 3.0; rr = np.geomspace(1e-6 * aH, 1e6 * aH, 200000); kphi = phi0_sq(rr, hern(rr, aH)) * aH
chk("K-Phi_hernquist", abs(kphi - 1) <= 1e-3, value=kphi)
kc = [cyl(np.geomspace(1e-6 * aH, 1e5 * aH, 200000), hern(np.geomspace(1e-6 * aH, 1e5 * aH, 200000), aH), x * aH) / float(hern_cyl(np.array([x * aH]), aH)[0]) for x in (0.1, 0.5, 1.0, 2.0, 5.0)]
chk("K-cyl_hernquist", max(abs(v - 1) for v in kc) <= 1e-3, ratios=kc)

# ================================================================ SPARC (QX8's loader, as DCS1 imports it)
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = _a
GALS = Q8.load_sparc(); UPS = np.asarray(Q8.UPS, float); IU = int(np.where(np.isclose(UPS, 0.50))[0][0])
def sparc_vphi(q):
    gb = q["GB"][:, IU]; r = q["Rm"]; ok = np.isfinite(gb) & np.isfinite(r)
    gb, r = gb[ok], r[ok]; o = np.argsort(r); gb, r = gb[o], r[o]
    v2 = gb[0] * r[0] / 2 + TRAP(gb, r) + gb[-1] * r[-1]                       # V linear in r below the first point (D1)
    return math.sqrt(max(v2, 0.0)) / 1e3
VSP = np.array([sparc_vphi(q) for q in GALS]); MSP = np.array([(0.5 * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9 for q in GALS])
P(f"SPARC: {len(GALS)} galaxies; v_Phi median {np.median(VSP):.0f}, max {VSP.max():.0f} km/s ({GALS[int(np.argmax(VSP))]['name']}); M_b max {MSP.max():.3e}")
# K0-SPARC: MMR1's median R with the same cuts
for f in FEET:
    Rr = []
    for q in GALS:
        m = q["meta"]
        if not (m["Q"] <= 2 and m["Inc"] >= 30): continue
        ok = np.where(q["OK"][:, IU])[0]
        if len(ok) == 0: continue
        j = ok[np.argmax(q["R"][ok])]; gb = q["GB"][j, IU]; go = q["GO"][j]
        if not ((0.5 * m["L36"] + 1.33 * m["MHI"]) > 0): continue
        Rr.append(go / (gb * nu(gb / A0[f])))
    ref = {"canonical": 0.982, "alt": 0.904}[f]; chk(f"K0_SPARC_medianR|{f}", abs(float(np.median(Rr)) - ref) <= 1e-3, median=float(np.median(Rr)), n=len(Rr), ref=ref)

# ================================================================ KiDS bins and HUDs
EDGE = np.array([10.3, 10.6, 10.8, 11.0]); VK = 10 ** (alp + bet * EDGE); VK2 = 10 ** (alp + bet * EDGE + 2 * rsd); MK = 1.4 * 10 ** EDGE
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW1_varying_law_search")); _c = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW1_varying_law_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law1_core as L1
    HR = L1.rows("canonical")
os.chdir(_c)
hm = HR["hud"]; MH = HR["M"][hm]; RH = HR["R"][hm]
MH_msun = MH / MSUN if np.median(MH) > 1e20 else MH                                       # rows() M = g R^2 / G (SI)
VH = np.sqrt(G * MH_msun * MSUN / (RH / 10.0)) / 1e3
P(f"KiDS bins v_Phi from the SLACS line at upper edges {EDGE.tolist()}: {np.round(VK, 1).tolist()} (K2 +2 sigma: {np.round(VK2, 1).tolist()}) km/s")
P(f"HUDs: n {hm.sum()}; v_Phi upper estimate median {np.median(VH):.1f}, max {VH.max():.1f} km/s; M_b max {MH_msun.max():.3e}")
VTH = float(max(VSP.max(), VK.max(), VH.max())); VTH2 = float(max(VSP.max(), VK2.max(), VH.max())); MTH = float(max(MSP.max(), MK.max(), MH_msun.max()))
src = "SPARC" if VTH == VSP.max() else ("KiDS" if VTH == VK.max() else "HUD")
P(f"THRESHOLD v_th = {VTH:.1f} km/s (set by {src}); K2 v_th = {VTH2:.1f}; GM bracket M_th = {MTH:.4e} Msun")
RES["gate"] = dict(v_th=VTH, v_th_K2=VTH2, M_th=MTH, set_by=src, sparc_max=float(VSP.max()), sparc_argmax=GALS[int(np.argmax(VSP))]["name"], kids=VK, kids_K2=VK2,
                   hud_max=float(VH.max()), slacs_line=dict(alpha=alp, beta=bet, rms=rsd),
                   slacs_on={imf: dict(primary=int((VS[imf] > VTH).sum()), K2=int((VS[imf] > VTH2).sum()), GM=int((10 ** LMS[imf] > MTH).sum()), n=len(S)) for imf in VS},
                   slacs_vphi={imf: VS[imf] for imf in VS})
P("SLACS gate on (of 70): " + "; ".join(f"{imf} primary {v['primary']}, K2 {v['K2']}, GM {v['GM']}" for imf, v in RES["gate"]["slacs_on"].items()))
save()

# ================================================================ X-COP (the record's line rows: CS2's block, as XH1 executes it)
REB = os.path.join(REPO, "rebuild_2026_10_22"); TS = open(os.path.join(REB, "CS2_core_law_out_of_sample", "cs2_out_of_sample.py")).read()
code = TS[TS.index("# ------------------------------------------------------------------ X-COP (matched-clumping profiles)"):
          TS.index("# ------------------------------------------------------------------ graders per law")]
CJ = json.load(open(os.path.join(REB, "CS2_core_law_out_of_sample", "cs2_out_of_sample_results.json"))); KX = {}
SX = {"os": os, "np": np, "math": math, "csv": csv, "fits": fits, "minimize_scalar": minimize_scalar, "brentq": brentq, "REPO": REPO,
      "check": (lambda k, ok, msg: KX.__setitem__("CS2_" + k, bool(ok))), "R0C": CJ["calibration"]["r0_law"]["c"], "R0P": CJ["calibration"]["r0_law"]["p"], "SREF": 70.50}
exec(compile(code, "cs2_xcop_block", "exec"), SX)
XC = SX["XC"]; chk("K0_xcop_rows_K2", all(KX.values()), cs2=KX)
XR = []                                                                                    # (cluster index, r_kpc, M_HSE, M_b) for x <= 0.75
XB = []
for ic, c in enumerate(XC):
    x1 = [r for r in c["rows"] if abs(r[0] - 1.0) < 1e-9]; Mbt = x1[0][3]
    p_ = os.path.join(REPO, "real_research", "data", "xcop", c["name"])
    with fits.open(os.path.join(p_, f"{c['name']}_fgas_profile.fits")) as h: gas = h[1].data.copy(); rg5 = h[1].header["R500"]
    with fits.open(os.path.join(p_, f"{c['name']}_mstar.fits")) as h: stt = h[2].data.copy()
    rgas = np.asarray(gas["RADIUS"], float) * rg5; rst = np.asarray(stt["RADIUS"], float)
    lo = max(rgas[rgas > 0].min(), rst[rst > 0].min()); hi_ = min(rgas.max(), rst.max())
    rg = np.geomspace(lo, hi_, 400); mb = np.array([SX["li"](rgas, gas["MGAS"], t) + SX["li"](rst, stt["MSTAR"], t) for t in rg])
    okm = np.isfinite(mb); rg, mb = rg[okm], mb[okm]
    vphi = math.sqrt(G * MSUN / KPC * phi0_sq(rg, mb)) / 1e3
    XB.append(dict(name=c["name"], Mbt=Mbt, vphi=vphi, rmin_kpc=float(rg[0]), rmax_kpc=float(rg[-1])))
    for x, r, mh, mbr in c["rows"]:
        if x > 0.75: continue
        XR.append((ic, x, r, mh, mbr))
XR = np.array(XR); P(f"X-COP: {len(XC)} clusters, {len(XR)} rows; v_Phi " + ", ".join(f"{b['name']} {b['vphi']:.0f}" for b in XB) + " km/s")
XG = {k: np.array([1.0 if b["vphi"] > t else 0.0 for b in XB]) for k, t in (("primary", VTH), ("K2", VTH2))}
XG["GM"] = np.array([1.0 if b["Mbt"] > MTH else 0.0 for b in XB])
RES["xcop"]["clusters"] = XB; RES["xcop"]["rows"] = XR   # (cluster index, x, r_kpc, M_HSE, M_b) in Msun
def xcop_d(eta, s, f, mode="add", gate="primary"):
    ic = XR[:, 0].astype(int); r = XR[:, 2]; mh = XR[:, 3]; mb = XR[:, 4]
    Mbt = np.array([XB[i]["Mbt"] for i in ic]); a = s * np.array([rM_kpc(m, A0[f]) for m in Mbt]); gg = XG[gate][ic]
    Mc = gg * eta * Mbt * hern(r, a)
    if mode == "add": Mm = mb * nu(G * mb * MSUN / (r * KPC) ** 2 / A0[f]) + Mc
    else: Ms = mb + Mc; Mm = Ms * nu(G * Ms * MSUN / (r * KPC) ** 2 / A0[f])
    return np.log10(mh / Mm)
def xline(d): return dict(mean=float(d.mean()), rms=float(np.sqrt(np.mean(d ** 2))), n=int(len(d)), passes=bool(abs(d.mean()) <= 0.05 and np.sqrt(np.mean(d ** 2)) <= 0.10))
for f in FEET:
    lo_ = xline(xcop_d(0.0, 1.0, f)); RES["xcop"][f"law_only|{f}"] = lo_; P(f"[{f}] X-COP law only: mean {lo_['mean']:+.4f} rms {lo_['rms']:.4f} -> {'PASS' if lo_['passes'] else 'FAIL'}")
def fit_xcop(f, mode, gate="primary"):
    ET = np.linspace(0, 20, 401); SS = np.geomspace(0.01, 10, 121); best = (1e99, 0, 1)
    for s in SS:
        for e in ET:
            v = float(np.sum(xcop_d(e, s, f, mode, gate) ** 2))
            if v < best[0]: best = (v, e, s)
    r = minimize(lambda p: float(np.sum(xcop_d(p[0], math.exp(p[1]), f, mode, gate) ** 2)), [best[1], math.log(best[2])], method="L-BFGS-B",
                 bounds=[(0, 20), (math.log(0.01), math.log(10))])
    e, s = float(r.x[0]), float(math.exp(r.x[1]))
    if r.fun > best[0]: e, s = best[1], best[2]
    return e, s
FIT = {}
for f in FEET:
    for mode in ("add", "law"):
        for gate in (("primary", "K2", "GM") if mode == "add" else ("primary",)):
            e, s = fit_xcop(f, mode, gate); ln = xline(xcop_d(e, s, f, mode, gate)); FIT[(f, mode, gate)] = (e, s)
            RES["fit"][f"{f}|{mode}|{gate}"] = dict(eta=e, s=s, xcop=ln, budget=("MET" if e <= 5.41 else "EXCEEDED"),
                                                    a_kpc_median=float(np.median([s * rM_kpc(b["Mbt"], A0[f]) for b in XB])), n_gated=int(XG[gate].sum()))
            P(f"[{f}] FIT X-COP ({mode}, gate {gate}, {int(XG[gate].sum())}/{len(XB)} on): eta {e:.4f} s {s:.4f} (a median {RES['fit'][f'{f}|{mode}|{gate}']['a_kpc_median']:.0f} kpc) "
              f"-> X-COP mean {ln['mean']:+.4f} rms {ln['rms']:.4f} {'PASS (fitted)' if ln['passes'] else 'FAIL'}; budget {'MET' if e <= 5.41 else 'EXCEEDED'}")
save()

# ================================================================ SLACS grade
def slacs_grade(f, imf, eta, s, mode="add", gate="primary"):
    fk, ek = Fk(imf); Fv = np.array([d[fk] for d in S]); eF = np.array([d[ek] for d in S]); Bv = BCACHE[(f, imf)]
    th = {"primary": VTH, "K2": VTH2}.get(gate); Bn = []
    for i, d in enumerate(S):
        Ms = lensM(d, imf) / MSUN; on = (10 ** LMS[imf][i] > MTH) if gate == "GM" else (VS[imf][i] > th)
        Re = d["Re_V"]; RE = d["RE"]; a = s * rM_kpc(Ms, A0[f]); den = Ms * M2D(RE / Re)
        if not on or eta == 0: Bn.append(Bv[i]); continue
        if mode == "add": Bn.append(Bv[i] + eta * Ms * float(hern_cyl(np.array([RE]), a)[0]) / den)
        else:
            rr = np.geomspace(1e-5 * Re, 3000.0, 6000); Msr = Ms * M3D(rr / Re) + eta * Ms * hern(rr, a)
            Bn.append(cyl(rr, Msr * nu(G * Msr * MSUN / (rr * KPC) ** 2 / A0[f]), RE) / den)
    Bn = np.array(Bn); fpred = 1 - 1 / Bn; fobs = 1 - Fv; z = (fpred - fobs) / eF
    w, mz, lo, hi_ = word(z)
    return dict(word=w, median_z=mz, boot95=[lo, hi_], Mpred_over_ME_med=float(np.median(Fv * Bn)), n_on=int(sum(1 for b0, b1 in zip(Bv, Bn) if b1 != b0)),
                fixed=bool(abs(mz) <= 1))
for f in FEET:
    for imf in ("Chabrier", "Salpeter"):
        l0 = slacs_grade(f, imf, 0.0, 1.0); RES["slacs"][f"law_only|{f}|{imf}"] = l0
        P(f"[{f}] SLACS {imf} law only: median z {l0['median_z']:+.2f}, M_pred/M_E {l0['Mpred_over_ME_med']:.3f} -> {l0['word']}")
        for (ff, mode, gate), (e, s) in FIT.items():
            if ff != f: continue
            r = slacs_grade(f, imf, e, s, mode, gate); RES["slacs"][f"{f}|{imf}|{mode}|{gate}"] = r
            P(f"[{f}] SLACS {imf} predicted ({mode}, {gate}; eta {e:.3f} s {s:.3f}): {r['n_on']} lenses gated on; median z {r['median_z']:+.2f} "
              f"[{r['boot95'][0]:+.2f}, {r['boot95'][1]:+.2f}], M_pred/M_E {r['Mpred_over_ME_med']:.3f} -> {r['word']}")
save()

# ================================================================ SPARC G10a (QX8 grader as DCS1 runs it) and KiDS RAR (DCS1's Brouwer Fig 9)
def pooled(lgp_of):
    wr2 = wr = ws = 0.0
    for i, q in enumerate(GALS):
        lgp = lgp_of(i, q); OKm, W = q["OK"], q["W"]; r = np.where(OKm, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OKm, W[:, None], 0.0)
        a2 = (Wm * r * r).sum(0); a1 = (Wm * r).sum(0); a0_ = Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0_, 1e-300))); wr2 += a2[k]; wr += a1[k]; ws += a0_[k]
    return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
def lg(g): return np.log10(np.maximum(g, 1e-300))
def g10a(f, eta, s, mode, force):
    a0 = A0[f]
    def lp(i, q):
        on = force or (VSP[i] > VTH)
        if not on or eta == 0: return lg(f_law(q["GB"], a0))
        Mbt = (UPS * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9; a = s * np.sqrt(G * Mbt * MSUN / a0) / KPC
        gc = G * eta * Mbt[None, :] * MSUN * hern(q["R"][:, None], a[None, :]) / q["Rm"][:, None] ** 2
        return lg(f_law(q["GB"], a0) + gc) if mode == "add" else lg(f_law(q["GB"] + gc, a0))
    return pooled(lp)
REFG = {"canonical": 0.0540874741364631, "alt": 0.053717972291490536}; REFK = {"canonical": 268.57564940011076, "alt": 207.78538118292659}
DL = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar"); Gpc, PCm = 4.517e-30, 3.0857e16; fac = 4 * Gpc * PCm
LMIN = [8.5, 10.3, 10.6, 10.8]; LM = np.array([9.9, 10.45, 10.7, 10.9]) + math.log10(1.4)
gbk, gok, bik = [], [], []
for b in range(4):
    a_ = np.loadtxt(os.path.join(DL, f"Fig-9_RAR-KiDS-isolated_Massbin-{b + 1}.txt"), comments="#"); gbk.append(a_[:, 0]); gok.append(fac * a_[:, 1] / a_[:, 4]); bik.append(np.full(len(a_), b))
gbk, gok, bik = np.concatenate(gbk), np.concatenate(gok), np.concatenate(bik); nk = len(gbk)
cv = np.loadtxt(os.path.join(DL, "Fig-9_RAR-KiDS-isolated_Massbins_covmatrix.txt"), comments="#"); idx = {(LMIN[bik[k]], round(math.log10(gbk[k]), 3)): k for k in range(nk)}
Cm = np.zeros((nk, nk))
for row in cv: Cm[idx[(row[0], round(math.log10(row[2]), 3))], idx[(row[1], round(math.log10(row[3]), 3))]] = fac ** 2 * row[4] / row[6]
Ci = np.linalg.inv(Cm); Mbk = 10 ** LM[bik]; rk = np.sqrt(G * Mbk * MSUN / gbk) / KPC
from scipy.stats import chi2 as CHI2
KLINE = float(CHI2.ppf(0.9973, nk))
def kchi(f, eta, s, mode, force, vk=VK, vth=None):
    vth = VTH if vth is None else vth; a0 = A0[f]; on = np.array([force or (vk[b] > vth) for b in bik]).astype(float)
    a = s * np.sqrt(G * Mbk * MSUN / a0) / KPC; gc = on * G * eta * Mbk * MSUN * hern(rk, a) / (rk * KPC) ** 2
    m = f_law(gbk, a0) + gc if mode == "add" else f_law(gbk + gc, a0); r = gok - m; return float(r @ Ci @ r)
for f in FEET:
    g0 = g10a(f, 0.0, 1.0, "add", False); chk(f"K0_G10a_law|{f}", abs(g0["rms"] - REFG[f]) <= 1e-6, rms=g0["rms"], ref=REFG[f])
    k0 = kchi(f, 0.0, 1.0, "add", False); chk(f"K0_KiDS_RAR_law|{f}", abs(k0 / REFK[f] - 1) <= 1e-9, chi2=k0, ref=REFK[f])
    RES["g10a"][f"law_only|{f}"] = g0; RES["kids_rar"][f"law_only|{f}"] = dict(chi2=k0, line=KLINE, word="PASSES" if k0 <= KLINE else "FAILS")
    for (ff, mode, gate), (e, s) in FIT.items():
        if ff != f: continue
        gp = g10a(f, e, s, mode, False); kp = kchi(f, e, s, mode, False, VK2 if gate == "K2" else VK, VTH2 if gate == "K2" else VTH)
        kz = kchi(f, 0.0, 1.0, "add", False)
        broken_g = (gp["rms"] > 0.0660) != (g0["rms"] > 0.0660) or gp["rms"] > g0["rms"] + 0.002
        broken_k = ((kp <= KLINE) != (k0 <= KLINE)) or (kp - k0 > 9)
        RES["g10a"][f"{f}|{mode}|{gate}"] = dict(**gp, broken=bool(broken_g)); RES["kids_rar"][f"{f}|{mode}|{gate}"] = dict(chi2=kp, dchi2=kp - k0, broken=bool(broken_k))
        P(f"[{f}] controls ({mode}, {gate}): G10a rms {gp['rms']:.5f} (law {g0['rms']:.5f}) {'BROKEN' if broken_g else 'not broken'}; "
          f"KiDS RAR chi2 {kp:.2f} (law {k0:.2f}, line {KLINE:.2f}) {'BROKEN' if broken_k else 'not broken'}")
        if gate == "primary":
            gm = g10a(f, e, s, mode, True); km = kchi(f, e, s, mode, True)
            RES["mutate"][f"{f}|{mode}"] = dict(G10a_rms=gm["rms"], G10a_mean=gm["mean"], bites=bool(gm["rms"] > 0.0660), KiDS_RAR_chi2=km, KiDS_dchi2=km - k0)
            P(f"[{f}] MUTATE gate on in every galaxy ({mode}): G10a rms {gm['rms']:.5f} mean {gm['mean']:+.4f} -> {'BITES (G10a FAILS)' if gm['rms'] > 0.0660 else 'does not bite'}; "
              f"KiDS RAR chi2 {km:.2f} (dchi2 {km - k0:+.2f})")
    for etaz in (0.0,):
        chk(f"K-zero|{f}", g10a(f, 0.0, 0.5, "law", True)["rms"] == g0["rms"] and kchi(f, 0.0, 0.5, "law", True) == k0 and xline(xcop_d(0.0, 0.5, f, "law"))["mean"] == RES["xcop"][f"law_only|{f}"]["mean"])
    save()
# ================================================================ P2 (information only): (eta, s) fitted on G13a, predicted on X-COP and SLACS
CJF = os.path.join(HERE, "ccc1_clusters.json")
if os.path.exists(CJF) and "best" in json.load(open(CJF)).get("p2", {}):
    bp = json.load(open(CJF))["p2"]["best"]; e, s = bp["eta"], bp["s"]
    for f in FEET:
        ln = xline(xcop_d(e, s, f)); sc = slacs_grade(f, "Chabrier", e, s); ss = slacs_grade(f, "Salpeter", e, s)
        RES.setdefault("p2", {})[f] = dict(eta=e, s=s, xcop=ln, slacs_chabrier=sc, slacs_salpeter=ss)
        P(f"[{f}] P2 (eta {e}, s {s}, fitted on G13a canonical h0672 f* 0.034; information only): X-COP mean {ln['mean']:+.4f} rms {ln['rms']:.4f} "
          f"{'PASS' if ln['passes'] else 'FAIL'}; SLACS Chabrier z {sc['median_z']:+.2f} {sc['word']}; Salpeter z {ss['median_z']:+.2f} {ss['word']}")
P(f"done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB. Information only; adopts nothing.")
save()
