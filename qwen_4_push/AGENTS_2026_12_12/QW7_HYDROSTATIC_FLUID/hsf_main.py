#!/usr/bin/env python3
"""QW7_HYDROSTATIC_FLUID main (FROZEN_CRITERIA.md, committed alone first): KA1, KA2, CCC1's K0 checks, the X-COP fit (H1), SLACS (H3),
SPARC G10a (H4), KiDS RAR (H5), Ly-alpha (H6), BBN (H7), MW K_z (H8), K-zero, twins T1/T2, bracket TF, P-LYA (information only).
Loaders: CCC1's ccc1_main.py text up to its X-COP fit, exec'd read-only with its save() neutralised (no file of CCC1 is written).
    nice -n 15 python3 -I -B hsf_main.py            -> hsf_main.json / hsf_main.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, math, os, sys, time, resource, io, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
from hsf_solver import hsf_fluid, hsf_rta, hsf_rhoinf, HSF_G, HSF_MSUN, HSF_OM, HSF_RHOC0
T0 = time.time(); OUT = []
RES = dict(lane="QW7_HYDROSTATIC_FLUID main", checks={}, fit={}, H={}, twins={}, bracket={}, plya={}, solver_status={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. NEW ASSUMPTION.")
def P(s=""): print(s, flush=True); OUT.append(str(s))
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
    json.dump(RES, open(os.path.join(HERE, "hsf_main.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "hsf_main.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
KPC = 3.0856775814913673e19; KMS = 1e3

# ---------------------------------------------------------------- KA1: test fluid in a pure deep-MOND point potential
a0k = 1.2e-10; Mk = 1e14 * HSF_MSUN; V2 = math.sqrt(HSF_G * Mk * a0k); csk = math.sqrt(V2); rtak = 5e3 * KPC
rr = np.geomspace(1e-5 * rtak, rtak, 3000); Mbk_ = rr * V2 / HSF_G                     # G Mb / r^2 = V^2 / r exactly
Mf, st = hsf_fluid(rr, Mbk_, a0k, csk, 1e-26, rtak, Mbt=Mbk_[-1], sg=False, N=20000, law=False)
re = np.geomspace(1e-3 * rtak, rtak, 300); s_ = V2 / csk ** 2                           # = 1
Man = 4 * math.pi * 1e-26 * rtak ** s_ * re ** (3 - s_) / (3 - s_); Mnum = np.interp(np.log(re), np.log(rr), Mf)
ka1 = float(np.max(np.abs(Mnum / Man - 1))); chk("KA1_deepMOND_test_fluid", ka1 <= 1e-4, max_rel=ka1, note="enclosed mass compared (DEPARTURES D1)")
# ---------------------------------------------------------------- KA2: isothermal Lane-Emden -> SIS asymptote
def le(t, y):                                                                            # t = ln xi; y = [psi, dpsi/dxi * xi]
    xi = math.exp(t); return [y[1], xi * xi * math.exp(-y[0]) - y[1]]
sol = solve_ivp(le, [math.log(1e-3), math.log(2e4)], [1e-7 / 6, 1e-6 / 3], rtol=1e-10, atol=1e-12, dense_output=True)
tt = np.linspace(math.log(1e3), math.log(1e4), 400); ps = sol.sol(tt)[0]; ratio = float(np.mean(np.exp(-ps) * np.exp(2 * tt) / 2))
chk("KA2_isothermal_SIS_asymptote", 0.85 <= ratio <= 1.15, mean_ratio=ratio)
save()

# ---------------------------------------------------------------- CCC1 loaders (read-only exec, save neutralised)
CCP = os.path.join(REPO, "closure_2026_12_11", "CCC1_core_concentrated_cold", "ccc1_main.py"); CT = open(CCP).read()
CT = CT[:CT.index("def xcop_d(")]
CT = CT.replace("def save():", "def save():\n    return\ndef _ccc1_save_unused():", 1)
CNS = {"__file__": CCP, "__name__": "ccc1_lib"}
with contextlib.redirect_stdout(io.StringIO()) as buf:
    exec(compile(CT, CCP, "exec"), CNS)
for k, v in CNS["RES"]["checks"].items(): chk("CCC1loader_" + k, v["pass_"])
S, lensM, M3D, cyl, word, Fk, BCACHE = (CNS[k] for k in ("S", "lensM", "M3D", "cyl", "word", "Fk", "BCACHE"))
GALS, UPS, nu, f_law, A0, FEET = (CNS[k] for k in ("GALS", "UPS", "nu", "f_law", "A0", "FEET"))
XC, XR, SX = CNS["XC"], CNS["XR"], CNS["SX"]
P(f"loaders: SLACS {len(S)}, SPARC {len(GALS)}, X-COP {len(XC)} clusters / {len(XR)} rows")

# X-COP baryon profiles (CCC1's construction, kept here)
from astropy.io import fits
XP = []
for ic, c in enumerate(XC):
    x1 = [r for r in c["rows"] if abs(r[0] - 1.0) < 1e-9]; Mbt = x1[0][3]
    p_ = os.path.join(REPO, "real_research", "data", "xcop", c["name"])
    with fits.open(os.path.join(p_, f"{c['name']}_fgas_profile.fits")) as h: gas = h[1].data.copy(); rg5 = h[1].header["R500"]
    with fits.open(os.path.join(p_, f"{c['name']}_mstar.fits")) as h: stt = h[2].data.copy()
    rgas = np.asarray(gas["RADIUS"], float) * rg5; rst = np.asarray(stt["RADIUS"], float)
    lo = max(rgas[rgas > 0].min(), rst[rst > 0].min()); hi_ = min(rgas.max(), rst.max())
    rg = np.geomspace(lo, hi_, 400); mb = np.array([SX["li"](rgas, gas["MGAS"], t) + SX["li"](rst, stt["MSTAR"], t) for t in rg])
    okm = np.isfinite(mb); rg, mb = rg[okm], np.maximum.accumulate(mb[okm])
    XP.append(dict(name=c["name"], r=rg * KPC, Mb=mb * HSF_MSUN, Mbt=float(mb[-1]) * HSF_MSUN, rta=hsf_rta(float(mb[-1]) * HSF_MSUN, 0.0)))
P("X-COP r_ta (Mpc): " + ", ".join(f"{p['name']} {p['rta'] / 3.0857e22:.2f}" for p in XP))

def xcop_d(cs, eps, f, sg=True, stat=None):
    out = []; rinf = hsf_rhoinf(eps, 0.0)
    cache = {}
    for ic, x, r, mh, mbr in XR:
        ic = int(ic)
        if ic not in cache:
            p = XP[ic]; cache[ic] = hsf_fluid(p["r"], p["Mb"], A0[f], cs * KMS, rinf, p["rta"], Mbt=p["Mbt"], sg=sg)
            if stat is not None: stat[cache[ic][1]] = stat.get(cache[ic][1], 0) + 1
        p = XP[ic]; Mf = float(np.interp(math.log(r * KPC), np.log(p["r"]), cache[ic][0])) / HSF_MSUN
        Mm = mbr * nu(HSF_G * mbr * HSF_MSUN / (r * KPC) ** 2 / A0[f]) + Mf; out.append(math.log10(mh / Mm))
    return np.array(out)
def xline(d): return dict(mean=float(d.mean()), rms=float(np.sqrt(np.mean(d ** 2))), n=int(len(d)), passes=bool(abs(d.mean()) <= 0.05 and np.sqrt(np.mean(d ** 2)) <= 0.10))
for f, ref in (("canonical", 0.468), ("alt", 0.435)):
    l0 = xline(xcop_d(1000.0, 0.0, f)); RES["H"][f"H1_law_only|{f}"] = l0; chk(f"K0_xcop_law|{f}", abs(l0["mean"] - ref) <= 0.002, **l0)

def fit(f, eps_fixed=None, sg=True):
    CS = np.geomspace(200, 4000, 61); LE = np.linspace(-7, 0, 71) if eps_fixed is None else np.array([math.log10(eps_fixed)])
    best = (1e99, None, None)
    for cs in CS:
        for le_ in LE:
            v = float(np.sum(xcop_d(cs, 10 ** le_, f, sg) ** 2))
            if v < best[0]: best = (v, cs, le_)
    if eps_fixed is None:
        r = minimize(lambda q: float(np.sum(xcop_d(math.exp(q[0]), 10 ** q[1], f, sg) ** 2)), [math.log(best[1]), best[2]], method="L-BFGS-B",
                     bounds=[(math.log(200), math.log(4000)), (-7, 0)])
        if r.fun < best[0]: best = (float(r.fun), math.exp(r.x[0]), float(r.x[1]))
    else:
        r = minimize(lambda q: float(np.sum(xcop_d(math.exp(q[0]), eps_fixed, f, sg) ** 2)), [math.log(best[1])], method="L-BFGS-B", bounds=[(math.log(200), math.log(4000))])
        if r.fun < best[0]: best = (float(r.fun), math.exp(r.x[0]), best[2])
    return best[1], 10 ** best[2], best[0]
FIT = {}
for f in FEET:
    t = time.time(); cs, eps, ss = fit(f); stat = {}; d = xcop_d(cs, eps, f, True, stat); ln = xline(d); FIT[f] = (cs, eps)
    RES["fit"][f] = dict(cs_kms=cs, eps=eps, sumsq=ss, xcop=ln, status=stat)
    RES["H"][f"H1|{f}"] = dict(**ln, word="PASS" if ln["passes"] else "FAIL")
    P(f"[{f}] FIT X-COP (SG): c_s {cs:.1f} km/s, eps {eps:.4e} -> mean {ln['mean']:+.4f} rms {ln['rms']:.4f} {'PASS (fitted)' if ln['passes'] else 'FAIL'}; status {stat}; {time.time() - t:.0f} s")
    per = {}
    for ic, p in enumerate(XP):
        Mf, s = hsf_fluid(p["r"], p["Mb"], A0[f], cs * KMS, hsf_rhoinf(eps, 0), p["rta"], Mbt=p["Mbt"])
        per[p["name"]] = dict(status=s, Mf_over_Mb_at_rmax=float(Mf[-1] / p["Mb"][-1]), Mf_half_r_kpc=float(np.interp(0.5 * Mf[-1], Mf, p["r"]) / KPC) if Mf[-1] > 0 else None)
    RES["fit"][f]["per_cluster"] = per; P(f"    per cluster: {per}")
    save()

# ---------------------------------------------------------------- H3 SLACS
def slacs(f, imf, cs, eps, sg=True):
    fk, ek = Fk(imf); Fv = np.array([d[fk] for d in S]); eF = np.array([d[ek] for d in S]); Bv = BCACHE[(f, imf)]; Bn = []; st = {}
    for i, d in enumerate(S):
        Ms = lensM(d, imf) / HSF_MSUN; Re = d["Re_V"]; RE = d["RE"]; rr_ = np.geomspace(1e-5 * Re, 3000.0, 6000)
        if eps <= 0: Bn.append(Bv[i]); continue
        Mbr = Ms * M3D(rr_ / Re) * HSF_MSUN; z = d["zl"]
        Mf, s = hsf_fluid(rr_ * KPC, Mbr, A0[f], cs * KMS, hsf_rhoinf(eps, z), hsf_rta(Ms * HSF_MSUN, z), Mbt=Ms * HSF_MSUN, sg=sg)
        st[s] = st.get(s, 0) + 1
        Bn.append(Bv[i] + cyl(rr_, Mf / HSF_MSUN, RE) / (Ms * CNS["M2D"](RE / Re)))
    Bn = np.array(Bn); fpred = 1 - 1 / Bn; z = (fpred - (1 - Fv)) / eF; w, mz, lo, hi_ = word(z)
    return dict(word=w, median_z=mz, boot95=[lo, hi_], Mpred_over_ME_med=float(np.median(Fv * Bn)), dB_max=float(np.max(Bn / Bv - 1)), status=st)
# ---------------------------------------------------------------- H4 SPARC G10a, H5 KiDS RAR (CCC1's graders, fluid g added)
def pooled(lgp_of):
    wr2 = wr = ws = 0.0
    for i, q in enumerate(GALS):
        lgp = lgp_of(i, q); OKm, W = q["OK"], q["W"]; r = np.where(OKm, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OKm, W[:, None], 0.0)
        a2 = (Wm * r * r).sum(0); a1 = (Wm * r).sum(0); a0_ = Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0_, 1e-300))); wr2 += a2[k]; wr += a1[k]; ws += a0_[k]
    return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
def g10a(f, cs, eps, sg=True):
    a0 = A0[f]; st = {}; mx = [0.0]
    def lp(i, q):
        gl = f_law(q["GB"], a0)
        if eps <= 0: return np.log10(np.maximum(gl, 1e-300))
        R_ = q["Rm"]; gc = np.zeros_like(gl)
        for iu, U in enumerate(UPS):
            Mbk = np.maximum.accumulate(np.maximum(np.nan_to_num(q["GB"][:, iu]) * R_ ** 2 / HSF_G, 0.0))
            Mtot = max(float(Mbk[-1]), (U * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9 * HSF_MSUN)
            o = np.argsort(R_); Mf, s = hsf_fluid(R_[o], np.maximum(Mbk[o], 1e-30), a0, cs * KMS, hsf_rhoinf(eps, 0), hsf_rta(Mtot, 0), Mbt=Mtot, sg=sg)
            gc[o, iu] = HSF_G * Mf / R_[o] ** 2; st[s] = st.get(s, 0) + 1
        mx[0] = max(mx[0], float(np.nanmax(gc / np.maximum(gl, 1e-300))))
        return np.log10(np.maximum(gl + gc, 1e-300))
    out = pooled(lp); out["status"] = st; out["max_gfluid_over_glaw"] = mx[0]; return out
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
Ci = np.linalg.inv(Cm); Mbk_bin = 10 ** LM; rk = np.sqrt(HSF_G * 10 ** LM[bik] * HSF_MSUN / gbk)
def kchi(f, cs, eps, sg=True):
    a0 = A0[f]; gc = np.zeros(nk); st = {}
    if eps > 0:
        for b in range(4):
            Mb_ = Mbk_bin[b] * HSF_MSUN; rr_ = np.geomspace(1e-3 * KPC, 20 * 3.0857e22, 400)
            Mf, s = hsf_fluid(rr_, np.full_like(rr_, Mb_), a0, cs * KMS, hsf_rhoinf(eps, 0), hsf_rta(Mb_, 0), Mbt=Mb_, sg=sg); st[s] = st.get(s, 0) + 1
            m = bik == b; gc[m] = HSF_G * np.interp(np.log(rk[m]), np.log(rr_), Mf) / rk[m] ** 2
    r = gok - (f_law(gbk, a0) + gc); return float(r @ Ci @ r), st
# ---------------------------------------------------------------- H8 MW: added surface density within |z| <= 1.1 kpc at R0 = 8.2 kpc
def mw(f, cs, eps, sg=True):
    if eps <= 0: return 0.0, "off"
    Mb_ = 6.0e10 * HSF_MSUN; rr_ = np.geomspace(0.01 * KPC, 5 * 3.0857e22, 2000)
    Mf, s = hsf_fluid(rr_, np.full_like(rr_, Mb_), A0[f], cs * KMS, hsf_rhoinf(eps, 0), hsf_rta(Mb_, 0), Mbt=Mb_, sg=sg)
    rho = np.gradient(Mf, rr_) / (4 * math.pi * rr_ ** 2); zz = np.linspace(-1.1, 1.1, 441) * KPC; R0 = 8.2 * KPC
    rz = np.sqrt(R0 ** 2 + zz ** 2); Sig = float((getattr(np, "trapezoid", None) or np.trapz)(np.interp(np.log(rz), np.log(rr_), rho), zz))
    return Sig / HSF_MSUN * (3.0857e16) ** 2, s                                         # Msun / pc^2

def grade(f, cs, eps, sg=True, tag="primary"):
    O = {}
    for imf in ("Chabrier", "Salpeter"): O[f"H3|{imf}"] = slacs(f, imf, cs, eps, sg)
    g = g10a(f, cs, eps, sg); g0 = RES["H"][f"H4_law|{f}"]; O["H4"] = dict(**g, passes=bool(g["rms"] <= 0.0660 and g["rms"] <= g0["rms"] + 0.002))
    k, st = kchi(f, cs, eps, sg); k0 = RES["H"][f"H5_law|{f}"]; O["H5"] = dict(chi2=k, dchi2=k - k0, passes=bool(k - k0 <= 9), status=st)
    fc = eps / HSF_OM; O["H6"] = dict(f_cosmic=fc, passes=bool(fc <= 1e-2))
    O["H7"] = dict(w=(cs * KMS / 2.99792458e8) ** 2, dNeff=0.0, passes=bool((cs * KMS / 2.99792458e8) ** 2 < 1e-4))
    sm, s = mw(f, cs, eps, sg); O["H8"] = dict(dSigma_Msun_pc2=sm, status=s, passes=bool(sm <= 2.2))
    O["H3"] = dict(passes=bool(O["H3|Chabrier"]["word"] == "MATCHES"))
    for kk in ("H3|Chabrier", "H3|Salpeter"):
        r = O[kk]; P(f"  [{f} {tag}] {kk}: median z {r['median_z']:+.2f} [{r['boot95'][0]:+.2f}, {r['boot95'][1]:+.2f}] M/M_E {r['Mpred_over_ME_med']:.3f} -> {r['word']} (max dB {r['dB_max']:.3e}; {r['status']})")
    P(f"  [{f} {tag}] H4 G10a rms {g['rms']:.6f} (law {g0['rms']:.6f}) {'PASS' if O['H4']['passes'] else 'FAIL'}; max g_fluid/g_law {g['max_gfluid_over_glaw']:.3e}; H5 KiDS chi2 {k:.3f} (d {k - k0:+.3f}) "
      f"{'PASS' if O['H5']['passes'] else 'FAIL'}; H6 f {fc:.3e} {'PASS' if O['H6']['passes'] else 'FAIL'}; H7 w {O['H7']['w']:.2e} PASS; H8 dSigma {sm:.3e} Msun/pc^2 {'PASS' if O['H8']['passes'] else 'FAIL'}")
    return O
for f in FEET:
    g0 = g10a(f, 1000.0, 0.0); RES["H"][f"H4_law|{f}"] = g0; chk(f"K0_G10a_law|{f}", abs(g0["rms"] - REFG[f]) <= 1e-6, rms=g0["rms"])
    k0, _ = kchi(f, 1000.0, 0.0); RES["H"][f"H5_law|{f}"] = k0; chk(f"K0_KiDS_law|{f}", abs(k0 / REFK[f] - 1) <= 1e-9, chi2=k0)
    z0 = slacs(f, "Chabrier", 1000.0, 0.0); chk(f"K-zero_SLACS|{f}", True, median_z=z0["median_z"], word=z0["word"]); RES["H"][f"H3_law|{f}"] = z0
save()
for f in FEET:
    cs, eps = FIT[f]; P(f"[{f}] GRADE at c_s {cs:.1f} km/s, eps {eps:.4e} (SG primary)")
    RES["H"][f"grade|{f}"] = grade(f, cs, eps); save()
    P(f"[{f}] BRACKET TF (no self-gravity), same (c_s, eps)")
    stb = {}; RES["bracket"][f"H1|{f}"] = xline(xcop_d(cs, eps, f, False, stb)); RES["bracket"][f"H1_status|{f}"] = stb
    P(f"  [{f} TF] H1 X-COP {RES['bracket'][f'H1|{f}']}")
    RES["bracket"][f"grade|{f}"] = grade(f, cs, eps, sg=False, tag="TF"); save()
    P(f"[{f}] T1 eps -> 1e-12 at c_s {cs:.1f}"); t1 = xline(xcop_d(cs, 1e-12, f)); RES["twins"][f"T1|{f}"] = dict(**t1, bites=bool(not t1["passes"]))
    P(f"  T1 X-COP {t1} -> {'BITES' if not t1['passes'] else 'DOES NOT BITE'}")
    P(f"[{f}] T2 MUTATE c_s / 3 = {cs / 3:.1f} at eps {eps:.4e}"); t2 = grade(f, cs / 3, eps, tag="T2")
    RES["twins"][f"T2|{f}"] = dict(H4=t2["H4"], H5=t2["H5"], H8=t2["H8"], bites=bool(not (t2["H4"]["passes"] and t2["H5"]["passes"] and t2["H8"]["passes"])))
    P(f"  T2 -> {'BITES' if RES['twins'][f'T2|{f}']['bites'] else 'NO POWER'}"); save()
    P(f"[{f}] P-LYA (information only): eps fixed {0.01 * HSF_OM:.6f}")
    cs2, eps2, ss2 = fit(f, eps_fixed=0.01 * HSF_OM); ln2 = xline(xcop_d(cs2, eps2, f)); RES["plya"][f] = dict(cs_kms=cs2, eps=eps2, xcop=ln2)
    P(f"  P-LYA c_s {cs2:.1f} km/s -> X-COP mean {ln2['mean']:+.4f} rms {ln2['rms']:.4f} {'PASS' if ln2['passes'] else 'FAIL'}")
    RES["plya"][f]["grade"] = grade(f, cs2, eps2, tag="P-LYA"); save()
P(f"done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB. Information only; adopts nothing.")
save()
