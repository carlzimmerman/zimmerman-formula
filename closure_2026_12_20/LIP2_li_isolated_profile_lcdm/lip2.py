#!/usr/bin/env python3
"""LIP2 (FROZEN_CRITERIA.md, committed alone first): LCDM's predicted lens term on Li et al.'s spectroscopically
isolated Delta Sigma (Zenodo 25262072), like for like with LIP1: same data, same rebuilt lens population, same statistic.
lip1.py (frozen) is executed up to its grading block and its own functions do the stacking of form B and the grading.
  nice -n 15 python3 -I -B lip2.py                 -> lip2.out / lip2.json            (one graded run)
  nice -n 15 python3 -I -B lip2.py --mutate M1|M2|M3  -> lip2_MUTATE_<M>.out / .json  (exit 0 if the registered bite occurs)
INFORMATION ONLY; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a
gravitating field component, never a particle. Adopts nothing."""
import argparse, contextlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad

_ap = argparse.ArgumentParser(); _ap.add_argument("--mutate", choices=["M1", "M2", "M3"], default=None)
MUT = _ap.parse_args().mutate
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LIPD = os.path.join(REPO, "closure_2026_12_16", "LIP1_li_isolated_profile_test"); LIP = os.path.join(LIPD, "lip1.py")
STEM = "lip2" if MUT is None else f"lip2_MUTATE_{MUT}"; T0 = time.time(); OUT = []
RES = dict(lane="LIP2", mutate=MUT, checks={}, lines={}, formB={}, head_to_head={}, words={}, info={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

P(f"LIP2{'' if MUT is None else ' MUTATE ' + MUT}. INFORMATION ONLY; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")

# ---------------- LIP1's own code up to its grading block: data, harness, population, stack(), full()
src = open(LIP).read(); cut = src.index("MODELS = {}")
G = {"__file__": LIP, "__name__": "lip1_lib"}; _a = sys.argv; sys.argv = [LIP]; _buf = io.StringIO()
with contextlib.redirect_stdout(_buf):
    exec(compile(src[:cut], LIP, "exec"), G)
sys.argv = _a
for ln in _buf.getvalue().splitlines(): P("  [lip1.py] " + ln)
NS = G["NS"]; Rl = G["Rl"]; D1 = G["D1"].copy(); C1 = G["C1"]; FOOTS = list(G["FOOTS"]); RO = G["RO"]
GR = G["GR"]; GIDX = G["GIDX"]; ALL = G["ALL"]; OUTG = G["OUTG"]; OUTI = G["OUTI"]; full = G["full"]; chi2f = G["chi2"]
lm = G["lm"]; I = G["I"]; qu = G["qu"]; zcat = G["z"]; lmG = G["lmG"]; w_eq = G["w_eq"]; w_dl = G["w_dl"]
P(f"lip1.py prefix executed: {len(I):,} lenses  [{time.time() - T0:.0f} s]")
RES["checks"]["K1"] = dict(pass_=bool(G["k1"]))
RES["checks"]["K4_lip1_base"] = dict(base_max_rel=G["RES"]["checks"]["K4"]["base_max_rel"], note="LIP1's own check, base stack only (its DEPARTURES D1); not a control of this lane")

# ---------------- LCDM machinery (harness ingredients; this lane's mean over the halo-mass posterior)
mn = lambda y: np.log1p(y) - y / (1 + y)
ZEFF = 0.19; FCOS = "canonical"; LMH = np.round(np.arange(9.5, 16.0001, 0.02), 2)
rho_m0 = NS["OM"] * NS["rhoc"](0.0)
_LNN = {}; _BIAS = {}
def lnn_st(z):
    """ln dn/dlnM (Sheth-Tormen 1999) on LMH at redshift z, with the harness's sigma(R, z)."""
    key = round(z, 3)
    if key not in _LNN:
        M = 10 ** LMH; R = (3 * M / (4 * math.pi * rho_m0)) ** (1 / 3); sig = np.array([NS["sigR"](FCOS, r, z) for r in R])
        nu = 1.686 / sig; a, p, A = 0.707, 0.3, 0.3222
        nuf = A * np.sqrt(2 * a * nu ** 2 / math.pi) * (1 + (a * nu ** 2) ** (-p)) * np.exp(-a * nu ** 2 / 2)
        _LNN[key] = np.log(rho_m0 / M * nuf * np.gradient(-np.log(sig), np.log(M)))
    return _LNN[key]
def bias_grid():
    if "b" not in _BIAS: _BIAS["b"] = np.array([NS["tinker_b"](FCOS, 10 ** l, ZEFF) for l in LMH])
    return _BIAS["b"]
def post_weights(lms_obs, lms_mean, lnn, sig):
    """P(M_h | observed M*) on a grid: mass function x lognormal scatter in M* at fixed M_h. Normalised weights."""
    lw = lnn - 0.5 * ((lms_obs - lms_mean) / sig) ** 2; w = np.exp(lw - lw.max()); return w / w.sum()
def halo_mix(Mst, z, scat, grid=None):
    """(M_h array, weights): one inverted mass if scat <= 0, else the posterior over the grid."""
    if scat <= 0: return np.array([10 ** NS["mh_of_mstar"](Mst, z)]), np.array([1.0])
    g = LMH if grid is None else grid
    lnn = lnn_st(z) if grid is None else np.interp(g, LMH, lnn_st(z))
    w = post_weights(math.log10(Mst), np.log10(NS["mstar_of_mh"](g, z)), lnn, scat)
    k = w > 1e-7 * w.max(); return 10 ** g[k], w[k] / w[k].sum()
def M3_line(Mst, z, scat=0.0, cut=True, grid=None):
    """Mean enclosed 3D mass (Msun; r in Mpc) of a lens of stellar mass Mst: stars + NFW (Duffy 2008, 200c)."""
    Mh, w = halo_mix(Mst, z, scat, grid)
    cR = np.array([NS["nfw_pars"](m, z) for m in Mh]); c = cR[:, 0]; R2 = cR[:, 1]; rs = R2 / c; amp = w * Mh / mn(c)
    def M3(r):
        r = np.asarray(r, float)[..., None]
        return Mst + np.sum(amp * mn((np.minimum(r, R2) if cut else r) / rs), axis=-1)
    return M3, dict(Mh=Mh, w=w)
def esd_of(M3, R): return np.interp(np.log(R), np.log(RO), NS["esd_from_M2"](NS["cyl_from_M3"](M3)))
def host_esd_L(lg_b, M3host, R):
    """LIP1's host-contamination term (per unit c_F) with an LCDM host: same offset projection as lip1.py's host_esd."""
    Mg = 10 ** lg_b; Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); s = 0.68 * Rh
    c = NS["cyl_on"](M3host, NS["PG"]); pt = c[0]; dc = np.diff(c)
    Ft = NS["frac"](NS["RN"][:, None], s, NS["PM"][None, :]); Min = pt * (NS["RN"] > s) + Ft @ dc
    return np.interp(np.log(R), np.log(NS["RN"]), NS["esd_from_M2"](Min, NS["RN"]))
def esd_2h_at(bias, r_ex, R):
    old = NS["RR"]; NS["RR"] = R
    try: return NS["esd_2h"](FCOS, ZEFF, bias, r_ex)
    finally: NS["RR"] = old
assert NS["RN"][0] < Rl[ALL].min() and NS["RN"][-1] > Rl[ALL].max()

# ---------------- controls on the machinery (no lens data involved)
CUT_L0 = (MUT != "M3")                                  # M3: L0's NFW not cut at R200c
kl1 = 0.0; kl2a = 0.0; kl2b = 0.0; ident = 0.0
for lMs in (10.0, 10.8, 11.3):
    Mst = 10 ** lMs; z = 0.2; Mh = 10 ** NS["mh_of_mstar"](Mst, z); c, R200 = NS["nfw_pars"](Mh, z); rs = R200 / c
    M3, _ = M3_line(Mst, z, 0.0, CUT_L0)
    R = np.geomspace(1.5 * R200, 5.0, 12); kl1 = max(kl1, float(np.max(np.abs(esd_of(M3, R) / ((Mst + Mh) / (math.pi * R ** 2) / 1e12) - 1))))
    ident = max(ident, float(np.max(np.abs(esd_of(M3, Rl) / esd_of(NS["M3_lcdm"](Mst, z), Rl) - 1))))
    rho0 = Mh / (4 * math.pi * rs ** 3 * (math.log1p(c) - c / (1 + c)))
    rho = lambda r: rho0 / ((r / rs) * (1 + r / rs) ** 2) if r < R200 else 0.0
    Sig = lambda Rp: 0.0 if Rp >= R200 else 2 * quad(lambda l: rho(math.hypot(Rp, l)), 0, math.sqrt(R200 ** 2 - Rp ** 2), limit=200)[0]
    M2 = lambda Rp: Mst + 2 * math.pi * quad(lambda x: Sig(x) * x, 0, min(Rp, R200), limit=200)[0]
    ind = np.array([(M2(x) / (math.pi * x ** 2) - Sig(x)) / 1e12 for x in Rl]); rel = np.abs(esd_of(M3, Rl) / ind - 1); near = np.abs(np.log(Rl / R200)) < 0.1
    kl2a = max(kl2a, float(rel[~near].max())); kl2b = max(kl2b, float(rel[near].max()) if near.any() else 0.0)
RES["checks"]["KL1"] = dict(max_rel=kl1, builder_vs_harness_M3_lcdm=ident, pass_=bool(kl1 <= 2e-3))
RES["checks"]["KL2"] = dict(max_rel_away=kl2a, max_rel_near_cut=kl2b, pass_=bool(kl2a <= 5e-3 and kl2b <= 3e-2))
P(f"KL1 cut NFW = point mass beyond 1.5 R200c: max rel {kl1:.2e} (line 2e-3) -> {'PASS' if kl1 <= 2e-3 else 'FAIL'}   [this lane's builder vs the harness's M3_lcdm: {ident:.1e}]")
P(f"KL2 independent quadrature: away from the cut {kl2a:.2e} (line 5e-3), within 10 % of it {kl2b:.2e} (line 3e-2) -> {'PASS' if RES['checks']['KL2']['pass_'] else 'FAIL'}")
a3 = abs(NS["mstar_of_mh"](NS["MO"]["M10"], 0.0) / 10 ** NS["MO"]["M10"] / 0.0351 - 1)
rt = max(abs(math.log10(NS["mstar_of_mh"](NS["mh_of_mstar"](10 ** l, 0.2), 0.2)) - l) for l in (9.5, 10.0, 10.5, 11.0, 11.5))
RES["checks"]["KL3"] = dict(anchor_rel=a3, round_trip_dex=rt, pass_=bool(a3 <= 1e-12 and rt <= 1e-6))
P(f"KL3 Moster 2013: M*(M_1, z=0)/M_1 vs 0.0351 rel {a3:.1e}; inversion round trip {rt:.1e} dex -> {'PASS' if RES['checks']['KL3']['pass_'] else 'FAIL'}")
c4 = abs(NS["nfw_pars"](2e12 / (NS["H0"] / 100), 0.0)[0] / 5.71 - 1); RES["checks"]["KL4"] = dict(rel=c4, pass_=bool(c4 <= 1e-12))
P(f"KL4 Duffy 2008: c(2e12/h, z=0) vs 5.71 rel {c4:.1e} -> {'PASS' if c4 <= 1e-12 else 'FAIL'}")
k5i = 0.0
for lMs in (10.0, 10.8, 11.3):
    Mst = 10 ** lMs; l0 = NS["mh_of_mstar"](Mst, 0.2); g = l0 + np.arange(-0.02, 0.0200001, 1e-5)
    k5i = max(k5i, float(np.max(np.abs(esd_of(M3_line(Mst, 0.2, 0.001, True, g)[0], Rl) / esd_of(M3_line(Mst, 0.2, 0.0, True)[0], Rl) - 1))))
gt = np.arange(-3.0, 3.0000001, 0.001); beta, alpha, sg = 0.5, 1.2, 0.15
wt = post_weights(0.0, beta * gt, -alpha * math.log(10) * gt, sg); mu = float(np.sum(wt * gt)); sd = float(math.sqrt(np.sum(wt * (gt - mu) ** 2)))
mu_th = -alpha * math.log(10) * (sg / beta) ** 2; sd_th = sg / beta; k5ii = max(abs(mu / mu_th - 1), abs(sd / sd_th - 1))
RES["checks"]["KL5"] = dict(tiny_scatter_max_rel=k5i, toy_mean=mu, toy_mean_theory=mu_th, toy_sd=sd, toy_sd_theory=sd_th, pass_=bool(k5i <= 1e-3 and k5ii <= 1e-2))
P(f"KL5 scatter machinery: 0.001 dex scatter vs inverted, max rel {k5i:.1e} (line 1e-3); power-law toy mean {mu:+.4f} vs {mu_th:+.4f} dex, width {sd:.4f} vs {sd_th:.4f} -> {'PASS' if RES['checks']['KL5']['pass_'] else 'FAIL'}")
if MUT == "M3":
    bite = (kl1 > 5e-2); RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; RES["checks"]["MUTATE"] = dict(run="M3", kl1=kl1, registered_bite=bool(bite))
    P(f"M3 (L0's NFW not cut): KL1 max rel {kl1:.2e} against the bite line 5e-2; lane word NOT EVALUABLE. registered bite: {bite}"); finish(0 if bite else 1)

# ---------------- stacks
shift = 0.095 + np.where(qu[I], 0.15, 0.0)
LGB = {True: lmG, False: lmG - shift}                    # log M_b with / without the CENTRAL shifts
zb = np.round(np.clip(np.round(zcat[I] / 0.05) * 0.05, 0.05, 0.50), 2)
_PROF = {}; _HOST = {}; _TWOH = {}; _MST = {}
def mst_of(lg):
    if lg not in _MST: _MST[lg] = NS["mstar_of_mgal"](10 ** lg)
    return _MST[lg]
def lens_profile(lg, z, scat, cut):
    key = (lg, z, scat, cut)
    if key not in _PROF:
        M3, mix = M3_line(mst_of(lg), z, scat, cut); _PROF[key] = (esd_of(M3, Rl), float(np.sum(mix["w"] * mix["Mh"])))
    return _PROF[key]
def host_profile(lg, scat, cut):
    key = (lg, scat, cut)
    if key not in _HOST:
        M3, _ = M3_line(NS["mstar_of_mgal"](3 * 10 ** lg), ZEFF, scat, cut); _HOST[key] = host_esd_L(lg, M3, Rl)
    return _HOST[key]
def twoh_profile(lg, scat):
    key = (lg, scat)
    if key not in _TWOH:
        Mh, w = halo_mix(mst_of(lg), ZEFF, scat); b = float(np.sum(w * np.interp(np.log10(Mh), LMH, bias_grid()))); Mm = float(np.sum(w * Mh))
        _TWOH[key] = esd_2h_at(b, NS["nfw_pars"](Mm, ZEFF)[1], Rl)
    return _TWOH[key]
LINES = {  # name: (CENTRAL shifts, scatter dex, cut at R200c, two-halo, host term)
    "L0": (True, 0.0, CUT_L0, False, True), "L1": (False, 0.0, True, False, True), "L2": (False, 0.15, True, False, True),
    "L3": (False, 0.15, True, True, True), "L3u": (False, 0.15, False, False, True), "L3s": (False, 0.20, True, True, True),
    "L3c": (True, 0.15, True, True, True), "L0n": (True, 0.0, CUT_L0, False, False)}
ORDER = ["L0", "L1", "L2", "L3", "L3u", "L3s", "L3c", "L0n"]; WORDSET = ["L0", "L1", "L2", "L3", "L3u", "L3s", "L3c"]
def stack_L(name, w):
    sh, scat, cut, twoh, host = LINES[name]; lgb = LGB[sh]
    pair = np.c_[np.round(lgb, 2), zb]; u, inv = np.unique(pair, axis=0, return_inverse=True); W = np.bincount(inv.ravel(), weights=w) / w.sum()
    lens = np.zeros(len(Rl)); mh = 0.0
    for k in range(len(u)):
        e, m = lens_profile(float(u[k, 0]), float(u[k, 1]), scat, cut); lens += W[k] * e; mh += W[k] * m
    u2, inv2 = np.unique(np.round(lgb, 1), return_inverse=True); W2 = np.bincount(inv2, weights=w) / w.sum()
    hst = 0.013 * sum(W2[k] * host_profile(float(u2[k]), scat, cut) for k in range(len(u2))) if host else np.zeros(len(Rl))
    th = sum(W2[k] * twoh_profile(float(u2[k]), scat) for k in range(len(u2))) if twoh else np.zeros(len(Rl))
    return dict(model=lens + hst + th, lens=lens, host=hst, twoh=th, log_mean_Mh=math.log10(mh), n_pairs=int(len(u)))
def hh_word(d): return "FORM B CLOSER" if d >= 9.0 else ("LCDM CLOSER" if d <= -9.0 else "NOT SEPARATED")
def lane_word(hh):
    if all(hh[l] == "FORM B CLOSER" for l in WORDSET): return "LIP2-FORM-B-CLOSER-EVERY-LINE"
    if hh["L3"] == "LCDM CLOSER": return "LIP2-LCDM-CLOSER-STANDARD-LINE"
    if hh["L0"] == "FORM B CLOSER" and hh["L3"] == "NOT SEPARATED": return "LIP2-REGISTERED-LINE-ONLY"
    return "LIP2-NOT-SEPARATED"
def show(tag, r):
    P(f"  {tag} D-ABS  : " + " ".join(f"{g} {r['ABS'][g]['A']:.3f}+-{r['ABS'][g]['sigma']:.3f}({r['ABS'][g]['nsig']:+.2f}s){'' if r['ABS'][g]['pass_'] else '*'}" for g in GR)
      + f" | chi2 {r['ABS_chi2']:.1f}/{len(ALL)} p {r['ABS_p']:.3g}")
    P(f"  {tag} D-SHAPE: " + " ".join(f"{g} {r['SHAPE'][g]['A']:.3f}+-{r['SHAPE'][g]['sigma']:.3f}({r['SHAPE'][g]['nsig']:+.2f}s){'' if r['SHAPE'][g]['pass_'] else '*'}" for g in OUTG)
      + f" | chi2 {r['SHAPE_chi2']:.1f}/{len(OUTI)} p {r['SHAPE_p']:.3g} (anchor {r['anchor']:.3f}) -> {r['word']}")

# ---------------- mutations M1 and M2: the data vector is replaced by a model
if MUT == "M1":
    S3 = stack_L("L3", w_eq); D = S3["model"].copy(); r3 = full(S3["model"], D, C1); show("[M1] L3 on data := L3", r3); ok = r3["word"].startswith("PASSES") and all(abs(r3["ABS"][g]["A"] - 1) < 1e-9 for g in GR)
    hh = {}
    for f in FOOTS:
        rb = full(G["stack"](f, "c", w_eq), D, C1); d = r3["ABS_chi2"] - rb["ABS_chi2"]; hh[f] = (d, hh_word(d)); ok &= hh[f][1] == "LCDM CLOSER"
        P(f"  [M1] [{f}] form B chi2 {rb['ABS_chi2']:.1f}; Dchi2 (L3 - form B) {d:+.1f} -> {hh[f][1]}")
    RES["checks"]["MUTATE"] = dict(run="M1", L3_word=r3["word"], head_to_head=hh, registered_bite=bool(ok)); P(f"M1 (data := L3 model). registered bite: {bool(ok)}"); finish(0 if ok else 1)
if MUT == "M2":
    MB = G["stack"]("canonical", "c", w_eq); D = MB.copy(); rb = full(MB, D, C1); show("[M2] form B canonical on data := form B canonical", rb)
    r0 = full(stack_L("L0", w_eq)["model"], D, C1); d = r0["ABS_chi2"] - rb["ABS_chi2"]
    ok = rb["word"].startswith("PASSES") and all(abs(rb["ABS"][g]["A"] - 1) < 1e-9 for g in GR) and hh_word(d) == "FORM B CLOSER"
    P(f"  [M2] [canonical] L0 chi2 {r0['ABS_chi2']:.1f}; Dchi2 (L0 - form B) {d:+.1f} -> {hh_word(d)}")
    RES["checks"]["MUTATE"] = dict(run="M2", formB_word=rb["word"], dchi2=d, registered_bite=bool(ok)); P(f"M2 (data := form B canonical model). registered bite: {bool(ok)}"); finish(0 if ok else 1)

# ---------------- form B, recomputed through lip1.py's own functions; KB
L1J = json.load(open(os.path.join(LIPD, "lip1.json"))); kb = 0.0; kbA = 0.0; MB = {}; RB = {}
for f in FOOTS:
    MB[f] = {v: G["stack"](f, v, w_eq) for v in ("c", "m", "p")}; MB[f]["dl"] = G["stack"](f, "c", w_dl)
    RB[f] = {v: full(MB[f][v], D1, C1) for v in ("c", "m", "p")}; RB[f]["dl"] = full(MB[f]["dl"], D1, C1)
    kb = max(kb, float(np.max(np.abs(MB[f]["c"] / np.array(L1J["info"]["model_clean1"][f]) - 1))))
    kbA = max(kbA, abs(RB[f]["c"]["ABS"]["G1M"]["A"] - L1J["grades"][f]["ABS"]["G1M"]["A"]))
RES["checks"]["KB"] = dict(model_max_rel=kb, A_G1M_max_abs=kbA, pass_=bool(kb <= 1e-8 and kbA <= 1e-9))
P(f"\nKB form B reproduced: stored LIP1 model max rel {kb:.1e} (line 1e-8); A at G1M max abs {kbA:.1e} (line 1e-9) -> {'PASS' if RES['checks']['KB']['pass_'] else 'FAIL'}  [{time.time() - T0:.0f} s]")
for f in FOOTS:
    show(f"[form B {f}]", RB[f]["c"]); RES["formB"][f] = dict(grade=RB[f]["c"], model=MB[f]["c"], words_variants={v: RB[f][v]["word"] for v in ("m", "p", "dl")})

# ---------------- LCDM lines
P("\nLCDM lines (no footing dependence; one word each):")
SL = {}; RL = {}; SLd = {}; RLd = {}
for name in ORDER:
    SL[name] = stack_L(name, w_eq); RL[name] = full(SL[name]["model"], D1, C1)
    SLd[name] = stack_L(name, w_dl); RLd[name] = full(SLd[name]["model"], D1, C1)
    sh, scat, cutf, twoh, host = LINES[name]
    P(f"\n================ [{name}] shifts {sh}, scatter {scat}, cut {cutf}, two-halo {twoh}, host {host}; log10 mean M_h {SL[name]['log_mean_Mh']:.3f}; {SL[name]['n_pairs']} (mass, z) cells  [{time.time() - T0:.0f} s]")
    P("  model (Msun/pc^2) at Li's radii: " + " ".join(f"{R:.2f}:{m:.2f}" for R, m in zip(Rl, SL[name]["model"])))
    show(f"[{name}]", RL[name])
    RES["lines"][name] = dict(spec=dict(shifts=sh, scatter=scat, cut=cutf, two_halo=twoh, host=host), grade=RL[name], model=SL[name]["model"], lens=SL[name]["lens"],
                              host=SL[name]["host"], twoh=SL[name]["twoh"], log_mean_Mh=SL[name]["log_mean_Mh"], word_dl=RLd[name]["word"])
P("\nA at 0.5-1.1 Mpc (D-ABS): form B " + " / ".join(f"{RB[f]['c']['ABS']['G1M']['A']:.3f} +- {RB[f]['c']['ABS']['G1M']['sigma']:.3f}" for f in FOOTS)
  + "; " + "; ".join(f"{n} {RL[n]['ABS']['G1M']['A']:.3f} +- {RL[n]['ABS']['G1M']['sigma']:.3f}" for n in ORDER))
hs = {g: float(np.mean(SL["L0"]["host"][GIDX[g]] / SL["L0"]["model"][GIDX[g]])) for g in GR}; RES["info"]["L0_host_share"] = hs
P("share of the host term in L0, per group: " + ", ".join(f"{g} {v:.3f}" for g, v in hs.items()))
try:
    HM = json.load(open(os.path.join(G["LI"], "fits", "halo_models.json")))["clean1"]; li = {}
    for k in ("inner", "full"):
        pr = HM[k]["NFW"]["parameters"]; li[k] = dict(log10_M200c=pr.get("log10_M200c_Msun"), c=pr.get("concentration"))
    RES["info"]["li_nfw_fit_clean1"] = li; P(f"Li et al.'s own NFW fit to clean1 (information; fitted, not predicted): {li}")
except Exception as ex: P(f"Li et al.'s NFW fit for clean1 not read ({type(ex).__name__})")

# ---------------- head to head and words
def table(RBsel, RLsel):
    out = {}
    for name in WORDSET:
        da = RLsel[name]["ABS_chi2"] - RBsel["ABS_chi2"]; ds = RLsel[name]["SHAPE_chi2"] - RBsel["SHAPE_chi2"]
        out[name] = dict(dchi2_abs=da, word_abs=hh_word(da), dchi2_shape=ds, word_shape=hh_word(ds))
    return out
cx, px = chi2f(np.zeros_like(G["X1"]), G["X1"], G["CX"], ALL); k2 = px >= 0.01; RES["checks"]["K2"] = dict(chi2=cx, p=px, pass_=bool(k2))
RN_ = G["RN_"]; DN = G["DN"]; CN = G["CN"]; ix = np.where((RN_ >= 0.5) & (RN_ <= 1.1))[0]; Ci = np.linalg.inv(CN[np.ix_(ix, ix)]); one = np.ones(len(ix))
mu3 = float(one @ Ci @ DN[ix] / (one @ Ci @ one)); s3 = float(1 / math.sqrt(one @ Ci @ one)); k3 = mu3 / s3 >= 2.0; RES["checks"]["K3"] = dict(mean=mu3, sigma=s3, z=mu3 / s3, pass_=bool(k3))
P(f"\nK2 clean1 cross shear vs zero: chi2 {cx:.1f}/{len(ALL)} p {px:.3g} -> {'PASS' if k2 else 'FAIL'}")
P(f"K3 Li's noisy-minus-spec Delta Sigma at 0.5-1.1 Mpc: {mu3:+.3f} +- {s3:.3f} ({mu3 / s3:+.2f} sigma) -> {'PASS' if k3 else 'FAIL'}")
ev = all(RES["checks"][k]["pass_"] for k in ("K1", "K2", "K3", "KB", "KL1", "KL2", "KL3", "KL4", "KL5"))
P("\nHead to head: Dchi2 = chi2(LCDM line) - chi2(form B); D-ABS sets the word (15 bins), D-SHAPE printed beside (9 bins).")
for f in FOOTS:
    T = table(RB[f]["c"], RL); RES["head_to_head"][f] = T; hh = {n: T[n]["word_abs"] for n in WORDSET}; w = lane_word(hh)
    P(f"  [{f}] form B chi2 D-ABS {RB[f]['c']['ABS_chi2']:.1f}, D-SHAPE {RB[f]['c']['SHAPE_chi2']:.1f}")
    for n in WORDSET:
        P(f"    {n:4s} chi2 D-ABS {RL[n]['ABS_chi2']:9.1f}  Dchi2 {T[n]['dchi2_abs']:+9.1f} -> {T[n]['word_abs']:14s} | D-SHAPE chi2 {RL[n]['SHAPE_chi2']:8.1f}  Dchi2 {T[n]['dchi2_shape']:+8.1f} -> {T[n]['word_shape']}")
    fr = {}
    for v in ("m", "p"): fr[f"node variant {v}"] = lane_word({n: table(RB[f][v], RL)[n]["word_abs"] for n in WORDSET})
    fr["D_l^2 weights (both models)"] = lane_word({n: table(RB[f]["dl"], RLd)[n]["word_abs"] for n in WORDSET})
    frag = any(x != w for x in fr.values()); RES["words"][f] = dict(would_be=w, fragile=bool(frag), fragility=fr, word=(w + (" (FRAGILE)" if frag else "")) if ev else "NOT EVALUABLE")
    P(f"    fragility lane words: {fr}")
P("")
P("Registered like-for-like word (PRX1 section 6 (c), addendum A3): form B's SPLIT maps to CANNOT BE DECIDED whatever LCDM reads. Unchanged.")
for name in ("L0", "L3"): P(f"LCDM line {name} own word: {RL[name]['word']}")
for f in FOOTS:
    P(f"LIP2 WORD [{f}]: {RES['words'][f]['word']}" + ("" if ev else f"   (would-be: {RES['words'][f]['would_be']})"))
P(f"done [{time.time() - T0:.0f} s]. G11a's frozen word unchanged. Information only. Adopts nothing.")
finish(0)
