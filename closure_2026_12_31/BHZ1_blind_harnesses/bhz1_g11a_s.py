#!/usr/bin/env python3
"""BHZ1 harness H11 (FROZEN_CRITERIA.md section 1): G11a's second cell D11a-S (PRX1 addendum A3), form B and LCDM like
for like on a stacked Delta Sigma around spectroscopically isolated centrals.
    nice -n 17 python3 -I -B bhz1_g11a_s.py            controls K3, mocks, sabotages, noisy draws -> bhz1_g11a_s.out / .json
    nice -n 17 python3 -I -B bhz1_g11a_s.py DIR        the same controls, then the word on DIR (declared format, README_G11A_S.md)
Form B: LIP1's code path (lip1.py 41ab703cf1), node variants c, m, p. LCDM: KRR1's M3_lcdm on the same path. Both footings,
never pooled. Information only; a word moves only by Carl's dated decision. kappa = 1/2, 5.41 and L* FITTED."""
import contextlib, csv, hashlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py")
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
LIPD = os.path.join(REPO, "closure_2026_12_16", "LIP1_li_isolated_profile_test")
GRP = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
ARGS = sys.argv[1:]; DIR = ARGS[0] if ARGS else None
STEM = "bhz1_g11a_s_data" if DIR else "bhz1_g11a_s"; T0 = time.time(); OUT = []
RES = dict(lane="BHZ1 H11", checks={}, mocks={}, noisy={}, data=None)
QUIET = [False]
def P(s=""):
    if QUIET[0]: return
    OUT.append(str(s)); print(s, flush=True)
BAD = []
def check(n, ok): P(f"  {'PASS' if ok else 'FAIL'}  {n}"); RES["checks"][n] = bool(ok); BAD.extend([] if ok else [n])
VARS = ("c", "m", "p")
GR = {"G100": (0.08, 0.13), "G200": (0.15, 0.25), "G300": (0.28, 0.45), "G1M": (0.50, 1.10), "G3M": (1.30, 2.70)}; OUTG = ["G300", "G1M", "G3M"]

# ---------------- model harness (ISO1 build on HF230 gives KRR1's functions with rule 6 installed), exactly as lip1.py
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], ISO, "exec"), G)
sys.argv = _a
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
with contextlib.redirect_stdout(io.StringIO()):
    NS = G["build"](SLSNB, HF)
FOOTS = list(NS["FOOTS"]); RO = NS["RO"]
P(f"BHZ1 H11 (G11a, cell D11a-S). harness built [{time.time() - T0:.0f} s]. Footings {FOOTS}, never pooled.")
def lens_esd(f, lg, v="c", R=None):                                     # lip1.py verbatim
    M3 = NS["M3_formB"](f, 10 ** lg, 0.3, 3, f"R6{v}X"); e = NS["esd_from_M2"](NS["cyl_from_M3"](M3))
    return np.interp(np.log(NS["RR"] if R is None else R), np.log(RO), e)
def host_esd(f, lg, v="c", R=None, model="B", z=0.3):                   # lip1.py, with the model letter passed through (KRR1's host_M3)
    Mg = 10 ** lg; Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); s = 0.68 * Rh
    M3 = NS["host_M3"](model, f, 3, z, 3 * Mg, f"R6{v}X"); c = NS["cyl_on"](M3, NS["PG"]); pt = c[0]; dc = np.diff(c)
    Ft = NS["frac"](NS["RN"][:, None], s, NS["PM"][None, :]); Min = pt * (NS["RN"] > s) + Ft @ dc
    e = NS["esd_from_M2"](Min, NS["RN"]); return np.interp(np.log(NS["RR"] if R is None else R), np.log(NS["RN"]), e)
def lcdm_esd(lg, z, R=None):                                            # KRR1's LCDM lens term on the same projection path
    M3 = NS["M3_lcdm"](NS["mstar_of_mgal"](10 ** lg), z); e = NS["esd_from_M2"](NS["cyl_from_M3"](M3))
    return np.interp(np.log(NS["RR"] if R is None else R), np.log(RO), e)
def mgal(lm, q): return np.log10(10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63))) + 0.095 + np.where(q, 0.15, 0.0)
def wmedian(x, w):
    o = np.argsort(x); c = np.cumsum(w[o]); return float(x[o][np.searchsorted(c, 0.5 * c[-1])])
def stack(kind, f, v, lmG, w, R, z=None):
    e1 = np.round(lmG, 2); u1, inv1 = np.unique(e1, return_inverse=True); W1 = np.bincount(inv1, weights=w) / w.sum()
    e2 = np.round(lmG, 1); u2, inv2 = np.unique(e2, return_inverse=True); W2 = np.bincount(inv2, weights=w) / w.sum()
    if kind == "B":
        m = sum(W1[k] * lens_esd(f, u1[k], v, R) for k in range(len(u1)))
        return m + 0.013 * sum(W2[k] * host_esd(f, u2[k], v, R) for k in range(len(u2)))
    m = sum(W1[k] * lcdm_esd(u1[k], z, R) for k in range(len(u1)))
    return m + 0.013 * sum(W2[k] * host_esd(f, u2[k], "c", R, model="L", z=z) for k in range(len(u2)))
def models(lm, q, z, w, R):
    lmG = mgal(lm, q); zm = wmedian(z, w)
    MB = {f: {v: stack("B", f, v, lmG, w, R) for v in VARS} for f in FOOTS}
    ML = stack("L", FOOTS[0], "c", lmG, w, R, zm)
    return MB, {f: ML for f in FOOTS}, zm

# ---------------- grade (LIP1 section 3), with N_real passed in and the D-SHAPE anchor guard
def groups(R): return {g: np.where((R >= lo) & (R <= hi))[0] for g, (lo, hi) in GR.items()}
def grade(model, d, C, GI, gl):
    out = {}
    for g in gl:
        ix = GI[g]; m = model[ix]; Ci = np.linalg.inv(C[np.ix_(ix, ix)]); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        out[g] = dict(A=A, sigma=s, nsig=float((A - 1) / s), pass_=bool(abs(A - 1) <= 2 * s))
    return out
def chi2(model, d, C, ix, nr):
    h = (nr - len(ix) - 2) / (nr - 1); r = d[ix] - model[ix]; c = float(r @ np.linalg.solve(C[np.ix_(ix, ix)], r)) * h; return c, float(CHI2.sf(c, len(ix)))
def full(model, d, C, R, nr):
    GI = groups(R); ALL = np.where((R >= 0.08) & (R <= 2.7))[0]; INN = np.concatenate([GI["G100"], GI["G200"]]); OUTI = np.concatenate([GI[g] for g in OUTG])
    gA = grade(model, d, C, GI, list(GR)); cA, pA = chi2(model, d, C, ALL, nr); passA = all(gA[g]["pass_"] for g in GR) and pA >= 0.01
    m = model[INN]; Ci = np.linalg.inv(C[np.ix_(INN, INN)]); a = float(m @ Ci @ d[INN] / (m @ Ci @ m))
    if math.isfinite(a) and a > 0:
        gS = grade(model, d / a, C / a ** 2, GI, OUTG); cS, pS = chi2(model, d / a, C / a ** 2, OUTI, nr)
    else:
        gS = {g: dict(A=float("nan"), sigma=float("nan"), nsig=float("nan"), pass_=False) for g in OUTG}; cS, pS = float("inf"), 0.0
    passS = all(gS[g]["pass_"] for g in OUTG) and pS >= 0.01
    both = [g for g in OUTG if not gA[g]["pass_"] and not gS[g]["pass_"]]
    w = "PASSES" if passA and passS else "FAILS" if both or (pA < 0.01 and pS < 0.01) else "SPLIT"
    return dict(word=w, ABS=gA, ABS_p=pA, SHAPE=gS, SHAPE_p=pS, anchor=a, both_fail=both)
def lfl(b, l):
    if b == "CANNOT BE DECIDED" or l == "CANNOT BE DECIDED": return "CANNOT BE DECIDED"
    return {("PASSES", "PASSES"): "BOTH PASS", ("PASSES", "FAILS"): "LCDM ONLY", ("FAILS", "PASSES"): "FORM B ONLY", ("FAILS", "FAILS"): "SHARED FAIL"}[(b, l)]

# ---------------- arrival, controls and the word on one dataset
SURVEYS = ("KiDS", "DES", "DECADE", "HSC", "UNIONS", "Euclid")
def arrival(a):
    why = []
    txt = json.dumps(a)
    if "2612.18036" in txt or "25262072" in txt: why.append("Li et al. 2612.18036 / Zenodo 25262072 is excluded as a grade (A3)")
    if not (any(a.get("shear_survey", "").startswith(s) for s in SURVEYS) or a.get("shear_survey_successor")): why.append("shear survey not named in A3")
    if a.get("team_includes_survey_members") is not True: why.append("team does not include survey members")
    iso = a.get("isolation", {})
    if not (iso.get("spectroscopic") is True and iso.get("neighbour_mass_ratio", 9) <= 0.5 and iso.get("R_proj_Mpc", 0) >= 1.0 and iso.get("dv_kms", 0) >= 1000): why.append("isolation not inside A3's lines")
    if a.get("lens_population") not in ("published", "reproduced"): why.append("lens stellar masses neither published nor reproduced")
    if a.get("cov_kind") not in ("jackknife", "simulation"): why.append("covariance kind not jackknife or simulation")
    if not (isinstance(a.get("n_realisations"), int) and a["n_realisations"] >= 50): why.append("fewer than 50 realisations")
    return why
def evaluate(D, tag, mcache):
    R, d, dx, C, Cx, nr = D["R"], D["ds"], D["dsx"], D["C"], D["Cx"], D["arrival"].get("n_realisations", 0)
    why = arrival(D["arrival"]); GI = groups(R)
    spd = all(np.allclose(M, M.T) and np.linalg.eigvalsh(M).min() > 0 for M in (C, Cx)); cover = all(len(GI[g]) >= 1 for g in GR)
    k1 = spd and cover and D.get("sums_ok", True)
    ALL = np.where((R >= 0.08) & (R <= 2.7))[0]
    if spd and isinstance(nr, int) and nr > len(ALL) + 2: cx, px = chi2(np.zeros_like(dx), dx, Cx, ALL, nr)
    else: cx, px = float("nan"), 0.0
    k2 = px >= 0.01
    key = D["popkey"]
    if key not in mcache: mcache[key] = models(D["lm"], D["q"], D["z"], D["w"], R)
    MB, ML, zm = mcache[key]; r = dict(arrival=why, K1=bool(k1), K2=dict(chi2=cx, p=px, pass_=bool(k2)), z_med=zm, foot={})
    for f in FOOTS:
        if not (spd and cover and isinstance(nr, int) and nr > len(ALL) + 2):
            r["foot"][f] = dict(formB="NOT EVALUABLE", lcdm="NOT EVALUABLE", like_for_like="NOT EVALUABLE", would_be=None); continue
        vw = {v: full(MB[f][v], d, C, R, nr) for v in VARS}; wl = full(ML[f], d, C, R, nr)
        ws = [vw[v]["word"] for v in VARS]; wb = "PASSES" if all(x == "PASSES" for x in ws) else "FAILS" if all(x == "FAILS" for x in ws) else "CANNOT BE DECIDED"
        wL = {"PASSES": "PASSES", "FAILS": "FAILS", "SPLIT": "CANNOT BE DECIDED"}[wl["word"]]
        Mm = MB[f]["c"].copy(); Mm[GI["G1M"]] *= 10 ** -0.185; mu = full(Mm, d, C, R, nr); mut = (not mu["ABS"]["G1M"]["pass_"]) and (not mu["SHAPE"]["G1M"]["pass_"])
        ok = (not why) and k1 and k2 and mut
        r["foot"][f] = dict(variants={v: dict(word=vw[v]["word"], G1M_ABS=vw[v]["ABS"]["G1M"]["A"], G1M_sigma=vw[v]["ABS"]["G1M"]["sigma"], ABS_p=vw[v]["ABS_p"], SHAPE_p=vw[v]["SHAPE_p"],
                                             fail_groups=[g for g in GR if not vw[v]["ABS"][g]["pass_"]] + [g + "(shape)" for g in OUTG if not vw[v]["SHAPE"][g]["pass_"]]) for v in VARS},
                            lcdm_detail=dict(word=wl["word"], G1M_ABS=wl["ABS"]["G1M"]["A"], ABS_p=wl["ABS_p"], SHAPE_p=wl["SHAPE_p"]), MUTATE=bool(mut),
                            would_be=dict(formB=wb, lcdm=wL, like_for_like=lfl(wb, wL)),
                            formB=wb if ok else "NOT EVALUABLE", lcdm=wL if ok else "NOT EVALUABLE", like_for_like=lfl(wb, wL) if ok else "NOT EVALUABLE")
    P(f"  [{tag}] arrival {'OK' if not why else why}; K1 {'PASS' if k1 else 'FAIL'}; K2 cross p {px:.3g} {'PASS' if k2 else 'FAIL'}")
    for f in FOOTS:
        x = r["foot"][f]
        if "variants" in x:
            P(f"     [{f}] form B variants " + ", ".join(f"{v} {x['variants'][v]['word']} (G1M {x['variants'][v]['G1M_ABS']:.3f}+-{x['variants'][v]['G1M_sigma']:.3f})" for v in VARS)
              + f"; LCDM {x['lcdm_detail']['word']} (G1M {x['lcdm_detail']['G1M_ABS']:.3f}); MUTATE {'bites' if x['MUTATE'] else 'DOES NOT BITE'}")
        P(f"     [{f}] **form B {x['formB']}; LCDM {x['lcdm']}; like for like {x['like_for_like']}**" + (f"   (would-be {x['would_be']})" if x["formB"] == "NOT EVALUABLE" and x.get("would_be") else ""))
    return r

def read_dir(p):
    a = json.load(open(os.path.join(p, "arrival.json"))); rows = list(csv.DictReader(open(os.path.join(p, "profile.csv"))))
    R = np.array([float(x["R_Mpc"]) for x in rows]); ds = np.array([float(x["DeltaSigma"]) for x in rows]); dsx = np.array([float(x["DeltaSigma_cross"]) for x in rows])
    L = list(csv.DictReader(open(os.path.join(p, "lenses.csv"))))
    lm = np.array([float(x["log_mstar"]) for x in L]); q = np.array([int(float(x["quiescent"])) for x in L]).astype(bool); z = np.array([float(x["z"]) for x in L])
    w = np.array([float(x.get("weight") or 1.0) for x in L]); ok = True
    sp = os.path.join(p, "SHA256SUMS")
    if os.path.exists(sp):
        for line in open(sp):
            h, fn = line.split(maxsplit=1); fn = fn.strip().lstrip("*"); ok &= hashlib.sha256(open(os.path.join(p, fn), "rb").read()).hexdigest() == h
    return dict(arrival=a, R=R, ds=ds, dsx=dsx, C=np.load(os.path.join(p, "cov.npy")), Cx=np.load(os.path.join(p, "cov_cross.npy")), lm=lm, q=q, z=z, w=w, sums_ok=ok, popkey="data")

# ================================================================ controls K3 (a) and (b)
P("\n== K3 model reproduction ==")
comp = NS["components"]("L", "canonical", 3, "central", "R6cX"); b = NS["BINS"][2]; tot = np.zeros(len(NS["RR"]))
for t in (0, 1):
    wg, _ = b["h"][t]; sh = 0.095 + (0.15 if t == 1 else 0.0)
    for j in np.where(wg > 0)[0]: tot += wg[j] * lcdm_esd(NS["HC"][j] + sh, b["z"])
relL = float(np.max(np.abs(tot / comp[2]["base"] - 1))); RES["K3b_rel"] = relL
check(f"K3b the LCDM lens term reproduces KRR1 components('L', canonical, 3, central) base, HF230 bin 3: max rel {relL:.1e} (line 1e-8)", relL <= 1e-8)
from astropy.io import fits
from scipy.spatial import cKDTree
LJ = json.load(open(os.path.join(LIPD, "lip1.json"))); Rl = np.asarray(LJ["info"]["R"], float)
d = fits.open(GRP, memmap=True)[1].data                                   # LIP1's lens rebuild, lip1.py verbatim in substance
ra = np.asarray(d["RA"], float); de = np.asarray(d["DEC"], float); z = np.asarray(d["Z"], float); zaf = np.asarray(d["Z_ASSIGNED_FLAG"]).astype(int)
lm = np.asarray(d["LOGMSTAR"], float); rmag = np.asarray(d["APP_MAG_R"], float); sat = np.asarray(d["IS_SAT"]).astype(bool); qu = np.asarray(d["QUIESCENT"]).astype(bool)
CK = 299792.458; hasm = np.isfinite(lm)
zz = np.linspace(0, 1.2, 4801); Ez = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7); chz = np.concatenate([[0], np.cumsum(0.5 * (1 / Ez[1:] + 1 / Ez[:-1]) * np.diff(zz))]) * CK / 70.0
dA = lambda v: np.interp(np.maximum(v, 0.01), zz, chz) / (1 + np.maximum(v, 0.01))
X = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]; T = cKDTree(X)
cand = (~sat) & (zaf == 0) & (z >= 0.05) & (z <= 0.50) & (rmag <= 18.75) & hasm & (lm >= 8.5) & (lm < 12.0)
L = np.where(cand)[0]; keep = np.ones(len(L), bool); DAl = dA(z[L])
for i0 in range(0, len(L), 5000):
    sl = slice(i0, min(i0 + 5000, len(L))); lists = T.query_ball_point(X[L[sl]], r=2 * np.sin(1.0 / DAl[sl] / 2))
    for k, (i, js) in enumerate(zip(L[sl], lists)):
        j = np.asarray(js); j = j[j != i]
        if j.size == 0: continue
        j = j[np.abs(CK * (z[j] - z[i]) / (1 + z[i])) < 1000.0]
        if j.size == 0: continue
        if (zaf[j] == 0).mean() < 0.80 or np.any(hasm[j] & (lm[j] > lm[i] + np.log10(0.5))): keep[i0 + k] = False
I = L[keep]; lmG = mgal(lm[I], qu[I]); del d, X, T
rel = {f: float(np.max(np.abs(stack("B", f, "c", lmG, np.ones(len(I)), Rl) / np.asarray(LJ["info"]["model_clean1"][f], float) - 1))) for f in FOOTS}; RES["K3a_rel"] = rel
check(f"K3a the form B stack over LIP1's rebuilt population ({len(I):,} lenses) reproduces lip1.json's model, variant c: max rel {rel} (line 1e-9)", all(v <= 1e-9 for v in rel.values()))
P(f"  [{time.time() - T0:.0f} s]")

# ================================================================ mocks
MC = {}
def mock_pop():
    g = np.random.default_rng(11); lm_ = g.normal(10.75, 0.35, 60000); lm_ = lm_[(lm_ >= 9.0) & (lm_ <= 11.8)][:20000]
    q_ = g.random(len(lm_)) < 1 / (1 + np.exp(-(lm_ - 10.6) / 0.2)); z_ = g.uniform(0.10, 0.30, len(lm_)); return lm_, q_, z_, np.ones(len(lm_))
Rm = np.geomspace(0.056, 4.46, 20); lmM, qM, zM, wM = mock_pop()
MB0, ML0, zm0 = models(lmM, qM, zM, wM, Rm); MC["mock"] = (MB0, ML0, zm0)
sig = 0.08 * MB0["canonical"]["c"] + 0.15; Cm = np.outer(sig, sig) * np.exp(-np.abs(np.log(Rm[:, None] / Rm[None])) / 0.3)
AR = dict(dataset="BHZ1 mock", shear_survey="DES", team_includes_survey_members=True, isolation=dict(spectroscopic=True, neighbour_mass_ratio=0.5, R_proj_Mpc=1.0, dv_kms=1000),
          lens_population="published", cov_kind="jackknife", n_realisations=100, units="physical Mpc, Msun/pc^2, H0 = 70")
def mock(ds, **kw):
    D = dict(arrival=dict(AR), R=Rm, ds=np.asarray(ds, float), dsx=np.zeros(len(Rm)), C=Cm.copy(), Cx=Cm.copy(), lm=lmM, q=qM, z=zM, w=wM, popkey="mock")
    for k, v in kw.items():
        if k == "arrival": D["arrival"].update(v)
        else: D[k] = v
    return D
P(f"\n== mocks (synthetic population of {len(lmM):,} lenses, weighted median z {zm0:.3f}; N_real 100) [{time.time() - T0:.0f} s] ==")
P("  model at the mock radii, canonical c: " + " ".join(f"{r:.2f}:{m:.2f}" for r, m in zip(Rm, MB0["canonical"]["c"])))
P("  LCDM at the mock radii:               " + " ".join(f"{r:.2f}:{m:.2f}" for r, m in zip(Rm, ML0["canonical"])))
TB = MB0["canonical"]["c"]; TL = ML0["canonical"]; GI = groups(Rm)
M = {}
M["T_B"] = evaluate(mock(TB), "T_B", MC); M["T_L"] = evaluate(mock(TL), "T_L", MC); M["NULL"] = evaluate(mock(np.zeros(len(Rm))), "NULL", MC)
s1 = TB.copy(); s1[GI["G1M"]] *= 10 ** 0.185; M["S1"] = evaluate(mock(s1), "S1 G1M x10^0.185", MC)
w_, v_ = np.linalg.eigh(Cm); w_[0] = -0.1 * w_[-1]; M["S2"] = evaluate(mock(TB, C=v_ @ np.diag(w_) @ v_.T), "S2 cov not positive definite", MC)
M["S3"] = evaluate(mock(TB, dsx=0.3 * TB), "S3 cross = 0.3 model", MC)
M["S4"] = evaluate(mock(TB, arrival=dict(n_realisations=40)), "S4 N_real 40", MC)
M["S5"] = evaluate(mock(TB, arrival=dict(dataset="Li et al. arXiv:2612.18036")), "S5 excluded dataset", MC)
RES["mocks"] = M
P("\n== known answers ==")
cv = lambda k, f: M[k]["foot"][f]
check("T_B: canonical variant c reads PASSES ON THE PROFILE, all controls pass", cv("T_B", "canonical")["variants"]["c"]["word"] == "PASSES" and cv("T_B", "canonical")["formB"] != "NOT EVALUABLE")
check("T_L: LCDM PASSES on both footings", all(cv("T_L", f)["lcdm"] == "PASSES" for f in FOOTS))
check("NULL: form B FAILS (every variant) and LCDM FAILS, both footings", all(cv("NULL", f)["formB"] == "FAILS" and cv("NULL", f)["lcdm"] == "FAILS" for f in FOOTS))
check("S1: form B FAILS on canonical (turns from T_B's word)", cv("S1", "canonical")["formB"] == "FAILS" and cv("T_B", "canonical")["formB"] != "FAILS")
for k in ("S2", "S3", "S4", "S5"): check(f"{k}: NOT EVALUABLE on both footings", all(cv(k, f)["formB"] == "NOT EVALUABLE" for f in FOOTS))
P("  power (information): form B on T_L: " + ", ".join(f"{f} {cv('T_L', f)['formB']}" for f in FOOTS) + "; LCDM on T_B: " + ", ".join(f"{f} {cv('T_B', f)['lcdm']}" for f in FOOTS))

P("\n== noisy draws, seeds 1001-1020 (information: seed sensitivity) ==")
for nm, base in (("T_B", TB), ("T_L", TL), ("NULL", np.zeros(len(Rm)))):
    cnt = {f: {} for f in FOOTS}
    for sd in range(1001, 1021):
        g = np.random.default_rng(sd); dn = g.multivariate_normal(base, Cm); xn = g.multivariate_normal(np.zeros(len(Rm)), Cm)
        QUIET[0] = True; r = evaluate(mock(dn, dsx=xn), f"{nm} seed {sd}", MC); QUIET[0] = False
        for f in FOOTS:
            k = f"B {r['foot'][f]['formB']} / L {r['foot'][f]['lcdm']}"; cnt[f][k] = cnt[f].get(k, 0) + 1
    RES["noisy"][nm] = cnt; P(f"  {nm}: " + " | ".join(f"[{f}] " + ", ".join(f"{k}: {v}" for k, v in sorted(cnt[f].items())) for f in FOOTS))

if DIR:
    P(f"\n== the dataset {DIR} ==")
    RES["data"] = evaluate(read_dir(DIR), "DATA", MC)
    if BAD: P("  a harness check failed above: the word is NOT EVALUABLE whatever is printed.")
RES["failed"] = BAD; RES["seconds"] = round(time.time() - T0, 1)
P(f"\nfailed checks: {BAD or 'none'}; {RES['seconds']} s. Information only; G11a's word unchanged (FAILS). Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
