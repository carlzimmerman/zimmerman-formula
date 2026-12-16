#!/usr/bin/env python3
"""LIP1 (FROZEN_CRITERIA.md, committed alone first): form B's CENTRAL lens term, stacked over a rebuilt DESI 1-Mpc-veto
lens population, graded against Li et al.'s published clean1 Delta Sigma (Zenodo 25262072). One grade, no re-run.
  nice -n 17 python3 -I -B lip1.py [--mutate]   -> lip1.out / lip1.json  (MUTATE: lip1_MUTATE.out / .json)
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing; changes no gate word."""
import argparse, contextlib, hashlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import chi2 as CHI2
MUT = argparse.ArgumentParser().parse_known_args()[1] == ["--mutate"]
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LI = os.path.join(REPO, "_external_data", "li2026_wlrotation_zenodo_25262072", "unz", "wlrotation-data")
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py")
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
GRP = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
STEM = "lip1_MUTATE" if MUT else "lip1"; T0 = time.time(); OUT = []; RES = dict(lane="LIP1", mutate=MUT, checks={}, grades={}, info={}, words={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

# ---------------- K1 data integrity
bad = 0
for line in open(os.path.join(LI, "SHA256SUMS")):
    h, fn = line.split(maxsplit=1); fn = fn.strip().lstrip("*")
    if hashlib.sha256(open(os.path.join(LI, fn), "rb").read()).hexdigest() != h: bad += 1
def load(rel):
    a = np.genfromtxt(os.path.join(LI, rel + ".csv"), delimiter=",", names=True); C = np.load(os.path.join(LI, rel + "_covariance.npy"))
    return a[a.dtype.names[0]], a[a.dtype.names[1]], C
Rl, D1, C1 = load("lensing/combined/clean1_delta_sigma"); _, D2, C2 = load("lensing/combined/clean2_delta_sigma")
_, X1, CX = load("lensing/combined/clean1_cross_sigma"); _, DN, CN = load("redshift_injection/delta_sigma_noisy_minus_spec")
RN_, _, _ = load("redshift_injection/delta_sigma_noisy_minus_spec")
pd = all(np.allclose(C, C.T) and np.all(np.linalg.eigvalsh(C) > 0) for C in (C1, C2, CX, CN))
k1 = bad == 0 and pd; RES["checks"]["K1"] = dict(bad_files=bad, posdef=pd, pass_=k1)
P(f"LIP1{' MUTATE' if MUT else ''}. K1 Li SHA256SUMS mismatches {bad}; covariances SPD {pd} -> {'PASS' if k1 else 'FAIL'}")
NJK = 64
GR = {"G100": (0.08, 0.13), "G200": (0.15, 0.25), "G300": (0.28, 0.45), "G1M": (0.50, 1.10), "G3M": (1.30, 2.70)}
GIDX = {g: np.where((Rl >= lo) & (Rl <= hi))[0] for g, (lo, hi) in GR.items()}; ALL = np.where((Rl >= 0.08) & (Rl <= 2.7))[0]
P(f"Li radii in groups: " + "; ".join(f"{g} {np.round(Rl[ix], 3).tolist()}" for g, ix in GIDX.items()) + f"; chi2 bins {len(ALL)}")

# ---------------- model harness (ISO1 build on HF230: gives KRR1's functions with rule 6 installed)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], ISO, "exec"), G)
sys.argv = _a
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
with contextlib.redirect_stdout(io.StringIO()):
    NS = G["build"](SLSNB, HF)
FOOTS = list(NS["FOOTS"]); RO = NS["RO"]; A0 = NS["A0"]
P(f"harness built  [{time.time() - T0:.0f} s]")
def lens_esd(f, lg, v="c", R=None):
    M3 = NS["M3_formB"](f, 10 ** lg, 0.3, 3, f"R6{v}X"); e = NS["esd_from_M2"](NS["cyl_from_M3"](M3))
    return np.interp(np.log(NS["RR"] if R is None else R), np.log(RO), e)
def host_esd(f, lg, v="c", R=None):
    Mg = 10 ** lg; Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); s = 0.68 * Rh
    M3 = NS["host_M3"]("B", f, 3, 0.3, 3 * Mg, f"R6{v}X"); c = NS["cyl_on"](M3, NS["PG"]); pt = c[0]; dc = np.diff(c)
    Ft = NS["frac"](NS["RN"][:, None], s, NS["PM"][None, :]); Min = pt * (NS["RN"] > s) + Ft @ dc
    e = NS["esd_from_M2"](Min, NS["RN"]); return np.interp(np.log(NS["RR"] if R is None else R), np.log(NS["RN"]), e)

# ---------------- K4: this code path reproduces the harness's CENTRAL base stack (HF230, canonical, bin 3)
if not MUT:
    comp = NS["components"]("B", "canonical", 3, "central", "R6cX"); b = NS["BINS"][2]; tot = np.zeros(len(NS["RR"]))
    for t in (0, 1):
        wg, _ = b["h"][t]; sh = 0.095 + (0.15 if t == 1 else 0.0)
        for j in np.where(wg > 0)[0]: tot += wg[j] * lens_esd("canonical", NS["HC"][j] + sh)
    rel = float(np.max(np.abs(tot / comp[2]["base"] - 1))); k4 = rel <= 1e-8
    hrel = float(np.max(np.abs(host_esd("canonical", b["lmG_med"] + 0.095 + b["fe"] * 0.15) / comp[2]["host"] - 1)))
    RES["checks"]["K4"] = dict(base_max_rel=rel, host_max_rel=hrel, pass_=bool(k4 and hrel <= 1e-8))
    P(f"K4 lens-term code vs harness CENTRAL base (HF230 bin 3): max rel {rel:.1e}; host term {hrel:.1e} -> {'PASS' if RES['checks']['K4']['pass_'] else 'FAIL'}")

# ---------------- lens population: LSI1's frozen veto over the whole DESI DR1 BGS group catalogue
d = fits.open(GRP, memmap=True)[1].data
ra = np.asarray(d["RA"], float); de = np.asarray(d["DEC"], float); z = np.asarray(d["Z"], float); zaf = np.asarray(d["Z_ASSIGNED_FLAG"]).astype(int)
lm = np.asarray(d["LOGMSTAR"], float); rmag = np.asarray(d["APP_MAG_R"], float); sat = np.asarray(d["IS_SAT"]).astype(bool); qu = np.asarray(d["QUIESCENT"]).astype(bool)
N = len(z); CK = 299792.458; hasm = np.isfinite(lm)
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
I = L[keep]; P(f"rebuilt 1-Mpc veto lenses: {len(I):,} of {len(L):,} candidates (Li et al.: 66,218 inside their shear footprints)  [{time.time() - T0:.0f} s]")
lmG = np.log10(10 ** lm[I] * (1 + 10 ** (-0.69 * lm[I] + 6.63))) + 0.095 + np.where(qu[I], 0.15, 0.0)
w_eq = np.ones(len(I)); w_dl = dA(z[I]) ** 2
RES["info"]["population"] = dict(n=int(len(I)), median_logMstar=float(np.median(lm[I])), median_z=float(np.median(z[I])), quiescent_frac=float(qu[I].mean()),
                                 median_logMb_shifted=float(np.median(lmG)))
P(f"  median log M* {np.median(lm[I]):.2f}, median z {np.median(z[I]):.3f}, quiescent {qu[I].mean():.2f}, median log M_b (with CENTRAL shifts) {np.median(lmG):.2f}")

# ---------------- stacked model at Li's radii (0.01 dex mass grid for the lens term, 0.1 dex for the host term)
def stack(f, v, w):
    e1 = np.round(lmG, 2); u1, inv1 = np.unique(e1, return_inverse=True); W1 = np.bincount(inv1, weights=w) / w.sum()
    e2 = np.round(lmG, 1); u2, inv2 = np.unique(e2, return_inverse=True); W2 = np.bincount(inv2, weights=w) / w.sum()
    m = sum(W1[k] * lens_esd(f, u1[k], v, Rl) for k in range(len(u1)))
    return m + 0.013 * sum(W2[k] * host_esd(f, u2[k], v, Rl) for k in range(len(u2)))
def grade(model, d, C):
    out = {}; ok = True
    for g, ix in GIDX.items():
        m = model[ix]; Ci = np.linalg.inv(C[np.ix_(ix, ix)]); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w)); p = abs(A - 1) <= 2 * s; ok &= p
        out[g] = dict(A=A, sigma=s, nsig=float((A - 1) / s), pass_=bool(p))
    return out, ok
def chi2(model, d, C, ix):
    h = (NJK - len(ix) - 2) / (NJK - 1); r = d[ix] - model[ix]; c = float(r @ np.linalg.solve(C[np.ix_(ix, ix)], r)) * h; return c, float(CHI2.sf(c, len(ix)))
INN = np.concatenate([GIDX["G100"], GIDX["G200"]]); OUTG = ["G300", "G1M", "G3M"]; OUTI = np.concatenate([GIDX[g] for g in OUTG])
def full(model, d, C):
    gA, _ = grade(model, d, C); cA, pA = chi2(model, d, C, ALL); passA = all(gA[g]["pass_"] for g in GR) and pA >= 0.01
    m = model[INN]; Ci = np.linalg.inv(C[np.ix_(INN, INN)]); a = float(m @ Ci @ d[INN] / (m @ Ci @ m))
    gS, _ = grade(model, d / a, C / a ** 2); cS, pS = chi2(model, d / a, C / a ** 2, OUTI); passS = all(gS[g]["pass_"] for g in OUTG) and pS >= 0.01
    both = [g for g in OUTG if not gA[g]["pass_"] and not gS[g]["pass_"]]
    w = ("PASSES ON LI'S ISOLATED PROFILE" if passA and passS else
         "FAILS ON LI'S ISOLATED PROFILE" if both or (pA < 0.01 and pS < 0.01) else "SPLIT")
    return dict(word=w, ABS=gA, ABS_chi2=cA, ABS_p=pA, SHAPE={g: gS[g] for g in OUTG}, SHAPE_chi2=cS, SHAPE_p=pS, anchor=a, both_fail=both)
def show(tag, r):
    P(f"  {tag} D-ABS  : " + " ".join(f"{g} {r['ABS'][g]['A']:.3f}+-{r['ABS'][g]['sigma']:.3f}({r['ABS'][g]['nsig']:+.2f}s){'' if r['ABS'][g]['pass_'] else '*'}" for g in GR)
      + f" | chi2 {r['ABS_chi2']:.1f}/{len(ALL)} p {r['ABS_p']:.3g}")
    P(f"  {tag} D-SHAPE: " + " ".join(f"{g} {r['SHAPE'][g]['A']:.3f}+-{r['SHAPE'][g]['sigma']:.3f}({r['SHAPE'][g]['nsig']:+.2f}s){'' if r['SHAPE'][g]['pass_'] else '*'}" for g in OUTG)
      + f" | chi2 {r['SHAPE_chi2']:.1f}/{len(OUTI)} p {r['SHAPE_p']:.3g} (anchor {r['anchor']:.3f}) -> {r['word']}")

MODELS = {}
for f in FOOTS:
    M = stack(f, "c", w_eq); MODELS[f] = M
    if MUT:
        Mm = M.copy(); Mm[GIDX["G1M"]] *= 10 ** -0.185; r = full(Mm, D1, C1); RES["grades"][f] = r; show(f"[{f}] MUTATE", r)
        continue
    P(f"\n================ [{f}]  model (Msun/pc^2) at Li's radii: " + " ".join(f"{R:.2f}:{m:.2f}" for R, m in zip(Rl, M)))
    r = full(M, D1, C1); show(f"[{f}] clean1", r)
    fr = {}
    for v in ("m", "p"): fr[f"variant {v}"] = full(stack(f, v, w_eq), D1, C1)["word"]
    fr["D_l^2 weights"] = full(stack(f, "c", w_dl), D1, C1)["word"]
    r["fragility"] = fr; P(f"  fragility words: {fr}")
    r2 = full(M, D2, C2); r["info_clean2"] = r2; show(f"[{f}] info clean2", r2)
    P(f"  HEADLINE data/model at 0.5-1.1 Mpc on Li's clean1: {r['ABS']['G1M']['A']:.3f} +- {r['ABS']['G1M']['sigma']:.3f} (D-ABS), "
      f"{r['SHAPE']['G1M']['A']:.3f} +- {r['SHAPE']['G1M']['sigma']:.3f} (D-SHAPE); KLG1 photo-z lenses {'1.217' if f == FOOTS[0] else '1.209'}")
    RES["grades"][f] = r
RES["info"]["model_clean1"] = {f: MODELS[f] for f in FOOTS}; RES["info"]["R"] = Rl; RES["info"]["data_clean1"] = D1
if MUT:
    ok = all(not RES["grades"][f]["ABS"]["G1M"]["pass_"] and not RES["grades"][f]["SHAPE"]["G1M"]["pass_"] for f in FOOTS)
    RES["checks"]["MUTATE"] = dict(pass_=ok); P(f"MUTATE (model x10^-0.185 at G1M fails that group on both forms, both footings): {'PASS' if ok else 'FAIL'}"); finish(0 if ok else 1)

# ---------------- K2, K3
cx, px = chi2(np.zeros_like(X1), X1, CX, ALL); k2 = px >= 0.01; RES["checks"]["K2"] = dict(chi2=cx, p=px, pass_=k2)
P(f"\nK2 clean1 cross shear vs zero: chi2 {cx:.1f}/{len(ALL)} p {px:.3g} -> {'PASS' if k2 else 'FAIL'}")
ix = np.where((RN_ >= 0.5) & (RN_ <= 1.1))[0]; Ci = np.linalg.inv(CN[np.ix_(ix, ix)]); one = np.ones(len(ix)); mu = float(one @ Ci @ DN[ix] / (one @ Ci @ one)); s = float(1 / math.sqrt(one @ Ci @ one))
k3 = mu / s >= 2.0; RES["checks"]["K3"] = dict(mean=mu, sigma=s, z=mu / s, pass_=bool(k3))
P(f"K3 Li's noisy-minus-spec Delta Sigma at 0.5-1.1 Mpc: {mu:+.3f} +- {s:.3f} Msun/pc^2 ({mu / s:+.2f} sigma) -> {'PASS' if k3 else 'FAIL'}")
ev = all(RES["checks"][k]["pass_"] for k in ("K1", "K2", "K3", "K4"))
P("")
for f in FOOTS:
    RES["words"][f] = RES["grades"][f]["word"] if ev else "NOT EVALUABLE"
    P(f"LIP1 WORD [{f}]: {RES['words'][f]}" + ("" if ev else f"   (would-be: {RES['grades'][f]['word']})"))
P(f"done [{time.time() - T0:.0f} s]. G11a's frozen word unchanged. Information only. Adopts nothing.")
finish(0)
