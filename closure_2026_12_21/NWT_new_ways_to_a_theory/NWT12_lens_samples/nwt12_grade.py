#!/usr/bin/env python3
"""NWT12 step 2 (CANDIDATES.md, committed alone first): samples K (KiDS-1000 isolated) and S (Li et al. 1-Mpc veto) on one
footing, each difference switched alone, then every allowed set. Reads cache/ (nwt12_build.py) and stored numbers only.
  nice -n 10 python3 -I -B nwt12_grade.py                     -> nwt12_grade.out / .json
  nice -n 10 python3 -I -B nwt12_grade.py --mutate agree|outer -> nwt12_grade_MUTATE_<m>.*, exits 1
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component. Adopts nothing."""
import argparse, itertools, json, math, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2 as CHI2
np.seterr(all="ignore")
MUT = (lambda p: (p.add_argument("--mutate", choices=["agree", "outer"]), p.parse_args().mutate)[1])(argparse.ArgumentParser())
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
jl = lambda *p: json.load(open(os.path.join(REPO, *p)))
LI = os.path.join(REPO, "_external_data", "li2026_wlrotation_zenodo_25262072", "unz", "wlrotation-data")
STEM = "nwt12_grade" + (f"_MUTATE_{MUT}" if MUT else ""); OUT = []; RES = dict(lane="NWT12", mutate=MUT, controls={}, singles={}, sets={}, words={}, info={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def ctl(name, ok, **k): RES["controls"][name] = dict(pass_=bool(ok), **k); P(f"  {name}: {'PASS' if ok else 'FAIL'} " + ", ".join(f"{a} {b}" for a, b in k.items()))
M = np.load(os.path.join(HERE, "cache", "models.npz")); M = {k: M[k] for k in M.files}; POP = np.load(os.path.join(HERE, "cache", "pop.npz")); POP = {k: POP[k] for k in POP.files}
EAUG = np.load(os.path.join(HERE, "cache", "aug.npz"))["E"]
FOOTS = ("canonical", "alt"); G = {"G100": (0.08, 0.13), "G200": (0.15, 0.25), "G300": (0.28, 0.45), "G1M": (0.50, 1.10), "G3M": (1.30, 2.70)}; GN = list(G)
RK = M["RR"]; COVK = M["COV"]; DK = M["dvec"].copy(); LN10 = math.log(10)
def li(rel):
    a = np.genfromtxt(os.path.join(LI, rel + ".csv"), delimiter=",", names=True); n = a.dtype.names
    return a[n[0]], a[n[1]], np.load(os.path.join(LI, rel + "_covariance.npy"))
RS, DS1, CS1 = li("lensing/combined/clean1_delta_sigma"); _, DS2, CS2 = li("lensing/combined/clean2_delta_sigma")
RN_, DN, CN = li("redshift_injection/delta_sigma_noisy_minus_spec"); _, Dn, Cn = li("redshift_injection/delta_sigma_noisy"); _, Dsp, Csp = li("redshift_injection/delta_sigma_spec")
gi = lambda R: {g: np.where((R >= lo) & (R <= hi))[0] for g, (lo, hi) in G.items()}
GS = gi(RS); GK1 = gi(RK); GK = {g: np.array([b * 15 + i for b in range(4) for i in v]) for g, v in GK1.items()}
ALLS = np.where((RS >= 0.08) & (RS <= 2.7))[0]; A1 = np.where(RK >= 0.08)[0]; ALLK = np.array([b * 15 + i for b in range(4) for i in A1])
# ---------------- sizes, each from a stored file
gpc = jl("closure_2026_12_10", "GPC1_g11a_pair_c", "gpc1.json"); ks2 = jl("closure_2026_12_03", "KSI2_where_the_gap_lives", "ksi2.json")
DM = gpc["sigma"]["median_offset"]                          # KiDS minus DESI, dex (about -0.067)
FSAT = 3879 / 27588; SHEAR = 0.018; ZERR = 0.010; ZRNG = dict(canonical=0.047, alt=0.046)
P("NWT12" + (f" MUTATE {MUT}" if MUT else "") + ". Information only; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")
P(f"sizes: MASS {DM:+.4f} dex; SAT c_F 0.013 -> {FSAT:.4f}; SHEAR {SHEAR}; ZERR {ZERR}; ZRANGE {ZRNG}")
zb = lambda p, r: float(np.average(POP[r + "_z"], weights=POP[r + "_dA"].astype(float) ** p))
PW = brentq(lambda p: zb(p, "r1") - 0.19413153197888858, -6, 6); z2 = zb(PW, "r2")
RES["info"]["WEIGHT"] = dict(p=PW, z1_equal=zb(0, "r1"), z2_equal=zb(0, "r2"), z2_weighted=z2, z2_published=0.21442)
P(f"WEIGHT: rebuilt mean z {zb(0, 'r1'):.4f} (published 0.1941) -> D_l^{PW:+.3f}; same p gives the 2-Mpc sample {z2:.4f} (published 0.2144, equal weights {zb(0, 'r2'):.4f}): {'held' if abs(z2 - 0.21442) <= 0.02 else 'REFUTED'}")
# ---------------- radius operators from the table grids
def op(src, R, avg):
    """matrix taking a profile on grid src (linear in ln R) to R, or to area-weighted means over log bins centred on R"""
    def lin(x):
        W = np.zeros((len(x), len(src))); l = np.log(src); j = np.clip(np.searchsorted(l, np.log(x)) - 1, 0, len(src) - 2); t = (np.log(x) - l[j]) / (l[j + 1] - l[j])
        W[np.arange(len(x)), j] = 1 - t; W[np.arange(len(x)), j + 1] = t; return W
    if not avg: return lin(R)
    h = 0.5 * np.median(np.diff(np.log(R))); u = np.linspace(-h, h, 41); return np.array([(lambda x: (x ** 2 / np.sum(x ** 2)) @ lin(x))(r * np.exp(u)) for r in R])
OPS = {(s, d, a): op(M[s], dict(K=RK, S=RS)[d], a) for s in ("RO", "RN") for d in "KS" for a in (False, True)}
def tab(name, grid, lg):
    T = M[name]; x = np.clip((np.asarray(lg, float) - grid[0]) / (grid[1] - grid[0]), 0, len(grid) - 1 - 1e-9); j = np.floor(x + 1e-9).astype(int); j = np.minimum(j, len(grid) - 2); t = (x - j)[:, None]
    return (1 - t) * T[j] + t * T[j + 1]
gasf = lambda l: 1 + 10 ** (-0.69 * l + 6.63)               # M_gal / M*, the record's formula
LS_ = np.linspace(6, 13, 7001); LGAL = LS_ + np.log10(gasf(LS_))
def hot(lg_unshifted): ls = np.interp(lg_unshifted, LGAL, LS_); return np.log10(1 + 0.5 / gasf(ls))
_m = {}
def modelS(X, on):
    """X: footing name or 'L'. on: the switches that touch S."""
    key = ("S", X, tuple(sorted(on & {"MASS", "WEIGHT", "CUT", "HOT", "RADII"})))
    if key in _m: return _m[key]
    r = "r2" if "CUT" in on else "r1"; lm = POP[r + "_lm"].astype(float) + (DM if "MASS" in on else 0.0); w = POP[r + "_dA"].astype(float) ** PW if "WEIGHT" in on else np.ones(len(lm)); w = w / w.sum()
    lg = lm + np.log10(gasf(lm)); av = "RADII" in on; oL, oH = OPS[("RO", "S", av)], OPS[("RN", "S", av)]
    if X != "L":
        lgs = lg + 0.095 + 0.15 * POP[r + "_q"] + (hot(lg) if "HOT" in on else 0.0)
        u, i = np.unique(np.round(lgs, 2), return_inverse=True); W = np.bincount(i, weights=w); u2, i2 = np.unique(np.round(lgs, 1), return_inverse=True); W2 = np.bincount(i2, weights=w)
        m = oL @ (W @ tab(f"B_{X}", M["LG"], u)) + 0.013 * (oH @ (W2 @ tab(f"BH_{X}", M["LGH"], u2)))
    else:
        zi = np.clip(np.round(POP[r + "_z"] / 0.05).astype(int) - 1, 0, 9); li_ = np.clip(np.round((lg - 8.4) / 0.02).astype(int), 0, len(M["LL"]) - 1)
        W = np.bincount(li_ * 10 + zi, weights=w, minlength=len(M["LL"]) * 10).reshape(-1, 10); u2, i2 = np.unique(np.round(lg, 1), return_inverse=True); W2 = np.bincount(i2, weights=w)
        m = oL @ np.einsum("lz,lzr->r", W, M["L"]) + oH @ (W2 @ (0.013 * tab("LH", M["LGH"], u2) + tab("L2", M["LGH"], u2)))
    _m[key] = m; return m
def modelK(X, on):
    key = ("K", X, tuple(sorted(on & {"NB", "SAT", "HOT", "RADII"})))
    if key in _m: return _m[key]
    av = "RADII" in on; oL, oH = OPS[("RO", "K", av)], OPS[("RN", "K", av)]; cF = FSAT if "SAT" in on else 0.013; out = []
    for b in range(4):
        w = M["Kh"][b]; HC = M["HC"]
        if X != "L":
            hh = hot(HC) if "HOT" in on else 0.0; med = np.array([M["Kmed"][b]]); lgm = med + 0.095 + 0.15 * M["Kfe"][b] + (hot(med) if "HOT" in on else 0.0)
            lens = lambda o, h: sum(o @ (w[t] @ tab(f"B_{X}", M["LG"], HC + 0.095 + 0.15 * t + h)) for t in (0, 1)); hst = lambda o, l: o @ tab(f"BH_{X}", M["LGH"], l)[0]
            o0, h0 = OPS[("RO", "K", False)], OPS[("RN", "K", False)]; lg0 = med + 0.095 + 0.15 * M["Kfe"][b]      # DEPARTURES D2: tables carry only the change
            m = M[f"K_base_{X}"][b] + lens(oL, hh) - lens(o0, 0.0) + cF * (M[f"K_host_{X}"][b] + hst(oH, lgm) - hst(h0, lg0))
            if "NB" in on: m = m + M[f"K_a1_{X}"][b]
        else:
            wt = w[0] + w[1]; z = np.clip(M["Kz"][b] / 0.05 - 1, 0, 8.999); j = int(z); t = z - j; L = (1 - t) * M["L"][:, j] + t * M["L"][:, j + 1]; x = np.clip((HC - 8.4) / 0.02, 0, len(L) - 1.001); k = x.astype(int); s = (x - k)[:, None]
            med = np.array([M["Kmed"][b]]); m = oL @ (wt @ ((1 - s) * L[k] + s * L[k + 1])) + oH @ (cF * tab("LH", M["LGH"], med)[0] + wt @ tab("L2", M["LGH"], HC))
        out.append(m)
    _m[key] = np.concatenate(out); return _m[key]
QL = np.kron(np.ones((4, 1)), op(RN_, np.maximum(RK, RN_[0]), False)); DLEAK = QL @ DN; CLEAK = QL @ CN @ QL.T
def dataK(X, on):
    d = DK.copy(); C = COVK + (EAUG if "COV" in on else 0.0)
    if "LEAK" in on: d = d - DLEAK; C = C + CLEAK
    s = np.ones(60)
    if "SHEAR" in on: s *= 10 ** -SHEAR
    if "ZERR" in on: s[GK["G1M"]] *= 10 ** -ZERR; s[GK["G3M"]] *= 10 ** -ZERR
    if "ZRANGE" in on: s[GK["G1M"]] *= 10 ** -ZRNG.get(X, 0.047)
    return d * s, C * np.outer(s, s)
def mixf(on):
    r = "r2" if "CUT" in on else "r1"; lm = POP[r + "_lm"] + (DM if "MASS" in on else 0.0); w = POP[r + "_dA"].astype(float) ** PW if "WEIGHT" in on else np.ones(len(lm))
    b = np.digitize(lm, [10.3, 10.6, 10.8]); return np.bincount(b, weights=w, minlength=4) / w.sum()
def amps(d, m, C, IX):
    W = np.zeros((5, len(d)))
    for k, g in enumerate(GN):
        ix = IX[g]; Ci = np.linalg.inv(C[np.ix_(ix, ix)]); v = Ci @ m[ix]; W[k, ix] = v / (m[ix] @ v)
    return W @ d, W @ C @ W.T
def c2(d, m, C, ix, h=1.0): r = d[ix] - m[ix]; return float(r @ np.linalg.solve(C[np.ix_(ix, ix)], r)) * h
def compare(X, on):
    on = frozenset(on); dK, CK = dataK(X, on); mK = modelK(X, on); mS = modelS(X, on); dS, CS = (DS2, CS2) if "CUT" in on else (DS1, CS1)
    if MUT:
        aS, _ = amps(DS1, modelS(X, frozenset()), CS1, GS); mb = modelK(X, frozenset())
        if MUT == "agree":
            dK = mb.copy()
            for k, g in enumerate(GN): dK[GK[g]] *= aS[k]
        else:
            for g in ("G1M", "G3M"): dK[GK[g]] *= 10 ** 0.6
    chiK = c2(dK, mK, CK, ALLK); aF, cF = amps(dK, mK, CK, GK); gK = bool(np.all(np.abs(aF - 1) <= 2 * np.sqrt(np.diag(cF))))
    if "MIX" in on:
        f = mixf(on); J = np.kron(f, np.eye(15)); aK, cK = amps(J @ dK, J @ mK, J @ CK @ J.T, GK1)
    else: aK, cK = aF, cF
    aS, cS = amps(dS, mS, CS, GS); chiS = c2(dS, mS, CS, ALLS, (64 - len(ALLS) - 2) / 63)
    o = dict(on=sorted(on), chiK=chiK, chiS=chiS, K_groups_pass=gK, AK=aK, AS=aS, sK=np.sqrt(np.diag(cK)), sS=np.sqrt(np.diag(cS)))
    if np.any(aK <= 0) or np.any(aS <= 0): return dict(o, D=[float("nan")] * 5, sD=[float("nan")] * 5, T=float("nan"), p=0.0, carries=False)
    D = np.log10(aK) - np.log10(aS); JK = np.diag(1 / (aK * LN10)); JS = np.diag(1 / (aS * LN10)); CD = JK @ cK @ JK + JS @ cS @ JS; sD = np.sqrt(np.diag(CD)); T = float(D @ np.linalg.solve(CD, D)); p = float(CHI2.sf(T, 5))
    return dict(o, D=D, sD=sD, T=T, p=p, carries=bool(abs(D[3]) <= 2 * sD[3] and abs(D[4]) <= 2 * sD[4] and p >= 0.01))
CAUSES = ["NB", "MASS", "MIX", "WEIGHT", "CUT", "LEAK", "SAT", "ZRANGE", "SHEAR", "ZERR", "HOT", "RADII", "COV"]
# ---------------- controls
if not MUT:
    P("\nControls")
    for f, ref, aug in (("canonical", 199.1117588282, 117.78858700935046), ("alt", 195.8266541520, None)):
        m = np.concatenate([M[f"K_base_{f}"][b] + M[f"K_a1_{f}"][b] + 0.013 * M[f"K_host_{f}"][b] for b in range(4)]); v = c2(DK, m, COVK, ALLK); mt = float(np.max(np.abs(modelK(f, frozenset({"NB"})) / m - 1)[ALLK]))
        ctl(f"C1 ISO1 chi2 [{f}]", abs(v / ref - 1) <= 1e-9 and mt <= 2e-3, chi2=f"{v:.10f}", table_vs_harness_max_rel=f"{mt:.1e}")
        ra = aug or gpc["cells"][f"base|{f}"]["B|AUG"]["chi2"]; va = c2(DK, m, COVK + EAUG, ALLK); ctl(f"C6 C-AUG chi2 [{f}]", abs(va - ra) <= 0.1, chi2=f"{va:.3f}", ref=f"{ra:.3f}")
        L1 = jl("closure_2026_12_16", "LIP1_li_isolated_profile_test", "lip1.json")["grades"][f]["ABS"]; a, _ = amps(DS1, modelS(f, frozenset()), CS1, GS); e = max(abs(a[k] - L1[g]["A"]) for k, g in enumerate(GN)); ctl(f"C2 LIP1 amplitudes [{f}]", e <= 1e-3, max_abs=f"{e:.1e}")
    l3 = np.array(jl("closure_2026_12_20", "LIP2_li_isolated_profile_lcdm", "lip2.json")["lines"]["L3"]["model"]); e = float(np.max(np.abs(modelS("L", frozenset()) / l3 - 1)[ALLS])); ctl("C3 LIP2 line L3", e <= 1e-2, max_rel=f"{e:.1e}")
    ctl("C4 rebuilt lens count", len(POP["r1_lm"]) == 265669, n=len(POP["r1_lm"]), n_2Mpc=len(POP["r2_lm"]))
    sv = DK.copy(); D0 = compare("canonical", ())["D"][3]; DK[GK["G1M"]] *= 10 ** 0.1; e = abs(compare("canonical", ())["D"][3] - D0 - 0.1); DK[:] = sv; ctl("C5 planted 0.1 dex at G1M", e <= 1e-6, err=f"{e:.1e}")
CTRL = all(v["pass_"] for v in RES["controls"].values())
# ---------------- singles, sets, words
def line(tag, r):
    P(f"  {tag:7s} D " + " ".join(f"{d:+.3f}({d / s:+.1f}s)" for d, s in zip(r["D"], r["sD"])) + f" | T {r['T']:6.1f} p {r['p']:.1e} {'CARRIES' if r['carries'] else '-'} | K logA G1M {math.log10(r['AK'][3]) if r['AK'][3] > 0 else float('nan'):+.3f} G3M {math.log10(r['AK'][4]) if r['AK'][4] > 0 else float('nan'):+.3f} chi2 {r['chiK']:.1f} | S logA G1M {math.log10(r['AS'][3]):+.3f} G3M {math.log10(r['AS'][4]):+.3f} chi2 {r['chiS']:.1f}")
ls = jl("closure_2026_12_16", "LSI1_spectroscopic_isolation_lensing", "lsi1_grade.json"); RES["info"]["LSI1_K3"] = {k: v for k, v in ls["checks"].items() if "K3" in k}
ix = np.where((RN_ >= 0.5) & (RN_ <= 1.1))[0]; Ci = np.linalg.inv(CN[np.ix_(ix, ix)]); s0 = 1 / math.sqrt(Ci.sum()); mu = float(Ci.sum(0) @ DN[ix] * s0 ** 2); dL = -1.05 + 0.70; sL = abs(dL) / 0.94
zL = (dL - mu) / math.hypot(sL, s0); RES["info"]["LEAK_vs_LSI1"] = dict(size=mu, size_err=s0, lsi1=dL, lsi1_err=sL, z=zL)
P(f"\nstored tests: LEAK size at 0.5-1.1 Mpc {mu:+.3f} +- {s0:.3f}; LSI1's twin on KiDS shear {dL:+.2f} +- {sL:.2f}; difference {zL:+.1f} sigma. KSI1's matched lenses: no gap, -0.026 / -0.029 +- 0.07, against +0.185 / +0.181: 3.0 sigma below. KSY1: -0.179 +- 0.026 dex round host-free lenses.")
AGAINST = {"SAT"} | ({"LEAK"} if True else set())           # KSI1's M speaks against both at 3 sigma (CANDIDATES section 4)
for X in FOOTS + ("L",):
    nm = "LCDM L3" if X == "L" else f"form B, {X}"; P(f"\n===== {nm}: D = log(A_K / A_S) at 0.1, 0.2, 0.35, 0.5-1.1, 1.3-2.7 Mpc"); S = {}
    use = [c for c in CAUSES if not (X == "L" and c in ("NB", "HOT"))]
    S["base"] = compare(X, ()); line("base", S["base"])
    for c in use: S[c] = compare(X, (c,)); line(c, S[c])
    RES["singles"][X] = S; one = [c for c in use if S[c]["carries"]]; good = []; n = 0
    for k in range(2, len(use) + 1):
        for cc in itertools.combinations(use, k):
            if "LEAK" in cc and "SAT" in cc: continue
            n += 1; q = compare(X, cc)
            if q["carries"]: good.append(q)
    mn = min((len(q["on"]) for q in good), default=0); small = [q for q in good if len(q["on"]) == mn]; clears = [q for q in good if q["chiK"] <= 73.68263852 and q["K_groups_pass"]]
    allin = max((q for q in good), key=lambda q: q["p"], default=None)
    P(f"  sets tried {n}; carrying {len(good)}; smallest size {mn}; of the carrying sets, K itself then passes its own line in {len(clears)}")
    for q in sorted(small, key=lambda q: -q["p"])[:12]: line("+".join(q["on"]), q)
    freq = {c: sum(c in q["on"] for q in good) / max(1, len(good)) for c in use}; P("  share of carrying sets holding each switch (0.50 = no preference): " + ", ".join(f"{c} {v:.2f}" for c, v in freq.items()))
    clean1 = [c for c in one if c not in AGAINST]
    w = "NO CONFLICT PLANTED" if S["base"]["carries"] else (f"ONE CAUSE FOUND ({', '.join(clean1)})" if clean1 else ("SEVERAL NEEDED" if (good or one) else "REAL CONFLICT"))
    if not CTRL: w = "NOT EVALUABLE"
    RES["words"][X] = w; RES["sets"][X] = dict(tried=n, carrying=len(good), min_size=mn, smallest=small, K_passes_own_line=len(clears), K_pass_examples=sorted(clears, key=lambda q: len(q["on"]))[:5], best=allin, freq=freq, singles_that_carry=one)
    P(f"  singles that carry: {one or 'none'}")
    P(f"NWT12 {'READING' if X == 'L' else 'WORD'} [{nm}]: {w}")
json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); code = 0
if MUT:
    ref = json.load(open(os.path.join(HERE, "nwt12_grade.json")))["words"]; ch = {f: ref[f] != RES["words"][f] for f in FOOTS}; P(f"\nMUTATE {MUT}: word changed {ch}"); code = 1
open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
