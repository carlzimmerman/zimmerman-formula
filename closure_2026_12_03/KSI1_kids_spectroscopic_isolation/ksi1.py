#!/usr/bin/env python3
"""KSI1 (FROZEN_CRITERIA.md, origin 825ec29243): does the KiDS 0.5-1.1 Mpc gap survive spectroscopic isolation?
W10 lenses matched (1 arcsec) to DESI DR1 bgs-groups v1.0 with spectroscopic z (Z_ASSIGNED_FLAG 0 or -1); sets M, C
(IS_SAT false), I (C and no spec-z neighbour with LOGMSTAR >= LOGMSTAR_lens - 1 within 3 Mpc and 1000 km/s), S_sat.
Data = B21 x (KSY1 staged ESD of the set / of W10); covariance = B21's scaled by the patch-jackknife noise ratio; model =
ISO1's build() with the set's mask and its own recount (ISO1's counting code, exec'd read-only). Words per footing on I.
  nice -n 17 python3 -I -B ksi1.py   -> ksi1.json / ksi1.out (+ ksi1_nb_{M,C,I}.npz)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
KSYD = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics")
DESI = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
T0 = time.time(); OUT = []
def P(s=""): s = str(s); OUT.append(s); print(s, flush=True)
RES = dict(lane="KSI1", criteria="825ec29243", checks={}, sets={}, readings={}, words={}, info={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "ksi1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "ksi1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True

# ---------------- 0. KSY1's staging checks
SJ = json.load(open(os.path.join(KSYD, "ksy1_stage.json")))
RES["checks"]["ksy1_stage"] = {k: SJ[k] for k in ("K1", "K2", "K3")}
st_ok = all(SJ[k]["pass_"] for k in ("K1", "K2", "K3"))
P(f"KSI1. KSY1 staging checks: K1 {SJ['K1']['pass_']}, K2 {SJ['K2']['pass_']} (exact {SJ['K2']['exact_max_rel']:.1e}, vs mean R {SJ['K2']['vs_meanR_max_rel']:.4f}), K3 {SJ['K3']['pass_']}"
  f" -> {'PASS' if st_ok else 'FAIL as frozen (see DEPARTURES)'}")
ok_all &= st_ok

# ---------------- 1. the DESI match
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); NL = len(ln["ra"])
d = fits.open(DESI, memmap=True)[1].data
gRA, gDE, gZ = (np.asarray(d[k], "f8") for k in ("RA", "DEC", "Z")); gZAF = np.asarray(d["Z_ASSIGNED_FLAG"]).astype(np.int64)
gSAT = np.asarray(d["IS_SAT"]).astype(bool); gLM = np.asarray(d["LOGMSTAR"], "f8"); gSPEC = np.isin(gZAF, (0, -1))
def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
XL = unitvec(ln["ra"], ln["dec"]); XG = unitvec(gRA, gDE); TG = cKDTree(XG)
ch1 = 2 * math.sin(math.radians(1.0 / 3600) / 2)
dd, gi = TG.query(XL, k=1, distance_upper_bound=ch1)
hit = np.isfinite(dd); gidx = np.where(hit, gi, -1)
from astropy.coordinates import SkyCoord, match_coordinates_sky
import astropy.units as u
i2, s2, _ = match_coordinates_sky(SkyCoord(ln["ra"] * u.deg, ln["dec"] * u.deg), SkyCoord(gRA * u.deg, gDE * u.deg))
hit2 = s2.arcsec < 1.0; g2 = np.where(hit2, i2, -1)
ka_m = bool(np.array_equal(gidx, g2)); ok_all &= ka_m
RES["checks"]["KA_match"] = dict(matched_kdtree=int(hit.sum()), matched_astropy=int(hit2.sum()), lens_by_lens_equal=ka_m, pass_=ka_m)
P(f"KA-match: W10 lenses within 1 arcsec of a bgs-groups galaxy: cKDTree {int(hit.sum()):,}, astropy {int(hit2.sum()):,}; lens by lens equal {ka_m} -> {'PASS' if ka_m else 'FAIL'}  [{time.time() - T0:.0f} s]")

# ---------------- 2. the sets
M = hit & np.where(hit, gSPEC[np.maximum(gidx, 0)], False)
C = M & ~np.where(M, gSAT[np.maximum(gidx, 0)], True); Ssat = M & np.where(M, gSAT[np.maximum(gidx, 0)], False)
c_kms = 2.998e5; H0 = 70.0
def DA(z):                                                   # physical angular-diameter distance, flat Om 0.3, h 0.7 (Mpc)
    zz = np.linspace(0, 1.0, 4096); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * c_kms / H0
    return np.interp(z, zz, chi) / (1 + np.asarray(z))
sidx = np.where(gSPEC)[0]; TS = cKDTree(XG[sidx])
iC = np.where(C)[0]; gC = gidx[iC]; zC = gZ[gC]; lmC = gLM[gC]; validC = lmC > 0
chord = 2 * np.sin(3.0 / DA(zC) / 2)
veto = np.zeros(len(iC), bool); npairs = 0
for a0 in range(0, len(iC), 2000):
    a1 = min(a0 + 2000, len(iC)); lists = TS.query_ball_point(XG[gC[a0:a1]], r=chord[a0:a1])
    for k, lst in enumerate(lists):
        if not lst: continue
        j = sidx[np.asarray(lst, np.int64)]; i = a0 + k
        j = j[j != gC[i]]; npairs += len(j)
        dv = np.abs(gZ[j] - zC[i]) * c_kms / (1 + zC[i])
        q = (dv <= 1000.0) & (gLM[j] > 0) & (gLM[j] >= lmC[i] - 1.0)
        veto[i] = bool(q.any())
I = np.zeros(NL, bool); I[iC[validC & ~veto]] = True
RES["sets"] = dict(W10=NL, matched_any=int(hit.sum()), M=int(M.sum()), C=int(C.sum()), S_sat=int(Ssat.sum()), I=int(I.sum()),
                   C_lens_logmstar_missing=int((~validC).sum()), C_vetoed=int(veto.sum()), neighbour_pairs_scanned=npairs)
P(f"sets: M {int(M.sum()):,} (spectroscopic z), C {int(C.sum()):,}, S_sat {int(Ssat.sum()):,}, I {int(I.sum()):,} "
  f"(C lenses with LOGMSTAR missing {int((~validC).sum()):,}; vetoed by a spec-z neighbour {int(veto.sum()):,})  [{time.time() - T0:.0f} s]")
del d

# ---------------- 3. recounts with ISO1's counting code (exec'd read-only up to its runs)
NBF = os.path.join(ISOD, "iso1_nb.py"); src = open(NBF).read(); cut = src.index("# ---------------- (b) known answer: host-free set")
NBNS = {"__file__": os.path.join(HERE, "_iso1_nb_exec.py"), "__name__": "iso1_nb_lib"}; _a = sys.argv; sys.argv = [NBF]
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], NBF, "exec"), NBNS)
sys.argv = _a
NB0 = np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"))
KEYS = ["grp", "Ng", "envh", "env", "RHO", "ME", "partners", "ex230", "ka4_230", "ex460", "ka4_460", "Pex230", "Pka4_230", "Pex460", "Pka4_460"]
o, _, _ = NBNS["count"](NBNS["lensset"](idx_lr=np.arange(NL))); REF = np.load(os.path.join(ISOD, "iso1_nb_iso.npz"))
ka_r = {k: bool(np.array_equal(o[k], REF[k])) for k in KEYS}; okr = all(ka_r.values()); ok_all &= okr; del o
RES["checks"]["KA_recount"] = dict(per_key=ka_r, pass_=okr)
P(f"KA-recount: ISO1's counting code through this wrapper on W10 reproduces iso1_nb_iso.npz key by key: {okr}  [{time.time() - T0:.0f} s]")
NBP = {}
for nm, msk in (("M", M), ("C", C), ("I", I)):
    idx = np.where(msk)[0]; o, s_, _ = NBNS["count"](NBNS["lensset"](idx_lr=idx))
    NBP[nm] = os.path.join(HERE, f"ksi1_nb_{nm}.npz"); np.savez_compressed(NBP[nm], I=idx, zb=NB0["zb"], mlim=NB0["mlim"], **o); del o
    P(f"  recount {nm}: {len(idx):,} lenses -> {os.path.basename(NBP[nm])}  [{time.time() - T0:.0f} s]")

# ---------------- 4. models (ISO1 build per set)
src = open(os.path.join(ISOD, "iso1_g11a.py")).read(); cut = src.index("OLD_NB = os.path.join(")
GI = {"__file__": os.path.join(ISOD, "iso1_g11a.py"), "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [GI["__file__"]]
exec(compile(src[:cut], GI["__file__"], "exec"), GI); sys.argv = _a
NSW = GI["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(NL, bool))
FOOTS, GROUPS, GIDX, ALLIDX, COV, dvec = NSW["FOOTS"], list(NSW["GROUPS"]), NSW["GIDX"], NSW["ALLIDX"], NSW["COV"], NSW["dvec"]
MODEL = {"W10": {f: NSW["corner_set"]("B", f, 3, "R6cX")[0]["CENTRAL"] for f in FOOTS}}
for nm, msk in (("M", M), ("C", C), ("I", I)):
    NSx = GI["build"](NBP[nm], msk); MODEL[nm] = {f: NSx["corner_set"]("B", f, 3, "R6cX")[0]["CENTRAL"] for f in FOOTS}; del NSx
    P(f"  model built for {nm}  [{time.time() - T0:.0f} s]")
def grade_cov(model, data, cov):
    out = {}; okg = True
    for g, ix in GIDX.items():
        Cg = cov[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ data[ix] / w); s = float(1 / math.sqrt(w))
        p = abs(A - 1) <= 2 * s; okg &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, pass_=bool(p), nsig=float((A - 1) / s))
    ix = ALLIDX; Cg = cov[np.ix_(ix, ix)]; r = data[ix] - model[ix]; c2 = float(r @ np.linalg.solve(Cg, r)); pv = float(CHI2.sf(c2, len(ix)))
    out["chi2"] = c2; out["n"] = len(ix); out["p"] = pv; out["chi2_pass"] = bool(pv >= 0.01); out["pass_"] = bool(okg and pv >= 0.01)
    return out
dka = 0.0; chi_iso = {"canonical": 199.1117588282, "alt": 195.8266541520}; okw = True
for f in FOOTS:
    g1 = grade_cov(MODEL["W10"][f], dvec, COV); g0 = NSW["grade"](MODEL["W10"][f])
    dka = max(dka, max(abs(g1[g]["A"] - g0[g]["A"]) for g in GROUPS), abs(g1["chi2"] - g0["chi2"]) / g0["chi2"])
    okw &= abs(g1["chi2"] / chi_iso[f] - 1) <= 1e-9
RES["checks"]["KA_grade"] = dict(max_diff=dka, pass_=bool(dka <= 1e-12)); RES["checks"]["KA_W10"] = dict(pass_=bool(okw)); ok_all &= (dka <= 1e-12) and okw
P(f"KA-grade: re-implemented grade vs KRR1's grade max diff {dka:.1e} -> {'PASS' if dka <= 1e-12 else 'FAIL'}; KA-W10 ISO1 chi2 reproduced: {okw}")

# ---------------- 5. the re-measured profiles (KSY1's staged sums)
SZ = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); WG, WW, PAT, K = SZ["WGt"], SZ["WW"], SZ["patch"], float(SZ["KG2SUN"])
EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; lmS = ln["logM"]; BIN = np.full(NL, -1)
for b in range(4): BIN[(lmS >= EDG[b]) & (lmS < EDG[b + 1])] = b
def esd(mask):
    out = np.zeros((4, 15))
    for b in range(4):
        sel = mask & (BIN == b); out[b] = WG[sel].sum(0) / WW[sel].sum(0) * K
    return out.reshape(60)
def jk(mask, fn):
    pats = np.unique(PAT[mask]); reps = np.array([fn(mask & (PAT != p)) for p in pats]); n = len(pats)
    return reps, math.sqrt(1.0) * np.sqrt((n - 1) / n * ((reps - reps.mean(0)) ** 2).sum(0)), pats
ALL = np.ones(NL, bool); E_W10 = esd(ALL); _, sW10, _ = jk(ALL, esd)
def data_cov(mask):
    E = esd(mask); _, sS, _ = jk(mask, esd); s = sS / sW10; return dvec * E / E_W10, COV * np.outer(s, s), E
# ---------------- 6. readings, per footing
DS = {nm: data_cov(msk) for nm, msk in (("M", M), ("C", C), ("I", I))}
UNION = np.unique(PAT[M]); P(f"patches holding matched lenses: {len(UNION)} of 50")
def la(gd, g):                                               # DEPARTURES D3: log A undefined for A <= 0
    A = gd[g]["A"]; return math.log10(A) if A > 0 else float("nan")
def fa(gd, g):
    return f"{gd[g]['logA']:+.3f}" if gd[g]["logA"] is not None else f"A={gd[g]['A']:+.3f}"
def delta_jk(setA, setB, modelA, modelB, covA, covB, f):
    vals = []
    for p in UNION:
        keep = PAT != p; EW = esd(ALL & keep)
        dA = dvec * esd(setA & keep) / EW; dB = dvec * esd(setB & keep) / EW
        gA_, gB_ = grade_cov(modelA, dA, covA), grade_cov(modelB, dB, covB)
        vals.append([la(gA_, g) - la(gB_, g) for g in ("G1M", "G3M")] + [gA_[g]["A"] - gB_[g]["A"] for g in ("G1M", "G3M")])
    v = np.array(vals); n = len(v); return np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))   # [log G1M, log G3M, lin G1M, lin G3M]; nan if any A <= 0
rng = np.random.default_rng(20261204); NUL = np.zeros(NL, bool); NUL[rng.choice(np.where(M)[0], int(I.sum()), replace=False)] = True
DS["null"] = data_cov(NUL)
for f in FOOTS:
    gr = {nm: grade_cov(MODEL[nm][f], DS[nm][0], DS[nm][1]) for nm in ("M", "C", "I")}
    gr["null"] = grade_cov(MODEL["M"][f], DS["null"][0], DS["null"][1])
    dI = {g: la(gr["I"], g) - la(gr["M"], g) for g in ("G1M", "G3M")}; dC = {g: la(gr["C"], g) - la(gr["M"], g) for g in ("G1M", "G3M")}
    lI = {g: gr["I"][g]["A"] - gr["M"][g]["A"] for g in ("G1M", "G3M")}; lC = {g: gr["C"][g]["A"] - gr["M"][g]["A"] for g in ("G1M", "G3M")}
    dN = la(gr["null"], "G1M") - la(gr["M"], "G1M")
    sI = delta_jk(I, M, MODEL["I"][f], MODEL["M"][f], DS["I"][1], DS["M"][1], f); sC = delta_jk(C, M, MODEL["C"][f], MODEL["M"][f], DS["C"][1], DS["M"][1], f)
    sN = delta_jk(NUL, M, MODEL["M"][f], MODEL["M"][f], DS["null"][1], DS["M"][1], f)
    okn = abs(dN) <= 3 * sN[0]; ok_all &= okn
    RES["checks"][f"null|{f}"] = dict(delta=dN, sigma=float(sN[0]), pass_=bool(okn))
    RES["readings"][f] = {nm: {g: dict(logA=gr[nm][g]["logA"], nsig=gr[nm][g]["nsig"], pass_=gr[nm][g]["pass_"]) for g in GROUPS} | dict(chi2=gr[nm]["chi2"], p=gr[nm]["p"], pass_=gr[nm]["pass_"]) for nm in gr}
    RES["readings"][f]["Delta_I"] = dict(G1M=dI["G1M"], G3M=dI["G3M"], sigma_G1M=float(sI[0]), sigma_G3M=float(sI[1]), lin_G1M=lI["G1M"], lin_G3M=lI["G3M"], sigma_lin_G1M=float(sI[2]), sigma_lin_G3M=float(sI[3]))
    RES["readings"][f]["Delta_C"] = dict(G1M=dC["G1M"], G3M=dC["G3M"], sigma_G1M=float(sC[0]), sigma_G3M=float(sC[1]), lin_G1M=lC["G1M"], lin_G3M=lC["G3M"], sigma_lin_G1M=float(sC[2]), sigma_lin_G3M=float(sC[3]))
    for nm in ("M", "C", "I", "null"):
        g = gr[nm]; P(f"[{f}] {nm}: " + " ".join(f"{gg} {fa(g, gg)}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
                     + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASSES' if g['pass_'] else 'FAILS'}")
    P(f"[{f}] Delta_I log A: G1M {dI['G1M']:+.4f} +- {sI[0]:.4f}, G3M {dI['G3M']:+.4f} +- {sI[1]:.4f}; linear A_I - A_M: G1M {lI['G1M']:+.4f} +- {sI[2]:.4f}, G3M {lI['G3M']:+.4f} +- {sI[3]:.4f}")
    P(f"[{f}] Delta_C log A: G1M {dC['G1M']:+.4f} +- {sC[0]:.4f}, G3M {dC['G3M']:+.4f} +- {sC[1]:.4f}; linear: G1M {lC['G1M']:+.4f} +- {sC[2]:.4f}, G3M {lC['G3M']:+.4f} +- {sC[3]:.4f}; null Delta {dN:+.4f} +- {sN[0]:.4f} -> {'PASS' if okn else 'FAIL'}")
    dW, sW = (dI["G1M"], sI[0]) if math.isfinite(dI["G1M"]) and math.isfinite(sI[0]) else (lI["G1M"], sI[2])   # D3: linear A if log A undefined
    if int(I.sum()) < 5000 or (math.isfinite(dI["G1M"]) and 2 * sI[0] >= 0.185): w = "NO POWER"
    elif gr["I"]["G1M"]["pass_"] and dW < -2 * sW: w = "SPECTROSCOPIC ISOLATION CLOSES THE 0.5-1.1 Mpc GAP"
    elif dW < -2 * sW: w = "LEAKAGE CARRIES PART OF THE GAP"
    else: w = "THE GAP SURVIVES SPECTROSCOPIC ISOLATION"
    RES["words"][f] = w; P(f"WORD [{f}]: {w}  [{time.time() - T0:.0f} s]")
# ---------------- 7. bite (data only): satellites carry more 0.5-1.1 Mpc signal than M
g1 = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.50 <= NSW["RR"][i] <= 1.10])
def pooled(mask):
    num = sum(WG[mask & (BIN == b)][:, [i for i in range(15) if 0.50 <= NSW["RR"][i] <= 1.10]].sum() for b in range(4))
    den = sum(WW[mask & (BIN == b)][:, [i for i in range(15) if 0.50 <= NSW["RR"][i] <= 1.10]].sum() for b in range(4)); return num / den
rb = pooled(Ssat) / pooled(M); reps = np.array([pooled(Ssat & (PAT != p)) / pooled(M & (PAT != p)) for p in UNION]); n = len(reps)
sb = float(np.sqrt((n - 1) / n * ((reps - reps.mean()) ** 2).sum())); zb = (rb - 1) / sb
okb = int(Ssat.sum()) >= 1000 and zb >= 3; ok_all &= okb
RES["checks"]["bite"] = dict(ratio=float(rb), sigma=sb, z=float(zb), n_sat=int(Ssat.sum()), pass_=bool(okb))
P(f"bite: satellites / M pooled 0.5-1.1 Mpc ESD ratio {rb:.3f} +- {sb:.3f} ({zb:+.1f} sigma; {int(Ssat.sum()):,} satellites) -> {'PASS' if okb else 'FAIL'}")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {f: "NO VERDICT" for f in FOOTS}
    P("A check failed as frozen: NO VERDICT on the words above (see DEPARTURES)."); finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
