#!/usr/bin/env python3
"""RAW11 grade (FROZEN_CRITERIA.md sections 3-6, DEPARTURES.md): G11a from our own raw stack, every data cell x every
model cell, GRADE-S (shape) and GRADE-A (absolute), G11c from raw on the same data cells, the per-assumption table,
the words per footing, and the controls K-model2, K-G11c, K-m, K-plant, K-plant-exact, K-mutant, K-cross, K-rot.
Reads raw/raw11_stage_{K1000,LEGACY}.npz and raw/raw11_models.npz. Runs once.
  nice -n 17 python3 -I -B raw11_grade.py     -> raw11_grade.out / .json
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing; changes no gate word."""
import os, sys, json, math, time, io, contextlib, itertools
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RAW = os.path.join(HERE, "raw"); DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); B21 = os.path.join(DATA, "brouwer2021_rar")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="RAW11", stage="grade", checks={}, words={}, table={}, info={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, "raw11_grade.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))
    open(os.path.join(HERE, "raw11_grade.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
FOOTS = ("canonical", "alt"); NPATCH = 200
MD = np.load(os.path.join(RAW, "raw11_models.npz"))
RR = MD["RR"]; GV, FHV, DAV, DIV, CFV = (list(MD[k]) for k in ("GV", "FHV", "DAV", "DIV", "CFV"))
BASE, A1, HOST = MD["BASE"], MD["A1"], MD["HOST"]
GROUPS = {"G100": (0.08, 0.13), "G200": (0.15, 0.25), "G300": (0.28, 0.45), "G1M": (0.50, 1.10), "G3M": (1.30, 2.70)}
def flat(il): return np.array([b * 15 + i for b in range(4) for i in il])
GIDX = {g: flat([i for i in range(15) if lo <= RR[i] <= hi]) for g, (lo, hi) in GROUPS.items()}
ALLIDX = flat([i for i in range(15) if RR[i] >= 0.08])
INNER = [np.array([b * 15 + i for i in range(15) if 0.08 <= RR[i] <= 0.45]) for b in range(4)]
NG = len(ALLIDX)
def hart(p): return (NPATCH - p - 2) / (NPATCH - 1)

# ---------------- the grader (KRR1's grade, generalised: covariance, Hartlap, dof)
def grade(model, d, C, hartlap=True, dof=None):
    out = {}; ok = True
    for g, ix in GIDX.items():
        Ci = np.linalg.inv(C[np.ix_(ix, ix)]) * (hart(len(ix)) if hartlap else 1.0); m = model[ix]; w = m @ Ci @ m
        A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w)); p = abs(A - 1) <= 2 * s; ok &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else float("nan"), nsig=float((A - 1) / s), pass_=bool(p))
    ix = ALLIDX; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(C[np.ix_(ix, ix)], r)) * (hart(len(ix)) if hartlap else 1.0)
    n = len(ix) if dof is None else dof; pv = float(CHI2.sf(c2, n))
    out.update(chi2=c2, n=n, p=pv, chi2_pass=bool(pv >= 0.01), pass_=bool(ok and pv >= 0.01)); return out
def levels(model, d, C):
    lam = np.ones(60)
    for b in range(4):
        ix = INNER[b]; Ci = np.linalg.inv(C[np.ix_(ix, ix)]); m = model[ix]; lam[b * 15:(b + 1) * 15] = float(m @ Ci @ d[ix]) / float(m @ Ci @ m)
    return lam
def grade_S(model, d, C, Cform="frozen", reps=None):
    lam = levels(model, d, C); dn = d / lam
    if Cform == "frozen": Cn = C / np.outer(lam, lam)
    else:                                          # D3 information form: jackknife of the lambda-normalised replicates
        dr = np.array([r / levels(model, r, C) for r in reps]); mu = dr.mean(0); Cn = (NPATCH - 1) / NPATCH * (dr - mu).T @ (dr - mu)
    g = grade(model, dn, Cn, dof=NG - 4); g["lambda"] = [float(lam[b * 15]) for b in range(4)]; return g
def show(tag, g):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}" + (f" | lambda {', '.join(f'{x:.3f}' for x in g['lambda'])}" if "lambda" in g else ""))

# ---------------- K-model2: this grader with B21's data and covariance reproduces fbr1_g11a_audit.json (no Hartlap, 48 dof)
D_, E_ = [], []
for i in (1, 2, 3, 4):
    a = np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt")); D_.append(a[:, 1] / a[:, 4])
dB21 = np.array(D_).reshape(60)
cv = np.loadtxt(os.path.join(B21, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt"))
COVB = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60); CORRB = COVB / np.sqrt(np.outer(np.diag(COVB), np.diag(COVB)))
AJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9", "fbr1_g11a_audit.json")))
okm = True; RES["checks"]["K-model2"] = {}
for f in FOOTS:
    g = grade(MD[f"{f}__c__CENTRAL"], dB21, COVB, hartlap=False); ref = AJ["regrade"][f"R6cX|{f}"]["CENTRAL"]
    rel = abs(g["chi2"] / ref["chi2"] - 1); dl = max(abs(g[k]["logA"] - ref[k]["logA"]) for k in GROUPS); okf = rel <= 1e-9 and dl <= 1e-9; okm &= okf
    RES["checks"]["K-model2"][f] = dict(chi2=g["chi2"], ref=ref["chi2"], rel=rel, max_dlogA=dl, pass_=bool(okf))
    P(f"K-model2 [{f}] grader on B21 data: chi2 {g['chi2']:.10f} vs {ref['chi2']:.10f} (rel {rel:.1e}), G1M logA {g['G1M']['logA']:+.4f}, max dlogA {dl:.1e} -> {'PASS' if okf else 'FAIL'}")

# ---------------- G11c machinery (V3W W3 D1, read-only through F2's sections 1 and 4)
REB = os.path.join(REPO, "rebuild_2026_10_22"); F2SRC = os.path.join(REB, "F2_outer_lensing", "f2_outer_lensing.py"); TF = open(F2SRC).read()
s1 = TF[:TF.index("# ============================================================================ 2. K0")]
s4 = TF[TF.index("# ============================================================================ 4. lens inventory"):TF.index("# ============================================================================ 5. Track A")]
NF = {"__file__": F2SRC, "__name__": "f2_ro"}; _a = sys.argv; sys.argv = [F2SRC]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s1 + "\n" + s4, F2SRC, "exec"), NF)
sys.argv = _a
H_NAT = 0.679; CENTRAL0 = dict(h=H_NAT, dMs=0.0, dcold=0.0, fhot=0.5, ye="zero", pz=1.0)
SELP = NF["sel_of"](NF["IDX_PRIM"])
Rn0, _, FN = NF["data_native"](H_NAT)
G11M = {}
for f in FOOTS:
    G11M[f] = {"L": NF["stack_model"](f, Rn0, CENTRAL0).ravel()}
    for nm, cfg in (("Ms-0.2", dict(CENTRAL0, dMs=-0.2)), ("Ms+0.2", dict(CENTRAL0, dMs=0.2)), ("cold-0.2", dict(CENTRAL0, dcold=-0.2)), ("cold+0.2", dict(CENTRAL0, dcold=0.2))):
        G11M[f][nm] = NF["stack_model"](f, Rn0, cfg).ravel()
def gls(y, m, Cm):
    Ci = np.linalg.inv(Cm); F = float(m @ Ci @ m); A = float(m @ Ci @ y) / F; r = y - A * m; x2 = float(r @ Ci @ r); n = len(y)
    s = 1 / math.sqrt(F); sc = max(1.0, math.sqrt(x2 / (n - 1))); return A, s * sc
def g11c(f, Y, C, hartlap=True):
    _, Yn, fn = NF["data_native"](H_NAT, Ydata=np.asarray(Y).reshape(4, 15)); y = Yn.ravel()[SELP]; Cm = (C * fn * fn)[np.ix_(SELP, SELP)] / (hart(len(SELP)) if hartlap else 1.0)
    A, s = gls(y, G11M[f]["L"][SELP], Cm); sysA = {k: gls(y, G11M[f][k][SELP], Cm)[0] for k in ("Ms-0.2", "Ms+0.2", "cold-0.2", "cold+0.2")}
    ss = math.sqrt((0.5 * (sysA["Ms+0.2"] - sysA["Ms-0.2"])) ** 2 + (0.5 * (sysA["cold+0.2"] - sysA["cold-0.2"])) ** 2); st = math.sqrt(s ** 2 + ss ** 2)
    return dict(A=A, s_stat=s, s_sys=ss, s_tot=st, z=(A - 1) / st, pass_=bool(abs(A - 1) <= 2 * st))
okc = True; RES["checks"]["K-G11c"] = {}
for f, ref in (("canonical", 1.1290), ("alt", 1.0347)):
    r = g11c(f, NF["Y"], NF["C"], hartlap=False); okf = abs(r["A"] - ref) <= 1e-4; okc &= okf
    RES["checks"]["K-G11c"][f] = dict(A=r["A"], ref=ref, pass_=bool(okf)); P(f"K-G11c [{f}] V3W statistic on B21 data: A {r['A']:.4f} vs {ref} -> {'PASS' if okf else 'FAIL'}")

# ---------------- staged sums -> data cells, with 200-patch jackknife replicates
def load_stage(label):
    S = np.load(os.path.join(RAW, f"raw11_stage_{label}.npz")); V = [str(x) for x in S["VARS"]]
    lb, rb, lp, rp = S["lbin"], S["rbin"], S["patch"], S["rpatch"]; KG = float(S["KG2SUN"])
    def grp(arr, bins, patches):                      # (keys, N, 15) -> (keys, 4, NPATCH, 15)
        ok = bins >= 0; idx = bins[ok] * NPATCH + patches[ok]; out = np.zeros((arr.shape[0], 4 * NPATCH, 15))
        for k in range(arr.shape[0]):
            for j in range(15): out[k, :, j] = np.bincount(idx, weights=arr[k][ok][:, j], minlength=4 * NPATCH)
        return out.reshape(arr.shape[0], 4, NPATCH, 15)
    SL = {v: grp(S["L"][i], lb, lp) for i, v in enumerate(V)}; SR = {v: grp(S["Rn"][i], rb, rp) for i, v in enumerate(V)}
    NLp = np.bincount((lb[lb >= 0] * NPATCH + lp[lb >= 0]), minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    NRp = np.bincount((rb * NPATCH + rp), minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    hl = np.stack([NLp[:, :NPATCH // 2].sum(1), NLp[:, NPATCH // 2:].sum(1)], 1); hr = np.stack([NRp[:, :NPATCH // 2].sum(1), NRp[:, NPATCH // 2:].sum(1)], 1)
    fac = (hl / hl.sum(1, keepdims=True)) / (hr / hr.sum(1, keepdims=True))          # D8 (review R4): random weight per (bin, hemisphere)
    fp = np.concatenate([np.repeat(fac[:, :1], NPATCH // 2, 1), np.repeat(fac[:, 1:], NPATCH // 2, 1)], 1)   # (4, NPATCH)
    SR = {v: x * fp[None, :, :, None] for v, x in SR.items()}; NRp = NRp * fp
    CONg = grp(S["CON"], lb, lp); WWc = SL["A|0.2|pt|none"][2]
    P(f"  [{label}] randoms N/S fractions per bin {np.round(hr[:, 0] / hr.sum(1), 3).tolist()} vs lenses {np.round(hl[:, 0] / hl.sum(1), 3).tolist()}; reweighted (D8)")
    return dict(V=V, SL=SL, SR=SR, NLp=NLp, NRp=NRp, KG=KG, CON=CONg, WWc=WWc, S=S)
def reps_of(Sx, w4):                                   # Sx (..., 4, NPATCH, 15) -> (NPATCH + 1, ..., 4, 15): full first, then leave-one-out
    tot = Sx.sum(-2); loo = tot[..., None, :] - Sx
    return np.concatenate([tot[None], np.moveaxis(loo, -2, 0)], 0)
def cell_reps(ST, v, rand, boost, comp=0):
    L = reps_of(ST["SL"][v], None); R = reps_of(ST["SR"][v], None)          # (201, keys, 4, 15)
    nl = np.concatenate([ST["NLp"].sum(1)[None], (ST["NLp"].sum(1)[:, None] - ST["NLp"]).T[:, :]], 0)[:, :, None]
    nr = np.concatenate([ST["NRp"].sum(1)[None], (ST["NRp"].sum(1)[:, None] - ST["NRp"]).T[:, :]], 0)[:, :, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        eL = L[:, comp] / L[:, 2] * ST["KG"]; eR = R[:, comp] / R[:, 2] * ST["KG"]; B = (L[:, 2] / nl) / (R[:, 2] / nr)
    d = (B if boost else 1.0) * eL - (eR if rand else 0.0)
    return np.nan_to_num(d.reshape(NPATCH + 1, 60))
def jk_cov(reps):
    x = reps[1:]; mu = x.mean(0); return (NPATCH - 1) / NPATCH * (x - mu).T @ (x - mu)
DZ, SC, AD = (0.1, 0.2, 0.3), ("pt", "pdf"), ("none", "tile")
DCELLS = ([dict(zs="A", dz=b, sc=c, ad=e, rand=r, boost=bo) for b in DZ for c in SC for e in AD for r in (True, False) for bo in (True, False)]
          + [dict(zs=a, dz=0.2, sc="pt", ad="none", rand=r, boost=bo) for a in ("P", "M") for r in (True, False) for bo in (True, False)])   # D5: 56 cells
def vname(c): return f"{c['zs']}|{c['dz']}|{c['sc']}|{c['ad']}"
CENT_D = dict(zs="A", dz=0.2, sc="pt", ad="none", rand=True, boost=True)
def dlabel(c): return ",".join(f"{k}={c[k]}" for k in c if c[k] != CENT_D.get(k)) or "CENTRAL-D"
MCELLS = [(ig, ih, ia, ii, a1, ic) for ig in range(3) for ih in range(2) for ia in range(4) for ii in range(3) for a1 in (1, 0) for ic in range(3)]
CENT_M = (1, 0, 2, 1, 1, 1)
def mvec(fi, mc):
    ig, ih, ia, ii, a1, ic = mc; return (BASE[fi, ig, ih, ia, ii] + a1 * A1[fi, ig, ih, ia, ii] + CFV[ic] * HOST[fi, ig, ih, ia, ii]).reshape(60)
def mlabel(mc):
    ig, ih, ia, ii, a1, ic = mc; parts = []
    if ig != 1: parts.append(f"gas x{GV[ig]}")
    if ih != 0: parts.append(f"f_hot {FHV[ih]}")
    if ia != 2: parts.append(f"d_all {DAV[ia]:+.3f}")
    if ii != 1: parts.append(f"d_imf {DIV[ii]}")
    if a1 != 1: parts.append("a1 off")
    if ic != 1: parts.append(f"c_F {CFV[ic]}")
    return ", ".join(parts) or "CENTRAL-M"
for f in FOOTS:
    fi = FOOTS.index(f); d = float(np.max(np.abs(mvec(fi, CENT_M) / MD[f"{f}__c__CENTRAL"] - 1)))
    P(f"model cell CENTRAL-M vs corner CENTRAL [{f}]: max rel {d:.1e}")
    if d > 1e-12: P("model assembly mismatch: NO VERDICT"); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)
CATS = {}
for lab in ("K1000", "LEGACY"):
    CATS[lab] = load_stage(lab); P(f"stage {lab} loaded: variants {len(CATS[lab]['V'])}; lenses per bin {CATS[lab]['NLp'].sum(1).astype(int).tolist()}  [{time.time() - T0:.0f} s]")

# ---------------- controls on the data
ST = CATS["K1000"]; reps_c = cell_reps(ST, vname(CENT_D), True, True); C_c = jk_cov(reps_c); d_c = reps_c[0]
# K-m
okmm = True
for f in FOOTS:
    m0 = mvec(FOOTS.index(f), CENT_M); g0 = grade_S(m0, d_c, C_c); g4 = grade_S(m0, d_c / 0.96, C_c / 0.96 ** 2)
    dm = max(abs(g0[k]["logA"] - g4[k]["logA"]) for k in GROUPS) + abs(g0["chi2"] - g4["chi2"]); okmm &= dm <= 1e-10
RES["checks"]["K-m"] = dict(max_diff=float(dm), pass_=bool(okmm)); P(f"K-m: GRADE-S with m = 0 and m = -0.04 identical to {dm:.1e} -> {'PASS' if okmm else 'FAIL'}")
# K-cross, K-rot
xr = cell_reps(ST, vname(CENT_D), True, True, comp=1); Cx = jk_cov(xr); ix = ALLIDX
c2x = float(xr[0][ix] @ np.linalg.solve(Cx[np.ix_(ix, ix)], xr[0][ix])) * hart(len(ix)); px = float(CHI2.sf(c2x, len(ix)))
RES["checks"]["K-cross"] = dict(chi2=c2x, p=px, pass_=bool(px >= 0.01)); P(f"K-cross: chi2 {c2x:.1f}/{len(ix)} p {px:.3f} -> {'PASS' if px >= 0.01 else 'FAIL'}")
def con_reps(j):
    num = reps_of(ST["CON"][j], None); den = reps_of(ST["WWc"], None)
    with np.errstate(divide="ignore", invalid="ignore"): return np.nan_to_num((num / den * ST["KG"]).reshape(NPATCH + 1, 60))
rr_ = con_reps(0); Cr = jk_cov(rr_); c2r = float(rr_[0][ix] @ np.linalg.solve(Cr[np.ix_(ix, ix)], rr_[0][ix])) * hart(len(ix)); pr_ = float(CHI2.sf(c2r, len(ix)))
RES["checks"]["K-rot"] = dict(chi2=c2r, p=pr_, pass_=bool(pr_ >= 0.01)); P(f"K-rot: rotated ellipticities, chi2 against zero {c2r:.1f}/{len(ix)} p {pr_:.3f} -> {'PASS' if pr_ >= 0.01 else 'FAIL'}")
# K-plant, K-plant-exact, K-mutant (each footing's own plant)
okp = True; RES["checks"]["K-plant"] = {}; MUTREACH = {}
for j, f in enumerate(FOOTS):
    fi = FOOTS.index(f); m0 = MD[f"{f}__c__CENTRAL"]
    pr = con_reps(1 + j); Cp = jk_cov(pr); gp1 = grade_S(m0, pr[0], Cp); ex = con_reps(5 + j)[0]
    # D9 (review R7): calibration twin. 400 draws = the noise-free injected profile + Gaussian noise from the plant's jackknife covariance
    rngp = np.random.default_rng(20261209 + j); Lc = np.linalg.cholesky(Cp + 1e-12 * np.eye(60) * np.mean(np.diag(Cp)))
    draws = ex[None, :] + rngp.standard_normal((400, 60)) @ Lc.T
    mutd = ex * np.where((RR >= 0.5) & (RR <= 1.1), 10 ** 0.142, 1.0)[None, :].repeat(4, 0).reshape(60)
    fr_p = float(np.mean([grade_S(m0, x, Cp)["pass_"] for x in draws])); fr_m = float(np.mean([not grade_S(m0, mutd + (x - ex), Cp)["pass_"] for x in draws]))
    gp = dict(gp1, pass_=bool(fr_p >= 0.70), twin_pass_rate=fr_p, single_realisation_pass=gp1["pass_"])
    dev = float(np.max(np.abs(ex[ALLIDX] - m0[ALLIDX]) / np.maximum(np.abs(m0[ALLIDX]), 0.05 / 0.03)))   # D4: 3 % or 0.05 Msun/pc^2
    mr = con_reps(3 + j); Cm_ = jk_cov(mr); gm = grade_S(m0, mr[0], Cm_)
    ok3 = gp["pass_"] and dev <= 0.03 and fr_m >= 0.90; okp &= ok3
    reach = [mlabel(mc) for mc in MCELLS if grade_S(mvec(fi, mc), mr[0], Cm_)["pass_"]]; MUTREACH[f] = reach
    RES["checks"]["K-plant"][f] = dict(plant=gp, exact_max_dev=dev, mutant=gm, mutant_twin_fail_rate=fr_m, mutant_reach_cells=reach, pass_=bool(ok3))
    show(f"K-plant [{f}] planted CENTRAL-M", gp); P(f"  K-plant-exact [{f}] noise-free injected vs model at R >= 0.08: max dev {dev:.4f} (<= 0.03)")
    show(f"K-mutant [{f}] planted gap x10^0.142 at 0.5-1.1 Mpc", gm)
    P(f"  -> K-plant twin pass rate {fr_p:.3f} (>= 0.70) {'PASS' if gp['pass_'] else 'FAIL'} [single injected realisation: {'passes' if gp1['pass_'] else 'fails'}], K-plant-exact {'PASS' if dev <= 0.03 else 'FAIL'}, "
      f"K-mutant twin fail rate {fr_m:.3f} (>= 0.90) {'PASS' if fr_m >= 0.90 else 'FAIL'} [single injected realisation: {'fails' if not gm['pass_'] else 'passes'}]; "
      f"information: model cells that rescue the mutant: {len(reach)} of {len(MCELLS)}" + (f" (e.g. {reach[0]})" if reach else ""))
for lab in ("K1000", "LEGACY"):
    js = json.load(open(os.path.join(HERE, f"raw11_stage_{lab}.json"))); RES["checks"][f"K-repro-{lab}"] = js["checks"]["K-repro"]
    P(f"K-repro [{lab}] (from the stage): max rel {js['checks']['K-repro']['max_rel']:.1e}, zero pattern {js['checks']['K-repro']['zero_pattern_equal']} -> {'PASS' if js['checks']['K-repro']['pass_'] else 'FAIL'}")
CTRL_OK = okm and okc and okmm and RES["checks"]["K-cross"]["pass_"] and RES["checks"]["K-rot"]["pass_"] and okp and all(RES["checks"][f"K-repro-{l}"]["pass_"] for l in ("K1000", "LEGACY"))
P(f"ALL CONTROLS {'PASS' if CTRL_OK else 'DO NOT ALL PASS: the words below are printed as would-be words; lane word NO VERDICT'}  [{time.time() - T0:.0f} s]")

# ---------------- G11c from raw on every data cell x m
MS_ = (0.0, -0.02, -0.04)
def g11c_cell(ST, c, f):
    reps = cell_reps(ST, vname(c), c["rand"], c["boost"]); C = jk_cov(reps)
    return {m: g11c(f, reps[0] / (1 + m), C / (1 + m) ** 2) for m in MS_}
# ---------------- the sweep, per catalogue and footing
def run_cat(lab, f):
    ST = CATS[lab]; fi = FOOTS.index(f); out = dict(cells=[], central=None)
    MV = {mc: mvec(fi, mc) for mc in MCELLS}; FAV = MD[f"{f}__c__FAVOURABLE"]; favch = json.loads(str(MD[f"{f}__c__FAVCHOICE"])); fav_a2 = favch.get("a") == "a2"
    for c in DCELLS:
        reps = cell_reps(ST, vname(c), c["rand"], c["boost"]); C = jk_cov(reps); d = reps[0]
        gc = g11c_cell(ST, c, f); g11c_ok = any(v["pass_"] for v in gc.values())
        passing = [mlabel(mc) for mc in MCELLS if grade_S(MV[mc], d, C)["pass_"]]
        gfav = grade_S(FAV, d, C)
        if gfav["pass_"]: passing.append("FAVOURABLE-M" + (" (rests on LCDM-calibrated a2)" if fav_a2 else ""))
        out["cells"].append(dict(cell=dlabel(c), g11c=gc, g11c_any=g11c_ok, passing=passing))
        if c == CENT_D:
            out["central"] = grade_S(MV[CENT_M], d, C); out["central_A"] = {m: grade(MV[CENT_M], d / (1 + m), C / (1 + m) ** 2) for m in MS_}
            out["central_fav"] = gfav; out["central_g11c"] = gc
            out["central_corr"] = grade_S(MV[CENT_M], d, CORRB * np.sqrt(np.outer(np.diag(C), np.diag(C))))
            out["central_D3"] = grade_S(MV[CENT_M], d, C, Cform="D3", reps=reps[1:])
            out["central_mp"] = {v: grade_S(MD[f"{f}__{v}__CENTRAL"], d, C) for v in ("m", "p")}
    return out
def word_of(o):
    if o["central"]["pass_"]: return "PASSES", []
    cred = []; noncred = []
    for cl in o["cells"]:
        for p in cl["passing"]:
            ok = cl["g11c_any"] and "a2" not in p
            (cred if ok else noncred).append(f"[{cl['cell']}] x [{p}]" + ("" if ok else (" (G11c breaks)" if not cl["g11c_any"] else " (a2 only)")))
    return ("NOT DECIDED" if cred else "FAILS"), (cred if cred else noncred)
SW = {}
for lab in ("K1000", "LEGACY"):
    for f in FOOTS:
        SW[(lab, f)] = run_cat(lab, f); P(f"sweep [{lab}|{f}] done  [{time.time() - T0:.0f} s]")

# ---------------- per-assumption table (one at a time from CENTRAL-D x CENTRAL-M)
def table(lab, f):
    ST = CATS[lab]; fi = FOOTS.index(f); m0 = mvec(fi, CENT_M); rows = []
    reps = cell_reps(ST, vname(CENT_D), True, True); C0 = jk_cov(reps); d0 = reps[0]; g0 = grade_S(m0, d0, C0); c0 = g11c(f, d0 / 0.98, C0 / 0.98 ** 2)
    def row(name, g, gc=None):
        dg = g["G1M"]["logA"] - g0["G1M"]["logA"]; dg3 = g["G3M"]["logA"] - g0["G3M"]["logA"]
        rows.append(dict(name=name, G1M=g["G1M"]["logA"], G1M_nsig=g["G1M"]["nsig"], dG1M=dg, dG1M_sig=dg / (g0["G1M"]["sigma"] / math.log(10) / max(g0["G1M"]["A"], 1e-9)), G3M=g["G3M"]["logA"], dG3M=dg3, chi2=g["chi2"], p=g["p"], passes=g["pass_"],
                         moves=bool(abs(dg) >= 0.02), closes=bool(g["G1M"]["pass_"]), g11c_A=(gc["A"] if gc else None), g11c_pass=(gc["pass_"] if gc else None)))
    row("CENTRAL", g0, c0)
    for k, vals in (("zs", ("P", "M")), ("dz", (0.1, 0.3)), ("sc", ("pdf",)), ("ad", ("tile",)), ("rand", (False,)), ("boost", (False,))):
        for v in vals:
            c = dict(CENT_D, **{k: v}); r = cell_reps(ST, vname(c), c["rand"], c["boost"]); C = jk_cov(r)
            row(f"data: {k} = {v}", grade_S(m0, r[0], C), g11c(f, r[0] / 0.98, C / 0.98 ** 2))
    r = cell_reps(ST, "A|0.2|pt|ksy1", True, True); C = jk_cov(r); row("data: KSY1 query geometry", grade_S(m0, r[0], C), g11c(f, r[0] / 0.98, C / 0.98 ** 2))
    for m in (0.0, -0.04): row(f"data: m = {m} (shape-neutral)", grade_S(m0, d0 / (1 + m), C0 / (1 + m) ** 2), g11c(f, d0 / (1 + m), C0 / (1 + m) ** 2))
    row("covariance: B21 correlation x own sigma", grade_S(m0, d0, CORRB * np.sqrt(np.outer(np.diag(C0), np.diag(C0)))))
    row("covariance: D3 (level uncertainty propagated)", grade_S(m0, d0, C0, Cform="D3", reps=reps[1:]))
    for j, idx in ((2, range(4)), (3, range(3)), (0, range(3)), (1, range(2)), (4, (0,)), (5, range(3))):
        for i in idx:
            mc = list(CENT_M); mc[j] = i; mc = tuple(mc)
            if mc == CENT_M: continue
            row(f"model: {mlabel(mc)}", grade_S(mvec(fi, mc), d0, C0))
    for v in ("m", "p"): row(f"model: layout variant {v}", grade_S(MD[f"{f}__{v}__CENTRAL"], d0, C0))
    row("model: FAVOURABLE-M " + str(json.loads(str(MD[f"{f}__c__FAVCHOICE"]))), grade_S(MD[f"{f}__c__FAVOURABLE"], d0, C0))
    return rows
for lab in ("K1000", "LEGACY"):
    for f in FOOTS:
        rows = table(lab, f); RES["table"][f"{lab}|{f}"] = rows
        P(f"\nPER-ASSUMPTION TABLE [{lab}|{f}] (GRADE-S; G1M = 0.5-1.1 Mpc, G3M = 1.3-2.7 Mpc, log A data / model; G11c A at m -0.02 for data rows)")
        for r in rows:
            P(f"  {r['name'][:70]:70s} G1M {r['G1M']:+.3f} ({r['G1M_nsig']:+.1f}s) d {r['dG1M']:+.3f} ({r['dG1M_sig']:+.1f}s){' MOVES' if r['moves'] else ''}{' CLOSES' if r['closes'] else ''} | G3M {r['G3M']:+.3f} d {r['dG3M']:+.3f} | chi2 {r['chi2']:.1f} p {r['p']:.2g} {'PASS' if r['passes'] else 'fail'}"
              + (f" | G11c A {r['g11c_A']:.3f} {'pass' if r['g11c_pass'] else 'FAIL'}" if r['g11c_A'] is not None else ""))

# ---------------- words
P("")
for f in FOOTS:
    o = SW[("K1000", f)]; w, why = word_of(o); ol = SW[("LEGACY", f)]; wl, whyl = word_of(ol)
    P(f"CENTRAL [K1000|{f}] GRADE-S:"); show("CENTRAL-D x CENTRAL-M", o["central"]); show("FAVOURABLE-M", o["central_fav"])
    show("fragility: B21 correlation x own sigma", o["central_corr"]); show("information: D3 covariance", o["central_D3"])
    for v in ("m", "p"): show(f"fragility: layout variant {v}", o["central_mp"][v])
    for m in MS_: show(f"GRADE-A (absolute, m {m})", o["central_A"][m])
    P("  G11c from raw at CENTRAL-D: " + "; ".join(f"m {m}: A {v['A']:.3f} +- {v['s_tot']:.3f} ({v['z']:+.2f} s) {'pass' if v['pass_'] else 'FAIL'}" for m, v in o["central_g11c"].items()))
    P(f"CENTRAL [LEGACY|{f}] GRADE-S:"); show("CENTRAL-D x CENTRAL-M", ol["central"])
    for m in MS_: show(f"LEGACY GRADE-A (absolute, m {m})", ol["central_A"][m])
    P("  LEGACY G11c from raw at CENTRAL-D: " + "; ".join(f"m {m}: A {v['A']:.3f} +- {v['s_tot']:.3f} {'pass' if v['pass_'] else 'FAIL'}" for m, v in ol["central_g11c"].items()))
    for lab_ in ("K1000", "LEGACY"):                  # information: our level against B21's on the inner points (the kappa_b of earlier lanes)
        STx = CATS[lab_]; rx = cell_reps(STx, vname(CENT_D), True, True); kb = []
        for b in range(4):
            ixb = INNER[b]; Ci = np.linalg.inv(COVB[np.ix_(ixb, ixb)]); kb.append(float(rx[0][ixb] @ Ci @ dB21[ixb]) / float(rx[0][ixb] @ Ci @ rx[0][ixb]))
        RES["info"][f"kappa_b_{lab_}"] = kb
        if f == FOOTS[0]: P(f"  information [{lab_}]: B21 / our CENTRAL-D on 0.08-0.45 Mpc per bin (kappa_b): {', '.join(f'{x:.3f}' for x in kb)}")
    frag = []
    if wl != w: frag.append(f"KiDS-Legacy reads {wl}")
    def cw(g): return "PASSES" if g["pass_"] else w
    if not o["central"]["pass_"]:
        if o["central_corr"]["pass_"]: frag.append("the B21-correlation covariance passes CENTRAL")
        for v in ("m", "p"):
            if o["central_mp"][v]["pass_"]: frag.append(f"layout variant {v} passes CENTRAL")
    else:
        if not o["central_corr"]["pass_"]: frag.append("the B21-correlation covariance fails CENTRAL")
        for v in ("m", "p"):
            if not o["central_mp"][v]["pass_"]: frag.append(f"layout variant {v} fails CENTRAL")
    word = w + (" [FRAGILE: " + "; ".join(frag) + "]" if frag else "")
    if not CTRL_OK: word = f"NO VERDICT (would-be: {word})"
    RES["words"][f] = dict(word=word, primary=w, legacy=wl, reasons=why[:200], n_reasons=len(why), legacy_reasons=whyl[:50], mutant_reach=MUTREACH.get(f))
    ncell = sum(len(c["passing"]) for c in o["cells"]); ng11 = sum(1 for c in o["cells"] if not c["g11c_any"])
    P(f"  sweep [K1000|{f}]: passing (data cell, model cell) pairs {ncell} of {len(DCELLS) * (len(MCELLS) + 1)}; data cells where G11c fails for every m: {ng11} of {len(DCELLS)}")
    P(f"  sweep [LEGACY|{f}]: passing pairs {sum(len(c['passing']) for c in ol['cells'])}; G11c-failing data cells {sum(1 for c in ol['cells'] if not c['g11c_any'])}")
    for r in why[:12]: P(f"    {'credible rescue' if w == 'NOT DECIDED' else 'non-credible pass'}: {r}")
    if len(why) > 12: P(f"    ... {len(why) - 12} more (json)")
    P(f"WORD G11a FROM RAW [{f}]: {word}")
RES["sweep_summary"] = {f"{k[0]}|{k[1]}": dict(central=v["central"], central_A=v["central_A"], central_g11c=v["central_g11c"], central_corr=v["central_corr"], central_D3=v["central_D3"], central_mp=v["central_mp"], cells=v["cells"]) for k, v in SW.items()}
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.")
finish(0)
