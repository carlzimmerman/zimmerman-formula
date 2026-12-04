#!/usr/bin/env python3
"""HFG1 (FROZEN_CRITERIA.md, origin a002f8b038): G11a around host-free lenses with the measurement's own errors, and
whether isolation has converged (HF230 / HF345 / HF460 from hostfree.npz dmin).
Reads KSY1's per-lens R-binned sums (real_research/data/lensing_rar/ksy1_perlens_R.npz) with KSY1's profile() copied
verbatim, ISO1's harness (iso1_g11a.py's definitions exec'd read-only up to its OLD_NB line, as KSY1 does) and ISO1's
counting code (iso1_nb.py exec'd read-only up to its "(b) known answer" marker, as KSI1 does).
  nice -n 17 python3 -I -B hfg1.py   -> hfg1.json / hfg1.out (+ real_research/data/lensing_rar/hfg1_nb/*.npz)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. No download. Adopts nothing."""
import contextlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); NBDIR = os.path.join(DATA, "hfg1_nb")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
KSYD = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics")
SEED = 20261204; NL = 181477; NP = 50
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="HFG1", criteria="a002f8b038", checks={}, WA={}, WB={}, info={}, words={}, recommendation={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "hfg1.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "hfg1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True

# ---------------- sets (KA-sets)
dmin = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"]
MASK = {"W10": np.ones(NL, bool), "HF230": dmin >= 230.0, "HF345": dmin >= 345.0, "HF460": dmin >= 460.0}
sizes = {k: int(v.sum()) for k, v in MASK.items()}
nest = bool(np.all(MASK["HF230"][MASK["HF345"]]) and np.all(MASK["HF345"][MASK["HF460"]]))
oks = sizes["HF230"] == 40667 and sizes["HF345"] == 26826 and sizes["HF460"] == 19347 and nest and len(dmin) == NL
RES["checks"]["KA_sets"] = dict(sizes=sizes, nested=nest, pass_=oks); ok_all &= oks
P(f"HFG1. KA-sets: sizes {sizes}, nested {nest} -> {'PASS' if oks else 'FAIL'}")

# ---------------- recounts with ISO1's counting code (KA-recount on HF230, then HF345 / HF460)
NBF = os.path.join(ISOD, "iso1_nb.py"); src = open(NBF).read(); cut = src.index("# ---------------- (b) known answer: host-free set")
NBNS = {"__file__": os.path.join(HERE, "_iso1_nb_exec.py"), "__name__": "iso1_nb_lib"}; _a = sys.argv; sys.argv = [NBF]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], NBF, "exec"), NBNS)
sys.argv = _a
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"); NB0 = np.load(SLSNB)
KEYS = ["grp", "Ng", "envh", "env", "RHO", "ME", "partners", "ex230", "ka4_230", "ex460", "ka4_460", "Pex230", "Pka4_230", "Pex460", "Pka4_460"]
Ihf = np.where(MASK["HF230"])[0]; o, _, _ = NBNS["count"](NBNS["lensset"](idx_lr=Ihf))
ka_r = {k: bool(np.array_equal(o[k], NB0[k])) for k in KEYS}; ka_r["I"] = bool(np.array_equal(Ihf, NB0["I"])); okr = all(ka_r.values()); del o
RES["checks"]["KA_recount"] = dict(per_key=ka_r, pass_=okr); ok_all &= okr
P(f"KA-recount: ISO1's counting code through this wrapper on HF230 reproduces sls1_nb.npz key by key: {okr}  [{time.time() - T0:.0f} s]")
os.makedirs(NBDIR, exist_ok=True); NBP = {"W10": os.path.join(ISOD, "iso1_nb_iso.npz"), "HF230": SLSNB}
for nm in ("HF345", "HF460"):
    idx = np.where(MASK[nm])[0]; o, s_, _ = NBNS["count"](NBNS["lensset"](idx_lr=idx))
    NBP[nm] = os.path.join(NBDIR, f"hfg1_nb_{nm}.npz"); np.savez_compressed(NBP[nm], I=idx, zb=NB0["zb"], mlim=NB0["mlim"], **o)
    exb = float((o["ex230"].astype(np.float64).sum((0, 1)) * 10 ** (o["ME"][:-1] + 0.05)).sum()) / len(idx)
    RES["info"][f"recount_{nm}"] = dict(n=len(idx), excess_Mb_per_lens_W230=exb); del o
    P(f"  recount {nm}: {len(idx):,} lenses -> hfg1_nb_{nm}.npz; excess M_b per lens (W 230, s <= R_h) {exb:.3e} Msun  [{time.time() - T0:.0f} s]")
del NBNS

# ---------------- ISO1 harness builds (W10, HF230, HF345, HF460)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
NSS = {}
for S in ("W10", "HF230", "HF345", "HF460"):
    NSS[S] = G["build"](NBP[S], MASK[S]); P(f"  ISO1 build [{S}]: lenses {sizes[S]:,}, KRR1 KA1-KA5 {NSS[S]['KA_OK']}  [{time.time() - T0:.0f} s]")
okb = all(bool(NSS[S]["KA_OK"]) for S in NSS); RES["checks"]["KRR1_KA_builds"] = okb; ok_all &= okb
NS = NSS["W10"]; FOOTS = NS["FOOTS"]; GROUPS = list(NS["GROUPS"]); GIDX = NS["GIDX"]; ALLIDX = NS["ALLIDX"]; RR = NS["RR"]
COV = NS["COV"]; dvec = NS["dvec"].copy(); sigB = np.sqrt(np.diag(COV)); CORR = COV / np.outer(sigB, sigB)
CS = {}
def corners(S, f, v="c"):
    key = (S, f, v)
    if key not in CS:
        outs, _ = NSS[S]["corner_set"]("B", f, 3, f"R6{v}X"); CS[key] = {nm: np.asarray(outs[nm], float) for nm in ("CENTRAL", "FAVOURABLE")} | {"fav": outs["_fav_choice"]}
    return CS[key]

# ---------------- grade (KRR1's, with the covariance as an argument; KSY1's re-implementation)
def grade(model, d, C, Cg_override=None):
    out = {}; ok = True
    for g, ix in GIDX.items():
        Cg = C[np.ix_(ix, ix)] if Cg_override is None else Cg_override[g]
        m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        p = abs(A - 1) <= 2 * s; ok &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, pass_=bool(p), nsig=float((A - 1) / s))
    ix = ALLIDX; Cg = C[np.ix_(ix, ix)]; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(Cg, r)); pv = float(CHI2.sf(c2, len(ix)))
    out["chi2"] = c2; out["n"] = len(ix); out["p"] = pv; out["chi2_pass"] = bool(pv >= 0.01); out["pass_"] = bool(ok and pv >= 0.01)
    return out
def fz(v): return float("nan") if v is None else v
def gshow(tag, g):
    return (f"{tag}: " + " ".join(f"{gg} {fz(g[gg]['logA']):+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
            + f" | chi2 {g['chi2']:.1f}/{g.get('n', 48)} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
def gsum(g): return {gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"], A=g[gg]["A"], sigma=g[gg]["sigma"], pass_=g[gg]["pass_"]) for gg in GROUPS} | dict(chi2=g["chi2"], p=g["p"], pass_=g["pass_"])
def word_of(gc, gf):
    return "PASSES" if gc["pass_"] else ("NOT DECIDED" if gf["pass_"] else "FAILS")
def failing(g): return [gg for gg in GROUPS if not g[gg]["pass_"]] + ([] if g["chi2_pass"] else ["chi2"])

# ---------------- KA-ISO (W10 CENTRAL chi^2 against ISO1)
IJ = json.load(open(os.path.join(ISOD, "iso1_g11a.json")))
for f in FOOTS:
    c2 = grade(corners("W10", f)["CENTRAL"], dvec, COV)["chi2"]; ref = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(c2 / ref - 1); ok = rel <= 1e-9
    RES["checks"][f"KA_ISO|{f}"] = dict(chi2=c2, iso1=ref, rel=rel, pass_=ok); ok_all &= ok
    P(f"KA-ISO [{f}]: W10 CENTRAL chi2 {c2:.10f} vs ISO1 {ref:.10f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}")

# ---------------- measured profiles per set (KSY1's profile(), verbatim), with patch jackknife
_ST = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); ST = {k: _ST[k] for k in ("WGt", "WW")}; KG = float(_ST["KG2SUN"]); patch = _ST["patch"]; del _ST
lmS = np.load(os.path.join(DATA, "lr_lenses.npz"))["logM"]; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
BIN = np.full(NL, -1); [BIN.__setitem__((lmS >= EDG[i]) & (lmS < EDG[i + 1]), i) for i in range(4)]
def sums(mask, keyG, keyW, pa):
    tg = np.zeros((4, 15)); tw = np.zeros((4, 15)); pg = np.zeros((NP, 4, 15)); pw = np.zeros((NP, 4, 15))
    for b in range(4):
        ix = np.where(mask & (BIN == b))[0]
        tg[b] = ST[keyG][ix].sum(0); tw[b] = ST[keyW][ix].sum(0)
        np.add.at(pg[:, b], pa[ix], ST[keyG][ix]); np.add.at(pw[:, b], pa[ix], ST[keyW][ix])
    return tg, tw, pg, pw
SUMS = {}
def profile(mask, tag=None):
    tg, tw, pg, pw = sums(mask, "WGt", "WW", patch)
    if tag: SUMS[tag] = (tg, tw, pg, pw)
    e = (tg / tw * KG).reshape(60); loo = ((tg[None] - pg) / (tw[None] - pw) * KG).reshape(NP, 60); return e, loo
def jkcov(loo):
    n = loo.shape[0]; d = loo - loo.mean(0); return (n - 1) / n * d.T @ d
PR = {S: profile(MASK[S], S) for S in MASK}
rng = np.random.default_rng(SEED); perm = rng.permutation(Ihf); HA = np.zeros(NL, bool); HA[perm[: len(perm) // 2]] = True; HB = MASK["HF230"] & ~HA
PR["HA"] = profile(HA); PR["HB"] = profile(HB)
II_ = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.08 <= RR[i] <= 0.45])
KAP = np.repeat([np.mean((dvec / PR["W10"][0])[[i for i in II_ if i // 15 == b]]) for b in range(4)], 15)
RES["info"]["kappa_b"] = [float(KAP[b * 15]) for b in range(4)]
P(f"profiles built; kappa_b {[round(float(KAP[b * 15]), 4) for b in range(4)]}  [{time.time() - T0:.0f} s]")
def own(S):
    """primary data form: D = kappa_b ESD_rec,S; C = Corr_B21 (x) sigma sigma^T, sigma = kappa_b sigma_jk."""
    e, loo = PR[S]; sj = np.sqrt(np.diag(jkcov(loo))); sg = KAP * sj
    return KAP * e, CORR * np.outer(sg, sg), KAP[None, :] * loo
def groupjk(S):
    """F2: per-group full jackknife sub-covariance of D (Hartlap-divided)."""
    _, _, Lk = own(S); Cj = jkcov(Lk); out = {}
    for g, ix in GIDX.items():
        h = (NP - len(ix) - 2) / (NP - 1); out[g] = Cj[np.ix_(ix, ix)] / h
    return out
def additive(S, C=None):
    """F1 / KA-HF: KSY1's additive form D = B21 + kappa_b (ESD_rec,S - ESD_rec,W10)."""
    eS, lS = PR[S]; eW, lW = PR["W10"]; D = dvec + KAP * (eS - eW)
    if C is None:
        s = np.sqrt(np.diag(jkcov(lS)) / np.diag(jkcov(lW))); C = COV * np.outer(s, s)
    return D, C

# ---------------- KA-HF: KSY1's additive form with KSY1's covariance reproduces ksy1.json
KJ = json.load(open(os.path.join(KSYD, "ksy1.json")))
for f in FOOTS:
    D, C = additive("HF230"); g = grade(corners("HF230", f)["CENTRAL"], D, C); ref = KJ["T4"][f]["HF"]["additive_D2"]["grade"]
    r1 = abs(g["chi2"] / ref["chi2"] - 1); r2 = abs(g["G1M"]["logA"] - ref["G1M"]["logA"]) / max(abs(ref["G1M"]["logA"]), 1e-12)
    ok = r1 <= 1e-9 and r2 <= 1e-9; ok_all &= ok
    RES["checks"][f"KA_HF|{f}"] = dict(chi2=g["chi2"], ksy1_chi2=ref["chi2"], G1M_logA=g["G1M"]["logA"], ksy1_G1M_logA=ref["G1M"]["logA"], rel_chi2=r1, rel_G1M=r2, pass_=ok)
    P(f"KA-HF [{f}]: KSY1 additive form, KSY1 covariance: chi2 {g['chi2']:.10f} vs {ref['chi2']:.10f}; G1M log A {g['G1M']['logA']:+.10f} vs {ref['G1M']['logA']:+.10f} -> {'PASS' if ok else 'FAIL'}")

# ---------------- W-A: G11a on HF230 with the own covariance
for f in FOOTS:
    P(f"\n================ [{f}] W-A: G11a on HF230 ({sizes['HF230']:,} lenses), own data form and own covariance")
    D, C, _ = own("HF230"); cs = corners("HF230", f); gc = grade(cs["CENTRAL"], D, C); gf = grade(cs["FAVOURABLE"], D, C); w = word_of(gc, gf)
    P("  " + gshow("CENTRAL", gc)); P("  " + gshow(f"FAVOURABLE {cs['fav']}", gf)); P(f"  primary word: {w}; failing (CENTRAL): {failing(gc) or 'none'}")
    frag = {}
    for v in ("m", "p"):
        cv = corners("HF230", f, v); frag[f"variant {v}"] = word_of(grade(cv["CENTRAL"], D, C), grade(cv["FAVOURABLE"], D, C))
    D1, _ = additive("HF230", C); g1c = grade(cs["CENTRAL"], D1, C); g1f = grade(cs["FAVOURABLE"], D1, C); frag["F1 additive, own covariance"] = word_of(g1c, g1f)
    GJ = groupjk("HF230"); g2c = grade(cs["CENTRAL"], D, C, GJ); g2f = grade(cs["FAVOURABLE"], D, C, GJ); frag["F2 per-group jackknife"] = word_of(g2c, g2f)
    P("  " + gshow("F1 CENTRAL", g1c)); P("  " + gshow("F2 CENTRAL", g2c))
    fr = sorted(k for k, v in frag.items() if v != w); wf = w + (f" (FRAGILE: {'; '.join(f'{k} reads {frag[k]}' for k in fr)})" if fr else "")
    P(f"  fragility: {frag} -> W-A [{f}]: {wf}")
    RES["WA"][f] = dict(word=w, word_full=wf, fragile=bool(fr), CENTRAL=gsum(gc), FAVOURABLE=gsum(gf), fav_choice=cs["fav"], failing=failing(gc),
                        fragility=frag, F1_CENTRAL=gsum(g1c), F2_CENTRAL=gsum(g2c))
    gk = grade(cs["CENTRAL"], *additive("HF230")); RES["WA"][f]["KSY1_reading"] = gsum(gk); P("  beside it, KSY1's reading (additive, KSY1 covariance): " + gshow("", gk))

# ---------------- W-B: convergence (HF345, HF460 against HF230; joint leave-one-out, models fixed)
def gA(model, d, C, ix):
    Cg = C[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); return float(m @ Ci @ d[ix] / (m @ Ci @ m))
for f in FOOTS:
    P(f"\n================ [{f}] W-B: convergence of isolation")
    D0, C0, L0 = own("HF230"); m0 = corners("HF230", f)["CENTRAL"]; RES["WB"][f] = {}; conv = True; drift = []
    for S in ("HF345", "HF460"):
        DS, CSv, LS = own(S); mS = corners(S, f)["CENTRAL"]; row = {}
        for g in ("G1M", "G3M"):
            ix = GIDX[g]; a0 = gA(m0, D0, C0, ix); aS = gA(mS, DS, CSv, ix)
            r0 = np.array([gA(m0, L0[k], C0, ix) for k in range(NP)]); rS = np.array([gA(mS, LS[k], CSv, ix) for k in range(NP)])
            if min(a0, aS) > 0 and np.all(r0 > 0) and np.all(rS > 0):
                dl = math.log10(aS) - math.log10(a0); reps = np.log10(rS) - np.log10(r0); kind = "log"
            else:
                dl = aS - a0; reps = rS - r0; kind = "linear"
            sd = float(np.sqrt((NP - 1) / NP * ((reps - reps.mean()) ** 2).sum())); row[g] = dict(Delta=dl, sigma=sd, kind=kind, A_S=aS, A_HF230=a0)
        gcS = grade(mS, DS, CSv); gfS = grade(corners(S, f)["FAVOURABLE"], DS, CSv); row["own_G11a_word"] = word_of(gcS, gfS); row["CENTRAL"] = gsum(gcS)
        ok = abs(row["G1M"]["Delta"]) <= 2 * row["G1M"]["sigma"]; conv &= ok
        if not ok: drift.append(f"{S} {'down' if row['G1M']['Delta'] < 0 else 'up'}")
        RES["WB"][f][S] = row
        P(f"  {S} ({sizes[S]:,}): Delta G1M {row['G1M']['Delta']:+.3f} +- {row['G1M']['sigma']:.3f} ({row['G1M']['kind']}) -> {'within' if ok else 'OUTSIDE'} 2 sigma; "
          f"info Delta G3M {row['G3M']['Delta']:+.3f} +- {row['G3M']['sigma']:.3f}; own G11a word {row['own_G11a_word']}")
        P("    " + gshow(f"{S} CENTRAL", gcS))
    wb = "CONVERGED" if conv else "DRIFTS (" + ", ".join(drift) + ")"; RES["WB"][f]["word"] = wb; P(f"  W-B [{f}]: {wb}")

# ---------------- twins
P("\n================ twins")
for f in FOOTS:
    D, C, _ = own("HF230"); m = corners("HF230", f)["CENTRAL"]; Lc = np.linalg.cholesky(C); rg = np.random.default_rng(SEED)
    Z = rg.standard_normal((400, 60)); npass = 0; nfail_b = 0; mb = m.copy(); mb[GIDX["G1M"]] *= 10 ** 0.185
    for k in range(400):
        nz = Lc @ Z[k]
        npass += grade(m, m + nz, C)["pass_"]; nfail_b += not grade(m, mb + nz, C)["pass_"]
    rp = npass / 400; rb = nfail_b / 400; okc = rp >= 0.70; okb = rb >= 0.90; ok_all &= okc and okb
    RES["checks"][f"calibration_twin|{f}"] = dict(pass_rate=rp, pass_=okc); RES["checks"][f"bite_twin|{f}"] = dict(fail_rate=rb, pass_=okb)
    P(f"  [{f}] calibration twin: grade passes in {rp:.3f} of 400 planted truths (>= 0.70) -> {'PASS' if okc else 'FAIL'}; "
      f"bite twin (x 10^0.185 at G1M): fails in {rb:.3f} (>= 0.90) -> {'PASS' if okb else 'FAIL'}")
    DA_, CA_, LA_ = own("HA"); DB_, CB_, LB_ = own("HB"); ix = GIDX["G1M"]
    aA = gA(m, DA_, CA_, ix); aB = gA(m, DB_, CB_, ix); rA = np.array([gA(m, LA_[k], CA_, ix) for k in range(NP)]); rB = np.array([gA(m, LB_[k], CB_, ix) for k in range(NP)])
    if min(aA, aB) > 0 and np.all(rA > 0) and np.all(rB > 0): dh = math.log10(aA) - math.log10(aB); reps = np.log10(rA) - np.log10(rB)
    else: dh = aA - aB; reps = rA - rB
    sh = float(np.sqrt((NP - 1) / NP * ((reps - reps.mean()) ** 2).sum())); okh = abs(dh) <= 3 * sh; ok_all &= okh
    RES["checks"][f"half_split_null|{f}"] = dict(Delta=dh, sigma=sh, pass_=okh)
    P(f"  [{f}] half-split null (HF230 halves, HF230's model): Delta G1M {dh:+.3f} +- {sh:.3f} -> {'PASS' if okh else 'FAIL'}")
tg, tw, pg, pw = SUMS["HF230"]; rb_ = np.random.default_rng(SEED); BS = []
for k in range(500):
    c = np.bincount(rb_.integers(0, NP, NP), minlength=NP).astype(float)
    BS.append((np.einsum("p,pbr->br", c, pg) / np.einsum("p,pbr->br", c, pw) * KG).reshape(60))
sb = np.std(np.array(BS), axis=0, ddof=1); sjk = np.sqrt(np.diag(jkcov(PR["HF230"][1]))); sel = np.concatenate([GIDX["G1M"], GIDX["G3M"]])
ratio = float(np.median(sb[sel] / sjk[sel])); okbs = 0.80 <= ratio <= 1.25; ok_all &= okbs
RES["checks"]["second_route_sigma"] = dict(median_ratio_boot_over_jk=ratio, pass_=okbs)
P(f"  second route on sigma: patch-bootstrap / jackknife sigma, median over HF230's G1M + G3M points {ratio:.3f} (in [0.80, 1.25]) -> {'PASS' if okbs else 'FAIL'}")

# ---------------- information: chi^2 anatomy on HF230, W10 graded the same way, sigma ratios
P("\n================ information")
for f in FOOTS:
    D, C, _ = own("HF230"); m = corners("HF230", f)["CENTRAL"]; ix = ALLIDX; r = D[ix] - m[ix]; w = np.linalg.solve(C[np.ix_(ix, ix)], r); con = r * w
    Dk, Ck = additive("HF230"); rk = Dk[ix] - m[ix]; conk = rk * np.linalg.solve(Ck[np.ix_(ix, ix)], rk)
    byb = {f"bin {b + 1}": [float(con[ix // 15 == b].sum()), float(conk[ix // 15 == b].sum())] for b in range(4)}
    byg = {}
    for g, gi in GIDX.items():
        sel_ = np.isin(ix, gi); byg[g] = [float(con[sel_].sum()), float(conk[sel_].sum())]
    rest = ~np.isin(ix, np.concatenate(list(GIDX.values()))); byg["outside groups"] = [float(con[rest].sum()), float(conk[rest].sum())]
    RES["info"][f"chi2_anatomy|{f}"] = dict(by_bin_own_ksy1=byb, by_group_own_ksy1=byg, total_own=float(con.sum()), total_ksy1=float(conk.sum()))
    P(f"  [{f}] HF230 chi2 anatomy [own, KSY1 cov]: by bin {{{', '.join(f'{k}: {v[0]:.1f} / {v[1]:.1f}' for k, v in byb.items())}}}")
    P(f"           by group {{{', '.join(f'{k}: {v[0]:.1f} / {v[1]:.1f}' for k, v in byg.items())}}}")
    DW, CW, _ = own("W10"); cw = corners("W10", f); gwc = grade(cw["CENTRAL"], DW, CW); gwf = grade(cw["FAVOURABLE"], DW, CW)
    RES["info"][f"W10_own|{f}"] = dict(word=word_of(gwc, gwf), CENTRAL=gsum(gwc)); P("  " + gshow(f"[{f}] W10, own form and covariance (info)", gwc) + f" -> {word_of(gwc, gwf)}")
for S in ("W10", "HF230"):
    rr = np.sqrt(np.diag(jkcov(PR[S][1]))) * KAP / sigB
    RES["info"][f"sigma_jk_over_B21|{S}"] = {g: float(np.median(rr[GIDX[g]])) for g in GROUPS}
    P(f"  sigma_jk (x kappa_b) / sigma_B21, median per group [{S}]: " + ", ".join(f"{g} {np.median(rr[GIDX[g]]):.3f}" for g in GROUPS))

# ---------------- words
P("")
for f in FOOTS:
    wa = RES["WA"][f]["word_full"]; wb = RES["WB"][f]["word"]; lw = f"{wa} AROUND HOST-FREE LENSES; ISOLATION {wb}"
    RES["words"][f] = lw; P(f"LANE WORD [{f}]: {lw}")
    rec = RES["WA"][f]["word"] == "PASSES" and not RES["WA"][f]["fragile"] and wb == "CONVERGED"
    RES["recommendation"][f] = bool(rec)
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    P("A check failed: NO VERDICT on the words above; no recommendation.")
    RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; RES["recommendation"] = {f: False for f in FOOTS}; finish(1)
for f in FOOTS:
    P(f"RECOMMENDATION [{f}]: " + ("grade G11a on host-free lenses (dmin >= 230) with the measurement's own errors (the owner's dated decision; not an adoption)"
                                 if RES["recommendation"][f] else "none"))
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
