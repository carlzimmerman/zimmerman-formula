#!/usr/bin/env python3
"""LSI1 grade (FROZEN_CRITERIA.md sections 3-6; DEPARTURES D1-D3). One grade, no re-run.
Model: ISO1's build() (iso1_g11a.py, executed from its source up to its main block, as HFG1 does), with ONE patched
token: the lens file path in ISO1's lens line reads the environment variable LSI_LENS (default lr_lenses.npz).
K4: that patched harness, fed a copy of lr_lenses.npz's fields with HF230's mask and sls1_nb.npz, reproduces the
unpatched harness's HF230 CENTRAL model to 1e-10 on both footings, and the unpatched model graded on KLG1's own Legacy
data form reproduces klg1_grade_LEGACY.json's CENTRAL chi^2 to 1e-9.
Data: per-lens sums from lsi1_stage.py (MAIN). D-ABS = lens ESD minus random-point ESD, per B21 mass bin, no rescaling.
D-SHAPE = D-ABS / a_b, a_b the GLS amplitude of form B on bin b's two inner groups (0.08-0.25 Mpc); outer three groups
graded. Covariance (D1): Corr_B21 (x) sigma_jk sigma_jk^T; F2 per-group jackknife (Hartlap) as fragility.
  nice -n 17 python3 -I -B lsi1_grade.py [--mutate]  -> lsi1_grade.out / .json  (MUTATE: lsi1_MUTATE.out / .json)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing; changes no gate word."""
import argparse, contextlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2
ap = argparse.ArgumentParser(); ap.add_argument("--mutate", action="store_true"); MUT = ap.parse_args().mutate
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); LD = os.path.join(DATA, "lsi1")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
KLGD = os.path.join(REPO, "closure_2026_12_08", "KLG1_kids_legacy_hostfree_g11a")
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
NP = 50; STEM = "lsi1_MUTATE" if MUT else "lsi1_grade"; T0 = time.time(); OUT = []
RES = dict(lane="LSI1", mutate=MUT, checks={}, grades={}, info={}, words={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

# ---------------- model harness (ISO1 build, one patched token)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], ISO, "exec"), G)
sys.argv = _a
OLD = 'LN = np.load(os.path.join(DATA, "lr_lenses.npz")); _MK'
NEW = 'LN = np.load(os.environ.get("LSI_LENS", os.path.join(DATA, "lr_lenses.npz"))); _MK'
assert G["SRC_P"].count(OLD) == 1; SRC_ORIG = G["SRC_P"]; SRC_LSI = SRC_ORIG.replace(OLD, NEW)
def build(nb, mask, lens=None, patched=True):
    G["SRC_P"] = SRC_LSI if patched else SRC_ORIG
    if lens: os.environ["LSI_LENS"] = lens
    else: os.environ.pop("LSI_LENS", None)
    with contextlib.redirect_stdout(io.StringIO()):
        NS = G["build"](nb, mask)
    os.environ.pop("LSI_LENS", None); return NS
def corners(NS, f, v="c"):
    with contextlib.redirect_stdout(io.StringIO()):
        outs, _ = NS["corner_set"]("B", f, 3, f"R6{v}X")
    return np.asarray(outs["CENTRAL"], float)

LR = np.load(os.path.join(DATA, "lr_lenses.npz")); NLR = len(LR["z"])
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
NA = build(SLSNB, HF, patched=False)
FOOTS = list(NA["FOOTS"]); GROUPS = list(NA["GROUPS"]); GIDX = NA["GIDX"]; ALLIDX = NA["ALLIDX"]; RR = NA["RR"]
COV = NA["COV"]; sB = np.sqrt(np.diag(COV)); CORR = COV / np.outer(sB, sB)
P(f"LSI1 grade{' (MUTATE)' if MUT else ''}. Harness loaded; footings {FOOTS}; groups {GROUPS}  [{time.time() - T0:.0f} s]")

# ---------------- grade (HFG1's grade(), verbatim logic; groups and points as arguments)
def grade(model, d, C, groups=None, allidx=None, Cg_override=None):
    groups = groups or GROUPS; ix_all = ALLIDX if allidx is None else allidx; out = {}; ok = True
    for g in groups:
        ix = GIDX[g]; Cg = C[np.ix_(ix, ix)] if Cg_override is None else Cg_override[g]
        m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        p = abs(A - 1) <= 2 * s; ok &= p
        out[g] = dict(A=A, sigma=s, nsig=float((A - 1) / s), pass_=bool(p))
    Cg = C[np.ix_(ix_all, ix_all)]; r = d[ix_all] - model[ix_all]; c2 = float(r @ np.linalg.solve(Cg, r)); pv = float(CHI2.sf(c2, len(ix_all)))
    out.update(chi2=c2, n=len(ix_all), p=pv, chi2_pass=bool(pv >= 0.01), pass_=bool(ok and pv >= 0.01), groups=groups); return out
def gshow(tag, g):
    return (f"{tag}: " + " ".join(f"{gg} {g[gg]['A']:.3f}+-{g[gg]['sigma']:.3f}({g[gg]['nsig']:+.2f}s){'' if g[gg]['pass_'] else '*'}" for gg in g["groups"])
            + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.3g} -> {'PASS' if g['pass_'] else 'FAIL'}")
def failing(g): return [gg for gg in g["groups"] if not g[gg]["pass_"]] + ([] if g["chi2_pass"] else ["chi2"])

# ---------------- K4
if not MUT:
    tmp = os.path.join(LD, "_k4_lr_copy.npz"); np.savez(tmp, **{k: LR[k] for k in LR.files})
    NB_ = build(SLSNB, HF, lens=tmp); k4 = {}
    for f in FOOTS:
        a, b = corners(NA, f), corners(NB_, f); rel = float(np.max(np.abs(b / a - 1))); k4[f] = dict(max_rel=rel, pass_=bool(rel <= 1e-10))
    os.remove(tmp)
    KO = np.load(os.path.join(DATA, "klg1_kids_legacy", "klg1_own_LEGACY.npz")); KJ = json.load(open(os.path.join(KLGD, "klg1_grade_LEGACY.json")))
    for f in FOOTS:
        c2 = grade(corners(NA, f), KO["D"], KO["C"])["chi2"]; ref = KJ["WA"][f]["CENTRAL"]["chi2"]; rel = abs(c2 / ref - 1)
        k4[f"klg1_chi2|{f}"] = dict(chi2=c2, ref=ref, rel=rel, pass_=bool(rel <= 1e-9))
    ok4 = all(v["pass_"] for v in k4.values()); RES["checks"]["K4"] = dict(per=k4, pass_=ok4)
    P(f"K4 model reproduction (patched harness = unpatched on HF230; KLG1 Legacy chi2): " + ", ".join(f"{k} {v.get('max_rel', v.get('rel')):.1e}" for k, v in k4.items()) + f" -> {'PASS' if ok4 else 'FAIL'}")
    del NB_

# ---------------- lenses, sums, profiles
LF = os.path.join(HERE, "lsi1_lenses.npz"); LN = np.load(LF); NL = len(LN["z"]); SETS = {k: LN[f"m_{k}"].astype(bool) for k in ("ISO1", "ISO2", "PHOTO")}
ST = np.load(os.path.join(LD, "lsi1_perlens_MAIN.npz")); KG = float(ST["KG2SUN"]); patch = ST["patch"]; rpatch = ST["rpatch"]
assert ST["WGt"].shape == (NL, 15)
EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; BIN = np.full(NL, -1)
for i in range(4): BIN[(LN["logM"] >= EDG[i]) & (LN["logM"] < EDG[i + 1])] = i
def sums(mask, kg, kw, pa):
    tg = np.zeros((4, 15)); tw = np.zeros((4, 15)); pg = np.zeros((NP, 4, 15)); pw = np.zeros((NP, 4, 15))
    for b in range(4):
        ix = np.where(mask & (BIN == b))[0]; tg[b] = ST[kg][ix].sum(0); tw[b] = ST[kw][ix].sum(0)
        np.add.at(pg[:, b], pa[ix], ST[kg][ix]); np.add.at(pw[:, b], pa[ix], ST[kw][ix])
    return tg, tw, pg, pw
def prof(mask, kg="WGt", kw="WW", rk=("RWGt", "RWW")):
    tg, tw, pg, pw = sums(mask, kg, kw, patch); rg, rw, rpg, rpw = sums(mask, rk[0], rk[1], rpatch)
    with np.errstate(invalid="ignore", divide="ignore"):
        e = (tg / tw - rg / rw).reshape(60) * KG
        loo = ((tg[None] - pg) / (tw[None] - pw) - (rg[None] - rpg) / (rw[None] - rpw)).reshape(NP, 60) * KG
    return e, loo
def jkcov(loo):
    n = loo.shape[0]; d = loo - loo.mean(0); return (n - 1) / n * d.T @ d
def own(mask):
    e, loo = prof(mask); s = np.sqrt(np.diag(jkcov(loo))); return e, CORR * np.outer(s, s), loo
def groupjk(loo):
    Cj = jkcov(loo); return {g: Cj[np.ix_(ix, ix)] / ((NP - len(ix) - 2) / (NP - 1)) for g, ix in GIDX.items()}
INNER = ["G100", "G200"]; OUTER = ["G300", "G1M", "G3M"]; OUTIDX = sorted(i for g in OUTER for i in GIDX[g])
def shape(model, D, C):
    a = np.ones(60)
    for b in range(4):
        ix = [i for g in INNER for i in GIDX[g] if i // 15 == b]; m = model[ix]; Ci = np.linalg.inv(C[np.ix_(ix, ix)])
        a[b * 15:(b + 1) * 15] = (m @ Ci @ D[ix]) / (m @ Ci @ m)
    return D / a, C / np.outer(a, a), a[::15]

nw = {k: int(((ST["WW"].sum(1) > 0) & SETS[k] & (BIN >= 0)).sum()) for k in SETS}
RES["info"]["lenses_with_weight"] = nw; P(f"lenses with source pairs, in B21 mass bins: {nw}")
k1 = nw["ISO1"] >= 5000; RES["checks"]["K1"] = dict(n=nw["ISO1"], pass_=k1); P(f"K1 ISO1 >= 5,000: {'PASS' if k1 else 'FAIL'}")

DI, CI, LI = own(SETS["ISO1"])
if MUT: DI = DI.copy(); DI[GIDX["G1M"]] *= 10 ** 0.185
NSI = build(os.path.join(LD, "lsi1_nb_ISO1.npz"), SETS["ISO1"], lens=LF)
NSI2 = None if MUT else build(os.path.join(LD, "lsi1_nb_ISO2.npz"), SETS["ISO2"], lens=LF)
P(f"models built  [{time.time() - T0:.0f} s]")
DP, CP, LP = own(SETS["PHOTO"])

def word_for(f):
    MC = corners(NSI, f); gA = grade(MC, DI, CI); Ds, Cs, amp = shape(MC, DI, CI); gS = grade(MC, Ds, Cs, OUTER, OUTIDX)
    both_fail = [g for g in OUTER if not gA[g]["pass_"] and not gS[g]["pass_"]]
    if gA["pass_"] and gS["pass_"]: w = "PASSES WITH SPECTROSCOPIC ISOLATION"
    elif both_fail or (not gA["chi2_pass"] and not gS["chi2_pass"]): w = "FAILS WITH SPECTROSCOPIC ISOLATION"
    else: w = "SPLIT"
    return w, MC, gA, gS, amp
for f in FOOTS:
    w, MC, gA, gS, amp = word_for(f)
    P(f"\n================ [{f}] ISO1 ({nw['ISO1']:,} lenses)")
    P("  " + gshow("D-ABS   CENTRAL", gA)); P("  " + gshow("D-SHAPE CENTRAL", gS) + f"   (inner-anchor a_b {np.round(amp, 3).tolist()})")
    gp = grade(MC, DP, CP); nop = abs(gp["G1M"]["A"] - 1) < 2 * gA["G1M"]["sigma"]
    P(f"  NO POWER check: PHOTO A(0.5-1.1) {gp['G1M']['A']:.3f} vs prediction 1; 2 sigma(ISO1) {2 * gA['G1M']['sigma']:.3f} -> {'NO POWER' if nop else 'has power'}")
    R = dict(word=w, D_ABS=gA, D_SHAPE=gS, anchor=amp, PHOTO_DABS=gp, no_power=bool(nop), failing_ABS=failing(gA), failing_SHAPE=failing(gS))
    if not MUT:
        frag = {}
        for v in ("m", "p"):
            Mv = corners(NSI, f, v); frag[f"variant {v}"] = dict(ABS=grade(Mv, DI, CI)["pass_"], SHAPE=grade(Mv, *shape(Mv, DI, CI)[:2], OUTER, OUTIDX)["pass_"])
        frag["F2 per-group jackknife (D-ABS)"] = dict(ABS=grade(MC, DI, CI, Cg_override=groupjk(LI))["pass_"])
        R["fragility"] = frag; P(f"  fragility (pass flags): {frag}")
        M2 = corners(NSI2, f); D2, C2, _ = own(SETS["ISO2"]); g2 = grade(M2, D2, C2)
        R["info_ISO2_DABS"] = g2; P("  info " + gshow("ISO2 D-ABS CENTRAL", g2))
        P("  info " + gshow("PHOTO D-ABS vs ISO1 model", gp))
        P(f"  HEADLINE data/model at 0.5-1.1 Mpc: ISO1 {gA['G1M']['A']:.3f} +- {gA['G1M']['sigma']:.3f} (D-ABS), {gS['G1M']['A']:.3f} +- {gS['G1M']['sigma']:.3f} (D-SHAPE); "
          f"PHOTO {gp['G1M']['A']:.3f}; KLG1 photo-z host-free lenses {'1.217' if f == FOOTS[0] else '1.209'}")
    RES["grades"][f] = R; P(f"  word (before controls): {w}")

if MUT:
    bites = all(RES["grades"][f]["word"].startswith("FAILS") for f in FOOTS); RES["checks"]["MUTATE"] = dict(pass_=bites)
    P(f"\nMUTATE (x10^0.185 at 0.5-1.1 Mpc): {'PASS (FAILS on both footings)' if bites else 'FAIL'}"); finish(0 if bites else 1)

# ---------------- K2 cross shear, K3 PHOTO bites
ex, lx = prof(SETS["ISO1"], "WGx", "WW", ("RWGx", "RWW")) if "RWGx" in ST.files else (None, None)
if ex is None: ex, lx = prof(SETS["ISO1"], "WGx", "WW")
sx = np.sqrt(np.diag(jkcov(lx))); Cx = CORR * np.outer(sx, sx); ix = ALLIDX
c2x = float(ex[ix] @ np.linalg.solve(Cx[np.ix_(ix, ix)], ex[ix])); px = float(CHI2.sf(c2x, len(ix))); k2 = px >= 0.01
RES["checks"]["K2_cross"] = dict(chi2=c2x, n=len(ix), p=px, pass_=k2); P(f"\nK2 cross shear (ISO1, D-ABS form): chi2 {c2x:.1f}/{len(ix)} p {px:.3g} -> {'PASS' if k2 else 'FAIL'}")
G1 = np.array(GIDX["G1M"]); r15 = sorted(set(int(i % 15) for i in G1))
def pooled(mask):
    m = mask & (BIN >= 0)
    def one(ex_patch=None):
        keep = m if ex_patch is None else m & (patch != ex_patch); keepr = m if ex_patch is None else m & (rpatch != ex_patch)
        tg = ST["WGt"][keep][:, r15].sum(); tw = ST["WW"][keep][:, r15].sum(); rg = ST["RWGt"][keepr][:, r15].sum(); rw = ST["RWW"][keepr][:, r15].sum()
        return (tg / tw - rg / rw) * KG
    return one(), np.array([one(p) for p in range(NP)])
vI, lI = pooled(SETS["ISO1"]); vP, lP = pooled(SETS["PHOTO"]); dl = lP - lI; sd = math.sqrt((NP - 1) / NP * ((dl - dl.mean()) ** 2).sum())
z3 = (vP - vI) / sd; k3 = z3 >= 2.0
RES["checks"]["K3_photo_bites"] = dict(ISO1=vI, PHOTO=vP, diff=vP - vI, sigma=sd, z=z3, ratio=vP / vI, pass_=bool(k3))
P(f"K3 PHOTO twin at 0.5-1.1 Mpc (all masses pooled, randoms subtracted): ISO1 {vI:.4f}, PHOTO {vP:.4f} Msun/pc^2; ratio {vP / vI:.3f}; "
  f"paired jackknife {z3:+.2f} sigma -> {'PASS' if k3 else 'FAIL'}")
RES["info"]["NFW_inner_fit"] = "NOT RUN (information row; not needed for the word)"; RES["info"]["LCDM_chain"] = "NOT RUN (information row)"

# ---------------- words
k0 = json.load(open(os.path.join(HERE, "lsi1_k0.json")))["pass_"] if os.path.exists(os.path.join(HERE, "lsi1_k0.json")) else False
RES["checks"]["K0"] = dict(pass_=bool(k0)); P(f"K0 (lsi1_k0.json): {'PASS' if k0 else 'FAIL or missing'}")
evaluable = all(RES["checks"][k]["pass_"] for k in ("K0", "K1", "K2_cross", "K3_photo_bites", "K4"))
P("")
for f in FOOTS:
    R = RES["grades"][f]; wb = R["word"]; wf = "NO POWER" if R["no_power"] else wb
    RES["words"][f] = wf if evaluable else "NOT EVALUABLE"
    P(f"LSI1 WORD [{f}]: {RES['words'][f]}" + ("" if evaluable else f"   (would-be: {wf})"))
RES["checks"]["all_pass"] = bool(evaluable)
P(f"done [{time.time() - T0:.0f} s]. G11a's frozen word unchanged (FAILS). Information for Carl's decision only. Adopts nothing.")
finish(0)
