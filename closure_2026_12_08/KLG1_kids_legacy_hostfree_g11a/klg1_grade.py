#!/usr/bin/env python3
"""KLG1 grade (KLG1_CRITERIA.md, frozen): G11a on HF230 (primary) and HF345 / HF460 (information) from a per-lens sums
npz written by klg1_stage.py (KSY1's layout), graded exactly as HFG1 graded KiDS-1000. HFG1's own code (hfg1.py,
sha256-checked) is executed from its source in four verbatim slices: the sets (KA-sets), the ISO1 builds + KRR1 grade +
KA-ISO, the profiles / kappa_b / own form / F1 / F2, and the twins (calibration, bite, half split, second route on
sigma). Only the sums file is swapped (HFG1 read ksy1_perlens_R.npz) and SEED is 20261208 (criteria section 6).
Added here, as the criteria require: F1 with KSY1's randoms subtracted (KSY1's profile kind t_minus_rand, ksy1.py
lines 93-101), the K3 cross-shear null, the zero-weight-lens count, the carried-over-kappa_b information row, K0 (label
K1000), and MUTATE (--mutate).
  nice -n 17 python3 -I -B klg1_grade.py --sums <npz> --label K1000|LEGACY [--mutate]
    -> klg1_grade_<label>.out / .json   (MUTATE: klg1_MUTATE.out / .json)
    -> real_research/data/lensing_rar/klg1_kids_legacy/klg1_own_<label>.npz (HF230 own D and C, for klg1_lcdm.py)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. Adopts nothing; changes no gate word."""
import argparse, contextlib, hashlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

ap = argparse.ArgumentParser()
ap.add_argument("--sums", required=True); ap.add_argument("--label", required=True, choices=("K1000", "LEGACY"))
ap.add_argument("--mutate", action="store_true")
ARGS = ap.parse_args()
LABEL = ARGS.label; MUT = ARGS.mutate

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); OUTD = os.path.join(DATA, "klg1_kids_legacy")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
KSYD = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics")
HFGD = os.path.join(REPO, "closure_2026_12_04", "HFG1_host_free_g11a_own_errors"); HFG = os.path.join(HFGD, "hfg1.py")
HFG_SHA = "4a85f0ffb174edeb6a124775b55fd815a4b4710d01229be698daed737e33cf86"
SEED = 20261208; NL = 181477; NP = 50; ZW_MAX = 0.02
STEM = "klg1_MUTATE" if MUT else f"klg1_grade_{LABEL}"
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="KLG1", label=LABEL, mutate=MUT, sums=os.path.basename(ARGS.sums), checks={}, WA={}, info={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True

_raw = open(HFG, "rb").read()
if hashlib.sha256(_raw).hexdigest() != HFG_SHA:
    P("hfg1.py sha256 differs from the frozen value: NOT EVALUABLE."); finish(2)
HSRC = _raw.decode()
def hslice(a, b):
    i = HSRC.index(a); j = HSRC.index(b, i); assert HSRC.count(a) == 1 and HSRC.count(b) == 1, (a, b); return HSRC[i:j]
def hexec(code): exec(compile(code, HFG, "exec"), globals())

# ---------------- HFG1 slice 1: sets (KA-sets), verbatim
hexec(hslice("# ---------------- sets (KA-sets)", "# ---------------- recounts with ISO1's counting code"))
Ihf = np.where(MASK["HF230"])[0]
# HFG1's recounts are on disk (hfg1_nb/); they are inputs here, not recomputed.
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
NBP = {"W10": os.path.join(ISOD, "iso1_nb_iso.npz"), "HF230": SLSNB,
       "HF345": os.path.join(DATA, "hfg1_nb", "hfg1_nb_HF345.npz"), "HF460": os.path.join(DATA, "hfg1_nb", "hfg1_nb_HF460.npz")}

# ---------------- HFG1 slice 2: ISO1 builds, corners, KRR1 grade and helpers, KA-ISO, verbatim
hexec(hslice("# ---------------- ISO1 harness builds", "# ---------------- measured profiles per set"))

# ---------------- the sums file (the only swapped input)
_ST = np.load(ARGS.sums)
ST = {k: _ST[k] for k in ("WGt", "WGx", "WW", "RWGt", "RWW")}; KG = float(_ST["KG2SUN"]); patch = _ST["patch"]; rpatch = _ST["rpatch"]
assert ST["WGt"].shape == (NL, 15)
if LABEL == "K1000":                                   # K0, part 1: sums reproduce ksy1_perlens_R.npz to 1e-12
    _K = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); k0 = {}
    for k in ("WGt", "WGx", "WW", "NN", "WR", "RWGt", "RWGx", "RWW", "RNN", "RWR"):
        x = np.asarray(_ST[k], float); y = np.asarray(_K[k], float); nz = y != 0
        rel = float(np.max(np.abs(x[nz] / y[nz] - 1))) if nz.any() else 0.0; zp = bool(np.array_equal(x == 0, y == 0))
        k0[k] = dict(max_rel=rel, zero_pattern_equal=zp, pass_=bool(rel <= 1e-12 and zp))
    for k in ("patch", "rpatch", "ridx"):
        k0[k] = dict(pass_=bool(np.array_equal(_ST[k], _K[k])))
    ok0 = all(v["pass_"] for v in k0.values()); RES["checks"]["K0_sums"] = dict(per_key=k0, pass_=ok0); del _K
    P(f"K0 sums vs ksy1_perlens_R.npz (1e-12 relative, zero patterns, patches): {'PASS' if ok0 else 'FAIL'}  "
      + ", ".join(f"{k} {v.get('max_rel', 0):.1e}" for k, v in k0.items() if "max_rel" in v))
del _ST

# ---------------- HFG1 slice 3: profiles, kappa_b (recomputed on this sums file), own form, F2, F1; verbatim
hexec(hslice('lmS = np.load(os.path.join(DATA, "lr_lenses.npz"))["logM"]; EDG', "# ---------------- KA-HF"))

# zero-weight lenses (criteria section 3)
zw = {S: int(((ST["WW"].sum(1) == 0) & MASK[S]).sum()) for S in ("W10", "HF230", "HF345", "HF460")}
zw_ok = zw["HF230"] <= ZW_MAX * sizes["HF230"]; RES["checks"]["zero_weight"] = dict(counts=zw, limit=ZW_MAX * sizes["HF230"], pass_=zw_ok)
P(f"zero-weight lenses (no source pair): {zw}; HF230 limit {ZW_MAX * sizes['HF230']:.0f} -> {'PASS' if zw_ok else 'FAIL (NOT EVALUABLE)'}")

# KSY1's randoms profile (ksy1.py profile(), kinds rand / t_minus_rand), on this sums file
def rprofile(mask):
    rg, rw, rpg, rpw = sums(mask, "RWGt", "RWW", rpatch)
    er = (rg / rw * KG).reshape(60); lr = ((rg[None] - rpg) / (rw[None] - rpw) * KG).reshape(NP, 60); return er, lr
def additive_rand(S, C):
    """F1 with KSY1's randoms subtracted from both profiles: D = B21 + kappa_b ((ESD_S - R_S) - (ESD_W10 - R_W10)), with C_S."""
    eS, _ = PR[S]; eW, _ = PR["W10"]; rS, _ = rprofile(MASK[S]); rW, _ = rprofile(MASK["W10"])
    return dvec + KAP * ((eS - rS) - (eW - rW)), C

# own-form vector and covariance for klg1_lcdm.py
os.makedirs(OUTD, exist_ok=True)
_D, _C, _ = own("HF230")
if not MUT:
    np.savez(os.path.join(OUTD, f"klg1_own_{LABEL}.npz"), D=_D, C=_C, KAP=KAP, label=LABEL)

# ---------------- MUTATE: HFG1's bite planted in the measured profile (criteria section 6)
if MUT:
    allf = True
    for f in FOOTS:
        D, C, _ = own("HF230"); Dm = D.copy(); Dm[GIDX["G1M"]] *= 10 ** -0.185; cs = corners("HF230", f)
        gc = grade(cs["CENTRAL"], Dm, C); gf = grade(cs["FAVOURABLE"], Dm, C); w = word_of(gc, gf); ok = w == "FAILS"; allf &= ok
        RES["WA"][f] = dict(word=w, CENTRAL=gsum(gc), FAVOURABLE=gsum(gf), bites=ok)
        P("  " + gshow(f"[{f}] MUTATE CENTRAL", gc)); P(f"  [{f}] MUTATE word {w} -> {'BITES' if ok else 'DOES NOT BITE'}")
    RES["checks"]["MUTATE"] = dict(pass_=bool(allf)); P(f"MUTATE [{LABEL}]: {'PASS (FAILS on both footings)' if allf else 'FAIL'}")
    finish(0 if allf else 1)

# ---------------- W-A (HFG1's loop, with F1 also read with randoms subtracted)
for f in FOOTS:
    P(f"\n================ [{f}] KLG1 primary [{LABEL}]: G11a on HF230 ({sizes['HF230']:,} lenses), own data form and own covariance")
    D, C, _ = own("HF230"); cs = corners("HF230", f); gc = grade(cs["CENTRAL"], D, C); gf = grade(cs["FAVOURABLE"], D, C); w = word_of(gc, gf)
    P("  " + gshow("CENTRAL", gc)); P("  " + gshow(f"FAVOURABLE {cs['fav']}", gf)); P(f"  primary word: {w}; failing (CENTRAL): {failing(gc) or 'none'}")
    frag = {}; var = {}
    for v in ("m", "p"):
        cv = corners("HF230", f, v); gvc = grade(cv["CENTRAL"], D, C); gvf = grade(cv["FAVOURABLE"], D, C); frag[f"variant {v}"] = word_of(gvc, gvf); var[v] = gsum(gvc)
    D1, _ = additive("HF230", C); g1c = grade(cs["CENTRAL"], D1, C); g1f = grade(cs["FAVOURABLE"], D1, C); frag["F1 additive, own covariance"] = word_of(g1c, g1f)
    D1r, _ = additive_rand("HF230", C); g1rc = grade(cs["CENTRAL"], D1r, C); g1rf = grade(cs["FAVOURABLE"], D1r, C); frag["F1 additive, randoms subtracted"] = word_of(g1rc, g1rf)
    GJ = groupjk("HF230"); g2c = grade(cs["CENTRAL"], D, C, GJ); g2f = grade(cs["FAVOURABLE"], D, C, GJ); frag["F2 per-group jackknife"] = word_of(g2c, g2f)
    P("  " + gshow("F1 CENTRAL", g1c)); P("  " + gshow("F1 randoms-subtracted CENTRAL", g1rc)); P("  " + gshow("F2 CENTRAL", g2c))
    fr = sorted(k for k, v in frag.items() if v != w); wf = w + (f" (FRAGILE: {'; '.join(f'{k} reads {frag[k]}' for k in fr)})" if fr else "")
    P(f"  fragility: {frag} -> [{f}]: {wf}")
    RES["WA"][f] = dict(word=w, word_full=wf, fragile=bool(fr), CENTRAL=gsum(gc), FAVOURABLE=gsum(gf), fav_choice=cs["fav"], failing=failing(gc),
                        fragility=frag, variants_CENTRAL=var, F1_CENTRAL=gsum(g1c), F1_rand_CENTRAL=gsum(g1rc), F2_CENTRAL=gsum(g2c))
    for S in ("HF345", "HF460"):                        # information: the stricter sets' own words
        DS, CSv, _ = own(S); gsc = grade(corners(S, f)["CENTRAL"], DS, CSv); gsf = grade(corners(S, f)["FAVOURABLE"], DS, CSv)
        RES["info"][f"{S}|{f}"] = dict(word=word_of(gsc, gsf), CENTRAL=gsum(gsc)); P("  info " + gshow(f"{S} CENTRAL", gsc) + f" -> {word_of(gsc, gsf)}")

# ---------------- K0, part 2 (K1000): HFG1's HF230 CENTRAL chi^2 to 1e-9
if LABEL == "K1000":
    HJ = json.load(open(os.path.join(HFGD, "hfg1.json"))); k0c = {}
    for f in FOOTS:
        ref = HJ["WA"][f]["CENTRAL"]["chi2"]; c2 = RES["WA"][f]["CENTRAL"]["chi2"]; rel = abs(c2 / ref - 1)
        k0c[f] = dict(chi2=c2, hfg1=ref, rel=rel, pass_=bool(rel <= 1e-9))
        P(f"K0 [{f}]: HF230 CENTRAL chi2 {c2:.10f} vs hfg1.json {ref:.10f} (rel {rel:.1e}) -> {'PASS' if rel <= 1e-9 else 'FAIL'}")
    RES["checks"]["K0_chi2"] = dict(per_footing=k0c, pass_=all(v["pass_"] for v in k0c.values()))

# ---------------- K3 cross-shear null (primary data form and C_S, against zero)
ex = (lambda t: (t[0] / t[1] * KG).reshape(60))(sums(MASK["HF230"], "WGx", "WW", patch)); Dx = KAP * ex; _, Cs, _ = own("HF230")
ix = ALLIDX; c2x = float(Dx[ix] @ np.linalg.solve(Cs[np.ix_(ix, ix)], Dx[ix])); px = float(CHI2.sf(c2x, len(ix))); okx = px >= 0.01; ok_all &= okx
RES["checks"]["K3_cross"] = dict(chi2=c2x, n=len(ix), p=px, pass_=okx)
P(f"\nK3 cross-shear null on HF230: chi2 {c2x:.1f}/{len(ix)} p {px:.3g} (>= 0.01) -> {'PASS' if okx else 'FAIL'}")

# ---------------- HFG1 slice 4: twins (calibration, bite, half split, second route on sigma), verbatim; gA verbatim
hexec(HSRC[HSRC.index("def gA("): HSRC.index("\n", HSRC.index("return float(m @ Ci @ d[ix] / (m @ Ci @ m))")) + 1])
hexec(hslice("# ---------------- twins", "# ---------------- information: chi^2 anatomy"))

# ---------------- information: carried-over kappa_b (HFG1's KiDS-1000 values), random signal
KOLD = np.repeat(json.load(open(os.path.join(HFGD, "hfg1.json")))["info"]["kappa_b"], 15)
RES["info"]["kappa_b"] = [float(KAP[b * 15]) for b in range(4)]
for f in FOOTS:
    e, loo = PR["HF230"]; sg = KOLD * np.sqrt(np.diag(jkcov(loo))); Do = KOLD * e; Co = CORR * np.outer(sg, sg); cs = corners("HF230", f)
    go = grade(cs["CENTRAL"], Do, Co); gof = grade(cs["FAVOURABLE"], Do, Co)
    RES["info"][f"carried_kappa|{f}"] = dict(word=word_of(go, gof), CENTRAL=gsum(go)); P("  info " + gshow(f"[{f}] carried-over kappa_b CENTRAL", go) + f" -> {word_of(go, gof)}")
er, lr = rprofile(MASK["HF230"]); sr = np.sqrt(np.diag(jkcov(lr))); ixg = GIDX["G1M"]
RES["info"]["random_G1M_mean"] = dict(mean=float(er[ixg].mean()), sigma_median=float(np.median(sr[ixg])))
P(f"  info: KSY1-style randoms around HF230, 0.5-1.1 Mpc mean ESD {er[ixg].mean():+.4f} Msun/pc^2 (median point sigma {np.median(sr[ixg]):.4f})")

# ---------------- words
P("")
where = "ON THE NEW SHEAR" if LABEL == "LEGACY" else "ON KIDS-1000 (K0 path)"
k0ok = True
if LABEL == "K1000":
    k0ok = RES["checks"]["K0_sums"]["pass_"] and RES["checks"]["K0_chi2"]["pass_"]
evaluable = ok_all and zw_ok and k0ok
for f in FOOTS:
    lw = f"{RES['WA'][f]['word_full']} AROUND HOST-FREE LENSES {where}"
    RES["words"][f] = lw if evaluable else "NOT EVALUABLE"
    P(f"KLG1 WORD [{f}]: {RES['words'][f]}" + ("" if evaluable else f"   (would-be: {lw})"))
RES["checks"]["all_pass"] = bool(evaluable)
P(f"done [{time.time() - T0:.0f} s]. Information for Carl's decision only; changes no gate word. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0 if (k0ok or LABEL != "K1000") else 1)
