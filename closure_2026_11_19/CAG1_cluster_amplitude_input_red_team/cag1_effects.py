#!/usr/bin/env python3
"""CAG1 (FROZEN_CRITERIA.md): decompose ESH1's form B cluster amplitude gap (eRASS1 x HSC, H-Z combined L_out) into input assumptions.
Reuses ESH1's grader read-only: esh1_grade.py is exec'd up to its read-out (definitions, data, weights, models), nothing is written there.
    python3 -I cag1_effects.py            # all effects, joint sum, LCDM non-lensing variants, checks -> cag1_results.json, cag1.out
    python3 -I cag1_effects.py --mutate   # MUTATE: model-input effects with the wrong sign -> cag1_results_MUTATE.json, cag1_MUTATE.out
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
T0 = time.time()
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); ESH = os.path.join(os.path.dirname(HERE), "ESH1_erass1_independent_shear_outer")
SRC = open(os.path.join(ESH, "esh1_grade.py")).read(); SRC = SRC[:SRC.index("RES = dict(tag=TAG")]
_argv = sys.argv; sys.argv = [os.path.join(ESH, "esh1_grade.py")]
E = {"__file__": os.path.join(ESH, "esh1_grade.py"), "__name__": "esh1_ro"}; exec(compile(SRC, "esh1_grade_ro", "exec"), E); sys.argv = _argv
F, NS, NZ = E["F"], E["NS"], E["NZ"]; RM = F.RM; np_ = np
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
# ---- gas extension with an optional tail cut (G4); identical to the record's code when CUT_X is huge
G2TXT = F.GC2; ln = "    sh = np.where(r > Rm, sm*(r/Rm)**-GC2_SLOPE, sh)\n"; assert G2TXT.count(ln) == 1
exec(G2TXT.replace(ln, ln + "    sh = np.where(r > CUT_X*Rm, 0.0, sh)\n"), NS); NS["CUT_X"] = 1e9
SLOPE0 = NS["GC2_SLOPE"]
def shape_M(x, slope):
    """record gas shape: M(<x R500)/M(<R500) for beta 2/3, rc 0.15 R500, power-law tail slope beyond R500."""
    r = np.logspace(-3, np.log10(max(3.0, 2 * x)), 4000); sh = (1 + (r / 0.15) ** 2) ** -1.0; sm = (1 + (1 / 0.15) ** 2) ** -1.0
    sh = np.where(r > 1, sm * r ** -slope, sh); dm = r ** 2 * sh; M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]
    return float(np.interp(x, r, M) / np.interp(1.0, r, M))
# ---- K18 total stellar mass (21 clusters, Table 2)
def mstar_k18(M500): return 10 ** (12.71 + 0.59 * (math.log10(M500) - 14.5))
CEN = dict(k=1.091, s=1.0, slope=SLOPE0, cut=1e9, g5=0.0, star="k18")
def cfg(**kw): d = dict(CEN); d.update(kw); return d
BASE = dict(k=1.012, s=1.0, slope=SLOPE0, cut=1e9, g5=0.0, star=0.034)   # ESH1's chain exactly
def fstar_of(c, p):
    mg = c["MGAS500"] * 1e11 * p["k"] * 10 ** p["g5"]
    if p["star"] == "k18": return mstar_k18(c["M500cat"] * 1e13) / mg
    if isinstance(p["star"], str) and p["star"].startswith("f500_"): return float(p["star"][5:]) * c["M500cat"] * 1e13 / mg
    return float(p["star"])
_C = {}
def formb_cl(c, p, h, foot="canonical"):
    fs = fstar_of(c, p); key = (c["name"], h, foot, p["k"], p["s"], p["slope"], p["cut"], p["g5"], round(fs, 10))
    if key not in _C:
        z = c["cat_z"]; q = F.qd(z, h); NS["GC2_SLOPE"] = p["slope"]; NS["CUT_X"] = p["cut"]
        x = p["s"] ** (1 / 3); mg = c["MGAS500"] * 1e11 * p["k"] * 10 ** p["g5"] * shape_M(x, p["slope"]) * q ** 2.5; R5 = c["R500_kpc"] / 1e3 * x * q
        Rp, o = E["formb_full"](mg, R5, z, fs, False, foot); _C[key] = (Rp, o, q, fs)
        NS["GC2_SLOPE"] = SLOPE0; NS["CUT_X"] = 1e9
    return _C[key]
def model_formb(p, h, foot="canonical"):
    def fn(c, r):
        Rp, o, q, _ = formb_cl(c, p, h, foot); ds, sg = o["B"]
        DS = q * E["interp_log"](Rp, ds, q * r); SG = q * E["interp_log"](Rp, sg, q * r); return DS / (1 - c["Lz"] * SG)
    return fn
# ---- LCDM non-lensing variants (reference cosmology, catalogue h70 units)
cosmo = E["cosmo"]; from colossus.halo import concentration
def r500_of(M, z):  # Mpc (h70), M in M_sun
    rho = cosmo.rho_c(z) * 0.7 ** 2 * 1e9  # M_sun / Mpc^3
    return (3 * M / (4 * math.pi * 500 * rho)) ** (1 / 3)
_L = {}
def lcdm_gas_M(c, p, fg):
    key = (c["name"], p["k"], p["s"], p["slope"], p["g5"], fg)
    if key not in _L:
        x = p["s"] ** (1 / 3); R5c = c["R500_kpc"] / 1e3 * x; mg5 = c["MGAS500"] * 1e11 * p["k"] * 10 ** p["g5"] * shape_M(x, p["slope"])
        M = mg5 / fg
        for _ in range(200):
            Rn = r500_of(M, c["cat_z"]); Mn = mg5 * shape_M(Rn / R5c, p["slope"]) / fg
            if abs(Mn / M - 1) < 1e-8: M = Mn; break
            M = Mn
        _L[key] = M
    return _L[key]
def nfw500(M, c, r):
    cc = concentration.concentration(M * cosmo.h, "500c", c["cat_z"], model="diemer19")
    return E["nfw_model"](M, cc, c["cat_z"], "500c", r, True, c["Lz"])
def model_lcdm_gas(p, fg=0.131): return lambda c, r: nfw500(lcdm_gas_M(c, p, fg), c, r)
def model_lcdm_hse(fac): return lambda c, r: nfw500(c["M500cat"] * 1e13 * fac, c, r)
# ---- grading on H-Z combined
BINS = ("H_z1", "H_z2", "H_z3")
def hz(fn):
    gs = []
    for b in BINS:
        R, d, s = E["dset"](b); gs.append(E["grade"](R, d, s, E["stack"](E["ZB"][b], R, fn)))
    L = E["comb"](gs, "L"); La = E["comb"]([dict(out=g["anc"]) for g in gs], "L")
    return dict(L=L["v"], sL=L["s"], La=La["v"], sLa=La["s"])
RES = dict(tag=TAG, checks={}, effects={}, lcdm={})
P(f"CAG1{(' ' + TAG) if TAG else ''}: input red team of ESH1's cluster amplitude gap (eRASS1 x HSC H-Z combined); kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# ---- KA: reproduce ESH1
ST = json.load(open(os.path.join(ESH, "esh1_results.json")))["HZ_combined"]
ka = {}
for fs in (0.034, 0.0615):
    for h in (0.672, 0.686):
        g = hz(model_formb(dict(BASE, star=fs), h)); ka[f"{fs}|{h}"] = (g["L"], ST["formB"][f"canonical|{fs}|{h}"]["L"]["v"])
g = hz(E["model_lcdm_cat"]); ka["lcdm_cat"] = (g["L"], ST["lcdm"]["cat_M500"]["L"]["v"])
okKA = all(abs(a - b) <= (0.002 if k == "lcdm_cat" else 0.001) for k, (a, b) in ka.items())
for k, (a, b) in ka.items(): P(f"KA {k}: re-run {a:+.4f}  ESH1 stored {b:+.4f}")
P(f"KA {'PASS' if okKA else 'FAIL'}"); RES["checks"]["KA"] = dict(ok=okKA, vals=ka)
c0 = E["ZB"]["H_z2"][0]; _, oc, _, _ = formb_cl(c0, BASE, 0.672, "canonical"); _, oa, _, _ = formb_cl(c0, BASE, 0.672, "alt")
kf = float(np.nanmax(np.abs(oa["B"][0] / oc["B"][0] - 1))); P(f"KF footings max rel |d| {kf:.1e} -> {'PASS one profile serves both' if kf < 1e-6 else 'DIFFER'}"); RES["checks"]["KF"] = kf
H = 0.672
B0 = hz(model_formb(BASE, H)); G0 = B0["L"]; P(f"G0 (base, h {H}) L_out {G0:+.4f} +- {B0['sL']:.4f}; L_anc {B0['La']:+.4f}")
LG0 = hz(model_lcdm_gas(BASE)); LH0 = hz(model_lcdm_hse(0.8)); LC0 = ka["lcdm_cat"][0]
P(f"LCDM base: cat {LC0:+.4f}; gas (f_gas 0.131) {LG0['L']:+.4f} (anc {LG0['La']:+.4f}); HSE x0.8 {LH0['L']:+.4f}")
def eff(name, ps, status, lcdm=True):
    """ps: dict end -> param set (relative to BASE). Delta = L0 - L_new for form B (and LCDM-gas when the effect is a gas input)."""
    out = dict(status=status)
    for end, p in ps.items():
        g = hz(model_formb(p, H)); o = dict(dB=G0 - g["L"], dB_anc=B0["La"] - g["La"])
        if lcdm: lg = hz(model_lcdm_gas(p)); o["dLgas"] = LG0["L"] - lg["L"]
        out[end] = o
    RES["effects"][name] = out
    P(f"  {name:34s} [{status}] " + "; ".join(f"{e}: dB {o['dB']:+.4f} (anc {o['dB_anc']:+.4f})" + (f", dLCDMgas {o['dLgas']:+.4f}" if 'dLgas' in o else '') for e, o in out.items() if e != 'status'))
    return out
sg = -1 if MUT else 1
P("\n== single effects (Delta > 0 closes form B's gap):")
kc = 1.012 * (1.091 / 1.012) ** sg; kl = 1.012 * (1.034 / 1.012) ** sg; kh = 1.012 * (0.106 / 0.080) ** sg
eff("G1 gas normalisation", {"central": dict(BASE, k=kc), "low": dict(BASE, k=kl), "high": dict(BASE, k=kh)}, "SUPPORTED")
eff("G2 aperture R500", {"low": dict(BASE, s=0.896), "high": dict(BASE, s=1.008), "HSE_1/2.1": dict(BASE, s=1 / 2.1)}, "SUPPORTED c0; HSE bracket")
eff("G3 tail slope", {"low": dict(BASE, slope=2.6756), "high": dict(BASE, slope=3.0711)}, "SUPPORTED c0")
eff("G4 no gas beyond 1.5 R500", {"bracket": dict(BASE, cut=1.5)}, "BRACKET ONLY")
eff("G5 clumping / T / Eddington", {"low": dict(BASE, g5=-0.02), "high": dict(BASE, g5=0.01)}, "SUPPORTED range, c0")
st_c = "k18" if not MUT else 0.0
eff("S1 stars", {"central": dict(BASE, star=st_c), "low": dict(BASE, star="f500_0.010" if not MUT else 0.0), "high": dict(BASE, star="f500_0.020" if not MUT else 0.0)}, "SUPPORTED", lcdm=False)
fsv = [fstar_of(c, dict(BASE, star="k18")) for c in E["A63"] if c["MGAS500"] > 0]; fsj = [fstar_of(c, cfg()) for c in E["A63"] if c["MGAS500"] > 0]
P(f"KS: per-cluster K18 f* = M*/M_gas median {np.median(fsv):.3f} (16-84 {np.percentile(fsv,16):.3f}-{np.percentile(fsv,84):.3f}); after G1 central {np.median(fsj):.3f} -> {'PASS' if 0.08 <= np.median(fsv) <= 0.40 else 'FAIL'}")
RES["checks"]["KS"] = dict(med=float(np.median(fsv)), med_joint=float(np.median(fsj)))
# D5 stacking weights: recompute W, Lz with other n(z)
def set_weights(z0, cut):
    ZS = E["ZS"]; NZ_ = ZS ** 2 * np.exp(-(ZS / z0) ** 1.5)
    for c in E["CL"]:
        m = ZS > c["z"] + cut; nb = np.trapz(NZ_ * m, ZS); sc = np.array([E["sigcr_inv"](c["z"], z) for z in ZS[m]]); Lz = np.trapz(NZ_[m] * sc, ZS[m]) / nb
        c.update(nbg=nb, Lz=Lz, W=nb * Lz ** 2 / E["DA"](c["z"]) ** 2)
d5 = {}
for z0, cut in ((0.5, 0.2), (0.7, 0.2), (0.6, 0.1), (0.6, 0.3)):
    set_weights(z0, cut); d5[f"z0 {z0} cut {cut}"] = G0 - hz(model_formb(BASE, H))["L"]
set_weights(0.6, 0.2); assert abs(hz(model_formb(BASE, H))["L"] - G0) < 1e-9
RES["effects"]["D5 stacking weights"] = dict(status="SUPPORTED range, c0", ends=d5, low=min(d5.values()), high=max(d5.values()))
P(f"  D5 stacking weights: " + "; ".join(f"{k}: {v:+.4f}" for k, v in d5.items()))
DATA = {"D1 photo-z / dilution": (-0.0096, -0.035, 0.015), "D2 shear m": (0.0, -0.004, 0.004), "D3 miscentring": (0.0, -0.005, 0.0),
        "D4 reduced shear": (0.0, -0.01, 0.01), "D5 stacking weights": (0.0, RES["effects"]["D5 stacking weights"]["low"], RES["effects"]["D5 stacking weights"]["high"]),
        "D6 poor-fit exclusion (bracket)": (0.0, -0.020, 0.0)}
RES["data_side"] = {k: dict(central=a, low=b, high=c) for k, (a, b, c) in DATA.items()}
Dd = sum(v[0] for k, v in DATA.items() if "bracket" not in k)
# ---- joint (supported centrals together)
P("\n== joint run (G1 central + S1 central; G2, G3, G5 at 0):")
JP = cfg(k=kc, star=st_c)
out = {}
for h in (0.672, 0.686):
    b0 = hz(model_formb(BASE, h)); j = hz(model_formb(JP, h)); out[h] = dict(G0=b0["L"], L=j["L"], La=j["La"], dIn=b0["L"] - j["L"], dIn_anc=b0["La"] - j["La"], sL=j["sL"])
    P(f"  h {h}: G0 {b0['L']:+.4f} -> joint L_out {j['L']:+.4f} (Delta_in {b0['L'] - j['L']:+.4f}); L_anc {b0['La']:+.4f} -> {j['La']:+.4f}")
lgJ = hz(model_lcdm_gas(JP)); RES["lcdm"] = dict(cat=LC0, gas_base=LG0, gas_joint=lgJ, hse08=LH0, hse_bracket=hz(model_lcdm_hse(1 / 2.1)), gas_fg0106=hz(model_lcdm_gas(BASE, 0.106)), gas_fg0106_joint=hz(model_lcdm_gas(JP, 0.106)))
for k, v in RES["lcdm"].items():
    if isinstance(v, dict): P(f"  LCDM {k}: L_out {v['L']:+.4f} (anc {v['La']:+.4f})")
sumsingles = sum(RES["effects"][n]["central"]["dB"] for n in ("G1 gas normalisation", "S1 stars"))
# ---- residual and words
def halfr(n): e = RES["effects"][n]; return (max(e["high"]["dB"], e["low"]["dB"], e.get("central", {"dB": 0})["dB"]) - min(e["high"]["dB"], e["low"]["dB"], e.get("central", {"dB": 0})["dB"])) / 2
SUP = ["G1 gas normalisation", "G2 aperture R500", "G3 tail slope", "G5 clumping / T / Eddington", "S1 stars"]
hr = {n: halfr(n) for n in SUP}; hr.update({k: (v[2] - v[1]) / 2 for k, v in DATA.items() if "bracket" not in k})
def words(R, sR):
    Z = R / sR
    if abs(Z) <= 2: return "CLOSED"
    if Z > 2 and R < 0.10: return "REDUCED TO <0.1 dex"
    if Z > 2 and R >= 0.12: return "ROBUST"
    return "NO VERDICT"
sR = math.sqrt(0.0278 ** 2 + sum(v ** 2 for v in hr.values()))
R = out[0.672]["G0"] - out[0.672]["dIn"] - Dd; W = words(R, sR)
P(f"\n== residual (h 0.672): R = G0 {out[0.672]['G0']:+.4f} - Delta_in {out[0.672]['dIn']:+.4f} - Delta_d {Dd:+.4f} = {R:+.4f} +- {sR:.4f} (Z {R/sR:+.2f}) -> {W}")
P("   half ranges: " + "; ".join(f"{k} {v:.4f}" for k, v in hr.items()))
# FRAGILE: one supported effect at an end (others central). Shift = end - central of that effect.
fr = {}
Rh = out[0.686]["G0"] - out[0.686]["dIn"] - Dd; wh = words(Rh, sR); P(f"   h 0.686: R {Rh:+.4f} -> {wh}")
if wh != W: fr["h 0.686"] = wh
for n in SUP:
    e = RES["effects"][n]; c = e.get("central", {"dB": 0.0})["dB"]
    for end in ("low", "high"):
        Rx = R - (e[end]["dB"] - c); w = words(Rx, sR); e[end]["R_if"] = Rx
        if w != W: fr[f"{n} {end}"] = f"{w} (R {Rx:+.4f})"
for k, (c, lo, hi) in DATA.items():
    if "bracket" in k: continue
    for end, v in (("low", lo), ("high", hi)):
        Rx = R - (v - c); w = words(Rx, sR)
        if w != W: fr[f"{k} {end}"] = f"{w} (R {Rx:+.4f})"
P(f"   FRAGILE: {fr if fr else 'no'}")
# joint at the gas high end (HSC-XXL) with stars: reported
jh = hz(model_formb(cfg(k=kh, star=st_c), 0.672)); Rjh = out[0.672]["G0"] - (out[0.672]["G0"] - jh["L"]) - Dd
P(f"   reported: joint with G1 at its HSC-XXL end + S1 central: R {Rjh:+.4f} -> {words(Rjh, sR)}")
RES.update(G0=out[0.672]["G0"], joint=out, Dd=Dd, R=R, sR=sR, word=W, fragile=fr, halfranges=hr, sum_singles_in=sumsingles, R_joint_gas_high=Rjh)
# LCDM residuals (same data side)
for lab, base, joint in (("LCDM-gas f_gas 0.131", LG0["L"], lgJ["L"]), ("LCDM-cat (lensing-calibrated)", LC0, LC0), ("LCDM-HSE x0.8", LH0["L"], LH0["L"])):
    P(f"   {lab}: base L_out {base:+.4f}; after supported inputs {joint:+.4f}; minus data side {joint - Dd:+.4f}")
RES["runtime_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, f"cag1_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"cag1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
P(f"runtime {time.time() - T0:.1f} s")
