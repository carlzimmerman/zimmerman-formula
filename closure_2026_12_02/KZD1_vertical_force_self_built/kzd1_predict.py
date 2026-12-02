#!/usr/bin/env python3
"""KZD1 predictions (criteria FROZEN_CRITERIA.md section 5), computed before any DR3 or DR4 row of this lane is read.

CFG553's sealed machinery (cfg553_predict.py lines up to its 'controls' block: baryon variants and the Pred class) is
executed read-only. Models: RM-v, RM-phi, PD (both footings), NFW fitted to DR3 (CFG553's rival), and LFL1's halo
predicted in advance (four masses, Dutton-Maccio c, Cautun+20 contraction; LFL1's functions copied, K2 checks them).
Quantities: K_z/(2 pi G) on the 36-cell grid, at (R0, 1.1) and (R0, 2.0); Sigma_true, Sigma_dark, Sigma_baryon for
|z| < 1.1 and < 2.0 at R0; rho_dark,slab (mean dark density over 1.1 < |z| < 2.0 at R0).
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
Run: nice -n 10 python3 -B kzd1_predict.py
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, json, math, io, contextlib, hashlib, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C553 = os.path.join(ROOT, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions")
SEALED_SHA = "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9"
LFL1 = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "lfl1_score.py")
INPUTS_PATH = os.path.join(ROOT, "closure_2026_11_25", "SBP1_seal_paper", "SBP1_lcdm_inputs.json")
INPUTS_SHA = "f20288d8e3222a1131a0d9a29664f01d1f52cdeaaed21b9076f35d5d2a366e75"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


assert sha(os.path.join(C553, "cfg553_predictions.json")) == SEALED_SHA, "sealed CFG553 json is not the pinned file"
assert sha(INPUTS_PATH) == INPUTS_SHA, "SBP1 inputs are not the pinned file"
SEALED = json.load(open(os.path.join(C553, "cfg553_predictions.json")))
INPUTS = json.load(open(INPUTS_PATH))

# ---------------------------------------------------------------- CFG553 machinery, read-only
src = open(os.path.join(C553, "cfg553_predict.py")).read()
head = src.split("\n# ------------------------------------------------------------------ controls\nP(")[0]
assert "class Pred" in head and "def predict" in head
# CFG532's head parses a published curve compilation (an external file absent on this machine since 11-2026) that feeds
# only its comparator curve C3, never the baryons or any model; as in KAP1, that one line gets placeholder arrays in this
# read-only copy. K1 (CFG553's sealed values reproduced to 1e-6) shows the models are unaffected.
_LINE = "CR, CV, CE = parse_compilation(REVIEW_TEX)"
_PH = "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # KZD1 placeholder"
assert head.count("src = open(SRC532).read()") == 1
head = head.replace("src = open(SRC532).read()", "src = open(SRC532).read(); assert src.count(_LINE) == 1; src = src.replace(_LINE, _PH)")
NS = {"__file__": os.path.join(C553, "cfg553_predict.py"), "__name__": "cfg553_head", "_LINE": _LINE, "_PH": _PH}
os.environ.pop("CFG553_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg553_head", "exec"), NS)
Pred, VARIANTS, KZ_UNIT, R0 = NS["Pred"], NS["VARIANTS"], NS["KZ_UNIT"], NS["R0"]
G, P1_R, P1_Z, S_LIST, S_LAB = NS["G"], NS["P1_R"], NS["P1_Z"], NS["S_LIST"], NS["S_LAB"]
CENSUS = [f"B1_{l}" for l in S_LAB]
FOOTS = ("canonical", "alt")
MSUNPC3_GEVCM3 = NS["MSUNPC3_GEVCM3"]

# ---------------------------------------------------------------- LFL1's predicted halo (copied verbatim in substance)
H0 = 67.7
RHO = 3 * (H0 / 1e3) ** 2 / (8 * math.pi * G)
MASSES = INPUTS["M200_list"]


def nfw_M(M200, c, r):
    r200 = (3 * M200 / (4 * math.pi * 200 * RHO)) ** (1 / 3); rs = r200 / c; m = math.log(1 + c) - c / (1 + c)
    x = np.asarray(r) / rs
    return M200 * (np.log1p(x) - x / (1 + x)) / m


def c200(M200):
    cm = INPUTS["c_M"]; return 10 ** (cm["a"] + cm["b"] * math.log10(M200 * cm["h_pivot"] / cm["pivot_Msun_over_h"]))


def cautun_dm(M200, c, Mb, r_out):
    p = INPUTS["contraction"]["cautun20"]; Mt0 = nfw_M(M200, c, r_out); Mdm0 = (1 - p["f_b_cosmic"]) * Mt0; m = Mdm0.copy()
    for _ in range(200):
        m = 0.5 * m + 0.5 * p["A"] * (Mt0 / (m + Mb(r_out))) ** p["B"] * Mdm0
    return m


def baryon_profile(d, var):
    R2 = np.array(d["grids"]["P2_R"])
    N = d["predictions"]["footing_independent"]["NFW"][var]; f = N["NFW_fit"]
    Vb2 = np.array(N["P2"]["Vc"]) ** 2 - G * nfw_M(f["M200"], f["c"], R2) / R2
    Mb = np.maximum.accumulate(np.maximum(R2 * Vb2 / G, 0.0))
    return lambda r: np.interp(np.asarray(r), R2, Mb, left=0.0, right=Mb[-1]) * np.where(np.asarray(r) < R2[0], (np.asarray(r) / R2[0]) ** 3, 1.0)


def halo_V(d, M200, var, r):
    r = np.asarray(r, dtype=float); Mb = baryon_profile(d, var)
    return np.sqrt(G * (Mb(r) + cautun_dm(M200, c200(M200), Mb, r)) / r)


class LCDMPred:
    """CFG553's baryon field (mix) + LFL1's contracted spherical halo."""

    def __init__(self, M200, var):
        V = VARIANTS[var]; self.mix = V["mix"]; self.rho_b = V["rho"]; self.kind = "LCDM"
        self.Mb = baryon_profile(SEALED, var); self.M200 = M200; self.c = c200(M200)
        self.rt = np.geomspace(0.05, 400.0, 4000)
        self.Mdm = cautun_dm(M200, self.c, self.Mb, self.rt)
        self.dMdr = np.gradient(self.Mdm, self.rt)

    def gRz(self, R, z):
        R = np.asarray(R, float); z = np.abs(np.asarray(z, float))
        dR = sum(c * b.m.gRz(R, z)[0] for b, c in self.mix.parts)
        dz = sum(c * b.m.gRz(R, z)[1] for b, c in self.mix.parts)
        r = np.sqrt(R ** 2 + z ** 2)
        gr = G * np.interp(r, self.rt, self.Mdm) / r ** 2
        return dR + gr * R / r, dz + gr * z / r

    def Kz(self, R, z):
        return self.gRz(R, z)[1]

    def rho_dark(self, R, z):
        r = np.sqrt(np.asarray(R, float) ** 2 + np.asarray(z, float) ** 2)
        return np.interp(r, self.rt, self.dMdr) / (4 * math.pi * r ** 2)


def quantities(pm):
    K = np.array([[pm.Kz(np.full(1, R), np.full(1, z))[0] / KZ_UNIT for z in P1_Z] for R in P1_R])
    k11 = float(pm.Kz(np.array([R0]), np.array([1.1]))[0] / KZ_UNIT)
    k20 = float(pm.Kz(np.array([R0]), np.array([2.0]))[0] / KZ_UNIT)
    out = dict(Kz_grid=K.tolist(), Kz11_R0=k11, Kz20_R0=k20)
    for zt, tag in ((1.1, "11"), (2.0, "20")):
        zc = np.linspace(0.0, zt, 4001); Rc = np.full_like(zc, R0)
        sb = 2 * np.trapz(pm.rho_b(Rc, zc), zc) / 1e6
        sd = 2 * np.trapz(pm.rho_dark(Rc, zc), zc) / 1e6
        out[f"Sigma{tag}_baryon"] = float(sb); out[f"Sigma{tag}_dark"] = float(sd); out[f"Sigma{tag}_true"] = float(sb + sd)
    rs = (out["Sigma20_dark"] - out["Sigma11_dark"]) / (2 * 900.0)      # Msun/pc^3
    out["rho_dark_slab_Msun_pc3"] = rs; out["rho_dark_slab_GeV_cm3"] = rs * MSUNPC3_GEVCM3
    return out


LOG, CHK = [], []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def check(ok, msg):
    CHK.append((bool(ok), msg)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")


P("KZD1 predictions (criteria FROZEN_CRITERIA.md section 5). Before any DR3 or DR4 row of this lane. kappa = 1/2 FITTED.")
res = {"canonical": {}, "alt": {}, "footing_independent": {}}
for foot in FOOTS:
    for kind in ("RMv", "RMphi", "PD"):
        res[foot][kind] = {}
        for var in CENSUS:
            res[foot][kind][var] = quantities(Pred(kind, var, foot))
res["footing_independent"]["NFW"] = {var: quantities(Pred("NFW", var, "canonical")) for var in CENSUS}
res["footing_independent"]["LCDM_predicted"] = {}
for i, M in enumerate(MASSES):
    res["footing_independent"]["LCDM_predicted"][f"M{i}"] = {var: dict(quantities(LCDMPred(M, var)), M200=M, c200=c200(M)) for var in CENSUS}

# ---------------------------------------------------------------- K1: sealed CFG553 values reproduced
dev = 0.0
for foot in FOOTS:
    for kind in ("RMv", "RMphi", "PD"):
        for var in CENSUS:
            S = SEALED["predictions"][foot][kind][var]["P1"]; M = res[foot][kind][var]
            dev = max(dev, abs(M["Kz11_R0"] / S["Kz11_R0"] - 1), float(np.max(np.abs(np.array(M["Kz_grid"]) / np.array(S["Kz_o2piG"]) - 1))))
            S3 = SEALED["predictions"][foot][kind][var]["P3"]
            dev = max(dev, abs(M["Sigma11_true"] / S3["Sigma11_true_Msun_pc2"] - 1))
for var in CENSUS:
    S = SEALED["predictions"]["footing_independent"]["NFW"][var]; M = res["footing_independent"]["NFW"][var]
    dev = max(dev, abs(M["Kz11_R0"] / S["P1"]["Kz11_R0"] - 1), float(np.max(np.abs(np.array(M["Kz_grid"]) / np.array(S["P1"]["Kz_o2piG"]) - 1))),
              abs(M["Sigma11_true"] / S["P3"]["Sigma11_true_Msun_pc2"] - 1))
check(dev < 1e-6, f"K1 CFG553 sealed K_z grid, Kz11_R0 and Sigma11_true reproduced (RM-v, RM-phi, PD, NFW; both footings; 5 s): max rel dev {dev:.2e}")

# ---------------------------------------------------------------- K2: LFL1's halo_V reproduced (its own module)
spec = importlib.util.spec_from_file_location("lfl1_score", LFL1); L = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(L)
Rt = np.array(SEALED["grids"]["P2_R"] + SEALED["grids"]["P5_R"], float)
d2 = max(float(np.max(np.abs(L.halo_V(SEALED, M, v, Rt) / halo_V(SEALED, M, v, Rt) - 1))) for M in MASSES for v in CENSUS)
check(d2 < 1e-6, f"K2 LFL1 halo_V reproduced by the copied functions (4 masses x 5 s, P2 + P5 radii): max rel dev {d2:.2e}")
# the K_z machinery of the LCDM class vs V_c: in-plane circular speed of baryons (mix) + halo vs LFL1 (information)
pm = LCDMPred(MASSES[2], "B1_s1"); Rp = np.array([8.122, 12.0, 20.0])
vmix = np.sqrt(Rp * pm.gRz(Rp, np.full_like(Rp, NS["ZC0"]))[0]); vl = halo_V(SEALED, MASSES[2], "B1_s1", Rp)
P(f"  info: LCDM class in-plane V_c (disc baryons + halo) {np.round(vmix, 2).tolist()} vs LFL1 spherical-baryon V_c {np.round(vl, 2).tolist()} km/s at R {Rp.tolist()}")


# ---------------------------------------------------------------- bands
def band(models, q, cell=None):
    v = []
    for m in models:
        for var in CENSUS:
            x = m[var][q]
            v.append(x[cell[0]][cell[1]] if cell else x)
    return [min(v), max(v)]


QS = ("Kz11_R0", "Kz20_R0", "Sigma11_true", "Sigma11_dark", "Sigma20_true", "rho_dark_slab_Msun_pc3", "rho_dark_slab_GeV_cm3")
bands = {}
for foot in FOOTS:
    B = bands[foot] = {}
    for kind in ("RMv", "RMphi", "PD"):
        B[kind] = {q: band([res[foot][kind]], q) for q in QS}
    B["bracket"] = {q: [B[k][q] for k in ("RMv", "RMphi", "PD")] for q in QS}
lcdm = list(res["footing_independent"]["LCDM_predicted"].values())
bands["footing_independent"] = {"NFW": {q: band([res["footing_independent"]["NFW"]], q) for q in QS},
                                "LCDM_predicted": {q: band(lcdm, q) for q in QS}}
P("\nBands at R0 (census s band; LCDM = hull over 4 masses x 5 s):")
for q in QS:
    row = f"  {q:<24}"
    for foot in FOOTS:
        row += f" {foot[:5]} RMv {bands[foot]['RMv'][q][0]:.3f}-{bands[foot]['RMv'][q][1]:.3f} RMphi {bands[foot]['RMphi'][q][0]:.3f}-{bands[foot]['RMphi'][q][1]:.3f} PD {bands[foot]['PD'][q][0]:.3f}-{bands[foot]['PD'][q][1]:.3f} |"
    row += f" NFW {bands['footing_independent']['NFW'][q][0]:.3f}-{bands['footing_independent']['NFW'][q][1]:.3f} LCDMpred {bands['footing_independent']['LCDM_predicted'][q][0]:.3f}-{bands['footing_independent']['LCDM_predicted'][q][1]:.3f}"
    P(row)
P("\nK_z/(2 pi G) at s = 1, z = 0.5 / 1.1 / 2.0 kpc, by R (canonical RMv | canonical PD | NFW | LCDM M200 1.17e12):")
for i, R in enumerate(P1_R):
    f = lambda m: "/".join(f"{x:6.1f}" for x in m["B1_s1"]["Kz_grid"][i])
    P(f"  R {R:4.1f}  {f(res['canonical']['RMv'])} | {f(res['canonical']['PD'])} | {f(res['footing_independent']['NFW'])} | {f(res['footing_independent']['LCDM_predicted']['M2'])}")

out = dict(lane="KZD1", criteria="FROZEN_CRITERIA.md (committed alone 361da677a3 local / e348fa3fb8 origin)", sealed_cfg553_sha256=SEALED_SHA,
           lcdm_inputs_sha256=INPUTS_SHA, R0_model=R0, P1_R=P1_R.tolist(), P1_z=P1_Z.tolist(), s_list=S_LIST, s_labels=S_LAB,
           kz_unit_note="K_z/(2 pi G) in Msun/pc^2; Sigma in Msun/pc^2; rho in Msun/pc^3 and GeV/cm^3",
           predictions=res, bands=bands, checks=[dict(ok=o, msg=m) for o, m in CHK], kappa="1/2 FITTED")
json.dump(out, open(os.path.join(HERE, "kzd1_predictions.json"), "w"), indent=1, sort_keys=True)
open(os.path.join(HERE, "kzd1_predict.out"), "w").write("\n".join(LOG) + "\n")
h = sha(os.path.join(HERE, "kzd1_predictions.json"))
open(os.path.join(HERE, "PREDICTIONS_HASH.txt"), "w").write(f"{h}  kzd1_predictions.json\n")
P(f"\nchecks {sum(o for o, _ in CHK)}/{len(CHK)}; sha256 kzd1_predictions.json {h}")
sys.exit(0 if all(o for o, _ in CHK) else 1)
