#!/usr/bin/env python3
"""LFL1: a like-for-like Milky Way test, prediction against prediction (FROZEN_CRITERIA.md, a191b4f001).

F = form B, CFG553's sealed RM-v curves (both footings, never pooled). L = a halo predicted in advance (the seal note's
frozen inputs: four masses, Dutton-Maccio concentration, Cautun+20 contraction, the same census baryons). Neither has a
parameter fitted to any rotation curve. The measurement files, the points kept, the covariance and the minimisation
over the baryon scale are MWB1's: its Sealed class, chi2_min, score_curve, dist and R0_SET are imported unchanged.
LFL1 prints its own label beside the sealed one and never replaces it.

  python3 -B lfl1_score.py --checks               K1-K3 and the required precision (no DR4 byte is read)
  python3 -B lfl1_score.py --dr3-rehearsal        Ou+24 and Eilers+19 as MWB1's rehearsal encodes them, NON-SCORING
  python3 -B lfl1_score.py --score a.json b.json  Gaia DR4 measurement files (MWB1's schema)
  LFL1_MUTATE=1  F and L exchanged in the label step (K3 must fail);  LFL1_MUTATE=2  the four masses doubled (K1 must fail)
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import hashlib, importlib.util, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("LFL1_MUTATE", "0")
PIN = {  # sha256 of the files this lane leans on, as deposited
    "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py": "661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd",
    "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json": "f20288d8e3222a1131a0d9a29664f01d1f52cdeaaed21b9076f35d5d2a366e75",
    "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_predicted.json": "9057c23a5c10092dbefd0674f0d750a33db5ce35317a0a3559b1e6b0a6299453",
}
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


for rel, want in PIN.items():
    if hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest() != want:
        raise SystemExit(f"REFUSED: {rel} is not the pinned file")
_spec = importlib.util.spec_from_file_location("mwb1_score", os.path.join(ROOT, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"))
MW = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(MW)
INPUTS = json.load(open(os.path.join(ROOT, "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json")))
MASSES = [m * (2.0 if MUT == "2" else 1.0) for m in INPUTS["M200_list"]]
G = 4.30091e-6; H0 = 67.7; RHO = 3 * (H0 / 1e3) ** 2 / (8 * math.pi * G)      # the seal note's (CFG514 / CFG553) conventions
EXCL, GAP = 0.0027, 9.0


# ------------------------------------------------------------------ the predicted halo (copied from SBP1_lcdm_predicted.py, not imported; K1 checks the copy)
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


class Halo:
    """The predicted halo tabulated as MWB1 tabulates the sealed models: five s values on the P2 + P5 radii."""
    def __init__(self, S):
        self.S = S; self.sg = S.sg; self.s = S.s; self.Rc = S.Rc
        self.tab = {i: np.array([halo_V(S.d, M, v, S.Rc) for v in MW.VAR]) for i, M in enumerate(MASSES)}

    def curve(self, model, foot, R):
        C = self.tab[int(model)]
        CR = np.array([np.interp(R, self.Rc, c) for c in C])
        return np.array([[np.interp(s, self.s, CR[:, j]) for j in range(len(R))] for s in self.sg])

    def band(self, r):
        v = [float(np.interp(r, self.Rc, c)) for i in self.tab for c in self.tab[i]]
        return min(v), max(v)


# ------------------------------------------------------------------ the label
def lfl_label(pF, pL, delta):
    if MUT == "1":
        delta = -delta
    if pF < EXCL and pL < EXCL:
        return "BOTH EXCLUDED"
    if delta >= GAP:
        return "FORM B PREFERRED"
    if delta <= -GAP:
        return "PREDICTED HALO PREFERRED"
    return "LEVEL"


def scalar_label(dF, dL):
    if MUT == "1":
        dF, dL = dL, dF
    if dF >= 3 and dL >= 3:
        return "BOTH EXCLUDED"
    if dF <= 2 and dL >= 3:
        return "FORM B PREFERRED"
    if dL <= 2 and dF >= 3:
        return "PREDICTED HALO PREFERRED"
    return "LEVEL"


SCAL = (("P2_Vc_R0", 8.122), ("P2_V20", 20.0), ("P5_V30", 30.0), ("P5_V40", 40.0), ("P5_V50", 50.0), ("P5_V60", 60.0))


def one(S, H, A, foot, R0_used, lite=False):
    c = A["curve"]
    R = np.array(c["R"], dtype=float) * 8.122 / R0_used
    V = np.array(c["V"], dtype=float); st = np.array(c["sigma_stat"], dtype=float); nf = float(c.get("norm_frac", 0.0))
    keep = (R >= S.Rc[0]) & (R <= S.Rc[-1]); R, V, st = R[keep], V[keep], st[keep]
    fl = S.floors["P2"]; N = len(R)
    cF, sF = MW.chi2_min(S, "RMv", foot, R, V, st, nf, fl)
    cN = float("nan") if lite else MW.chi2_min(S, "NFW", foot, R, V, st, nf, fl)[0]
    cL = [MW.chi2_min(H, str(i), foot, R, V, st, nf, fl)[0] for i in range(len(MASSES))]
    k = int(np.argmin(cL)); pF, pL = float(chi2dist.sf(cF, N)), float(chi2dist.sf(cL[k], N))
    out = dict(N=N, chi2_F=cF, s_F=sF, chi2_L=cL, best_mass=MASSES[k], chi2_L_best=cL[k], delta=cL[k] - cF, p_F=pF, p_L=pL,
               chi2_fitted_NFW_info=cN, label=lfl_label(pF, pL, cL[k] - cF), scalars={})
    sc = {} if lite else MW.score_curve(S, A, foot, R0_used)
    for q, r in SCAL:
        if q in sc:
            m, sig = sc[q]["value"], sc[q]["sigma"]
            Fb = S.band("RMv", foot, q)[:2]; Lb = H.band(r)
            dF, dL = MW.dist(m, sig, *Fb), MW.dist(m, sig, *Lb)
            out["scalars"][q] = dict(value=m, sigma=sig, F_band=Fb, L_band=Lb, d_F=dF, d_L=dL, label=scalar_label(dF, dL))
    return out


def score(S, H, A):
    res = {}
    for foot in MW.FOOTS:
        r0s = [float(A["R0_kpc"])] + [r for r in MW.R0_SET if abs(r - float(A["R0_kpc"])) > 1e-9]
        per = [one(S, H, A, foot, r0) for r0 in r0s]
        first = per[0]; rows = {"vector": first["label"] if len({p["label"] for p in per}) == 1 else "LEVEL (R0 dependent)"}
        for q in first["scalars"]:
            labs = {p["scalars"][q]["label"] for p in per if q in p["scalars"]}
            rows[q] = first["scalars"][q]["label"] if len(labs) == 1 and all(q in p["scalars"] for p in per) else "LEVEL (R0 dependent)"
        res[foot] = dict(labels=rows, detail=first)
    return res


def show(tag, r):
    for foot in MW.FOOTS:
        d = r[foot]["detail"]
        P(f"  [{foot}] {tag}: N {d['N']}; chi2 form B {d['chi2_F']:.2f} (s {d['s_F']:.3f}); predicted halo "
          + " / ".join(f"{c:.2f}" for c in d["chi2_L"]) + f" for M200 " + " / ".join(f"{m / 1e12:.2f}" for m in MASSES)
          + f"e12 (best {d['chi2_L_best']:.2f}); Delta {d['delta']:+.2f}; p {d['p_F']:.3g} / {d['p_L']:.3g} -> {r[foot]['labels']['vector']}"
          + f"   [information: NFW with two parameters fitted to DR3, chi2 {d['chi2_fitted_NFW_info']:.2f}]")
        for q, v in d["scalars"].items():
            P(f"  [{foot}]   {q}: {v['value']:.1f} +- {v['sigma']:.1f}; form B {v['F_band'][0]:.1f}..{v['F_band'][1]:.1f} (d {v['d_F']:.2f}); "
              f"predicted halo {v['L_band'][0]:.1f}..{v['L_band'][1]:.1f} (d {v['d_L']:.2f}) -> {r[foot]['labels'][q]}")


def common(results):
    out = {}
    for foot in MW.FOOTS:
        keys = set().union(*[r[foot]["labels"].keys() for r in results]); out[foot] = {}
        for q in sorted(keys):
            labs = {r[foot]["labels"][q] for r in results if q in r[foot]["labels"]}
            out[foot][q] = labs.pop() if len(labs) == 1 else "LEVEL (analysis dependent)"
    return out


# ------------------------------------------------------------------ DR3 files, as MWB1's rehearsal encodes them
def dr3_files():
    ou = MW.load_tsv(os.path.join(MW.DATA, "mw_rc_ou2024_table1.tsv")); el = MW.load_tsv(os.path.join(MW.DATA, "mw_rc_eilers2019_table1.tsv"))
    ouR, ouV, ouE = ou["R_kpc"], ou["vc_kms"], 0.5 * (ou["sig_plus"] + ou["sig_minus"])
    elR, elV, elE = el["R_kpc"], el["vc_kms"], 0.5 * (el["sig_plus"] + el["sig_minus"])
    return [{"id": "Ou+24 (Gaia DR3) REHEARSAL", "R0_kpc": 8.178,
             "curve": {"R": list(ouR), "V": list(ouV), "sigma_stat": list(np.hypot(ouE, np.where(ouR <= 22.0, 0.03, 0.15) * ouV)), "norm_frac": 0.03}},
            {"id": "Eilers+19 (Gaia DR2) REHEARSAL", "R0_kpc": 8.122,
             "curve": {"R": list(elR), "V": list(elV), "sigma_stat": list(np.hypot(elE, 0.03 * elV)), "norm_frac": 0.03}}]


# ------------------------------------------------------------------ checks
def checks(S, H):
    ok = True
    # K1: the copy of the halo functions against the deposited rows
    ou = json.load(open(os.path.join(ROOT, "closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json")))["rows"]
    R = np.array([r["R"] for r in ou]); V = np.array([r["vc"] for r in ou])
    SP = np.array([r["sig_plus"] for r in ou]); SM = np.array([r["sig_minus"] for r in ou])
    dep = [r for r in json.load(open(os.path.join(ROOT, "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_predicted.json")))["rows"] if r["contraction"] == "cautun20"]
    worst, n = 0.0, 0
    for row in dep:
        M = row["M200"] * (2.0 if MUT == "2" else 1.0)
        Vt = halo_V(S.d, M, row["baryons"], R)
        s = np.hypot(np.where(Vt > V, SP, SM), 0.02 * Vt)
        got = (float(np.sum(((Vt - V) / s) ** 2)), float(np.interp(8.178, R, Vt)), float(np.interp(20.0, R, Vt)))
        for g, w in zip(got, (row["chi2"], row["V_R0"], row["V_20"])):
            worst = max(worst, abs(g - w) / abs(w)); n += 1
    k1 = n == 36 and worst <= 1e-9; ok &= k1
    P(f"K1 halo copy against the seal note's deposited rows: {n} numbers (12 rows), largest relative difference {worst:.2e} -> {'PASS' if k1 else 'FAIL'}")
    # K2: the same reading of form B and of the fitted NFW as MWB1's stored rehearsal
    reh = json.load(open(os.path.join(ROOT, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_dr3_rehearsal.json")))
    worst = 0.0
    for A, stored in zip(dr3_files(), reh):
        for foot in MW.FOOTS:
            d = one(S, H, A, foot, float(A["R0_kpc"])); w = stored[foot]["detail"]["curve"]["P2_vector"]
            worst = max(worst, abs(d["chi2_F"] - w["chi2_RMv"]) / w["chi2_RMv"], abs(d["chi2_fitted_NFW_info"] - w["chi2_NFW"]) / w["chi2_NFW"])
    k2 = worst <= 1e-9; ok &= k2
    P(f"K2 form B and the fitted NFW on DR3 against MWB1's stored rehearsal (2 analyses, 2 footings): largest relative difference {worst:.2e} -> {'PASS' if k2 else 'FAIL'}")
    # K3: synthetic truths at Ou+24's radii, 1 % errors, no normalisation term
    mid = len(S.sg) // 2
    assert abs(S.sg[mid] - 1.0) < 1e-12
    k3 = True
    for foot in MW.FOOTS:
        VF = S.curve("RMv", foot, R)[mid]
        d = one(S, H, {"R0_kpc": 8.122, "curve": {"R": list(R), "V": list(VF), "sigma_stat": list(0.01 * VF), "norm_frac": 0.0}}, foot, 8.122)
        good = d["chi2_F"] < 1e-9 and d["label"] != "PREDICTED HALO PREFERRED"; k3 &= good
        P(f"K3 [{foot}] truth = form B (s = 1): chi2 form B {d['chi2_F']:.2e}, best halo {d['chi2_L_best']:.2f} (M200 {d['best_mass'] / 1e12:.2f}e12), Delta {d['delta']:+.2f} -> {d['label']} ({'ok' if good else 'WRONG'})")
        for i, M in enumerate(MASSES):
            VL = H.curve(str(i), foot, R)[mid]
            d = one(S, H, {"R0_kpc": 8.122, "curve": {"R": list(R), "V": list(VL), "sigma_stat": list(0.01 * VL), "norm_frac": 0.0}}, foot, 8.122)
            good = d["chi2_L_best"] < 1e-9 and d["label"] != "FORM B PREFERRED"; k3 &= good
            P(f"K3 [{foot}] truth = predicted halo {M / 1e12:.2f}e12 (s = 1): chi2 halo {d['chi2_L_best']:.2e}, form B {d['chi2_F']:.2f}, Delta {d['delta']:+.2f} -> {d['label']} ({'ok' if good else 'WRONG'})")
    ok &= k3
    P(f"K3 synthetic truths -> {'PASS' if k3 else 'FAIL'}")
    # required precision: the uniform fractional error at which |Delta| reaches 9 (37 radii, no normalisation term)
    fs = np.geomspace(0.20, 1e-4, 40)
    def need(truth, which, foot):
        last = None
        for f in fs:
            d = one(S, H, {"R0_kpc": 8.122, "curve": {"R": list(R), "V": list(truth), "sigma_stat": list(f * truth), "norm_frac": 0.0}}, foot, 8.122, lite=True)
            val = d["delta"] if which == "F" else -d["delta"]
            if val >= GAP:
                return f"{100 * f:.2f} %"
            last = val
        return f"NOT SEPARABLE (|Delta| reaches {last:.1f} as the error goes to zero; the 2 % floor)"
    for foot in MW.FOOTS:
        P(f"required precision [{foot}]: truth = form B (s = 1), FORM B PREFERRED needs a per-point error of {need(S.curve('RMv', foot, R)[mid], 'F', foot)}")
        for i, M in enumerate(MASSES):
            P(f"required precision [{foot}]: truth = predicted halo {M / 1e12:.2f}e12 (s = 1), PREDICTED HALO PREFERRED needs {need(H.curve(str(i), foot, R)[mid], 'L', foot)}")
    for q, r in SCAL:
        P(f"bands at {q} ({r:g} kpc): form B " + " / ".join(f"{S.band('RMv', f, q)[0]:.1f}..{S.band('RMv', f, q)[1]:.1f}" for f in MW.FOOTS)
          + f" (canonical / alt); predicted halo {H.band(r)[0]:.1f}..{H.band(r)[1]:.1f}; fitted NFW (information) {S.band('NFW', 'canonical', q)[0]:.1f}..{S.band('NFW', 'canonical', q)[1]:.1f}")
    return ok


def main():
    S = MW.Sealed(MW.load_sealed()); H = Halo(S)
    P(f"LFL1 like-for-like Milky Way test (criteria a191b4f001). Sealed CFG553 {MW.SEALED_SHA[:12]}; halo inputs {PIN['closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json'][:12]}.")
    P("kappa = 1/2 FITTED; footings never pooled; not theory closed. LFL1's label never replaces a sealed label. Nothing here says the data favour the framework.")
    if MUT != "0":
        P(f"LFL1_MUTATE = {MUT}")
    if "--checks" in sys.argv:
        good = checks(S, H)
        P("CHECKS " + ("ALL PASS" if good else "FAILED") + (" (a MUTATE run: FAILED means DETECTED)" if MUT != "0" else ""))
        open(os.path.join(HERE, "lfl1_checks" + ("_MUTATE" + MUT if MUT != "0" else "") + ".out"), "w").write("\n".join(LOG) + "\n")
        return 0 if good else 1
    if "--dr3-rehearsal" in sys.argv:
        res = []
        for A in dr3_files():
            r = score(S, H, A); res.append(r); P(f"== {A['id']}: DR3-era data, NON-SCORING (the DR3 numbers were known before this lane) ==")
            show("vector", r)
        P("COMMON (NON-SCORING): " + json.dumps(common(res)))
        json.dump(res, open(os.path.join(HERE, "lfl1_dr3_rehearsal.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "lfl1_dr3_rehearsal.out"), "w").write("\n".join(LOG) + "\n")
        return 0
    if "--score" in sys.argv:
        res = []
        for f in sys.argv[sys.argv.index("--score") + 1:]:
            A = json.load(open(f))
            if A.get("gaia_release") != "DR4":
                raise SystemExit(f"REFUSED: {f} is not a Gaia DR4 analysis (decision 2026-11-24b section 4)")
            r = score(S, H, A); res.append(r); P(f"== {A['id']} =="); show("vector", r)
        P("COMMON: " + json.dumps(common(res)))
        return 0
    P(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
