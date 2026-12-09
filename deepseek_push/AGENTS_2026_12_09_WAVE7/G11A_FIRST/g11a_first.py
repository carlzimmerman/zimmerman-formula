#!/usr/bin/env python3
"""G11A_FIRST: the 0.5-1.1 Mpc KiDS lensing from the cold sector's charge profile plus the self-gravity band-pass.

Reads the committed chain read-only (KRR1's harness as ISO1 executes it, RGK1's layout, the B21 Fig-3 data and
covariance) and computes, per lens-mass bin and footing:

  P0  the record's rule-6 layout                      (the baseline of G11a)
  P1  the modulus's own profile  min(M_ph(x), X)      (the law's own halo, capped at the charge share)
  P2  the point-charge bound     M_b (1+X) at r=0     (the absolute ceiling of any profile with charge <= X M_b)
  P3  P0 weighted by the band-pass S(q), q = g_self/g_ext, and its charge-conserving renormalisation
  P4  P0 plus the two-halo charge integral (0.844 * the matter two-halo term, no exclusion hole)

and grades each with the frozen G11a grader (B21 Fig-3, 4 bins x 15 radii, 48 graded points, KRR1's covariance).
Both baselines: B1 = FBR1 A2's neighbour counts (the CLOSURE_SHEET's deciding numbers, +0.142 dex / +6.2 sigma,
chi2 319.0 / 316.9) and B2 = ISO1's isolation-conditioned counts (chi2 199.1 / 195.8, quoted beside LCDM 8954).

Writes numbers.json and g11a_first.out.  Adopts nothing; changes no gate word; no network.
kappa = 1/2 and 5.41 FITTED; footings never pooled.
"""
import contextlib, importlib.util, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py")
NB_ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz")
NB_OLD = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")

LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

RES = {"lane": "G11A_FIRST", "date": "2026-12-09", "adopts": "nothing", "gate_word_changed": False,
       "constants": {"kappa": "1/2 FITTED", "share_5p41": "FITTED", "X_layout_canonical": 59.486123673272104,
                     "X_layout_alt": 59.50285020948403, "q1": 0.16, "q2": 4.0, "n": 8.0,
                     "g_ext_over_a0": [0.01, 0.02]},
       "criteria": "WAVE7_BRIEF.md lane 5; CLN1_facts.json g11a_short; KLC1/klc1.json chi2 pair"}

T0 = time.time()
# ------------------------------------------------------------------ 1. the committed chain, read-only
spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout.npz"))
FOOTL = list(L["foots"]); VARS = list(L["variants"]); LMG = L["LMG"]; ZG = L["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3)))
def node(f, v, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(L[k][fi, vi, i, ZI]) for k in E.KEYS}

src = open(ISO).read(); CUT = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:CUT], ISO, "exec"), G)
sys.argv = _a
P("G11A_FIRST. building the ISO1 harness (read-only); the FBR1 neighbour counts are swapped in from NB_OLD")
NS = G["build"](NB_ISO, np.ones(181477, bool))
P(f"  harness built in {time.time()-T0:.0f} s; KA1-KA5 pass {NS['KA_OK']}")

RR, DD, COV, GROUPS, BINS = NS["RR"], NS["DD"], NS["COV"], NS["GROUPS"], NS["BINS"]
ED = np.sqrt(np.diag(COV)).reshape(4, 15)
GIDX = NS["GIDX"]; FOOTS = NS["FOOTS"]; A0 = NS["A0"]; rM_Mpc = NS["rM_Mpc"]
G_SI, MS, PC, MPC = 6.6743e-11, 1.98847e30, 3.0857e16, 3.0857e22
FIMF = 0.15; DALL = 0.095
RES["data"] = {"radii_Mpc": RR.tolist(), "esd_Msun_pc2": DD.tolist(), "err_Msun_pc2": ED.tolist(),
               "groups": {k: list(v) for k, v in GROUPS.items()}}

# FBR1 A2's neighbour counts (KRR1's own construction, on NB_OLD) -- the B1 baseline
NCNT_OLD = []
for b in BINS:
    NB = np.load(NB_OLD)
    ex = NB["ex230"].astype(np.float64); Ng = NB["Ng"]; gM = (np.arange(len(Ng)) // 16) % 15
    n = np.zeros((len(NS["RHO"]), len(NS["MJ"])))
    for j in range(15):
        sel = gM == j; nl = Ng[sel].sum()
        if nl > 0 and b["wgM"][j] > 0: n += b["wgM"][j] * ex[sel].sum(0) / nl
    NCNT_OLD.append(n)
P(f"  FBR1 neighbour counts rebuilt from sls1_nb.npz: " + ", ".join(f"{(n * NS['MJ'][None, :]).sum():.3e}" for n in NCNT_OLD)
  + " Msun of M_b per lens")

def model_from_comp(comp):
    return np.concatenate([c["base"] + c["a1"] + 0.013 * c["host"] for c in comp])

NCNT_ISO = NS["NCNT"]

# ------------------------------------------------------------------ 2. the two baselines reproduce
def grade_baseline(ncnt):
    NS["NCNT"] = ncnt; NS["_cache"].clear()
    out = {}
    for f in FOOTS:
        comp = NS["components"]("B", f, 3, "central", "R6cX")
        g = NS["grade"](model_from_comp(comp))
        out[f] = (g, comp)
    return out

RES["baselines"] = {}
BASE_COMP = {}
ok_base = True
for lab, ncnt in (("B1_FBR1", NCNT_OLD), ("B2_ISO1", NCNT_ISO)):
    gs = grade_baseline(ncnt)
    RES["baselines"][lab] = {}
    for f in FOOTS:
        g, comp = gs[f]
        ref = {"B1_FBR1": {"canonical": 319.0076962026908, "alt": 316.8995892535},
               "B2_ISO1": {"canonical": 199.11175882823207, "alt": 195.8266541520}}[lab][f]
        rel = abs(g["chi2"] / ref - 1); ok_base &= rel <= 1e-9
        RES["baselines"][lab][f] = {"chi2": g["chi2"], "ref": ref, "rel": rel, "p": g["p"],
                                    "groups": {gg: {"logA": g[gg]["logA"], "nsig": g[gg]["nsig"], "A": g[gg]["A"], "sigma": g[gg]["sigma"]} for gg in GROUPS}}
        BASE_COMP[(lab, f)] = comp
        P(f"  {lab} [{f}]: CENTRAL chi2 {g['chi2']:.6f} vs committed {ref:.6f} (rel {rel:.1e})  "
          + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.2f}s)" for gg in GROUPS))
RES["baselines"]["reproduced"] = bool(ok_base)
if not ok_base:
    P("a baseline does not reproduce: NO VERDICT")
    json.dump(RES, open(os.path.join(HERE, "numbers.json"), "w"), indent=1); sys.exit(1)

# ------------------------------------------------------------------ 3. the band-pass and the charge profiles
def bandpass(q, q1=0.16, q2=4.0, n=8.0):
    q = np.asarray(q, float)
    qn = q1 ** n; Qn = q2 ** n
    return (q ** n / (qn + q ** n)) * (Qn / (Qn + q ** n))

def g_self(Menc_Msun, R_Mpc):
    return G_SI * Menc_Msun * MS / (R_Mpc * MPC) ** 2

GBP = {"q1": 0.16, "q2": 4.0, "n": 8.0}

def profile_M3(f, Mb, kind="layout", qcfg=None, gext_a0=0.015, niter=3):
    p = node(f, "c", math.log10(Mb)); rM = rM_Mpc(Mb, A0[f]); X = p["X"]
    if kind == "layout":
        return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
    if kind == "law":
        return lambda r: Mb * (1.0 + np.minimum(E.Mph(np.asarray(r, float) / rM), X))
    if kind == "point":
        return lambda r: np.full_like(np.asarray(r, float), Mb * (1.0 + X))
    if kind in ("bp_layout", "bp_layout_norm", "bp_law", "bp_law_norm"):
        rg = np.geomspace(1e-6, 6.0, 500)
        Mc = Mb * (np.minimum(E.Mph(rg / rM), X) if "law" in kind else E.M3(p, rg / rM))
        dM = np.diff(Mc, prepend=0.0)
        gext = gext_a0 * A0[f]
        Mw = Mb + Mc
        for _ in range(niter):
            q = g_self(Mw, rg) / gext
            S = bandpass(q, **(qcfg or GBP))
            cum = np.cumsum(S * dM)
            if kind.endswith("_norm"):
                tot = cum[-1]
                Mw = Mb + (Mc[-1] * cum / tot if tot > 0 else 0.0 * cum)
            else:
                Mw = Mb + cum
        Mw = np.maximum.accumulate(Mw)
        return lambda r: np.interp(np.asarray(r, float), rg, Mw, left=Mw[0], right=Mw[-1])
    raise ValueError(kind)

_ESD = {}
def esd_cached(f, lg, kind, qkey, gext_a0):
    key = (f, round(lg, 6), kind, qkey, gext_a0)
    if key not in _ESD:
        _ESD[key] = NS["esd_at"](profile_M3(f, 10 ** lg, kind, None if qkey is None else dict(qkey), gext_a0))
    return _ESD[key]

def stack_profile(f, b, kind, qcfg=None, gext_a0=0.015):
    qkey = None if qcfg is None else tuple(sorted(qcfg.items()))
    def fun(lg):
        return esd_cached(f, lg, kind, qkey, gext_a0)
    return NS["lens_stack"](fun, b, DALL, FIMF)

# ------------------------------------------------------------------ 4. q at the measurement radii (the band-pass window)
def q_table(f, gext_a0=0.015):
    rows = []
    for ib, b in enumerate(BINS):
        Mb = 10 ** (b["lmG_med"] + DALL + b["fe"] * FIMF)
        p = node(f, "c", math.log10(Mb)); rM = rM_Mpc(Mb, A0[f]); X = p["X"]
        row = {"bin": ib + 1, "Mb": Mb, "X": X, "r_ta_Mpc": p["xta"] * rM, "q_total": [], "q_baryon": []}
        for R in RR:
            Ml = Mb * (1.0 + float(E.M3(p, np.array([R / rM]))[0]))
            row["q_total"].append(float(g_self(Ml, R) / (gext_a0 * A0[f])))
            row["q_baryon"].append(float(g_self(Mb, R) / (gext_a0 * A0[f])))
        row["S_total"] = bandpass(np.array(row["q_total"]), **GBP).tolist()
        rows.append(row)
    return rows

RES["q_table"] = {f: q_table(f) for f in FOOTS}

# ------------------------------------------------------------------ 5. the two-halo charge integral
def two_halo_charge(f, b, charge_frac=5.41 / 6.41):
    lg = b["lmG_med"] + DALL + b["fe"] * FIMF; Mg = 10 ** lg
    Mst = NS["mstar_of_mgal"](Mg); lMh = NS["mh_of_mstar"](Mst, b["z"]); Mh = 10 ** lMh
    bias = NS["tinker_b"](f, Mh, b["z"])
    rex = NS["rowv"](f, 0.3, 3, "x_ta", lg) * rM_Mpc(Mg, A0[f])
    return charge_frac * NS["esd_2h"](f, b["z"], bias, 0.0), bias, rex

RES["two_halo"] = {}
for f in FOOTS:
    RES["two_halo"][f] = []
    for b in BINS:
        e0, bias, rex = two_halo_charge(f, b)
        RES["two_halo"][f].append({"bias": bias, "r_ex_Mpc": rex, "esd_charge_no_exclusion": e0.tolist()})

# ------------------------------------------------------------------ 6. the grades
PROFILES = ["layout", "law", "law+2h", "point", "bp_layout", "bp_layout_norm", "layout+2h"]
def grade_profile(lab, f, kind, qcfg=None, gext_a0=0.015):
    comp = BASE_COMP[(lab, f)]
    basekind = kind[:-3] if kind.endswith("+2h") else kind
    mods = []
    for ib, (c, b) in enumerate(zip(comp, BINS)):
        base = stack_profile(f, b, basekind, qcfg, gext_a0)
        m = base + c["a1"] + 0.013 * c["host"]
        if kind.endswith("+2h"):
            e0, _, _ = two_halo_charge(f, b)
            m = m + e0
        mods.append(m)
    return NS["grade"](np.concatenate(mods))

RES["grades"] = {}
for lab in ("B1_FBR1", "B2_ISO1"):
    RES["grades"][lab] = {}
    for f in FOOTS:
        RES["grades"][lab][f] = {}
        for kind in PROFILES:
            t0 = time.time()
            g = grade_profile(lab, f, kind)
            RES["grades"][lab][f][kind] = {"chi2": g["chi2"], "n": g["n"], "p": g["p"],
                                           "groups": {gg: {"logA": g[gg]["logA"], "nsig": g[gg]["nsig"], "A": g[gg]["A"], "sigma": g[gg]["sigma"]} for gg in GROUPS}}
            P(f"  {lab} [{f}] {kind:14s}: chi2 {g['chi2']:8.2f}/48 p {g['p']:.2e}  " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.2f})" for gg in GROUPS) + f"  [{time.time()-t0:.0f}s]")

# ------------------------------------------------------------------ 7b. per-radius profile ESDs (information)
RES["profiles_esd"] = {}
for f in FOOTS:
    RES["profiles_esd"][f] = {}
    for kind in ("layout", "law", "point"):
        rows = []
        for b in BINS:
            e = stack_profile(f, b, kind)
            rows.append({f"R{round(RR[i],3)}": float(e[i]) for i in range(len(RR)) if 0.05 < RR[i] < 2.7})
        RES["profiles_esd"][f][kind] = rows
    # the two-halo charge ESD per bin
    RES["profiles_esd"][f]["two_halo"] = [{f"R{round(RR[i],3)}": float(v["esd_charge_no_exclusion"][i]) for i in range(len(RR)) if 0.05 < RR[i] < 2.7} for v in RES["two_halo"][f]]

# ------------------------------------------------------------------ 7. band-pass sensitivity (canonical; the edges are phenomenological)
SENS = {}
for f in ("canonical",):
    SENS[f] = {}
    for q1 in (0.12, 0.16):
        for q2 in (1.5, 2.0, 4.0):
            for ge in (0.010, 0.020):
                qcfg = {"q1": q1, "q2": q2, "n": 8.0}
                g = grade_profile("B1_FBR1", f, "bp_layout_norm", qcfg=qcfg, gext_a0=ge)
                key = f"q1={q1}|q2={q2}|gext={ge}a0"
                SENS[f][key] = {"chi2": g["chi2"], "G1M_logA": g["G1M"]["logA"], "G1M_nsig": g["G1M"]["nsig"],
                                "G3M_logA": g["G3M"]["logA"], "G100_logA": g["G100"]["logA"], "G300_logA": g["G300"]["logA"]}
                P(f"  sensitivity [{f}] {key}: chi2 {g['chi2']:.1f}  G100 {g['G100']['logA']:+.3f} G300 {g['G300']['logA']:+.3f} G1M {g['G1M']['logA']:+.3f}({g['G1M']['nsig']:+.2f}) G3M {g['G3M']['logA']:+.3f}")
RES["sensitivity"] = SENS

# ------------------------------------------------------------------ 8. the shear (DeltaSigma -> gamma_t) and the charge budget
def cosmology(z, H0=70.0, Om=0.315):
    c = 2.99792458e5
    zz = np.linspace(0, z, 2000); Hz = H0 * np.sqrt(Om * (1 + zz) ** 3 + 1 - Om)
    return float(np.trapz(c / Hz, zz))

def sigma_crit(zl, zs):
    cl, cs = cosmology(zl), cosmology(zs)
    DA_l = cl / (1 + zl); DA_s = cs / (1 + zs); DA_ls = (cs - cl) / (1 + zs)
    # c^2/(4 pi G) [kg/m] * (Mpc^-1) -> kg/m^2, then kg/m^2 -> Msun/pc^2
    return (2.99792458e8) ** 2 / (4 * math.pi * G_SI) * DA_s / (DA_l * DA_ls) / MPC * PC ** 2 / MS

RES["shear"] = {}
for ib, b in enumerate(BINS):
    sc = sigma_crit(b["z"], 1.0)
    RES["shear"][f"bin{ib+1}"] = {"z_l": b["z"], "sigma_crit_Msun_pc2": sc}
P("  Sigma_crit (z_s=1.0): " + ", ".join(f"bin{i+1} {RES['shear'][f'bin{i+1}']['sigma_crit_Msun_pc2']:.0f}" for i in range(4)) + " Msun/pc2")

RES["budget"] = {}
for f in FOOTS:
    rows = []
    for ib, b in enumerate(BINS):
        Mb = 10 ** (b["lmG_med"] + DALL + b["fe"] * FIMF)
        p = node(f, "c", math.log10(Mb)); X = p["X"]; rM = rM_Mpc(Mb, A0[f])
        row = {"bin": ib + 1, "Mb": Mb, "X_Mb": X * Mb}
        for R in (0.561, 0.762, 1.036):
            i = int(np.argmin(np.abs(RR - R)))
            Mreq = DD[ib, i] * math.pi * (RR[i] * 1e6) ** 2       # DeltaSigma [Msun/pc^2] x area [pc^2]
            Ml = Mb * (1.0 + float(E.M3(p, np.array([RR[i] / rM]))[0]))
            row[f"R{round(RR[i], 3)}"] = {"M_req_over_XMb": float(Mreq / (X * Mb)), "M_layout_over_XMb": float(Ml / (X * Mb)),
                                          "M_req_Msun": float(Mreq), "M_layout_Msun": float(Ml)}
        rows.append(row)
    RES["budget"][f] = rows

# ------------------------------------------------------------------ 9. write
RES["log"] = LOG
json.dump(RES, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "g11a_first.out"), "w").write("\n".join(LOG) + "\n")
P(f"done [{time.time()-T0:.0f} s]. numbers.json and g11a_first.out written. Adopts nothing; changes no gate word.")
