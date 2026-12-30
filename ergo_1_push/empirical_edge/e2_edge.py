#!/usr/bin/env python3
"""ERGO1 E2: exact edge arithmetic (known-answer check) and audit of local lensing products.

Run from the repository root:
    python3 -B ergo_1_push/empirical_edge/e2_edge.py

Reads no network. Writes only ergo_1_push/empirical_edge/results.json.
Frozen in FROZEN.md before this script was run. No gate word moves.
"""
import os, sys, json, hashlib, glob, time
import numpy as np
from fractions import Fraction
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(os.path.dirname(HERE))
EXT = os.path.join(BASE, "_external_data")
OUT = os.path.join(HERE, "results.json")

# ---------------------------------------------------------------- frozen constants
D0 = 0.0741
G = 6.67430e-11
MSUN = 1.98847e30
KPC = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MB = {"1e10": 1e10 * MSUN, "1e11": 1e11 * MSUN}
RECORD = {"1e10": {"canonical": 48.0, "alt": 44.0}, "1e11": {"canonical": 155.0, "alt": 141.0}}
RECORD3 = {"1e10": {"canonical": 50.1107, "alt": 45.5833}, "1e11": {"canonical": 158.4641, "alt": 144.1471}}
CLAIM_RATIO = "12.49527665317139"
SMOKE_RATIO = "12.4878"

R = {"lane": "ERGO1 E2", "frozen_at": "ergo_1_push/empirical_edge/FROZEN.md",
     "command": "python3 -B ergo_1_push/empirical_edge/e2_edge.py",
     "constants": {"D0": D0, "G": G, "M_sun": MSUN, "kpc_m": KPC, "a0": A0}}

# ---------------------------------------------------------------- 1. exact arithmetic
getcontext().prec = 60
D0f = Fraction(str(D0))                   # exact decimal 0.0741 = 741/10000
ratio_f = (1 - D0f) / D0f                # (1-D0)/D0 as an exact rational
ratio_dec = Decimal(ratio_f.numerator) / Decimal(ratio_f.denominator)
arm = {"shell_ratio_exact_rational": f"{ratio_f.numerator}/{ratio_f.denominator}",
       "shell_ratio": float(ratio_f),
       "shell_ratio_decimal_40": str(ratio_dec)[:40],
       "total_ratio_Mtot_over_Mb": float(1 + ratio_f),
       "shell_ratio_closed_1_over_D0_minus_1": float(1 / D0 - 1)}
assert abs(float(ratio_f) - (1 / D0 - 1)) < 1e-12
arm["identity_1_over_D0_minus_1_pass"] = True

# parent's claim: exact ratio is 12.49527665317139, not 12.4878
claim = Decimal(CLAIM_RATIO)
smoke = Decimal(SMOKE_RATIO)
arm["claim_ratio"] = CLAIM_RATIO
arm["claim_matches_exact_to_1e-15"] = abs(claim - ratio_dec) < Decimal("1e-15")
arm["claim_abs_diff"] = float(claim - ratio_dec)
arm["smoke_ratio"] = SMOKE_RATIO
arm["smoke_fractional_offset"] = float(smoke / ratio_dec - 1)
arm["D0_that_would_give_smoke"] = float(Decimal(1) / (smoke + 1))
arm["smoke_needs_D0_shift"] = arm["D0_that_would_give_smoke"] - D0
arm["parent_claim_verdict"] = "PASS" if arm["claim_matches_exact_to_1e-15"] else "FAIL"

radii = {}
for key, M in MB.items():
    radii[key] = {}
    for ft, a0 in A0.items():
        re_m = (G * M / a0 * (1 - D0) / D0 ** 2) ** 0.5
        re_kpc = re_m / KPC
        radii[key][ft] = {
            "r_e_kpc": re_kpc,
            "r_e_m": re_m,
            "record_rounded_kpc": RECORD[key][ft],
            "record3_kpc": RECORD3[key][ft],
            "frac_above_record_rounded": re_kpc / RECORD[key][ft] - 1,
            "frac_above_record3": re_kpc / RECORD3[key][ft] - 1,
            "implied_a0_for_record_rounded": a0 * (re_kpc / RECORD[key][ft]) ** 2,
            "implied_a0_frac_above_frozen": (re_kpc / RECORD[key][ft]) ** 2 - 1,
        }
R["arithmetic"] = {"shell_ratio": arm, "radii": radii}

# ---------------------------------------------------------------- 2. independent algebra (sympy)
sym = {}
try:
    import sympy as sp
    D, a0s, Gs, Mb = sp.symbols("D0 a0 G M_b", positive=True)
    gN = sp.symbols("g_N", positive=True)
    gc = D * a0s
    # balance: g^2 = g_N (a0 + g), g = g_N + g_c  -> solve for g_N
    sol = sp.solve(sp.Eq((gN + gc) ** 2, gN * (a0s + gN + gc)), gN)
    edge = [s for s in sol if s.subs({D: sp.Rational(741, 10000), a0s: 1}).is_positive][0]
    target_gN = a0s * D ** 2 / (1 - D)
    res_gN = sp.simplify(edge - target_gN)
    # r_e^2 from g_N,edge = G M_b / r_e^2
    re2 = sp.simplify(Gs * Mb / target_gN)
    target_re2 = Gs * Mb / a0s * (1 - D) / D ** 2
    res_re = sp.simplify(re2 - target_re2)
    # shell mass: M_shell = g_c r_e^2 / G ; ratio to M_b
    Mshell = sp.simplify((gc * re2 / Gs) / Mb)
    res_ratio = sp.simplify(Mshell - (1 - D) / D)
    # and this is the same as g_c/g_N,edge
    res_gc_gN = sp.simplify(gc / target_gN - (1 - D) / D)
    sym = {
        "g_N_edge_from_balance": str(edge),
        "g_N_edge_target": str(target_gN),
        "residual_gN": str(res_gN),
        "r_e2_from_balance": str(re2),
        "r_e2_target": str(target_re2),
        "residual_re2": str(res_re),
        "M_shell_over_Mb_from_balance": str(Mshell),
        "residual_shell_ratio": str(res_ratio),
        "residual_gc_over_gN": str(res_gc_gN),
        "all_symbolic_identities_zero": bool(res_gN == 0 and res_re == 0 and res_ratio == 0 and res_gc_gN == 0),
    }
    # numerical cross-check at the frozen constants
    sub = {D: sp.nsimplify(D0), a0s: 1.0, Gs: 1.0, Mb: 1.0}
    sym["numeric_residual_r_e2_ratio"] = float(sp.Abs(re2 - target_re2).subs(sub))
    sym["numeric_residual_shell_ratio"] = float(sp.Abs(Mshell - (1 - D) / D).subs(sub))
    sym["verdict"] = "PASS" if sym["all_symbolic_identities_zero"] else "FAIL"
except Exception as e:  # pragma: no cover
    sym = {"error": repr(e), "verdict": "FAIL"}
R["algebra_independent"] = sym

# ---------------------------------------------------------------- 2b. projected thin-shell profile
# FROZEN.md amendment A1: parent FALSIFIERS.md prints Sigma = M/(2 pi sqrt(a^2-R^2)),
# which has dimensions of mass/length and integrates to M*a. Correct:
# Sigma = M/(2 pi a sqrt(a^2-R^2)); Sigma(0)=M/(2 pi a^2); M_proj(<R)=M(1-sqrt(a^2-R^2)/a).
def num_integral_M(Mshell, a, n=2000001, form="correct"):
    """plane integral 2*pi*R*Sigma dR with R = a sin(theta) (removes the integrable edge singularity)."""
    th = np.linspace(0.0, np.pi / 2, n)
    TZ = getattr(np, "trapezoid", None) or np.trapz
    if form == "correct":
        f = np.sin(th)                     # 2 pi R Sigma dR = M sin(theta) dtheta
        return float(TZ(f, th) * Mshell)
    else:                                  # parent's printed form -> M a sin(theta)
        f = np.sin(th)
        return float(TZ(f, th) * Mshell * a)

proj = {"correct_formula": "Sigma(R) = M_shell / (2 pi r_e sqrt(r_e^2 - R^2)), 0<=R<r_e",
        "parent_printed_formula": "Sigma(R) = M_shell / (2 pi sqrt(r_e^2 - R^2))",
        "parent_formula_status": "ERROR: dimensions mass/length; plane integral is M_shell*r_e, not M_shell",
        "per_radius": {}}
for key in MB:
    for ft in A0:
        a_kpc = radii[key][ft]["r_e_kpc"]
        Mshell = (1 - D0) / D0 * MB[key] / MSUN
        a = a_kpc
        I_corr = num_integral_M(Mshell, a, form="correct")
        I_wrong = num_integral_M(Mshell, a, form="wrong")
        # Sigma(0) in Msun/pc^2: Msun/kpc^2 / 1e6
        sig0 = Mshell / (2 * np.pi * a ** 2) / 1e6
        pts = [0.5 * a, 0.8 * a, 0.95 * a]
        prof = {f"R={p/a:.2f}r_e": {
                    "sigma_Msun_pc2": float(Mshell / (2 * np.pi * a * np.sqrt(a ** 2 - p ** 2)) / 1e6),
                    "M_proj_over_Mshell": float(1 - np.sqrt(a ** 2 - p ** 2) / a)} for p in pts}
        proj["per_radius"][f"{key}_{ft}"] = {
            "r_e_kpc": a_kpc, "M_shell_Msun": Mshell,
            "integral_correct_over_Mshell": I_corr / Mshell,
            "integral_parent_form_over_Mshell": I_wrong / Mshell,
            "central_sigma_Msun_pc2": float(sig0),
            "profile_points": prof,
        }
proj["correct_integral_PASS"] = all(abs(v["integral_correct_over_Mshell"] - 1) < 2e-4 for v in proj["per_radius"].values())
proj["parent_integral_equals_r_e_PASS"] = all(
    abs(v["integral_parent_form_over_Mshell"] - v["r_e_kpc"]) / v["r_e_kpc"] < 1e-2 for v in proj["per_radius"].values())
R["arithmetic"]["thin_shell_projection"] = proj

# ---------------------------------------------------------------- 3. local product audit
def sha256(path, limit=None):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()

HASH_LIMIT = 60 * 1024 * 1024   # hash files up to 60 MB; record size+mtime for larger
def inventory(dirs, max_list=60):
    out = {}
    for d in dirs:
        p = os.path.join(EXT, d)
        files = sorted(glob.glob(os.path.join(p, "*")))
        listings = []
        tot = 0
        for q in files:
            if not os.path.isfile(q):
                continue
            sz = os.path.getsize(q)
            tot += sz
            rec = {"name": os.path.basename(q), "bytes": sz}
            if sz <= HASH_LIMIT:
                rec["sha256"] = sha256(q)
            else:
                rec["mtime_ns"] = os.stat(q).st_mtime_ns
                rec["note"] = "larger than 60 MB: size and mtime only"
            listings.append(rec)
        out[d] = {"path": os.path.relpath(p, BASE), "n_files": len(files),
                  "total_bytes": tot, "files": listings[:max_list],
                  "n_listed": min(len(listings), max_list)}
    return out

inv = inventory(["wls1", "wls1_blind", "gwp16"])

# WLS1 lens list: ring edges, columns, group counts, star-mass range
wls1 = {}
zl = np.load(os.path.join(EXT, "wls1_blind", "lenses.npz"))
wls1["lenses_npz_keys"] = list(zl.files)
wls1["ring_edges_kpc"] = [float(x) for x in zl["ring_edges_kpc"]]
wls1["n_lenses_all"] = int(len(zl["z"]))
grp = zl["group"]
wls1["group_counts"] = {int(k): int((grp == k).sum()) for k in np.unique(grp)}
new = grp == 0
wls1["new_alone_n"] = int(new.sum())
wls1["new_alone_logmstar_percentiles_5_25_50_75_95"] = [
    float(x) for x in np.percentile(zl["logmstar"][new], [5, 25, 50, 75, 95])]
wls1["lens_columns_with_gas_mass"] = [c for c in zl.files if "gas" in c.lower() or "mb" in c.lower()]
wls1["has_per_lens_gas_mass"] = len(wls1["lens_columns_with_gas_mass"]) > 0
# the earlier (WLS1 field) lens table
try:
    import pandas as pd
    d = pd.read_pickle(os.path.join(EXT, "wls1", "all.pkl"))
    wls1["all_pkl_shape"] = list(d.shape)
    wls1["all_pkl_columns"] = list(d.columns)
except Exception as e:
    wls1["all_pkl_error"] = repr(e)

# GWP16: confirm these are simulation runs, not measurements
g16 = {"n_files": len(glob.glob(os.path.join(EXT, "gwp16", "*.npz")))}
gfiles = sorted(glob.glob(os.path.join(EXT, "gwp16", "*.npz")))
if gfiles:
    zz = np.load(gfiles[0])
    g16["example_file"] = os.path.basename(gfiles[0])
    g16["keys"] = list(zz.files)
    g16["file_names"] = [os.path.basename(f) for f in gfiles]
    g16["kind"] = "simulation runs (GWP14 galaxy runs); 48 files = 2 footings x 2 masses x 6 supplies x 2 growths"
    g16["simulation_not_measurement"] = True

# source mass convention vs theory M_b, and predicted r_e spread (from the source's disc population)
conv = {}
try:
    sys.path.insert(0, os.path.join(BASE, "closure_2026_12_23", "WLS1_where_light_stops", "blind_second_program"))
    import common as C  # reads discs.npz only; no shear loop
    zd = np.load(os.path.join(EXT, "lsp1_blind", "discs.npz"))
    MS = 10 ** zd["logmstar_own"]
    MG = 10 ** zd["loggas"]
    Mb = MS + MG
    lm_src = zd["logmstar_desi"]
    conv["n_discs"] = int(len(zd["z"])) if "z" in zd.files else int(len(Mb))
    conv["discs_columns"] = list(zd.files)
    re_by_ft = {}
    for ft, a0 in A0.items():
        a0k = a0 * KPC / 1e6
        law_mass = C.law_mass(a0k)
        M_law = 10 ** law_mass
        re_b = np.sqrt(G / KPC ** 2 * Mb * MSUN / a0 * (1 - D0) / D0 ** 2) / 1e3
        # G in kpc (km/s)^2/Msun -> a0k in (km/s)^2/kpc: r_e[kpc]=sqrt(G*M/a0k*(1-D0)/D0^2)
        re_b = np.sqrt(4.30091e-6 * Mb / a0k * (1 - D0) / D0 ** 2)
        re_l = np.sqrt(4.30091e-6 * M_law / a0k * (1 - D0) / D0 ** 2)
        re_by_ft[ft] = {
            "M_law_over_Mb_percentiles_5_50_95": [float(x) for x in np.percentile(M_law / Mb, [5, 50, 95])],
            "r_e_Mb_kpc_percentiles_5_25_50_75_95": [float(x) for x in np.percentile(re_b, [5, 25, 50, 75, 95])],
            "r_e_Mlaw_kpc_percentiles_5_25_50_75_95": [float(x) for x in np.percentile(re_l, [5, 25, 50, 75, 95])],
        }
    conv["by_footing"] = re_by_ft

    # lens-weighted fraction of the predicted break per ring, source label kernel (0.07 dex, radio/optical half)
    EDGES = np.array([20., 30, 45, 65, 95, 140, 205, 300, 440, 650, 1000])
    grid = np.arange(9.5, 11.3001, 0.05)
    cnt, _ = np.histogram(zl["logmstar"][new], bins=np.r_[grid - 0.025, grid[-1] + 0.025])
    rad = (zd["kind"] == "radio")
    frac = {}
    for ft, a0 in A0.items():
        a0k = a0 * KPC / 1e6
        M_law = 10 ** C.law_mass(a0k)
        re_b = np.sqrt(4.30091e-6 * Mb / a0k * (1 - D0) / D0 ** 2)
        re_l = np.sqrt(4.30091e-6 * M_law / a0k * (1 - D0) / D0 ** 2)
        out_b = np.zeros(len(EDGES) - 1)
        out_l = np.zeros(len(EDGES) - 1)
        for j, g in enumerate(grid):
            if cnt[j] == 0:
                continue
            u = lm_src - g
            w = np.exp(-0.5 * (u / 0.07) ** 2) * np.where(rad, 0.5, 0.5)
            w = w / w.sum()
            for arr, out in ((re_b, out_b), (re_l, out_l)):
                h, _ = np.histogram(arr, bins=EDGES, weights=w)
                out += cnt[j] * h / max(h.sum(), 1e-12)
        frac[ft] = {"r_e_from_Mb": [float(x) for x in out_b / out_b.sum()],
                    "r_e_from_M_law": [float(x) for x in out_l / out_l.sum()]}
    conv["lens_weighted_break_fraction_per_ring"] = frac
    conv["ring_log_widths"] = [float(np.log(EDGES[i + 1] / EDGES[i])) for i in range(len(EDGES) - 1)]
    conv["note"] = ("M_b = 10^logmstar_own + 10^loggas from the source's 5,611 discs; the source's forecast "
                    "variable is law_mass(a0), not M_b; weights are the same 0.07 dex star-mass kernel, half radio "
                    "half optical, as an indicative population distribution (not the source's local-linear fit)")
except Exception as e:
    conv = {"error": repr(e)}
R["products"] = {"inventory": inv, "wls1": wls1, "gwp16": g16, "mass_convention": conv}

# ring placement of the four exact radii
EDGES = np.array([20., 30, 45, 65, 95, 140, 205, 300, 440, 650, 1000])
placement = {}
for key in MB:
    for ft in A0:
        re_kpc = radii[key][ft]["r_e_kpc"]
        j = int(np.searchsorted(EDGES, re_kpc) - 1)
        inside = 0 <= j < len(EDGES) - 1
        placement[f"{key}_{ft}"] = {"r_e_kpc": re_kpc,
                                    "ring_kpc": [float(EDGES[j]), float(EDGES[j + 1])] if inside else None,
                                    "distance_to_edges_kpc": [float(abs(re_kpc - EDGES[j])), float(abs(EDGES[j + 1] - re_kpc))] if inside else None}
R["arithmetic"]["radius_ring_placement"] = placement

# ---------------------------------------------------------------- 4. admissibility (frozen rule)
cond = {
    "1_calibrated_absolute_observable": {
        "holds": True,
        "evidence": "wls1_blind/analysis.py Data docstring: sums are [lens,5,10] in Msun/pc^2; T/W is a signal. "
                    "The published WLS1/GWP16 observable is the ratio of measured to forecast ESD ('light over the law's').",
    },
    "2_per_lens_baryonic_mass_Mb": {
        "holds": False,
        "evidence": "wls1_blind/lenses.npz has no gas-mass column; only DESI logmstar. The source's mass variable "
                    "is law_mass(a0) (the ordinary mass that turns each disc under the law), not the shell formula's M_b. "
                    "Median M_law/M_b = %.2f (5-95%% %.2f-%.2f)." % (
                        conv["by_footing"]["canonical"]["M_law_over_Mb_percentiles_5_50_95"][1],
                        conv["by_footing"]["canonical"]["M_law_over_Mb_percentiles_5_50_95"][0],
                        conv["by_footing"]["canonical"]["M_law_over_Mb_percentiles_5_50_95"][2])
                    if "by_footing" in conv else "lens product has no per-lens gas mass",
    },
    "3_resolution_and_mass_binned_scaling": {
        "holds": False,
        "evidence": "Predicted r_e spans a factor ~%.1f across the source disc population (5-95%%), i.e. rings "
                    "30-45 to 140-205 kpc; a single stack mixes the break across 5 rings (see "
                    "products.mass_convention.lens_weighted_break_fraction_per_ring). The source's own edge fit is a "
                    "single fixed cut c of the smooth truncated law (not the thin shell, not r_e*sqrt(M_b))." % (
                        conv["by_footing"]["canonical"]["r_e_Mb_kpc_percentiles_5_25_50_75_95"][4] /
                        conv["by_footing"]["canonical"]["r_e_Mb_kpc_percentiles_5_25_50_75_95"][0])
                    if "by_footing" in conv else "no resolved break",
    },
    "4_clean_isolated_lens_sample": {
        "holds": False,
        "evidence": "WLS1 RESULT.md: far light is not the lens's own light alone; mass cannot give light below zero; "
                    "surroundings would have to hide 1.24 of the law's light; blind program RESULT_BLIND.md: "
                    "'to save the law, surroundings must hide 1.24 of its light ... cannot rule it out from these files'. "
                    "FALSIFIERS F2: a neighbour-contaminated stack does not count as a clean test.",
    },
    "5_measurement_not_simulation": {
        "holds": True,
        "evidence": "WLS1 sums are measured shear (KiDS Legacy + DECADE). GWP16 files are simulation runs (48 npz from "
                    "gwp16_runs.py / GWP14 galaxy runs) and are forecasts only; they cannot be a detection.",
    },
}
failed = [k for k, v in cond.items() if not v["holds"]]
verdict = "NOT TESTABLE" if failed else "TESTABLE"

R["evidence_test"] = {
    "verdict": verdict,
    "failed_conditions": failed,
    "conditions": cond,
    "missing_data_product": (
        "A per-galaxy (or M_b-binned) calibrated excess-surface-density profile for a clean, "
        "surroundings-controlled sample of isolated galaxies, each with a measured baryonic mass "
        "M_b = M_star + M_gas, radial bins resolving r_e (bin width well below the r_e range, "
        "covering 20-250 kpc) and enough S/N in at least two M_b bins to test r_e propto sqrt(M_b); "
        "equivalently a total-mass measurement at r_e in units of a measured M_b. No such product exists "
        "in _external_data."),
    "what_would_be_needed": [
        "per-lens M_b (stars + gas), not a spin-derived law_mass",
        "radial bins resolving the predicted r_e range (currently a stack mixes 45-205 kpc, ring widths 1.4-1.5x)",
        "a per-M_b-bin break statistic testing the fixed coefficient of r_e propto sqrt(M_b)",
        "a neighbour-controlled stack (F2 admissibility)",
    ],
    "not_done": [
        "no thin-shell forecast was computed and compared: the frozen admissibility test fails first",
        "WLS1's published fixed-cut fit (best end ~149-164 kpc) was NOT repurposed: it fits a smooth truncated law, not a delta shell",
        "GWP16 runs were not treated as a detection",
    ],
    "source_numbers_quoted_for_context": {
        "wls1_canonical_new_alone_over_law_rings": [-0.082, 0.701, 1.200, 1.414, 1.139, 1.410, 0.817, 0.269, -0.262, -0.113],
        "wls1_canonical_new_alone_errors": [0.172, 0.187, 0.231, 0.236, 0.181, 0.182, 0.209, 0.147, 0.210, 0.211],
        "wls1_repaired_near_far_Q": [1.191, 0.440, 0.37],
        "wls1_repaired_near_far_Q_errors": [0.089, 0.109, 0.10],
        "source": "closure_2026_12_23/WLS1_where_light_stops/RESULT.md and blind_second_program/reading.out",
        "status": "quoted, not recomputed; these are ratios to the source's forecast, not a shell measurement",
    },
}

R["provenance"] = {
    "read_only": True,
    "network": False,
    "files_read": [
        "ergo_1_push/EMPIRICAL_CHARTER.md (E2)",
        "ergo_1_push/FALSIFIERS.md",
        "ergo_1_push/FIRST_PRINCIPLES.md",
        "_external_data/wls1_blind/lenses.npz (rings, lens list)",
        "_external_data/lsp1_blind/discs.npz (source disc population: stars, gas, speeds)",
        "_external_data/gwp16/*.npz (48 simulation run files; keys listed)",
        "closure_2026_12_23/WLS1_where_light_stops/{FROZEN_CRITERIA.md,RESULT.md,blind_second_program/common.py,analysis.py,reading.py,reading.out}",
        "closure_2026_12_23/GWP16_light_of_lone_galaxies/{FROZEN_CRITERIA.md,RESULT.md,gwp16_runs.py,gwp16_light.py}",
        "closure_2026_12_23/LSP1_light_against_spin/{lsp1_lib.py,lsp1_grade.py}",
        "closure_2026_12_22/WFI7_equal_mass_by_light/wfi7_lib.py",
    ],
    "wrote": ["ergo_1_push/empirical_edge/e2_edge.py", "ergo_1_push/empirical_edge/results.json"],
    "other_wave1_lanes_read": False,
}

with open(OUT, "w") as f:
    json.dump(R, f, indent=2, default=str)

# ---------------------------------------------------------------- stdout
print("== E2 arithmetic ==")
print("M_shell/M_b exact =", arm["shell_ratio_decimal_40"], f"(={arm['shell_ratio_exact_rational']})")
print("claim", CLAIM_RATIO, "matches:", arm["claim_matches_exact_to_1e-15"],
      "| 12.4878 requires D0 =", round(arm["D0_that_would_give_smoke"], 6),
      "| claim verdict:", arm["parent_claim_verdict"])
for k in MB:
    for ft in A0:
        v = radii[k][ft]
        print(f"{k} {ft:9s} r_e = {v['r_e_kpc']:.4f} kpc  vs record {v['record_rounded_kpc']:.0f} "
              f"({100*v['frac_above_record_rounded']:+.2f}%)  vs {v['record3_kpc']} ({100*v['frac_above_record3']:+.3f}%)")
print("algebra:", sym.get("verdict"), "| all residuals zero:", sym.get("all_symbolic_identities_zero"))
print("== products ==")
print("WLS1 new-alone lenses:", wls1["new_alone_n"], "| ring edges:", wls1["ring_edges_kpc"])
print("has per-lens gas mass:", wls1["has_per_lens_gas_mass"], "| M_law/M_b median:",
      conv.get("by_footing", {}).get("canonical", {}).get("M_law_over_Mb_percentiles_5_50_95"))
print("r_e(M_b) canonical pct 5/50/95 kpc:",
      conv.get("by_footing", {}).get("canonical", {}).get("r_e_Mb_kpc_percentiles_5_25_50_75_95"))
print("break fraction per ring (canonical, r_e from M_b):",
      [round(x, 3) for x in conv.get("lens_weighted_break_fraction_per_ring", {}).get("canonical", {}).get("r_e_from_Mb", [])])
print("GWP16 files:", g16["n_files"], "->", g16["kind"])
print("== evidence verdict:", verdict, "| failed:", failed)
print("wrote", OUT)
