"""Reconstruct the CFG596 reference on WLJ2's support and fit public KiDS-1000 shear.

Run with a Python containing numpy, scipy and astropy. Print the report as JSON.
Only the measured KiDS statistic on the held-redshift WLJ2 power prescription
is evaluated. The original DES and alternate-distance robustness paths are idle.
"""
import hashlib
import json
import math
import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NATIVE = ROOT / "campaign_fresh_gravity/CFG592_cosmic_shear_likelihood/cfg592_native.py"
RATIOS = ROOT / "campaign_fresh_gravity/CFG917_cmb_lensing_gate/cfg917_partA_T1x.json"
SNAPSHOT = next((ROOT / "sol61_push/cold_final_mile_2026_10_13/t1x_input_snapshot").glob("cfg650*.json"))
WL = ROOT / "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction"
CO2 = ROOT / "closure_2026_11_09/CO2_form_b_amplitude_pinned"
FITS = HERE / "kids1000_inputs/xipm_KIDS1000.fits"
COV = HERE / "kids1000_inputs/SOM_cov_multiplied.asc"
SOURCE = HERE / "wlj2_sensitivity.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def native():
    """Reuse the original loader, projector and nuisance optimizer for the PM background."""
    assert sha(NATIVE) == "345ce8f8fbb82dba84a1d2447c24db7de31318fde969f9525ae780e614ecdb5c"
    assert sha(FITS) == "466d1d761fedac02e53b5468cdbab20f622c2f04b830085cccdae5b629ebe66c"
    assert sha(COV) == "7a0a36040e065f43131f4a208fbda8f8290868eb9867bd2704a86b00f1cad5f1"
    source = NATIVE.read_text()
    prefix = source[:source.index("# ------------------------------------------------------------------ runs (CFG555 map")]
    prefix = prefix[:prefix.index("DESI = desi_median()")] + prefix[prefix.index("# ------------------------------------------------------------------ ell / Hankel"):]
    substitutions = {
        'glob.glob(os.path.join(WORK, "kids", "*", "data_fits", "xipm_KIDS1000_*.fits"))[0]': "input_fits",
        'os.path.join(WORK, "cfg", "SOM_cov_multiplied.asc")': "input_cov",
        '"KiDS": load_kids(), "DES": load_des()': '"KiDS": load_kids()',
    }
    for old, new in substitutions.items():
        assert prefix.count(old) == 1
        prefix = prefix.replace(old, new)
    extra = source[source.index("def node_P("):source.index("# ------------------------------------------------------------------ feedback context")]
    scope = dict(__file__=str(NATIVE), __name__="kids1000_native", input_fits=FITS, input_cov=COV)
    exec(compile(prefix + extra, str(NATIVE), "exec"), scope)
    return scope


def restore():
    """Invert five independently archived ratios for each k actually used by node_P."""
    numerator = read(SNAPSHOT)
    provenance = read(RATIOS.parent / "cfg917_T1x.json")
    assert sha(SNAPSHOT).startswith(provenance["sha256"]["F"])
    table = read(RATIOS)
    assert not table["mutate"] and table["inputs"]["S0"].endswith("cfg596_S0_canonical_N1024_L100_ns1024_lean.json")
    data = table["R_nodes"]
    ks = np.array(data["k"])
    epochs, powers = {}, {}
    max_cross_error = 0
    for i, a in enumerate(data["a"]):
        key, row = next((k, s) for k, s in numerator["snap"].items() if s["a"] == a)
        all_k = np.array(row["k"])
        valid = all_k <= math.pi * 1024 / 400
        assert np.array_equal(ks, all_k[valid])
        powers[key] = np.array(row["P"])[valid] / data["R_part"][i]
        grav = np.array(row["P_grav"])[valid] / data["R_grav"][i]
        max_cross_error = max(max_cross_error, float(np.max(np.abs(grav / powers[key] - 1))))
        epochs[key] = row["D"]
    assert len(ks) == 127 and max_cross_error < 4e-7
    # An independent historical calculation saved pair-A / P0 below k=0.5.
    bx = ROOT / "closure_2026_11_10/BX1_fixed_amplitude_reference"
    common = read(bx / "bx1_compare.json")["rows"]
    pa = read(bx / "bx1_splice_pairA_N512.json")["snap"]
    bx_error = 0
    for key, entry in common.items():
        low = np.array(entry["k"])
        p = np.exp(np.interp(np.log(low), np.log(pa[key]["k"]), np.log(pa[key]["P"])))
        assert np.array_equal(low, ks[:len(low)])
        compare = p / entry["over_L100_raw"]
        bx_error = max(bx_error, float(np.max(np.abs(compare / powers[key][:len(low)] - 1))))
    assert bx_error < 2e-12
    return ks, powers, epochs, dict(nk=len(ks), snapshots=list(epochs),
                                    max_ratio_crosscheck=max_cross_error,
                                    max_independent_low_k_relative_error=bx_error)


def final_median(last_raw, weight, measured):
    """Bound the final supported running median using the tabulated value at k=8.

    The four known raw values are the last three supported and the first
    unsupported. Of the next two unknowns u,v, only u enters the last
    supported median. At u fixed, letting v vary spans the two middle
    order statistics of the other four elements in the next median.
    """
    a, b, c, e = last_raw
    def values(u):
        last = np.clip(np.median([a, b, c, e, u]), 1., 3.)
        lo, hi = np.clip(sorted([b, c, e, u])[1:3], 1., 3.)
        return last, (1-weight)*last+weight*lo, (1-weight)*last+weight*hi
    knots = sorted(set([*last_raw, 1., 3.]))
    feasible = []
    tol = 2e-13
    for left, right in zip(knots, knots[1:]):
        x0, lo0, hi0 = values(left)
        x1, lo1, hi1 = values(right)
        if lo0 > measured+tol or hi1 < measured-tol:
            continue
        # Between consecutive knots all three functions are affine and
        # nondecreasing. Beyond them their clipped values stay constant.
        umin = 0. if hi0 >= measured-tol else (measured-tol-hi0)/(hi1-hi0)
        umax = 1. if lo1 <= measured+tol else (measured+tol-lo0)/(lo1-lo0)
        if umin <= umax:
            feasible.extend([x0+umin*(x1-x0), x0+umax*(x1-x0)])
    assert feasible and max(feasible)-min(feasible) < 1e-12, feasible
    return (max(feasible)+min(feasible))/2, max(feasible)-min(feasible)


def response(k, powers, epochs):
    pairs = {0.: ("x0.2562", "z0"), 0.5: ("x0.7548", "x0.2562"), 1.: ("z1", "x0.7548")}
    historical = read(CO2/"co2_shear.json")["alpha"]
    next_k = read(SNAPSHOT)["snap"]["z0"]["k"][len(k)]
    weight = (8.-k[-1])/(next_k-k[-1])
    assert 0 < weight < 1
    output, info = {}, {}
    for z, (early, late) in pairs.items():
        raw = np.log(powers[late] / powers[early]) / (2 * math.log(epochs[late] / epochs[early]))
        anchor = historical[str(z)]
        first_extra = raw[-1] + (anchor["raw_at"]["8.0"]-raw[-1])/weight
        extended = np.r_[raw, first_extra]
        med = np.clip([np.median(extended[max(0, j-2):j+3]) for j in range(len(raw))], 1., 3.)
        med[-1], width = final_median(extended[-4:], weight, anchor["at"]["8.0"])
        output[z] = med
        info[z] = dict(last_two=med[-2:].tolist(), final_feasible_interval_width=width)
        for kval, old in anchor["at"].items():
            if float(kval) <= k[-1]:
                assert abs(np.interp(float(kval), k, med)-old) < 1e-12
    return output, info


def make_likelihood():
    ns = native()
    survey = ns["SURV"]["KiDS"]
    k, powers, epochs, checks = restore()
    alpha, checks["alpha_edges"] = response(k, powers, epochs)
    source = read(SOURCE)
    k_halo = np.array(source["native_k_h_per_Mpc"])
    def build(ratio, amplitude=1.):
        nodes = {}
        for z, key in ((0., "z0"), (.5, "z0.5"), (1., "z1")):
            p = powers[key] * amplitude ** alpha[z]
            nodes[z] = (p, p)
        boost = np.interp(np.log(k), np.log(k_halo), ratio)
        return dict(k=k, k_lo=k[0], k_hi=math.pi*1024/400, nodes=nodes, B=boost)
    unity = np.ones_like(k_halo)
    s0 = build(unity)
    p0 = ns["Pmat"](s0, "S0")
    coverage = ns["support_mask"](survey, s0, p0)
    selected = survey["pubkeep"] & (coverage >= .9)
    D = ns["subset"](survey, selected)
    cache = {}
    def fit(ratio, amplitude=1.):
        cache_key = (np.array(ratio).tobytes(), amplitude)
        if cache_key not in cache:
            pm = ns["Pmat"](build(ratio, amplitude), "F")
            assert np.isfinite(pm).all()
            fit_ = ns["fit"](survey, D, pm)
            assert np.isfinite(fit_["t"]).all() and np.isfinite(fit_["x"]).all()
            cache[cache_key] = dict(chi2=fit_["chi2"], data_chi2=fit_["chi2_data"], A_IA=fit_["A_IA"],
                redshift_shifts=fit_["dz"], p_using_lane_dof=float(chi2.sf(fit_["chi2_data"], D["N"])))
        return cache[cache_key]
    return fit, D["N"], np.flatnonzero(selected).tolist(), checks, source


def run():
    fit, n_rows, selected, checks, source = make_likelihood()
    rows = read(CO2 / "co2_rows.json")
    actual = read(WL / "wlj2_shear.json")
    def scan(ratio, pinned):
        grid = np.arange(.70, .9001, .0125)
        vals = [fit(ratio, (float(s)/.811)**2)["chi2"] for s in grid]
        i = int(np.argmin(vals))
        assert 0 < i < len(grid)-1
        sl = slice(max(0, i-2), min(i+3, len(grid)))
        a, b, _ = np.polyfit(grid[sl], vals[sl], 2)
        best, width = -b/(2*a), 1/math.sqrt(a)
        return dict(best=best, width=width, offset=(pinned-best)/width,
                    sigma8=grid.tolist(), penalized_chi2=vals)
    baseline = fit(np.ones_like(source["native_k_h_per_Mpc"]))
    assert n_rows == 104 and abs(baseline["chi2"]-144.26) < .01, (n_rows,baseline)
    out = {}
    for foot, footdata in source["footings"].items():
        variants = footdata["native"]
        x = rows["P2"][foot]["sigma8"]
        amplitude = (x/.811)**2
        result = {}
        for variant, data in variants.items():
            ref = fit(data["R_bar"])
            total = fit(data["R_tot"])
            pinned = fit(data["R_tot"], amplitude)
            pinned_ref = fit(data["R_bar"], amplitude)
            scan_total, scan_ref = scan(data["R_tot"], x), scan(data["R_bar"], x)
            result[variant] = dict(reference=ref, total=total, cold_delta_chi2=total["chi2"]-ref["chi2"],
                                   pinned=pinned, pinned_reference=pinned_ref, scan_total=scan_total,
                                   scan_reference=scan_ref, delta_offset=scan_total["offset"]-scan_ref["offset"])
        result["pinned_sigma8"] = x
        prior = actual["C5"]["Ec3|"+foot]["d_cold"]
        priorp = actual["P4"]["Ec3|"+foot]
        result["archived_control_errors"] = dict(
            C5=result["baseline"]["cold_delta_chi2"]-prior,
            P4_chi2=result["baseline"]["pinned"]["chi2"]-priorp["chi2"],
            P4_data_chi2=result["baseline"]["pinned"]["data_chi2"]-priorp["chi2_data"],
            scan_offset=result["baseline"]["scan_total"]["offset"]-actual["P4_scan"]["Ec3|"+foot]["pinned_minus_best_in_widths"])
        assert abs(result["archived_control_errors"]["C5"]) < .002, result["archived_control_errors"]
        assert max(abs(e) for e in result["archived_control_errors"].values()) < .002, result["archived_control_errors"]
        out[foot] = result
    return dict(interpretation="Exploratory KiDS-1000 held-z=0 profile tests on the original WLJ2 mask. Both raw supported power and amplitude-response medians were reconstructed from archives. There is no regrade of the combined rows.",
                data_source="https://kids.strw.leidenuniv.nl/DR4/data_files/KiDS1000_cosmic_shear_data_release.tgz",
                survey_archive_sha256="97729199aeb23238767921f58f36341317aa5251beab99e2575eb35fe78c7bb3",
                inputs={str(p.relative_to(ROOT)):sha(p) for p in (NATIVE,RATIOS,SNAPSHOT,FITS,COV,SOURCE,CO2/"co2_rows.json",CO2/"co2_shear.json",WL/"wlj2_shear.json")},
                numerical_checks=checks, n_rows=n_rows, selected_zero_based=selected,
                raw_S0=baseline, results=out)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
