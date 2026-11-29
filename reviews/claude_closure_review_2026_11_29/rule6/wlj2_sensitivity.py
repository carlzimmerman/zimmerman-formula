"""Reproduce WLJ2's z=0 Ec3 power row and evaluate two ungraded sensitivity cases.

Run with python3 -B wlj2_sensitivity.py. Only the adjacent result is written.
The source prefix defines WLJ2's functions without executing its output driver.
"""
import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
LANE = REPO / "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction"
SOURCE = LANE / "wlj2_hm.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixed_baryon_profile(ns, foot, old_cut, outer_cut, diagnostics):
    """Replace only the inner cold profile of slow haloes on FRZ1's group branch."""
    np = ns["np"]
    original = ns["lay_case"](foot, 0.0, "Ec3", {})
    changed = []
    diagnostics["bins"] = changed

    def profile(hb):
        velocity = ns["F"]["v_vir"](hb)
        if not old_cut < velocity <= outer_cut:
            return original(hb)
        radius = ns["XL"].rsurf_com(hb, foot, 0.0, ns["CK3"], 1.0)
        ns["CUR"][0] = radius
        try:
            r, reference, info = ns["layout"](hb, foot, mode="Rb")
        finally:
            ns["CUR"][0] = 0.0
        assert info["regime"] == "cluster"
        baryons = ns["Bar"](hb, foot, r)
        cold_ref = reference - baryons
        law = ns["F"]["phantom"](baryons, r, ns["F"]["a0c"](foot))
        i = int(np.argmin(np.abs(r - radius)))
        assert 0 < i < len(r) - 1 and abs(r[i] / radius - 1) < 1e-12
        # Use the literal uncapped law only where it fits within the available
        # cold budget. If that test fails there is no admissible profile here.
        assert cold_ref[-1] > cold_ref[i]
        assert np.all(law[:i + 1] <= cold_ref[-1])
        scale = (cold_ref[-1] - law[i]) / (cold_ref[-1] - cold_ref[i])
        full = baryons + np.where(r <= radius, law, law[i] + scale * (cold_ref - cold_ref[i]))
        assert scale >= 0 and abs(full[-1] / reference[-1] - 1) < 1e-11
        assert np.min(np.diff(full)) >= -1e-12 * full[-1]
        changed.append(dict(mass_Msun_h=float(hb["M"]), v_kms=float(velocity),
                            t=float(scale), fraction_budget_at_join=float(law[i] / cold_ref[-1])))
        return r, full, info

    return profile


def run():
    ns = {"__name__": "_wl_audit", "__file__": str(SOURCE)}
    source = SOURCE.read_text().split('\nRES = dict(lane="WLJ2"', 1)[0]
    exec(compile(source, str(SOURCE), "exec"), ns)
    np = ns["np"]
    stored = json.loads((LANE / "wlj2_hm.json").read_text())
    cuts = ns["VST"]
    assert cuts is ns["F"]["VST"] and cuts is ns["Z"]["regime"].__globals__["VST"]
    result = dict(
        redshift=0.0, layout="Ec3", k_h_per_Mpc=ns["KSEL"],
        variants=dict(
            baseline="Committed WLJ2, including its documented group prescription.",
            fixed_baryon="Only where V_stiff < v_vir <= v*(0), keep the committed enclosed baryons, R3, reference, cold budget and outer reference shape. Replace the entire interior cold profile by the uncapped spherical simple-law excess of these baryons. Check feasibility at every interior grid radius. Outside R3 set the one multiplier by the original turnaround mass. All other haloes unchanged.",
            unified_cut="Use v*(0) also for the inner FRZ1/FZS1 split. Recompute both baryons and reference as well as the Ec3 numerator. Retain all inherited within-branch cap and leftover prescriptions."
        ),
        scope="Conditional halo-model predictions, both choices post hoc. Neither variant by itself regrades shear likelihoods or scorecard rows.",
        input_sha256={}, footings={}, native_k_h_per_Mpc=ns["KK"].tolist(),
    )
    sources = [SOURCE, LANE / "wlj2_hm.json",
               REPO / "closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_hm.py",
               REPO / "closure_2026_11_10/FZS1_forest_settled_radius/fzs1_hm.py",
               REPO / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py"]
    result["input_sha256"] = {str(path.relative_to(REPO)): digest(path) for path in sources}

    def summary(r):
        return {k: ns["at"](r[k]) for k in ("R_tot", "R_bar", "R_cold")}

    for ft in ns["FOOTS"]:
        ns["setz"](0.0)
        old, outer = cuts[ft], ns["C"].vstar_kms(ft, 0.0)
        published = stored["cases"][f"Ec3|{ft}|0.0"]
        baseline = ns["ratios_case"](ft, 0.0, "Ec3")
        residual = max(float(np.max(np.abs(baseline[k] - published[k])))
                       for k in ("R_tot", "R_bar", "R_cold"))
        assert residual < 1e-11
        diagnostics = {}
        replacement = fixed_baryon_profile(ns, ft, old, outer, diagnostics)
        base = ns["base"](ft, {})
        transforms, _ = ns["L"]["U_set"](replacement)
        power, _, _ = ns["L"]["spectra_ta"](transforms)
        rtot = 1 + (power - base["PLta"]) / base["Pstd"]
        rbar = baseline["R_bar"]
        fixed = dict(R_tot=rtot, R_bar=rbar, R_cold=rtot / rbar)
        cuts[ft] = outer
        ns["BASEC"].clear()
        try:
            unified = ns["ratios_case"](ft, 0.0, "Ec3")
        finally:
            cuts[ft] = old
            ns["BASEC"].clear()
        bins = diagnostics["bins"]
        velocities = [ns["F"]["v_vir"](hb) for hb in ns["L"]["HB"]]
        assert len(bins) == sum(old < v <= outer for v in velocities)
        result["footings"][ft] = dict(old_cut=old, outer_cut=outer,
            all_bins=len(velocities), affected=len(bins),
            baseline_max_abs_residual=residual, baseline=summary(baseline),
            fixed_baryon=summary(fixed), unified_cut=summary(unified),
            fixed_baryon_diagnostics=diagnostics,
            native={name: {k: row[k].tolist() for k in ("R_tot", "R_bar", "R_cold")}
                    for name, row in (("baseline", baseline), ("fixed_baryon", fixed),
                                      ("unified_cut", unified))})
    return result


if __name__ == "__main__":
    report = run()
    (HERE / "wlj2_sensitivity.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
