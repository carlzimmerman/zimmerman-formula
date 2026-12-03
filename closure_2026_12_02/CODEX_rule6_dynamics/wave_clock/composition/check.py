"""Compare the charge carried by co-moving tracers to the two galaxy mass laws."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
ARCHIVE = ROOT / "closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json"
FOLDS = HERE.parent / "cosmic_fold/class_results.json"
KD = ROOT / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"


def required_charge(baryons, acceleration_mass):
    # Positive root of C(C+B)=A B, rationalized to stay accurate for small A/B.
    return acceleration_mass / (0.5 + math.sqrt(0.25 + acceleration_mass / baryons))


def describe(values):
    return {
        "min": min(values), "max": max(values), "count": len(values),
        "supply_below_target": sum(x < 1 for x in values),
        "supply_within_ten_percent": sum(abs(x - 1) <= 0.1 for x in values),
    }


def static_sample(rows, f):
    compact_ratios, local_ratios = [], []
    for row in rows:
        compact = row["M_solar"]
        baryons = compact * (1 + row["edge_diffuse_Mb"])
        acceleration_mass = compact * (row["R3_kpc"] / row["rM_kpc"]) ** 2
        native = row["edge_cold_Mb"] * compact
        assert math.isclose(required_charge(compact, acceleration_mass), native, rel_tol=4e-12)
        compact_ratios.append(f * baryons / native)
        local_ratios.append(f * baryons / required_charge(baryons, acceleration_mass))
    return {"native_compact_target": describe(compact_ratios), "actual_baryon_target": describe(local_ratios)}


def main():
    samples = json.loads(ARCHIVE.read_text())["static"]
    cases = json.loads(FOLDS.read_text())["cases"]
    fit = json.loads(KD.read_text())["footings"]
    output = {"input_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in (ARCHIVE, FOLDS, KD)}, "footings": {}}
    for foot, model in fit.items():
        if foot not in ("canonical", "alt"):
            continue
        p = model["setting"]
        f = p["omega_d"] / p["omega_b"]
        compact = 10**10.45
        motion = {}
        for name, case in cases.items():
            if case["config"]["foot"] != foot:
                continue
            assert math.isclose(case["mean_cold_Msun_kpc3"] / case["mean_baryon_Msun_kpc3"], f)
            motion[name] = {}
            for aperture in ("third", "archived_today"):
                row = case["z0"][aperture]
                baryons = row["compact_baryon_Msun"] + row["diffuse_baryon_Msun"]
                motion[name][aperture] = row["cold_Msun"] / (f * baryons)
        reference = cases[foot + "_wave_b1_z1"]
        target = reference["reference_stock_Msun"]
        acceleration_mass = target * (target + compact) / compact
        output["footings"][foot] = {
            "cosmic_cold_over_baryon": f,
            "compatible_ordinary_acceleration_over_a0": 1 / (f * (f + 1)),
            "native_cells_by_epoch": {
                epoch.split("_z")[1]: static_sample(group["uncapped_cells"], f)
                for epoch, group in samples.items() if epoch.startswith(foot + "_z")},
            "reference": {
                "radius_kpc": reference["fixed_today_kpc"], "compact_Msun": compact,
                "cold_target_Msun": target, "paired_baryons_for_target_Msun": target / f,
                "baryons_above_compact_for_target_Msun": target / f - compact,
                "paired_baryons_for_actual_force_Msun": acceleration_mass / (f * (f + 1)),
                "paired_baryons_for_actual_force_over_compact": acceleration_mass / (compact * f * (f + 1)),
            },
            "measured_over_paired_by_aperture": motion,
        }
    assert len(output["footings"]) == 2
    (HERE / "results.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
