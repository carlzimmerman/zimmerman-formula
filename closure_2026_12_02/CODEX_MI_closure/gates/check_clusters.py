"""Separate the July force, cluster baryon inventory and inferred lens mass."""
import json
from math import isclose, sqrt
from pathlib import Path
from statistics import mean, median, stdev
import sys


SOURCE = Path("closure_2026_11_10/XCV1_xcop_nonhydrostatic_mass/xcv1.json")
RECOVERY = Path("closure_2026_12_02/CODEX_DR4_review/july_recovery.json")
G = 6.67430e-11
MSUN = 1.98847e30
KPC = 3.085677581491367e19


def main(output):
    data = json.loads(SOURCE.read_text())
    gate = data["footings"]["canonical"]["gate"]
    names = data["coverage"]["measured_stars"]
    assert len(names) == 5 and set(names) == set(gate["wl_H20"])
    result = {}
    for name in names:
        row = gate["per_cluster"][name]
        wl = gate["wl_H20"][name]
        assert not row["imputed"] and isclose(row["M_gas"] + row["M_star"], row["M_bar"])
        assert isclose(row["M_dyn"]/wl["M_WL_R200"], wl["ratio_caus_over_WL"])
        gbar = G*MSUN*row["M_bar"]/(KPC*row["r_kpc"])**2
        result[name] = {
            "R_kpc": row["r_kpc"],
            "gbar_SI": gbar,
            "lensing_mass_over_baryons": wl["M_WL_R200"]/row["M_bar"],
            "quoted_fractional_lensing_error": wl["eM_WL"],
            "kinematic_caustic_mass_over_baryons": row["M_dyn"]/row["M_bar"],
            "july_circular_canonical_mass_over_baryons": sqrt(1 + 9.36e-11/gbar),
            "july_circular_alt_mass_over_baryons": sqrt(1 + 1.1312e-10/gbar),
        }
    ratios = [row["lensing_mass_over_baryons"] for row in result.values()]
    recovery = json.loads(RECOVERY.read_text())
    july = recovery["summaries"]["july_MI"]
    draws = [r["fit"]["july_MI"]["gamma"] for r in recovery["rows"] if r["n"] == recovery["data_sized_draw"]]
    large = [r["fit"]["july_MI"]["gamma"] for r in recovery["rows"] if r["n"] == recovery["independent_large_draw"]]
    assert len(draws) == recovery["number_of_data_sized_draws"] == 32
    assert len(large) == 1 and isclose(large[0], july["large_independent"]["gamma"])
    assert isclose(mean(draws), july["mean"]) and isclose(stdev(draws), july["sd"])
    summary = {"xcop_apertures": result, "median_lensing_mass_over_baryons": median(ratios),
               "range_lensing_mass_over_baryons": [min(ratios), max(ratios)],
               "g2": {"forward_mean": july["mean"], "sd_of_32_estimates": july["sd"],
                      "large_draw": july["large_independent"]["gamma"],
                      "canonical_lower_edge_minus_forward_mean": 1.1614-july["mean"],
                      "canonical_lower_edge_minus_large_draw": 1.1614-july["large_independent"]["gamma"]}}
    output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
