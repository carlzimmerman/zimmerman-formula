"""Replay the July separation cut on the actual DR4 pairs and Newton reference."""
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RELEASE = ROOT / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
CATALOGUE = RELEASE / "wide_binaries_dr4.csv"
BINS = RELEASE / "sepbins_dr4.json"
DP8 = ROOT / "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"
PIPE = ROOT / "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"
CURVES = HERE / "july_curve.json"
PINS = {
    CATALOGUE: "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3",
    BINS: "cdef020880c709c1d0df11177a9b341384e04690f7bd413cf006718a6daaadda",
    DP8: "4a38669c9ac7d3767be681e63e8011a16dbd33b3da2b7726427a0d63bb31fe2a",
    PIPE: "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    CURVES: "8f466f8e5fd60242fbf92b49846e9beb6cd37d4a0c1717a41059a018e7369aad",
    ROOT / "real_research/reviews/wb_dr4_prereg_framework_curve.py":
        "6b8fad626067e076219f56309144b7d56c1050f129601b2d73f3286911ac3798",
    ROOT / "real_research/PREREGISTERED_EMPIRICAL_FLEET_2026-07.md":
        "e7b3f52f1b997a6ec5a4bde473043d8550e94af7cf57eedab93837cee77ee196",
}


def weighted_plateau(rows):
    errors = np.array([row["sig_med"] for row in rows])
    weights = 1 / errors**2
    ratios = np.array([1 + row["ratio"] for row in rows])
    return {
        "n_pairs": sum(row["n"] for row in rows),
        "n_reference": sum(row["n_model"] for row in rows),
        "ratio": float(np.average(ratios, weights=weights)),
        "sigma_stat_diagonal": float(1 / np.sqrt(sum(weights))),
        "normalized_bin_weights": list(weights / sum(weights)),
    }


def main():
    digests = {}
    for path, expected in PINS.items():
        value = hashlib.sha256(path.read_bytes()).hexdigest()
        if value != expected:
            raise ValueError(f"Input digest changed: {path.relative_to(ROOT)}")
        digests[str(path.relative_to(ROOT))] = value
    archive = json.loads(BINS.read_text())
    assert archive["catalogue_sha256"] == PINS[CATALOGUE]

    spec = importlib.util.spec_from_file_location("registered_sepbins", DP8)
    dp8 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dp8)
    assert Path(dp8.wbp.__file__).resolve() == PIPE
    _, model_sep, model_vel = dp8.model_population()
    data_sep, data_vel = dp8.read_catalogue(CATALOGUE)
    args = (data_sep, data_vel, model_sep, model_vel)
    bins = dp8.sepbins_data(*args)
    for actual, expected in zip(bins, archive["rows"]):
        assert all(actual[k] == expected[k] for k in ("lo", "hi", "n", "n_model"))
        assert all(abs(actual[k] - expected[k]) < 2e-14 for k in ("ratio", "sig_med"))
    assert len(bins) == len(archive["rows"]) == 7
    selected = [row for row in bins if row["lo"] >= 7]
    weighted = weighted_plateau(selected)
    pooled, = dp8.sepbins_data(*args, edges=[7., 30.], boot=2000, seed=5)
    assert weighted["n_pairs"] == pooled["n"] == 1863
    assert weighted["n_reference"] == pooled["n_model"] == 242045

    injection = json.loads(CURVES.read_text())
    curves, = [grid for grid in injection["comparisons"] if grid["seed"] == dp8.POPSEED]
    assert np.allclose(curves["observed"], [row["ratio"] for row in bins], rtol=0, atol=2e-14)
    errors = np.array([row["sig_med"] for row in selected])
    observed = np.array([1 + row["ratio"] for row in selected])
    mask = np.array([row["lo"] >= 7 for row in bins])
    comparison = {}
    for name, row in curves["rows"].items():
        predicted = 1 + np.array(row["predicted"])[mask]
        comparison[name] = {
            "weighted_ratio": float(np.average(predicted, weights=1/errors**2)),
            "chi2_diagonal": float(sum(((observed - predicted)/errors)**2)),
        }
    return {
        "input_sha256": digests,
        "release_pairs": len(data_sep),
        "reference_seed": dp8.POPSEED,
        "reference_draws_before_selection": dp8.NPOP,
        "released_reference_pairs_after_selection": len(model_sep),
        "velocity_cap": dp8.wbp.VTCAP,
        "bin_bootstrap": {"draws": dp8.BOOT, "seed": dp8.BOOTSEED},
        "separation_interval_kAU": [7, 30],
        "interval_convention": "lower inclusive, upper exclusive",
        "bins_7_30_kAU": selected,
        "inverse_variance_7_30_kAU": weighted,
        "inverse_variance_10_30_kAU": weighted_plateau(selected[1:]),
        "pooled_7_30_kAU": {
            "n_pairs": pooled["n"], "n_reference": pooled["n_model"],
            "ratio": 1 + pooled["ratio"], "sigma_stat": pooled["sig_med"],
            "bootstrap_draws": 2000, "bootstrap_seed": 5,
        },
        "injected_curves_7_30_kAU": comparison,
        "errors": "Statistical errors condition on the Newton reference. The weighted estimates use diagonal bin variances.",
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, allow_nan=False))
