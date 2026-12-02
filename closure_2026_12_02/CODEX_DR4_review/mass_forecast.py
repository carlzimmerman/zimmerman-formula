"""Compare the fixed 25 November mass splits with zero using DR4's marginal errors."""

import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MODEL = "closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_results.json"
DATA = "closure_2026_12_03/AST1_astra_ideas_against_dr4/ast1_results.json"
CAT = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
PINNED = {
    MODEL: "3fb920724f0c388c1651f5501d830f1eaa51cee3821b52a48ee4a406b6684ff9",
    DATA: "64e120336cdbc43d553ad8961ee2014dcf5d72bc498b524a7987a4e52edbe530",
    CAT: "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3",
}
EDGES = [2, 3, 5, 7, 10, 15, 20, 30]


def compare(bins):
    zero = math.fsum((b["observed"] / b["sigma"]) ** 2 for b in bins)
    result = {"n_pairs": sum(b["n_low"] + b["n_high"] for b in bins), "chi2_zero": zero}
    for footing in ("canonical", "alt"):
        chi2 = math.fsum(((b["observed"] - b[footing]) / b["sigma"]) ** 2 for b in bins)
        separation2 = math.fsum((b[footing] / b["sigma"]) ** 2 for b in bins)
        result[footing] = {
            "chi2_fixed": chi2,
            "chi2_zero_minus_fixed": zero - chi2,
            "distance_fixed_to_zero": math.sqrt(separation2),
        }
    return result


def main():
    for path, expected in PINNED.items():
        if hashlib.sha256((ROOT / path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Source digest changed: {path}")
    model = json.loads((ROOT / MODEL).read_bytes())["numbers"]
    data = json.loads((ROOT / DATA).read_bytes())["T1"]["real"]
    if len(data["per_s"]) != len(EDGES) - 1:
        raise ValueError("Expected all seven measured separation bins")
    bins = []
    for i, row in enumerate(data["per_s"]):
        lo, hi = EDGES[i:i + 2]
        if (row["lo"], row["hi"]) != (lo, hi) or min(row["n_lo"], row["n_hi"]) < 30:
            raise ValueError(f"Unexpected measured bin or insufficient pairs at {lo}–{hi}")
        errors = [row["sig_lo"], row["sig_hi"]]
        if any(not math.isfinite(e) or e <= 0 for e in errors):
            raise ValueError(f"Invalid bootstrap error at {lo}–{hi}")
        observed = row["rb_lo"] - row["rb_hi"]
        sigma = math.hypot(*errors)
        if not math.isclose((observed / sigma) ** 2, row["z2"], rel_tol=1e-12):
            raise ValueError(f"Per-bin zero-contrast check failed at {lo}–{hi}")
        b = dict(lo=lo, hi=hi, n_low=row["n_lo"], n_high=row["n_hi"], observed=observed, sigma=sigma)
        for footing in ("canonical", "alt"):
            template_bin = model["T_L"][footing][i]
            mass = model[f"mass_split_{footing}_L"]
            if (template_bin["lo"], template_bin["hi"]) != (lo, hi):
                raise ValueError(f"Unexpected {footing} template edges at {lo}–{hi}")
            b[footing] = mass["diff"][i]
            if not math.isclose(b[footing], mass["lowmass"][i] - mass["highmass"][i], abs_tol=1e-14):
                raise ValueError(f"Template contrast check failed for {footing} at {lo}–{hi}")
        bins.append(b)
    subsets = {"3-10_kAU": compare(bins[1:4]), "2-30_kAU": compare(bins)}
    if not math.isclose(subsets["2-30_kAU"]["chi2_zero"], data["D_s"], rel_tol=1e-12):
        raise ValueError("Full-profile zero contrast disagrees with AST1")
    result = {
        "comparison": "Descriptive fixed forecasts, diagonal bootstrap errors, zero fitted parameters",
        "source_sha256": PINNED,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "measured_bins": bins,
        "comparisons": subsets,
    }
    (HERE / "mass_forecast.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
