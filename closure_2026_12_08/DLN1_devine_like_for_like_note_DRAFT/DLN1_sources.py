#!/usr/bin/env python3
"""DLN1 sources: read every number and word of the DLC1 note from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_sources.py [PIN]

PIN defaults to DLN1_pin.txt. Numbers come from the DLC1 lane's JSON at the pin; outside numbers (the registered DR4
record, Devine's stated Tier 1 value) are checked verbatim in committed record files at the pin. Metadata from ARN1's
committed Zenodo metadata. Writes DLN1_facts.json. Reads no network. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
L = "closure_2026_12_08/DLC1_devine_catalogue_like_for_like"
SCAN = "closure_2026_12_08/DR4LIT5_post_release_scan_day_six/SCAN.md"
META = "closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_zenodo_metadata.json"


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "DLN1_pin.txt")).read().split()[0]
    J = json.loads(show(pin, f"{L}/dlc1.json")); K = json.loads(show(pin, f"{L}/dlc1_K2b_D1_deep_x1p10.json"))
    KM = json.loads(show(pin, f"{L}/dlc1_K2b_MUTATE_x1p00.json"))
    F = {}
    def put(k, v, src, path): F[k] = {"value": v, "source": src, "json_path": path}
    src = f"{L}/dlc1.json"
    for row in ("K1_ours_all", "D1", "D3", "O", "U", "U30_ours_vt_lt_3", "K2_D1_v_x1p10"):
        for f in ("canonical", "alt"):
            for i, q in enumerate(("g", "s", "n")):
                put(f"{row}_{f}_{q}", J["fits"][row][f][i], src, ["fits", row, f, i])
    for row in ("D4", "H"):
        put(f"{row}_ne", J["fits"][row]["not_evaluable"], src, ["fits", row, "not_evaluable"])
    for f in ("canonical", "alt"):
        put(f"word_{f}", J["words"][f], src, ["words", f])
        put(f"K1_{f}", J["controls"]["K1"][f], src, ["controls", "K1", f]); put(f"K2_{f}", J["controls"]["K2"][f], src, ["controls", "K2", f])
        put(f"K2b_{f}_g", K["fit"][f][0], f"{L}/dlc1_K2b_D1_deep_x1p10.json", ["fit", f, 0])
        put(f"K2b_{f}", K["bite"][f], f"{L}/dlc1_K2b_D1_deep_x1p10.json", ["bite", f])
        put(f"K2bM_{f}", KM["bite"][f], f"{L}/dlc1_K2b_MUTATE_x1p00.json", ["bite", f])
    put("K2b_deep", K["deep_pairs"], f"{L}/dlc1_K2b_D1_deep_x1p10.json", ["deep_pairs"])
    B = J["build"]
    for k, lab in (("n_file", "file rows"), ("n_sep", "after 2<s<30 kAU"), ("n_b", "after |b|>15"), ("n_g", "after G<17 both")):
        put(k, B["domain_cut_flow"][lab], src, ["build", "domain_cut_flow", lab])
    put("n_out_sep", B["domain_cut_flow"]["file rows"] - B["domain_cut_flow"]["after 2<s<30 kAU"], src, ["build", "domain_cut_flow", "file rows - after 2<s<30 kAU"])
    put("pct_out_sep", round(100 * F["n_out_sep"]["value"] / F["n_file"]["value"]), src, ["derived", "n_out_sep / n_file"])
    put("n_low_b", B["domain_cut_flow"]["after 2<s<30 kAU"] - B["domain_cut_flow"]["after |b|>15"], src, ["build", "domain_cut_flow", "sep - b"])
    put("pct_overlap", round(100 * J["fits"]["O"]["canonical"][2] / J["fits"]["D1"]["canonical"][2]), src, ["derived", "O n / D1 n"])
    for k in ("shared_pairs_any_tier", "median_abs_frac_diff_sep", "median_abs_frac_diff_vperp", "median_abs_frac_diff_mtot", "word"):
        put(f"K3_{k}", B["K3"][k], src, ["build", "K3", k])
    put("our_vt_ge3", B["our_pairs_with_vtilde_ge_3"], src, ["build", "our_pairs_with_vtilde_ge_3"])
    put("zip_sha", B["zip_sha256"], src, ["build", "zip_sha256"])
    for f, z in (("canonical", "D1"),):
        pass
    # z-distances, derived
    for f, ref in (("canonical", 1.1375), ("alt", 1.1575)):
        g, s = J["fits"]["D1"][f][0], J["fits"]["D1"][f][1]
        put(f"zref_{f}", round(abs(g - ref) / s, 1), src, ["derived", f"|D1 g - {ref}| / D1 s"])
        put(f"znewt_{f}", round((g - 1) / s, 1), src, ["derived", "(D1 g - 1) / D1 s"])
    # verbatim outside numbers
    VERB = [("dev_alpha", "+0.076 +- 0.055", SCAN, "alpha_grav +0.076 +- 0.055"), ("dev_n1", "17,229", SCAN, "N 17,229"),
            ("dev_n_all", "57,874", SCAN, "57,874 pairs"),
            ("crit_line", "2 sigma_fit", f"{L}/FROZEN_CRITERIA.md", "| **HIS ESTIMATOR CARRIES THE DIFFERENCE** | \\|g - ref\\| <= 2s and g - 1 >= 2s |"),
            ("pipe_sha", "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9", f"{L}/FROZEN_CRITERIA.md", "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9")]
    for k, v, path, sub in VERB:
        if show(pin, path).count(sub) < 1: sys.exit(f"verbatim {k}: {sub!r} not in {path} at {pin}")
        put(k, v, path, ["verbatim", sub])
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["metadata", "creators", 0, "affiliation"])
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "DLN1_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"DLN1 sources at {pin}: {len(F)} facts -> DLN1_facts.json")


if __name__ == "__main__":
    main()
