#!/usr/bin/env python3
"""ARN1 sources (DRAFT, NOT PUBLISHED): read every number and word of the arm-number note from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_sources.py [PIN]

PIN defaults to ARN1_pin.txt. Numbers come from the ARM1 / ARM2 / ARM3 lanes' JSON at the pin (json paths given);
metadata from EQN1's committed Zenodo metadata. Writes ARN1_facts.json. Reads no network.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json, os, subprocess, sys, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
L1 = "closure_2026_12_08/ARM1_spiral_arm_number"; L2 = "closure_2026_12_08/ARM2_counted_arms_savchenko"
L3 = "closure_2026_12_08/ARM3_phangs_power_forecast"
EQN1 = "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json"


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def get(d, p):
    for k in p: d = d[k]
    return d


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "ARN1_pin.txt")).read().split()[0]
    j1, j2, j3 = (json.loads(show(pin, f"{L}/{n}")) for L, n in ((L1, "arm1.json"), (L2, "arm2.json"), (L3, "arm3.json")))
    meta = json.loads(show(pin, EQN1))
    F = {}
    def put(k, v, src, path=None): F[k] = {"value": v, "source": src, "json_path": path}
    # ARM1
    put("a1_n", j1["n_cut"], f"{L1}/arm1.json", ["n_cut"]); put("a1_ngm", j1["K3"], f"{L1}/arm1.json", ["K3"])
    for f in ("canonical", "alt"): put(f"a1_P_{f}", j1["power"][f], f"{L1}/arm1.json", ["power", f])
    put("a1_word", j1["word"], f"{L1}/arm1.json", ["word"])
    pr = j1["pred"]
    put("a1_mH_med", st.median(v["H|1.5"] for v in pr.values()), f"{L1}/arm1.json", ["pred", "*", "H|1.5", "median"])
    for f in ("canonical", "alt"):
        put(f"a1_mL_med_{f}", st.median(v[f"L|{f}|radial|1.5"] for v in pr.values()), f"{L1}/arm1.json", ["pred", "*", f"L|{f}|radial|1.5", "median"])
    for X in ("1.0", "1.5", "2.0"):
        r = j1["res"][f"canonical|{X}|radial"]
        for k in ("nL", "nH", "n", "medlog_L", "medlog_H"): put(f"a1_{k}_X{X.replace('.', 'p')}", r[k], f"{L1}/arm1.json", ["res", f"canonical|{X}|radial", k])
    # ARM2
    put("a2_word", j2["word"], f"{L2}/arm2.json", ["word"]); put("a2_nfit", j2["K3"], f"{L2}/arm2.json", ["K3"])
    put("a2_nlim", j2["n_lower_limit"], f"{L2}/arm2.json", ["n_lower_limit"]); put("a2_n1", j2["n_table1"], f"{L2}/arm2.json", ["n_table1"])
    put("a2_K2law", j2["K2"]["law"], f"{L2}/arm2.json", ["K2", "law"]); put("a2_K2halo", j2["K2"]["halo"], f"{L2}/arm2.json", ["K2", "halo"])
    for f in ("canonical", "alt"):
        for k in ("sigma_s", "corr", "n"): put(f"a2_{k}_{f}", j2["power"][f][k], f"{L2}/arm2.json", ["power", f, k])
    r = j2["res"]["canonical|radial|0.85|0.25|0.0"]
    for k, p in (("beta", ["beta"]), ("beta_lo", ["beta_ci", 0]), ("beta_hi", ["beta_ci", 1]), ("s", ["s"]), ("s_lo", ["s_ci", 0]),
                 ("s_hi", ["s_ci", 1]), ("resid", ["resid"])):
        put(f"a2_{k}", get(r, p), f"{L2}/arm2.json", ["res", "canonical|radial|0.85|0.25|0.0"] + p)
    # ARM3
    put("a3_wA", j3["word_A"], f"{L3}/arm3.json", ["word_A"]); put("a3_wB", j3["word_B"], f"{L3}/arm3.json", ["word_B"])
    put("a3_nA", len(j3["A"]), f"{L3}/arm3.json", ["A", "len"]); put("a3_nB", len(j3["B"]), f"{L3}/arm3.json", ["B", "len"])
    put("a3_short", j3["drop"]["short_curve"], f"{L3}/arm3.json", ["drop", "short_curve"])
    for lab in ("A", "B"):
        for f in ("canonical", "alt"):
            key = f"{lab}|{f}|field|radial|S_all"; r = j3["res"][key]
            put(f"a3_ss_{lab}_{f}", r["sigma_s"]["0.11"], f"{L3}/arm3.json", ["res", key, "sigma_s", "0.11"])
            put(f"a3_need_{lab}_{f}", r["n_needed"], f"{L3}/arm3.json", ["res", key, "n_needed"])
            put(f"a3_corr_{lab}_{f}", r["corr"], f"{L3}/arm3.json", ["res", key, "corr"])
            put(f"a3_bmin_{lab}_{f}", r["b"][0], f"{L3}/arm3.json", ["res", key, "b", 0])
            put(f"a3_bmax_{lab}_{f}", r["b"][1], f"{L3}/arm3.json", ["res", key, "b", 1])
            put(f"a3_sdb_{lab}_{f}", r["sd_logb"], f"{L3}/arm3.json", ["res", key, "sd_logb"])
    put("a3_K3law", j3["K3"]["B|law"][0], f"{L3}/arm3.json", ["K3", "B|law", 0]); put("a3_K3halo", j3["K3"]["B|halo"][0], f"{L3}/arm3.json", ["K3", "B|halo", 0])
    put("a3_ncurves", j3["drop"]["short_curve"] + len(j3["B"]), f"{L3}/arm3.json", ["drop+B"])
    # frozen-criteria constants: value plus a verbatim substring that must occur in the criteria file at the pin
    CRIT = [("c_rf", 2.2, f"{L1}/ARM1_CRITERIA.md", "at R = 2.2 R_disk"), ("c_x", 1.5, f"{L1}/ARM1_CRITERIA.md", "X = 1.5 primary"), ("c_ups", 0.5, f"{L1}/ARM1_CRITERIA.md", "Upsilon_disk = 0.5"),
            ("c_p1", 0.3, f"{L1}/ARM1_CRITERIA.md", "If P < 0.3"), ("c_d1", 0.25, f"{L1}/ARM1_CRITERIA.md", "D >= 0.25"),
            ("c_ss", 0.35, f"{L2}/ARM2_CRITERIA.md", "sigma_s > 0.35"), ("c_sig2", 0.20, f"{L2}/ARM2_CRITERIA.md", "0.20 dex"),
            ("c_sig3", 0.11, f"{L3}/ARM3_CRITERIA.md", "sig = 0.11 dex"), ("c_k2tol", 0.3, f"{L2}/ARM2_CRITERIA.md", "within\n  0.3 of -1"),
            ("c_a0c", "9.3603\\times10^{-11}", f"{L1}/ARM1_CRITERIA.md", "a0 = 9.3603e-11 (canonical)"),
            ("c_a0a", "1.1312\\times10^{-10}", f"{L1}/ARM1_CRITERIA.md", "1.1312e-10 (alt)")]
    for k, v, path, sub in CRIT:
        if show(pin, path).count(sub) < 1: sys.exit(f"criteria constant {k}: '{sub}' not in {path} at {pin}")
        put(k, v, path, ["verbatim", sub])
    # metadata
    for k, p in (("creator", ["metadata", "creators", 0, "name"]), ("affil", ["metadata", "creators", 0, "affiliation"]),
                 ("license", ["metadata", "license"])):
        put(k, get(meta, p), EQN1, p)
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "ARN1_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"ARN1 sources at {pin}: {len(F)} facts -> ARN1_facts.json")


if __name__ == "__main__":
    main()
