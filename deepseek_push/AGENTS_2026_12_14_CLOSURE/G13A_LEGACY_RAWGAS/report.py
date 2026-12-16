#!/usr/bin/env python3
"""G13A_LEGACY_RAWGAS report: read cache_grade/*.json, print the G-OUT-M3 cells and the
frozen-line reading. Information only."""
import glob, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
CJ = os.path.join(HERE, "cache_grade")
ORDER = ["K0_legacy_recordgas", "K0b_k1000_apec", "MAIN_legacy_apec", "V1_legacy_apec_s2777",
         "V3_legacy_apec_xcopcal", "FRAG_abund05", "FRAG_ARF11", "FRAG_NH1e20", "FRAG_clump15", "FRAG_splus"]
print("# G13A_LEGACY_RAWGAS — G-OUT-M3 Z (canonical = alt to 0.003 unless noted), both h cells; line |Z| <= 2")
print("# legacy shear (KLC1 set_LEGACY) + raw eRASS1 gas (RAW13b APEC F, s). Information only.")
for tag in ORDER:
    for fs in ("0.034", "0.0615"):
        f = os.path.join(CJ, f"{tag}_{fs}.json")
        if not os.path.exists(f):
            continue
        d = json.load(open(f)); job = d["job"]
        for ft in ("canonical", "alt"):
            c = d["cells"][ft]
            cells = {h: c[h]["G-OUT-M3"] for h in ("h0672", "h0686")}
            zs = [cells[h]["Z"] for h in ("h0672", "h0686")]
            par = "PASS" if all(abs(z) <= 2 for z in zs) else "FAILS"
            print(f"{tag:24s} fs {fs} {ft:9s} F {job['F']} s {job['s']:.4f}  "
                  f"h0672 {cells['h0672']['Z']:+.3f}  h0686 {cells['h0686']['Z']:+.3f}  -> {par}")
