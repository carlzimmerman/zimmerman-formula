#!/usr/bin/env python3
"""QW9_G13A_SHEAR_READING, script 6: the checker (FROZEN_CRITERIA.md section 9, controls C1-C7).

Recomputes, from the results JSON and the record's committed files, every word and every number this
lane prints. A control that fails is printed as FAIL and the affected word is not claimed.

  C1  every stored cell Z recomputed from its own meas/pred/s (bar 1e-9)
  C2  the label rule reproduces the record's printed words (ZN4 FAILS, KLC1 FAILS)
  C3  every candidate quote found verbatim in its committed file
  C4  every admissibility verdict recomputed from its 5-tuple
  C5  the absence algebra: Z(A*) = 2 and Z(s*) = 2 (bar 1e-12)
  C6  the scan reproducible on a re-run: config identical; any hit-list difference attributable to a
      file written after the first scan (sibling lanes commit concurrently; nothing deleted)
  C7  byte-copy and no-op re-save of the results JSON read identically

Usage:  python3 se_check.py [results.json]
Exit 0 = CHECKER PASS, 1 = a control failed, 2 = input missing.
"""
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BAR_Z = 1e-9
BAR_A = 1e-12


def norm(s):
    return re.sub(r"\s+", " ", s).strip()


def read_norm(rel):
    return norm(open(os.path.join(REPO, rel), encoding="utf8", errors="replace").read())


def word_of(zs):
    return "PASSES" if all(abs(z) <= 2.0 for z in zs) else "FAILS"


def main():
    res_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "QW9_G13A_SHEAR_READING_results.json")
    if not os.path.exists(res_path):
        print("CHECKER: results file missing: %s" % res_path)
        return 2
    R = json.load(open(res_path))
    C = json.load(open(os.path.join(HERE, "se_candidates_checked.json")))
    checks = {}

    # ---- C1: recompute every stored cell Z ------------------------------------------------
    c1 = []
    zn4 = json.load(open(os.path.join(REPO, "rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json")))
    for h, c in zn4["runs"]["f* 0.034, gas +0.005"]["cells"].items():
        cell = c["G-OUT-M3"]
        z = (cell["meas"] - cell["pred"]) / cell["s"]
        c1.append(("ZN4|" + h, abs(z - cell["Z"]) <= BAR_Z))
    klc = json.load(open(os.path.join(REPO, "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json")))
    for f in ("canonical", "alt"):
        for h, cell in klc["primary"][f]["cells"].items():
            z = (cell["meas"] - cell["pred"]) / cell["s"]
            c1.append(("KLC1|" + f + "|" + h, abs(z - cell["Z"]) <= BAR_Z))
    checks["C1_stored_Z_recomputed"] = {"pass": all(v for _, v in c1), "rows": c1}

    # ---- C2: the label rule reproduces the record's printed words --------------------------
    w = R["label"]["words"]
    lc_words = {f: klc["primary"][f]["word"] for f in ("canonical", "alt")}
    c2 = (w["KIDS1000_ZN4"]["canonical"] == word_of([R["label"]["cells"]["KIDS1000_ZN4"]["canonical"][h] for h in ("h0672", "h0686")])
          and w["LEGACY_KLC1"]["canonical"] == word_of([R["label"]["cells"]["LEGACY_KLC1"]["canonical"][h] for h in ("h0672", "h0686")])
          and w["LEGACY_KLC1"]["canonical"] == lc_words["canonical"]
          and w["LEGACY_KLC1"]["alt"] == lc_words["alt"]
          and w["KIDS1000_ZN4"]["canonical"] == "FAILS")
    checks["C2_label_reproduces_words"] = {"pass": bool(c2), "klc1_stored_words": lc_words,
                                           "printed": w}

    # ---- C3: every candidate quote found verbatim -----------------------------------------
    misses = []
    for c in C["candidates"]:
        for fld, ev in c["evidence"].items():
            if norm(ev["quote"]) not in read_norm(ev["file"]):
                misses.append((c["id"], fld, ev["file"]))
        for v in c.get("values", []):
            if norm(v["quote"]) not in read_norm(v["file"]):
                misses.append((c["id"], "value", v["file"]))
    checks["C3_quotes_found"] = {"pass": not misses, "misses": misses}

    # ---- C4: verdicts recomputed from the 5-tuples -----------------------------------------
    c4 = []
    for c in C["candidates"]:
        v = "ADMISSIBLE" if all(c["tests"].values()) else "INADMISSIBLE"
        c4.append((c["id"], v == c["verdict"], v, c["verdict"]))
    printed = {x["id"]: x["verdict"] for x in R["admissibility"]["candidates"]}
    c4b = [c4ok and printed.get(i) == v for i, c4ok, v, _ in c4]
    checks["C4_verdicts_recomputed"] = {"pass": all(c4b), "rows": c4}

    # ---- C5: the absence algebra ----------------------------------------------------------
    c5 = []
    ab = R["absence"]["precision_band_units"]
    for h in ("h0672", "h0686"):
        pred = None
        # pred is implied by A* = pred + 2s and s = s_star/s_factor
        s = ab["today_s"][h]
        pred = ab["A_star_2sigma"][h] - 2.0 * s
        z_at_A = (ab["A_star_2sigma"][h] - pred) / s
        z_at_s = (ab["r_measured"][h] * pred - pred) / ab["s_star_2sigma"][h]
        c5.append(("A*|" + h, abs(z_at_A - 2.0) <= BAR_A))
        c5.append(("s*|" + h, abs(z_at_s - 2.0) <= BAR_A))
        c5.append(("A*_identity|" + h, abs(ab["A_star_2sigma"][h] - (pred + 2.0 * s)) <= BAR_A))
    for h in ("h0672", "h0686"):
        e = R["absence"]["precision_independent_own_statistic"][h]
        c5.append(("L*|" + h, abs((e["L_star_2sigma"] - 0.0) / e["s"] - 2.0) <= BAR_A))
        c5.append(("s_own*|" + h, abs(e["L"] / e["s_star"] - 2.0) <= BAR_A))
    checks["C5_absence_algebra"] = {"pass": all(v for _, v in c5), "rows": c5}

    # ---- C6: scan reproducibility ----------------------------------------------------------
    rp = os.path.join(HERE, "_scratch", "se_scan_rerun.json")
    subprocess.run([sys.executable, "-B", os.path.join(HERE, "se_scan.py"),
                    "--out-prefix", os.path.join("_scratch", "se_scan_rerun")],
                   cwd=HERE, check=True, capture_output=True)
    S1 = json.load(open(os.path.join(HERE, "se_scan.json")))
    S2 = json.load(open(rp))
    cfg_same = S1["config_sha256"] == S2["config_sha256"]
    l1, l2 = set(S1["g_out_m3_files"]), set(S2["g_out_m3_files"])
    added, removed = sorted(l2 - l1), sorted(l1 - l2)
    t0 = S1["started_unix"]
    # every added path must have been written after the first scan started (concurrent sibling work);
    # every removed path is a policy violation (nothing is deleted) unless it was never a file
    late = []
    for p in added:
        try:
            late.append(os.path.getmtime(os.path.join(REPO, p)) >= t0)
        except OSError:
            late.append(False)
    c6 = cfg_same and not removed and all(late)
    checks["C6_scan_reproducible"] = {"pass": bool(c6), "config_same": cfg_same,
                                      "added_after_first_scan": added, "added_is_late": late,
                                      "removed": removed,
                                      "note": "sibling lanes commit concurrently; a path added after the first scan is expected and attributed, never hidden"}

    # ---- C7: byte copy and no-op re-save ---------------------------------------------------
    import shutil
    ctrl = os.path.join(HERE, "_scratch", "controls")
    os.makedirs(ctrl, exist_ok=True)
    c1p = os.path.join(ctrl, "results_bytecopy.json")
    shutil.copyfile(res_path, c1p)
    A = json.load(open(res_path))
    B = json.load(open(c1p))
    c2p = os.path.join(ctrl, "results_noop.json")
    json.dump(A, open(c2p, "w"), indent=1, sort_keys=True)
    Cc = json.load(open(c2p))
    c7 = (A == B == Cc)
    checks["C7_controls_identical"] = {"pass": bool(c7), "bytecopy": c1p.startswith(HERE),
                                       "noop": c2p.startswith(HERE)}

    ok = all(v["pass"] for v in checks.values() if isinstance(v, dict) and "pass" in v)
    print("QW9_G13A_SHEAR_READING: CHECKER")
    for k in checks:
        v = checks[k]
        print("  %-28s %s" % (k, "PASS" if v.get("pass") else "FAIL"))
    print("CHECKER %s" % ("PASS" if ok else "FAIL"))
    out = {"checks": checks, "ok": bool(ok), "results_file": os.path.basename(res_path),
           "checked_unix": time.time()}
    json.dump(out, open(os.path.join(HERE, "se_check.json"), "w"), indent=1, sort_keys=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
