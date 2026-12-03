"""DR4EA1 phase B detector, step S5 on the DR4CS1 shell (frozen criteria; draft sections 1 and 2; DEPARTURES D-EA1-01..,
D-EA1-B01..). The phase A detector (ea1a_detect.py) is imported unchanged and pointed at phase B's data directory, the shell
base extract and phase B's outputs; nothing of phase A's files is written.

What changes for phase B (D-EA1-B01): data directory data/phaseB/; the shell base extract (DR4CS1 side extract stage_A.npz)
for the cells' G / BP-RP and the K1 reference; the injection map's distance bins 250-312.5-375-437.5-500 pc (the shell; the
other grid axes unchanged); the planning comparison at the planning grid's shell distance (d = 400 pc, map bin 375-437.5 pc);
the positive controls P1-P4 are phase A's (no new control fetch; read at scoring from phase A's committed s5_controls.json);
at most 2 worker processes. Outputs: s5b_calibration.json, s5b_kchecks.json, s5b_injection.json, s5b_hashes.json,
S5B_SUMMARY.md beside this file; stars.npz, flags.npz, inj_map.npz, compact/ in data/phaseB/.

No pair velocity, no v_perp_kms, no proper-motion difference and no R component's proper motion is read or kept.

    python3 -B ea1b_detect.py s5        # build -> calibrate (P5) -> K checks -> injection map, T1, T2 -> hashes, summary
    python3 -B ea1b_detect.py prune     # O5, after the S5B outputs are committed: raw B3 rows outside the injection subset
Environment (dry run / code tests only): EA1B_DATA (data directory), EA1B_OUT (output directory), EA1_DRY=1 (P5 / K1
failures do not stop), EA1B_NPER (injections per grid cell; the frozen value 50 otherwise).
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import argparse, gzip, hashlib, json, os, subprocess, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import ea1a_detect as D                                                          # noqa: E402  (the phase A detector, unchanged)

PHB = Path(os.environ.get("EA1B_DATA", str(REPO / "real_research" / "data" / "widebinaries" / "dr4ea1" / "phaseB")))
OUT = Path(os.environ.get("EA1B_OUT", str(HERE)))
SEXT = REPO / "real_research" / "data" / "widebinaries" / "dr4cs1_shell" / "side" / "real_research" / "data" / "widebinaries" / "dr4_extract"
D_EDGES_B = np.array([250.0, 312.5, 375.0, 437.5, 500.0])
NPROC_B = 2
PLAN_D = 400
LANE = "closure_2026_12_03/DR4EA1_epoch_screen"
HDR_B = ("DR4EA1 phase B (the DR4CS1 shell, 250-500 pc). kappa = 1/2 FITTED; footings never pooled; nothing adopted. The screen "
         "cannot separate Newton from a 10 % boost at 3 sigma (draft section 5).")
OUT_FILES = ("s5b_calibration.json", "s5b_kchecks.json", "s5b_injection.json", "s5b_hashes.json", "S5B_SUMMARY.md")


def jdump_b(obj, name):
    name = name.replace("s5_", "s5b_", 1) if name.startswith("s5_") else name
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / name
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
    os.replace(tmp, p)
    return p


def membership_b():
    B = np.load(PHB / "samples_phaseB.npz")
    z = np.zeros(0, np.int64)
    return {"cat": B["cat"], "field": B["field_sorted"], "inj": B["inj"], "field_order": B["field_order"],
            "p3": z, "p4": z, "p4_cat": z, "p4_field": z, "ctrl": z, "p1": z, "p2": z}


def planning_compare_b(Pdet):
    """the frozen rule (map vs planning grid within a factor of 2 in m50 at P = 1-30 yr; dark, circular, FAR 1 %) at the
    planning grid's shell distance d = 400 pc (map bin 375-437.5 pc). Same arithmetic as ea1a_detect.planning_compare."""
    plan = json.load(open(D.DRAFT / "ea1_sensitivity.json"))
    rows = []
    fi = D.FARS.index(0.01)
    for r in plan:
        if not r.get("physical") or r["d"] != PLAN_D or not (1.0 <= r["P_yr"] <= 30.0):
            continue
        gi = int(np.digitize(r["G"], D.G_EDGES) - 1); di = int(np.digitize(r["d"], D_EDGES_B) - 1)
        if gi < 0 or gi >= len(D.G_EDGES) - 1 or di < 0 or di >= len(D_EDGES_B) - 1:
            continue
        lp = np.log10(r["P_yr"]); lg = np.log10(D.P_GRID)
        j = int(np.clip(np.searchsorted(lg, lp) - 1, 0, len(lg) - 2)); u = (lp - lg[j]) / (lg[j + 1] - lg[j])
        pd = (1 - u) * Pdet[fi, :, j, 0, 0, gi, di] + u * Pdet[fi, :, j + 1, 0, 0, gi, di]
        if not np.all(np.isfinite(pd)):
            continue
        if pd[0] >= 0.5:
            m50 = ("le", float(D.M2_GRID[0]))
        elif pd[-1] < 0.5:
            m50 = ("gt", float(D.M2_GRID[-1]))
        else:
            k = int(np.argmax(pd >= 0.5))
            lm = np.log10(D.M2_GRID)
            v = lm[k - 1] + (0.5 - pd[k - 1]) / (pd[k] - pd[k - 1]) * (lm[k] - lm[k - 1])
            m50 = ("eq", float(10 ** v))
        pl = r["m50_dark"]
        if m50[0] == "eq":
            agree = (pl is not None) and 0.5 <= m50[1] / pl <= 2.0
        elif m50[0] == "le":
            agree = pl is not None and pl <= 2 * m50[1]
        else:
            agree = pl is None or pl > 0.5 * m50[1]
        rows.append(dict(M1=r["M1"], d=r["d"], G=r["G"], a=r["a"], P_yr=r["P_yr"], m50_planning=pl, m50_map=list(m50), agree=bool(agree)))
    allok = bool(rows) and all(x["agree"] for x in rows)
    return dict(rule="map vs planning grid (ea1_sensitivity.json, physical rows, d 400 pc (the grid's shell distance; map bin 375-437.5 pc), "
                     "P 1-30 yr; dark, circular, FAR 1 %) within a factor of 2 in m50; else the planning numbers are replaced by the "
                     "injection map everywhere", rows=rows, n=len(rows),
                result="AGREE" if allok else ("DISAGREE: planning numbers replaced by the injection map" if rows else "NO ROW COMPARABLE"))


def setup():
    """point the phase A detector at phase B (module globals only; phase A's files and processes are not touched)."""
    D.DATA = PHB
    D.RAW, D.COMP = PHB / "raw", PHB / "compact"
    D.EXT = SEXT
    D.NPROC = NPROC_B
    D.D_EDGES = D_EDGES_B
    D.HDR = HDR_B
    D.jdump = jdump_b
    D.membership = membership_b
    D.planning_compare = planning_compare_b
    if os.environ.get("EA1B_NPER"):
        D.N_PER = int(os.environ["EA1B_NPER"])


def sha256_file(p):
    return D.sha256_file(p)


def git_commit_of(path):
    r = subprocess.run(["git", "log", "-1", "--format=%H", "--", path], cwd=REPO, capture_output=True, text=True)
    return r.stdout.strip() or None


def s5b(log=print):
    dry = os.environ.get("EA1_DRY") == "1"
    T = D.build(log)
    T = dict(np.load(PHB / "stars.npz"))
    res_cal, cal = D.calibrate(T, log)
    if not cal["p5"]:
        log("[s5b] P5 FAIL: calibration fault, STOP" + (" (dry run: continuing)" if dry else ""))
        if not dry:
            return 2
    kc = D.kchecks(T, log, n_req=1 if dry else 1000)
    if kc["K1"]["result"] != "PASS":
        log("[s5b] K1 not PASS: STOP" + (" (dry run: continuing)" if dry else ""))
        if not dry:
            return 3
    inj = D.inject(T, cal, log)
    hashes = {"frozen_pipeline": sha256_file(REPO / "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"),
              "frozen_pipeline_expected": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
              "dp8_sepbins": sha256_file(REPO / "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"),
              "dp8_sepbins_expected": "4a38669c9ac7d3767be681e63e8011a16dbd33b3da2b7726427a0d63bb31fe2a",
              "criteria": sha256_file(HERE / "FROZEN_CRITERIA.md"),
              "criteria_commit": git_commit_of(f"{LANE}/FROZEN_CRITERIA.md"),
              "draft": sha256_file(D.DRAFT / "PREREGISTRATION_DRAFT.md"),
              "draft_expected": "8c3ec86f230c6136bc74995ec53c97b544bd915cf603c55c6c6a227c2cc32fe7",
              "samples_phaseB": sha256_file(PHB / "samples_phaseB.npz"),
              "stars_table": sha256_file(PHB / "stars.npz"), "flags_table": sha256_file(PHB / "flags.npz"),
              "injection_map": sha256_file(PHB / "inj_map.npz"), "manifest": sha256_file(PHB / "manifest.jsonl"),
              "code": {p.name: sha256_file(p) for p in sorted(list(HERE.glob("ea1a_*.py")) + list(HERE.glob("ea1b_*.py")))},
              "dry_run": dry}
    hashes["K3"] = "PASS" if (hashes["frozen_pipeline"] == hashes["frozen_pipeline_expected"] and hashes["dp8_sepbins"] ==
                              hashes["dp8_sepbins_expected"] and hashes["draft"] == hashes["draft_expected"]) else "FAIL"
    jdump_b(hashes, "s5b_hashes.json")
    lines = [f"# DR4EA1 phase B (the DR4CS1 shell), S5 summary ({D.utc()})" + (" [DRY RUN ON MOCK EPOCH DATA: not a result]" if dry else ""), "",
             HDR_B, "",
             "**The screen cannot separate Newton from a 10 % boost at 3 sigma**, on the 250 pc sample or in the shell "
             "(draft section 5, frozen criteria). Companions at 30-1,000 AU are invisible to 66 months of astrometry at these distances.", "",
             f"- Field calibration (shell field stars, 250-500 pc): {res_cal['n_field_evaluable']:,} evaluable field stars "
             f"({res_cal['n_field_fetched']:,} delivered), {res_cal['n_cells']} cells; field flagged fraction at FAR 3 %: "
             f"{res_cal['field_flagged_fraction'][str(D.FAR)]:.4f} (P5 {res_cal['P5']['result']}); median k1 / k2 / k3 over field stars "
             f"{res_cal['k_median_over_field_stars']['k1']:.3f} / {res_cal['k_median_over_field_stars']['k2']:.3f} / "
             f"{res_cal['k_median_over_field_stars']['k3']:.3f}.",
             "- Positive controls P1-P4: phase A's (no new control fetch, owner decision 2026-12-03h); read from phase A's committed "
             "s5_controls.json when E / E1 are scored. If any of them failed, every E / E1 word is UNDECIDED (screen control failed).",
             f"- K1: {kc['K1']['result']} {kc['K1']['median_absdiff_over_error']} (n {kc['K1']['n']}); T3 (sin / cos swapped): "
             f"{kc['T3']['result']} (bites: {kc['T3']['bites']}); K2: {kc['K2']['result']}, {kc['K2']['n_without_epoch_rows']} "
             f"R components without epoch rows; K3: {hashes['K3']}.",
             f"- Injection map (distance bins 250-312.5-375-437.5-500 pc): {inj['n_injections']:,} injections into {inj['n_hosts']:,} hosts; "
             f"T1 (shuffled times): {inj['T1']['result']} (D1-or-D2 rate {inj['T1']['d1_or_d2_rate_after_shuffle']}, limit "
             f"{inj['T1']['limit']:.3f}); T2 (planted 5 sigma acceleration): {inj['T2']['result']} (flagged {inj['T2']['d1_flag_fraction']:.3f}, "
             f"median fitted / planted {inj['T2']['median_fitted_over_planted']:.3f}); planning comparison (d = 400 pc): "
             f"{inj['planning_comparison']['result']}.",
             "", "Counts: " + json.dumps(kc["counts"]), "",
             "Files: s5b_calibration.json, s5b_kchecks.json, s5b_injection.json, s5b_hashes.json. No pair velocity was read. "
             "Registered before DR4CS1 unsealed; E / E1 are scored after DR4CS1's aggregate words were printed."]
    (OUT / "S5B_SUMMARY.md").write_text("\n".join(lines) + "\n")
    log("[s5b] done")
    return 0


def prune_b(log=print):
    """O5 for phase B: raw rows kept for R components (B1) and the injection subset; other field rows deleted."""
    M = membership_b()
    keep = set(M["cat"].tolist()) | set(M["inj"].tolist())
    n_files = freed = 0
    for f in sorted((PHB / "raw").glob("*.ecsv.gz")):
        if not (f.name.startswith("B3_") or f.name.startswith("R_")):
            continue
        with gzip.open(f, "rt", encoding="utf-8", errors="replace") as g:
            lines = g.readlines()
        hdr = [ln for ln in lines if ln.startswith("#")]
        body = [ln for ln in lines if not ln.startswith("#")]
        if not body:
            continue
        head, rows = body[0], body[1:]
        si = head.rstrip("\n").split(",").index("source_id")
        kept = [r for r in rows if int(r.split(",", si + 1)[si]) in keep]
        if len(kept) == len(rows):
            continue
        before = f.stat().st_size
        tmp = str(f) + ".tmp"
        with gzip.open(tmp, "wt", encoding="utf-8", compresslevel=6) as g:
            g.writelines(hdr + [head] + kept)
        os.replace(tmp, f)
        cp = PHB / "compact" / f.name.replace(".ecsv.gz", ".npz")
        if cp.exists():
            os.utime(cp, None)
        n_files += 1; freed += before - f.stat().st_size
    log(f"[prune b] {n_files} raw field files reduced to injection-subset rows; {freed / 1e9:.2f} GB freed")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("s5", "prune"))
    a = ap.parse_args()
    setup()
    PHB.mkdir(parents=True, exist_ok=True)
    logf = open(PHB / "detect.log", "a")

    def log(s):
        line = f"{D.utc()} {s}"; print(line, flush=True); logf.write(line + "\n"); logf.flush()
    if a.cmd == "s5":
        return s5b(log)
    return prune_b(log)


if __name__ == "__main__":
    sys.exit(main())
