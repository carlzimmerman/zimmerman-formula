#!/usr/bin/env python3
"""VET1 checks on Gaia DR3 (FROZEN_CRITERIA.md section 6). NON-SCORING: DR3 numbers are code-path tests, never results.

  K1  row P reproduces the DR3 pipeline gamma-hat to 1e-9 (both footings), against (a) a fresh run of the frozen
      pipeline itself on the same CSV and (b) the stored DP3 dry-run log of that CSV.
  K2  V2 on DR3's own rv_nb_transits / rv_renormalised_gof / rv_chisq_pvalue: NOT RUN when those columns are not on
      disk (they are not; fetching them needs the owner's 'GO VET1 DR3', see NEEDS_GO.md).
  K3  a veto that flags no star reproduces P exactly (V1 and V12 rows refitted separately, no cache).
  L1-L10 logic checks without fits (twin targets: L1 for twin 1, L2 for twin 2).
  S1  SYNTHETIC planted per-star columns through every row and every word (NOT K2; code path only).
Twins: VET1_MUTATE=1 / VET1_MUTATE=2 (run with --skip-fits; the twin must make the run FAIL).

  python3 -B test_vet1_dr3.py --work-dir DIR [--skip-fits]
kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict weight for any theory.
"""
import sys
sys.dont_write_bytecode = True
import socket


class _NoNet(socket.socket):
    def __init__(self, *a, **k):
        raise RuntimeError("VET1 socket guard: no network from test_vet1_dr3.py")


socket.socket = _NoNet
socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("VET1 socket guard"))

import argparse, copy, csv, hashlib, json, math, os, re, subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vet1_rows as VR                                   # noqa: E402  (reads VET1_MUTATE at import)

REPO = HERE.parents[1]
DR3 = REPO / "real_research" / "data" / "widebinaries" / "dr3_extract" / "wide_binaries_dr3.csv"
DRY = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "dry_run_dr3"
DR3_CONES = DRY / "wb_dr3_cones_literal.csv"
LOG_EXTRACT = DRY / "pipeline_dr3_extract_builder.log"
LOG_CONES = DRY / "pipeline_dr3_cones_literal.log"
SPEC4 = HERE / "vet1_spec_dr4.json"
SPEC3 = HERE / "vet1_spec_dr3.json"
FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)", re.M)
RESULTS = []


def check(name, ok, msg):
    RESULTS.append((name, bool(ok)))
    print(f"{name:4s} {'PASS' if ok else 'FAIL'}  {msg}", flush=True)


def parse_fits(text):
    out = {}
    for fn, g, s in FIT_RE.findall(text):
        k = "canonical" if fn == "canonical" else "alt"
        out.setdefault(k, (float(g), float(s)))
    return out


def test_spec(rule="three_condition"):
    spec = json.load(open(SPEC4))
    spec["v2"]["rule"] = rule
    spec["v1"]["readings"]["T_flag"] = {"summary": "TEST ONLY", "fetch": [], "any_of": [[["test.flag", "==", 1.0]]]}
    spec["v1"]["reading"] = "T_flag"
    return spec


def star(nb=None, gof=None, p=None, flag=None, spec=None):
    nbc, gc, pc = VR.v2_cols(spec)
    f = lambda v: "" if v is None else str(v)
    return {nbc: f(nb), gc: f(gof), pc: f(p), "test.flag": f(flag)}


def logic_checks():
    sp = test_spec()
    # L1 (twin 1 target): planted table, V2 vetoed count
    planted = [star(12, 6.0, 0.001, spec=sp), star(12, 6.0, 0.5, spec=sp), star(12, 3.0, 0.001, spec=sp),
               star(9, 6.0, 0.001, spec=sp), star(10, 4.0001, 0.01, spec=sp), star(10, 4.0, 0.001, spec=sp),
               star(30, 2.0, 0.9, spec=sp), star(None, None, None, spec=sp), star(15, 2.0, 0.005, spec=sp)]
    n = sum(VR.v2_veto(s, sp) for s in planted)
    check("L1", n == 2, f"V2 vetoes exactly 2 of 9 planted stars (rows 1 and 5: nb>=10, gof>4, p<=0.01); got {n}")
    # L2 (twin 2 target): planted pair, one star vetoed -> removed from V1, V2, V12
    pairs = [(1, 2), (3, 4)]
    stars = {1: star(12, 6.0, 0.001, 1, sp), 2: star(12, 1.0, 0.9, 0, sp), 3: star(12, 1.0, 0.9, 0, sp),
             4: star(12, 1.0, 0.9, 0, sp)}
    m, _ = VR.row_masks(pairs, stars, sp)
    ok = (m["V1"] == [False, True] and m["V2"] == [False, True] and m["V12"] == [False, True] and m["V2c"] == [True, True])
    check("L2", ok, f"pair with ONE star vetoed is removed (V1 {m['V1']}, V2 {m['V2']}, V12 {m['V12']}, V2c {m['V2c']})")
    # L3 nulls
    s = star(None, None, None, None, sp)
    check("L3", (not VR.v2_veto(s, sp)) and (not VR.v2_seen(s, sp)) and (not VR.v1_veto(s, sp["v1"]["readings"]["T_flag"])),
          "blank / null columns: not vetoed by V1 or V2, not in V2c (V2 cannot see them)")
    # L4 two-condition fallback path behind the spec key
    sp2 = test_spec("two_condition")
    check("L4", VR.v2_veto(star(12, 6.0, 0.5, spec=sp2), sp2) and not VR.v2_veto(star(12, 6.0, 0.5, spec=sp), sp),
          "spec v2.rule two_condition ignores the p-value; three_condition requires p <= 0.01")
    # L5 words at the 2 sigma_fit line
    w = [VR.shift_word(x) for x in (-2.0, -1.999, 0.0, 1.999, 2.0, -5.0)]
    exp = [VR.WORDS["down"], VR.WORDS["none"], VR.WORDS["none"], VR.WORDS["none"], VR.WORDS["up"], VR.WORDS["down"]]
    check("L5", w == exp, f"section 5 words at -2/-1.999/0/1.999/2/-5: {w}")
    check("L5b", VR.WORDS == {"down": "Consistent with contamination", "none": "No contamination signal from this veto",
                              "up": "Veto raises gamma-hat"}, "the three words are the frozen strings")
    # L6 NOT EVALUABLE below 1,000 pairs, no fit started
    header, rows, prs = VR.read_catalogue(DR3)
    called = []
    orig = VR.run_fit_on
    VR.run_fit_on = lambda *a, **k: called.append(1) or {"error": "should not run"}
    res, _ = VR.evaluate(header, rows[:999], prs[:999], {}, test_spec(), Path(WORK) / "L6", lambda s: None)
    VR.run_fit_on = orig
    check("L6", res["P"]["status"] == "NOT EVALUABLE" and res["P"]["N"] == 999 and not called,
          f"P with 999 pairs -> {res['P']['status']} N = {res['P']['N']}; fits started {len(called)}")
    # L7 fetch refuses without GO VET1 (DR4 and DR3 specs), nothing sent
    outs = []
    for spec_path in (SPEC4, SPEC3):
        r = subprocess.run([sys.executable, "-B", str(HERE / "vet1_fetch.py"), "--catalog", str(DR3), "--spec", str(spec_path),
                            "--out-dir", str(Path(WORK) / "L7_never"), "--owner-go-recorded", "test"],
                           capture_output=True, text=True)
        outs.append((r.returncode, "REFUSED" in r.stdout and "Nothing sent" in r.stdout))
    check("L7", all(c == 10 and ok for c, ok in outs) and not (Path(WORK) / "L7_never").exists(),
          f"vet1_fetch.py refuses with exit 10 and creates nothing (DR4, DR3): {outs}")
    # L8 fetch plan: no V1 table until a reading is set
    sys.path.insert(0, str(HERE)); import vet1_fetch as VF
    s4 = json.load(open(SPEC4)); p0 = [t for t, _, _ in VF.fetch_plan(s4)]
    s4b = copy.deepcopy(s4); s4b["v1"]["reading"] = "R2_table_15_11"; p1 = [t for t, _, _ in VF.fetch_plan(s4b)]
    check("L8", p0 == ["gaiadr4.all_source_rvs"] and p1 == ["gaiadr4.all_source_rvs", "gaiadr4.spurious_signal", "gaiadr4.vari_summary"],
          f"fetch plan with V1 unset {p0}; with R2 set {p1}")
    # L9 V1 reading unset -> V1 and V12 NOT RUN
    s9 = json.load(open(SPEC4))
    m9, _ = VR.row_masks(pairs, stars, s9)
    check("L9", "V1" not in m9 and "V12" not in m9 and s9["v1"]["reading"] is None,
          "spec v1.reading null (NEEDS OWNER) -> no V1 / V12 mask; printed NOT RUN")
    # L10 socket guard
    try:
        socket.socket(); ok = False
    except RuntimeError:
        ok = True
    check("L10", ok, "socket guard active in the test process")
    # L11 V1 readings engine on planted values (R1, R2, R3, R4)
    r = s4["v1"]["readings"]
    t = lambda name, row: VR.v1_veto(row, r[name])
    ok = (t("R1_astro_scanangle_sig35_gt_3p7", {"gaiadr4.spurious_signal.astro_scanangle_sig35": "3.71"})
          and not t("R1_astro_scanangle_sig35_gt_3p7", {"gaiadr4.spurious_signal.astro_scanangle_sig35": "3.7"})
          and not t("R1_astro_scanangle_sig35_gt_3p7", {"gaiadr4.spurious_signal.astro_scanangle_sig35": ""})
          and t("R2_table_15_11", {"gaiadr4.vari_summary.median_mag_g_fov": "14", "gaiadr4.spurious_signal.phot_g_scanangle_sig24": "6",
                                   "gaiadr4.spurious_signal.astro_scanangle_sig35": "3.8"})
          and not t("R2_table_15_11", {"gaiadr4.vari_summary.median_mag_g_fov": "16", "gaiadr4.spurious_signal.phot_g_scanangle_sig24": "7.1",
                                       "gaiadr4.spurious_signal.astro_scanangle_sig35": "9"})
          and t("R3_gbms_scan_angle_spurious", {"gaiadr4.gbms.scan_angle_spurious": "True"})
          and not t("R3_gbms_scan_angle_spurious", {"gaiadr4.gbms.scan_angle_spurious": "False"})
          and t("R4_spurious_class_nonzero", {"gaiadr4.all_source_astrometry.spurious_class": "16"})
          and not t("R4_spurious_class_nonzero", {"gaiadr4.all_source_astrometry.spurious_class": "0"}))
    check("L11", ok, "candidate V1 readings R1-R4 evaluate planted values as written in the spec")


def fresh_pipeline(csv_path, tag):
    log = Path(WORK) / f"ref_pipeline_{tag}.log"
    import time
    while True:
        ok, why = VR.fit_may_start()
        if ok: break
        print(f"     waiting 30 s before this fit: {why}", flush=True); time.sleep(30)
    with open(log, "w") as fh:
        subprocess.run(["nice", "-n", "15", sys.executable, "-B", str(VR.PIPE), "--catalog", str(csv_path)],
                       stdout=fh, stderr=subprocess.STDOUT, cwd=str(REPO))
    return parse_fits(log.read_text())


def k1_k3(csv_path, stored_log, tag, k3):
    header, rows, pairs = VR.read_catalogue(csv_path)
    ref_fresh = fresh_pipeline(csv_path, tag)
    ref_store = parse_fits(stored_log.read_text())
    sp = test_spec()
    stars = {s: {"test.flag": "0"} for p in pairs for s in p} if k3 else {}
    if not k3: sp["v1"]["reading"] = None
    res, counts = VR.evaluate(header, rows, pairs, stars, sp, Path(WORK) / f"rows_{tag}", lambda s: print("     " + s, flush=True),
                              cache=False, eol=VR.line_end(csv_path))
    VR.report(res, counts, lambda s: print("     " + s, flush=True))
    P = res["P"]
    for fn in ("canonical", "alt"):
        g, s = P[fn]["gamma_hat"], P[fn]["sigma_fit"]
        gf, sf = ref_fresh[fn]; gs, ss = ref_store[fn]
        check("K1", abs(g - gf) <= 1e-9 and abs(g - gs) <= 1e-9,
              f"[{tag} {fn}] P gamma-hat {g!r} vs fresh pipeline {gf} (|d| {abs(g - gf):.1e}) and stored dry-run log {gs} "
              f"(|d| {abs(g - gs):.1e}); tolerance 1e-9")
        check("K1s", abs(s - sf) <= 5e-5 + 1e-12 and abs(s - ss) <= 5e-5 + 1e-12,
              f"[{tag} {fn}] P sigma_fit {s!r} vs printed {sf} / {ss} (the pipeline prints 4 decimals: tolerance 5e-5)")
    if k3:
        for name in ("V1", "V12"):
            r = res[name]
            ok = r["status"] == "OK" and r["removed"] == 0 and r["subset_sha256"] == VR.sha(csv_path) and all(
                r[fn]["gamma_hat"] == P[fn]["gamma_hat"] and r[fn]["sigma_fit"] == P[fn]["sigma_fit"] and r[fn]["shift"] == 0.0
                for fn in ("canonical", "alt"))
            check("K3", ok, f"[{tag}] {name} with a veto that flags no star: removed {r['removed']}, subset identical to "
                            f"the input CSV, separate fit, gamma-hat and sigma_fit equal to P exactly, shift 0 "
                            f"({r['canonical'].get('word')})")
    return res


def synthetic(csv_path):
    """S1: SYNTHETIC planted columns (deterministic from source_id hash), NOT DR3's RV columns; code path only."""
    header, rows, pairs = VR.read_catalogue(csv_path)
    sp = test_spec()
    nbc, gc, pc = VR.v2_cols(sp)
    stars = {}
    for p in pairs:
        for s in p:
            h = int(hashlib.sha256(str(s).encode()).hexdigest()[:8], 16) / 0xFFFFFFFF
            stars[s] = {nbc: "5" if h < 0.10 else "14", gc: "6.0" if 0.10 <= h < 0.18 else "1.0",
                        pc: "0.001" if h < 0.30 else "0.5", "test.flag": "1" if 0.90 <= h < 0.95 else "0"}
    res, counts = VR.evaluate(header, rows, pairs, stars, sp, Path(WORK) / "S1", lambda s: print("     " + s, flush=True),
                              eol=VR.line_end(csv_path))
    print("     S1 (SYNTHETIC planted columns, NON-SCORING, NOT K2):", flush=True)
    VR.report(res, counts, lambda s: print("     " + s, flush=True))
    ok = all(res[n]["status"] == "OK" for n in VR.ORDER) and all(
        res[n][fn]["word"] in VR.WORDS.values() for n in ("V1", "V2", "V12") for fn in ("canonical", "alt"))
    check("S1", ok, "every row P / V1 / V2c / V2 / V12 fitted on both footings and printed a frozen word (synthetic vetoes)")


def main():
    global WORK
    ap = argparse.ArgumentParser(); ap.add_argument("--work-dir", required=True); ap.add_argument("--skip-fits", action="store_true")
    a = ap.parse_args(); WORK = a.work_dir; Path(WORK).mkdir(parents=True, exist_ok=True)
    print("VET1 DR3 checks. NON-SCORING: every DR3 number below is a code-path test, never a result.")
    print("kappa = 1/2 FITTED; footings never pooled; VET1 has no verdict weight for any theory.")
    if VR.MUTATE: print(f"*** TWIN RUN VET1_MUTATE={VR.MUTATE} (fits skipped: {a.skip_fits}) ***")
    check("T0", VR.sha(VR.PIPE) == VR.PIPE_SHA, f"frozen pipeline sha256 {VR.sha(VR.PIPE)[:16]}... (must be 7c884e0e...)")
    print(f"DR3 catalogue {DR3.relative_to(REPO)} sha256 {VR.sha(DR3)[:16]}; stored log {LOG_EXTRACT.relative_to(REPO)}")
    logic_checks()
    print("K2   NOT RUN  DR3's rv_nb_transits / rv_renormalised_gof / rv_chisq_pvalue are not on disk (stage_A.npz and the "
          "chunk files carry radial_velocity / radial_velocity_error only); fetching them needs 'GO VET1 DR3' (NEEDS_GO.md).")
    if not a.skip_fits:
        print("K1+K3 on the local DR3 build (wide_binaries_dr3.csv = DP3 dry-run 'extract_builder' CSV):")
        k1_k3(DR3, LOG_EXTRACT, "extract_builder", k3=True)
        print("K1 on the DP3 dry-run 'cones-literal' DR3 CSV (the DR4 primary's --cut13 cones-literal analogue):")
        k1_k3(DR3_CONES, LOG_CONES, "cones_literal", k3=False)
        synthetic(DR3)
    else:
        print("fits skipped (--skip-fits): K1, K3, S1 not run in this invocation")
    nf = sum(1 for _, ok in RESULTS if not ok)
    print(f"SUMMARY: {len(RESULTS) - nf} pass, {nf} fail; K2 NOT RUN. {'ALL RUN CHECKS PASS' if nf == 0 else 'FAILURES PRESENT'}")
    return 0 if nf == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
