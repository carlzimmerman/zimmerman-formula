"""Stand-in tests for ea1rv_convert.py (DEPARTURES D-EA1-L13). Every file here is SYNTHETIC (made-up numbers in the real
SINGLE header's column layout); no Gaia epoch-RV file is opened. Also checks that DR4RVV1's own reader
(rvv1_score.read_epochs) reads the converter's output.

    python3 -I -B test_ea1rv_convert.py <scratch dir>
"""
import csv, gzip, json, math, shutil, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CONV = Path(__import__("os").environ.get("EA1RV_TEST_CONV", HERE / "ea1rv_convert.py"))
T = Path(sys.argv[1]).resolve()
HEAD = ["solution_id", "source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "vbroad_validity_flag",
        "vbroad_invalid_reason", "grvs_validity_flag", "grvs_invalid_reason", "emission_lines", "rv_assumed_sb2",
        "radial_velocity", "radial_velocity_error", "radial_velocity_status", "rad_vel_bary_corr", "obs_time_bary_corr",
        "obs_time_rv", "raw_radial_velocity_error", "radial_velocity_mc_error", "els_probability",
        "rv_outlier_probability", "rv_outlier_condition", "outlier_status", "vbroad", "vbroad_error", "grvs_flux",
        "grvs_flux_error", "grvs_mag", "grvs_mag_error", "grvs_zero_point", "expected_sig_to_noise",
        "rv_systematic_corr"]
passed = failed = 0


def check(name, ok, extra=""):
    global passed, failed
    if ok:
        passed += 1; print(f"  PASS {name}")
    else:
        failed += 1; print(f"  FAIL {name} {extra}")


def row(sid, tid, valid=True, reason=0, sb2="False", rv="1.5", err="0.8", t=None):
    t = 2000.0 + 150.0 * (tid % 12) if t is None else t
    d = dict.fromkeys(HEAD, "")
    d.update(solution_id="1", source_id=str(sid), transit_id=str(tid), rv_validity_flag=valid if isinstance(valid, str)
             else ("True" if valid else "False"), rv_invalid_reason=str(reason), rv_assumed_sb2=sb2, radial_velocity=rv,
             radial_velocity_error=err, obs_time_rv=str(t), obs_time_bary_corr="123456789", radial_velocity_status="1")
    return d


def write_ecsv(path, rows, head=HEAD):
    lines = ["# %ECSV 1.0", "# ---", "# delimiter: ','"]
    body = "\n".join(lines) + "\n" + ",".join(head) + "\n" + "".join(",".join(r.get(c, "") for c in head) + "\n"
                                                                       for r in rows)
    with gzip.open(path, "wb") as g:
        g.write(body.encode() if rows or head else b"")


def make(name, files, requested):
    """files: list of (queue, batch, rows or None for an empty body, head)."""
    d = T / name
    shutil.rmtree(d, ignore_errors=True); (d / "raw").mkdir(parents=True)
    man = []
    for q, k, rows, head in files:
        fn = f"{q}_{k:05d}.ecsv.gz"
        if rows is None:
            with gzip.open(d / "raw" / fn, "wb") as g:
                g.write(b"")
        else:
            write_ecsv(d / "raw" / fn, rows, head or HEAD)
        man.append(dict(queue=q, batch=k, file=fn, ids=[], missing=[]))
    (d / "manifest.jsonl").write_text("".join(json.dumps(m) + "\n" for m in man))
    (d / "requested.txt").write_text("\n".join(map(str, requested)) + "\n")
    return d


def run(d):
    out = d / "out"
    p = subprocess.run([sys.executable, "-I", "-B", str(CONV), "test", str(d), str(out)], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr, out


print("C1 the full rule set on synthetic files")
S = {}
rs = []
rs += [row(1001, i) for i in range(8)] + [row(1001, 50, reason=1 << 9)]            # normal + a VALID row with bit 9
rs += [row(1002, i) for i in range(6)] + [row(1002, 100 + i, reason=1 << 15) for i in range(2)]   # bit 15
rs += [row(1003, i) for i in range(5)] + [row(1003, 100 + i, valid="", reason=1 << 11, rv="", err="") for i in range(3)]
rs += [row(1004, i) for i in range(6)] + [row(1004, 100, rv=""), row(1004, 101, err="0")]          # valid, unusable
rs += [row(1005, i) for i in range(6)] + [row(1005, 100 + i, valid=False, reason=1 << 8, rv="", err="") for i in range(2)]
rs += [row(1006, i) for i in range(4)] + [row(1006, 100 + i, valid=False, reason=1 << 9, rv="40.0") for i in range(4)]
rs += [row(1007, i) for i in range(5)] + [row(1007, 100, sb2="True")]                                # sb2 one row
rs += [row(1008, i, reason=1 << 62) for i in range(6)]                                               # bit 62
rs += [row(1009, i) for i in range(6)]                                                               # in DOUBLE
rs += [row(1010, i) for i in range(6)]                                                               # duplicated in RR
rs += [row(1011, i) for i in range(5)] + [row(1011, 100, valid="", reason=1 << 11, rv="", err="", sb2="True")]
rs += [row(1013, i) for i in range(5)] + [row(1013, 100, valid=False, reason=0)]                    # invalid, no reason
rs += [row(1014, i) for i in range(5)] + [row(1014, 100, sb2="")]                                    # empty sb2 flag
rr = [row(1010, i) for i in range(6)]
dbl = [dict(source_id="1009", transit_id="5")]
req = [1001, 1002, 1003, 1004, 1005, 1006, 1007, 1008, 1009, 1010, 1011, 1012, 1013, 1014]
d = make("C1", [("RS", 0, rs, None), ("RR", 0, rr, None), ("RD", 0, None, None), ("RD", 1, dbl, ["source_id", "transit_id"])],
         req)
rc, txt, out = run(d)
check("C1 exit 0", rc == 0, txt[-300:])
rep = json.loads((out / "convert_report.json").read_text()) if rc == 0 else {}
E = {}
if rc == 0:
    for r in csv.DictReader(open(out / "epoch_rv.csv")):
        E.setdefault(int(r["source_id"]), []).append(r)
check("C1 bit-15 rows dropped (2), bit-11 rows dropped (4)", rep.get("dropped_bit15") == 2 and rep.get("dropped_bit11") == 4)
check("C1 valid rows with an unusable value dropped (2)", rep.get("valid_unusable_dropped") == 2 and len(E.get(1004, [])) == 6)
check("C1 invalid rows kept with nan (1005: 8 rows, 2 nan), counted by bit 8",
      len(E.get(1005, [])) == 8 and sum(r["rv"] == "nan" for r in E.get(1005, [])) == 2
      and rep.get("invalid_no_finite_rv_by_bit") == {"8": 2})
check("C1 invalid_scatter = invalid AND bit 9 (1006: 4)", sum(int(r["invalid_scatter"]) for r in E.get(1006, [])) == 4
      and rep.get("invalid_scatter_rows") == 4)
check("C1 identical duplicates kept once (1010: 6 rows; 6 counted)", len(E.get(1010, [])) == 6
      and rep.get("duplicates_identical") == 6)
dl = set(int(x) for x in (out / "double_lined.txt").read_text().split()) if rc == 0 else set()
check("C1 double_lined = {1007 sb2, 1008 bit62, 1009 DOUBLE, 1011 sb2 on a bit-11 row}", dl == {1007, 1008, 1009, 1011}, dl)
check("C1 assumed_sb2 only from bit-11 rows reported (1)", rep.get("assumed_sb2_only_from_bit11_rows") == 1)
check("C1 invalid with no reason (1), empty sb2 flag counted (1)", rep.get("invalid_no_reason") == 1
      and rep.get("sb2_flag_empty") == 1)
check("C1 t_yr = obs_time_rv / 365.25", rc == 0 and abs(float(E[1001][1]["t_yr"]) - (2000.0 + 150.0) / 365.25) < 1e-12)
check("C1 star with no rows (1012) reported; DOUBLE batches with records 1 of 2",
      rep.get("stars_no_rows") == 1 and rep.get("double_batches_with_records") == 1 and rep.get("double_files") == 2)
src = list(csv.DictReader(open(out / "double_lined_sources.csv"))) if rc == 0 else []
s7 = [r for r in src if r["source_id"] == "1007"]
check("C1 double_lined_sources.csv has every requested star and n_sb2_true / n_rows",
      len(src) == len(req) and s7 and s7[0]["n_sb2_true"] == "1" and s7[0]["n_rows"] == "6")
check("C1 valid rows with bit 62 counted (6); a valid bit-9 row is used, not invalid_scatter",
      rep.get("valid_with_bit", {}).get("62") == 6 and rep.get("valid_with_bit", {}).get("9") == 1
      and sum(int(r["invalid_scatter"]) for r in E.get(1001, [])) == 0)
try:
    sys.path.insert(0, str(REPO / "closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg"))
    import rvv1_score
    per, srcv, dlr, amc = rvv1_score.read_epochs(str(out), req)
    a = per[1005]
    ok = (len(per[1001]) == 9 and dlr == dl and not srcv and sum(1 for x in a if x[3] == 0 and math.isnan(x[1])) == 2
          and sum(1 for x in per[1006] if x[4] == 1) == 4)
    check("C1 DR4RVV1's reader (rvv1_score.read_epochs) reads the output as written", ok)
except Exception as e:  # noqa: BLE001
    check("C1 DR4RVV1's reader (rvv1_score.read_epochs) reads the output as written", False, repr(e))

print("C2 a whole sample with no DOUBLE record: the sentence at the top of the report")
W = (0, 2, 4, 6, 8, 11)                    # transit ids spanning 1,650 d, so the whole-sample unit guard passes
d = make("C2", [("RS", 0, [row(2001, i) for i in W], None), ("RD", 0, None, None)], [2001])
rc, txt, out = run(d)
check("C2 report starts with the no-DOUBLE sentence", rc == 0 and txt.startswith("The whole sample returned no DOUBLE record"))


def halted(name, files, req, why):
    d = make(name, files, req)
    rc, txt, out = run(d)
    check(f"{name} STOPPED, nothing written ({why})", rc == 2 and "STOPPED, nothing written" in txt and why in txt
          and not out.exists(), txt[-200:])


print("H1-H7 guards: each stops and writes nothing")
halted("H1", [("RS", 0, [row(3001, i, t=100.0 + 400.0 * i) for i in range(7)], None)], [3001], "span more than 2,200 d")
halted("H2", [("RS", 0, [row(3002, i, t=100.0 + 10.0 * i) for i in range(7)], None)], [3002], "the whole sample spans")
halted("H3", [("RS", 0, [row(3003, i) for i in range(6)], None), ("RR", 0, [row(3003, 0, rv="9.9")], None)], [3003],
       "two copies differ")
halted("H4", [("RS", 0, [row(3004, i) for i in range(6)], [c for c in HEAD if c != "radial_velocity_error"])], [3004],
       "missing")
halted("H5", [("RS", 0, [row(3005, i) for i in range(5)] + [row(3005, 9, valid="")], None)], [3005],
       "rv_validity_flag is ''")
halted("H6", [("RS", 0, [row(3006, i) for i in W], None), ("RD", 0, [dict(transit_id="1")], ["transit_id"])],
       [3006], "missing")
halted("H7", [("RS", 0, [row(3007, i) for i in W] + [row(9999, i) for i in W], None)], [3007],
       "were not requested")

print("G1 the real run refuses while the epoch-RV fetch is not DONE (reads FETCH_STATE only)")
st = (REPO / "real_research/data/widebinaries/dr4ea1/rv/FETCH_STATE").read_text().strip()
if st != "DONE":
    p = subprocess.run([sys.executable, "-I", "-B", str(CONV), "run"], capture_output=True, text=True)
    check("G1 STOPPED: the fetch is not DONE", p.returncode == 2 and "is not DONE" in p.stdout, p.stdout[-200:])
else:
    print("  (skipped: the fetch is DONE)")
print(f"RESULT: {passed} PASS, {failed} FAIL")
