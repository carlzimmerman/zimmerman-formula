"""DR4EA1 -> DR4RVV1 epoch-RV converter: a transcription of DR4RVV1's departures D5 and D6
(closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg/DEPARTURES.md; D5 origin 463675b24c, D6 origin 3c9b3dcde5).
Committed before any epoch-RV value is read (DR4RVV1 section 1). DEPARTURES D-EA1-L13.

Input: the epoch-RV fetch's manifest (rv/manifest.jsonl) and raw files (rv/raw/*.ecsv.gz) of ea1rv_fetch.py.
Output, written only if every guard passes (else nothing is written), to EPOCH_DIR:
  epoch_rv.csv               source_id,t_yr,rv,rv_err,valid,invalid_scatter (one row per kept SINGLE transit)
  double_lined.txt           source ids: in_double OR assumed_sb2 OR bit62 (D5 item 4, D6 item 1)
  double_lined_sources.csv   source_id,in_double,assumed_sb2,bit62,n_sb2_true,n_rows for every requested star
  convert_report.json / convert_report.txt   counts only (no velocity value)

Columns read from SINGLE (D6): source_id, transit_id, rv_validity_flag, rv_invalid_reason, rv_assumed_sb2,
radial_velocity, radial_velocity_error, obs_time_rv. From DOUBLE: source_id only. No other column is read.
Rules:
- D5 item 1: rows with rv_invalid_reason bit 15 (duplicated transit) are dropped before anything is counted; rows with
  bit 11 (no RV) are dropped from epoch_rv.csv.
- D5 item 1 reading: an empty rv_invalid_reason is read as 0 (no bit) and counted.
- D5 item 2: valid = rv_validity_flag ("True" / "False"). An empty or unreadable flag STOPS the converter; D5 / D6 do not
  cover it.
- D5 item 3: invalid_scatter = (not valid) AND bit 9.
- D6 item 1: assumed_sb2 = ANY of the star's SINGLE rows with rv_assumed_sb2 True (an empty flag counts as false and is
  counted); bit62 = any row with bit 62.
  Lead's reading, stated here before any value: "any row" means every row except the bit-15 rows (which are not
  transits), so a bit-11 row, a real transit without an RV, still counts. The report gives the number of stars whose
  assumed_sb2 or bit62 comes ONLY from bit-11 rows.
- D6 item 2: t_yr = obs_time_rv / 365.25. Unit guard: any star's kept obs_time_rv values spanning more than 2,200 d, or
  the whole sample spanning less than 1,000 d, STOPS the converter.
- D6 item 3: valid rows with an empty or non-finite radial_velocity, radial_velocity_error or obs_time_rv, or an error
  <= 0, are dropped and counted. Invalid rows are kept whatever their values; non-finite values are written as nan; the
  number of invalid rows without a finite velocity is reported by bit.
- D6 item 4: a (source_id, transit_id) seen more than once is kept once; copies that differ in any column read STOP the
  converter. in_double = the star's source_id appears in a DOUBLE file (an empty body is "no record").
- A column named above missing from any file STOPS the converter (D6: a further departure first).
Guards (real data): the fetch's FETCH_STATE reads DONE; this file is committed and unchanged.

    python3 -I -B ea1rv_convert.py run            (real data -> rv/epoch_dir/; report also into this lane)
    python3 -I -B ea1rv_convert.py test RVDIR OUT (synthetic stand-in files; no guards)
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import csv, gzip, io, json, math, os, subprocess, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RV = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1" / "rv"
COLS = ["source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "rv_assumed_sb2", "radial_velocity",
        "radial_velocity_error", "obs_time_rv"]
TRUE, FALSE = {"true", "1"}, {"false", "0"}
REPORT_BITS = (8, 9, 10, 12, 62)


class Halt(Exception):
    pass


def rows_of(path, need):
    """ECSV body -> (header, iterator of dicts restricted to `need`). An empty body -> (None, [])."""
    raw = gzip.open(path, "rb").read()
    text = raw.decode("utf-8", "replace")
    if not text.strip():
        return None, []
    lines = [ln for ln in io.StringIO(text) if not ln.startswith("#")]
    if not lines:
        return None, []
    rd = csv.reader(lines)
    head = next(rd)
    miss = [c for c in need if c not in head]
    if miss:
        raise Halt(f"{path.name}: column(s) {miss} missing; a further DR4RVV1 departure is needed first (D6)")
    ix = [head.index(c) for c in need]
    return head, ({c: row[i] for c, i in zip(need, ix)} for row in rd if row)


def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return float("nan")
    return v


def flag(x, what, where):
    s = (x or "").strip().lower()
    if s in TRUE:
        return True
    if s in FALSE:
        return False
    raise Halt(f"{where}: {what} is {x!r}, neither True nor False; D5 / D6 do not cover it")


def convert(rvdir, outdir, requested):
    man = [json.loads(x) for x in (rvdir / "manifest.jsonl").read_text().splitlines() if x.strip()]
    single = [r for r in man if r["queue"] in ("RS", "RR") and r.get("file")]
    double = [r for r in man if r["queue"] == "RD" and r.get("file")]
    rep = {k: 0 for k in ("single_files", "single_rows_read", "dropped_bit15", "dropped_bit11", "duplicates_identical",
                          "valid_unusable_dropped", "rows_written", "valid_rows", "invalid_rows", "invalid_scatter_rows",
                          "invalid_no_reason", "invalid_no_finite_rv", "sb2_flag_empty", "reason_empty_read_as_0", "double_files",
                          "double_batches_with_records")}
    rep["valid_with_bit"] = {str(b): 0 for b in REPORT_BITS}
    rep["invalid_no_finite_rv_by_bit"] = {}
    seen = {}                      # (sid, tid) -> tuple of the raw strings read
    out = {}                       # sid -> list of rows
    sb2 = {}; sb2_only11 = {}; b62 = {}; b62_only11 = {}; nrows = {}; nsb2 = {}
    for r in single:
        rep["single_files"] += 1
        head, it = rows_of(rvdir / "raw" / r["file"], COLS)
        for row in it:
            rep["single_rows_read"] += 1
            where = f"{r['file']} source {row['source_id']} transit {row['transit_id']}"
            if not row["rv_invalid_reason"].strip():
                rep["reason_empty_read_as_0"] += 1
            reason = int(row["rv_invalid_reason"]) if row["rv_invalid_reason"].strip() else 0
            if reason >> 15 & 1:
                rep["dropped_bit15"] += 1; continue
            key = (int(row["source_id"]), int(row["transit_id"]))
            vals = tuple(row[c] for c in COLS)
            if key in seen:
                if seen[key] != vals:
                    raise Halt(f"{where}: two copies differ in a column read (D6 item 4)")
                rep["duplicates_identical"] += 1; continue
            seen[key] = vals
            sid = key[0]
            nrows[sid] = nrows.get(sid, 0) + 1
            s = (row["rv_assumed_sb2"] or "").strip()
            if s == "":
                rep["sb2_flag_empty"] += 1; sbt = False
            else:
                sbt = flag(s, "rv_assumed_sb2", where)
            bit11 = bool(reason >> 11 & 1); bit62 = bool(reason >> 62 & 1)
            if sbt:
                nsb2[sid] = nsb2.get(sid, 0) + 1
                sb2[sid] = True
                sb2_only11[sid] = sb2_only11.get(sid, True) and bit11
            if bit62:
                b62[sid] = True
                b62_only11[sid] = b62_only11.get(sid, True) and bit11
            if bit11:
                rep["dropped_bit11"] += 1; continue
            valid = flag(row["rv_validity_flag"], "rv_validity_flag", where)
            t, v, e = fnum(row["obs_time_rv"]), fnum(row["radial_velocity"]), fnum(row["radial_velocity_error"])
            if valid:
                if not (math.isfinite(t) and math.isfinite(v) and math.isfinite(e) and e > 0):
                    rep["valid_unusable_dropped"] += 1; continue
                rep["valid_rows"] += 1
                for b in REPORT_BITS:
                    if reason >> b & 1:
                        rep["valid_with_bit"][str(b)] += 1
                isc = 0
            else:
                rep["invalid_rows"] += 1
                isc = int(bool(reason >> 9 & 1))
                rep["invalid_scatter_rows"] += isc
                if reason == 0:
                    rep["invalid_no_reason"] += 1
                if not math.isfinite(v):
                    rep["invalid_no_finite_rv"] += 1
                    bits = [str(b) for b in range(64) if reason >> b & 1] or ["none"]
                    for b in bits:
                        rep["invalid_no_finite_rv_by_bit"][b] = rep["invalid_no_finite_rv_by_bit"].get(b, 0) + 1
            out.setdefault(sid, []).append((t, v, e, int(valid), isc))
            rep["rows_written"] += 1
    # unit guard (D6 item 2): obs_time_rv in days
    tall = [x[0] for rows in out.values() for x in rows if math.isfinite(x[0])]
    if not tall:
        raise Halt("no finite obs_time_rv in any kept row")
    wide = [s for s, rows in out.items()
            if len([x for x in rows if math.isfinite(x[0])]) > 1
            and max(x[0] for x in rows if math.isfinite(x[0])) - min(x[0] for x in rows if math.isfinite(x[0])) > 2200]
    if wide:
        raise Halt(f"unit guard: {len(wide)} star(s) span more than 2,200 d in obs_time_rv (first {wide[0]}); "
                   "the unit is not days (D6 item 2)")
    span_all = max(tall) - min(tall)
    if span_all < 1000:
        raise Halt(f"unit guard: the whole sample spans {span_all:.1f} < 1,000 in obs_time_rv; the unit is not days")
    rep["obs_time_rv_sample_span_d"] = round(span_all, 1)
    # DOUBLE: source_id only (D6 item 4)
    in_double = set()
    for r in double:
        rep["double_files"] += 1
        head, it = rows_of(rvdir / "raw" / r["file"], ["source_id"])
        got = {int(x["source_id"]) for x in it}
        rep["double_batches_with_records"] += int(bool(got))
        in_double |= got
    req = [int(s) for s in requested]
    cross = {}
    dl = []
    for s in req:
        k = (int(s in in_double), int(sb2.get(s, False)), int(b62.get(s, False)))
        cross[f"in_double={k[0]} assumed_sb2={k[1]} bit62={k[2]}"] = cross.get(
            f"in_double={k[0]} assumed_sb2={k[1]} bit62={k[2]}", 0) + 1
        if any(k):
            dl.append(s)
    rep.update(requested_stars=len(req), stars_with_rows=len(out), stars_no_rows=len(req) - len(set(out) & set(req)),
               in_double=len(in_double), assumed_sb2=sum(1 for s in req if sb2.get(s)),
               bit62=sum(1 for s in req if b62.get(s)), double_lined=len(dl), cross_count=cross,
               assumed_sb2_only_from_bit11_rows=sum(1 for s, v in sb2_only11.items() if v),
               bit62_only_from_bit11_rows=sum(1 for s, v in b62_only11.items() if v),
               stars_outside_request=len(set(out) - set(req)))
    if set(out) - set(req):
        raise Halt(f"{len(set(out) - set(req))} star(s) in the files were not requested")
    head_lines = []
    if not in_double:
        head_lines.append("The whole sample returned no DOUBLE record (rvs_epoch_parameters_double); the union with "
                          "rv_assumed_sb2 and bit 62 still stands and no line changes (D6 item 4).")
    # write (only now: every guard has passed)
    outdir.mkdir(parents=True, exist_ok=True)
    tmp = outdir / "epoch_rv.csv.tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source_id", "t_yr", "rv", "rv_err", "valid", "invalid_scatter"])
        for s in sorted(out):
            for t, v, e, va, isc in out[s]:
                w.writerow([s, repr(t / 365.25) if math.isfinite(t) else "nan", repr(v) if math.isfinite(v) else "nan",
                            repr(e) if math.isfinite(e) else "nan", va, isc])
    os.replace(tmp, outdir / "epoch_rv.csv")
    (outdir / "double_lined.txt").write_text("".join(f"{s}\n" for s in sorted(dl)))
    with open(outdir / "double_lined_sources.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source_id", "in_double", "assumed_sb2", "bit62", "n_sb2_true", "n_rows"])
        for s in sorted(req):
            w.writerow([s, int(s in in_double), int(sb2.get(s, False)), int(b62.get(s, False)), nsb2.get(s, 0),
                        nrows.get(s, 0)])
    rep["utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    txt = head_lines + [f"{k}: {json.dumps(v)}" for k, v in rep.items()]
    (outdir / "convert_report.json").write_text(json.dumps(rep, indent=1) + "\n")
    (outdir / "convert_report.txt").write_text("\n".join(txt) + "\n")
    return rep, "\n".join(txt)


def committed_unchanged():
    rel = os.path.relpath(__file__, REPO)
    a = subprocess.run(["git", "-C", str(REPO), "ls-files", "--error-unmatch", rel], capture_output=True)
    b = subprocess.run(["git", "-C", str(REPO), "diff", "--quiet", "HEAD", "--", rel])
    return a.returncode == 0 and b.returncode == 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    try:
        if cmd == "test":
            rvdir, outdir = Path(sys.argv[2]), Path(sys.argv[3])
            req = (rvdir / "requested.txt").read_text().split()
            rep, txt = convert(rvdir, outdir, req)
        elif cmd == "run":
            st = (RV / "FETCH_STATE").read_text().strip()
            if st != "DONE":
                raise Halt(f"the epoch-RV fetch is not DONE ({st})")
            if not committed_unchanged():
                raise Halt("ea1rv_convert.py is not committed or has local changes: commit it before any value is read")
            sys.path.insert(0, str(HERE))
            import ea1rv_fetch as F
            req = F.stars()
            rep, txt = convert(RV, RV / "epoch_dir", req)
            (HERE / "ea1rv_convert_report.txt").write_text(txt + "\n")
            (HERE / "ea1rv_convert_report.json").write_text(json.dumps(rep, indent=1) + "\n")
        else:
            raise SystemExit(__doc__)
    except Halt as e:
        print(f"STOPPED, nothing written: {e}")
        sys.exit(2)
    print(txt)


if __name__ == "__main__":
    main()
