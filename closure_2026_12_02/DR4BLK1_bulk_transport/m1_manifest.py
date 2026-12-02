#!/usr/bin/env python3
"""DR4BLK1 M1: assemble OUTDIR/m1_transport_manifest.json from the map step, the run and the audit logs, and copy the
report and the manifest (not the CSVs) into this lane folder with home paths removed.

  python3 -B m1_manifest.py OUTDIR
kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import json, re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def scrub(s, out):
    s = s.replace(str(out), "_external_data/sb1_dr4_bulk")
    s = s.replace(str(out.parent / "ou24_supplement"), "_external_data/ou24_supplement")
    return re.sub(r"/Users/[^/\s\"']+", "~", s)


def main(outdir):
    out = Path(outdir).resolve()
    run = json.load(open(out / "m1_run_part.json"))
    m = dict(run)
    for p, rec in m["products"].items():
        mp = json.load(open(out / f"m1_map_{p.replace('/', '__')}.json"))
        rec["footers_read"] = [dict(file=f["file"], listed_size=f["size"], footer_sha256=f["footer_sha256"]) for f in mp["files"]]
        rec["data_file_reads_bytes"] = sum(f["bytes"] for f in rec.get("data_files", []))
    steps = {}
    for name, fn in (("m1_map", out / "m1_map.out"), ("b3_audit", HERE / "m1_b3_audit.out"),
                     ("b3_audit_twin_T1", HERE / "m1_b3_audit_MUTATE1.out"), ("page_audit", HERE / "m1_pages_audit.out"),
                     ("page_audit_twin", HERE / "m1_pages_audit_MUTATE1.out")):
        t = fn.read_text() if fn.exists() else ""
        mm = re.search(r"bytes transferred(?: by this step)? ([\d,]+)", t)
        steps[name] = int(mm.group(1).replace(",", "")) if mm else None
    m["bytes_by_step"] = dict(steps, data_reads_all_products=sum(r["data_file_reads_bytes"] for r in m["products"].values()),
                              reader_build_probes_unlogged=3_610_000_000)
    m["note_on_totals"] = ("data_reads_all_products counts each data file's first fetch (files cached by a stopped earlier "
                           "attempt are counted once, by their cache record); test probes outside these steps are listed in "
                           "DEPARTURES.md")
    m["bytes_total_recorded"] = sum(v for v in m["bytes_by_step"].values() if v)
    json.dump(m, open(out / "m1_transport_manifest.json", "w"), indent=1)
    for f in ("m1_transport_manifest.json", "spm1_dr4_report.out", "spm1_dr4_report.json", "m1_run.out", "m1_map.out"):
        (HERE / f).write_text(scrub((out / f).read_text(), out))
    print(f"manifest: total recorded bytes {m['bytes_total_recorded']:,}; by step {m['bytes_by_step']}")


if __name__ == "__main__":
    main(sys.argv[1])
