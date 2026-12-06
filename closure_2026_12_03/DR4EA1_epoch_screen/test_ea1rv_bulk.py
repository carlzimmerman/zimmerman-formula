"""Stand-in tests for ea1rv_bulk.py (DEPARTURES D-EA1-L15). A local HTTP service plays ESA's bulk repository with
SYNTHETIC Parquet files (made-up rows in the real 32-column SINGLE layout); scratch folders only; no network beyond
127.0.0.1; no Gaia file is opened. Batch 0 plays "already fetched through DataLink"; batches 1-2 are the remaining stars.
Ends by running the committed converter (ea1rv_convert.py, test mode) on the assembled folder.

    python3 -I -B test_ea1rv_bulk.py <scratch dir>
"""
import csv, gzip, hashlib, json, os, random, shutil, subprocess, sys, threading, time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pyarrow as pa, pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
BULKPY = Path(os.environ.get("EA1RVB_TEST_BULK", HERE / "ea1rv_bulk.py"))
CONV = HERE / "ea1rv_convert.py"
T = Path(sys.argv[1]).resolve()
COLS = [("solution_id", pa.int64()), ("source_id", pa.int64()), ("transit_id", pa.int64()),
        ("rv_validity_flag", pa.bool_()), ("rv_invalid_reason", pa.int64()), ("vbroad_validity_flag", pa.bool_()),
        ("vbroad_invalid_reason", pa.int32()), ("grvs_validity_flag", pa.bool_()), ("grvs_invalid_reason", pa.int32()),
        ("emission_lines", pa.bool_()), ("rv_assumed_sb2", pa.bool_()), ("radial_velocity", pa.float32()),
        ("radial_velocity_error", pa.float32()), ("radial_velocity_status", pa.int64()), ("rad_vel_bary_corr", pa.float32()),
        ("obs_time_bary_corr", pa.int64()), ("obs_time_rv", pa.float64()), ("raw_radial_velocity_error", pa.float32()),
        ("radial_velocity_mc_error", pa.float32()), ("els_probability", pa.list_(pa.float32())),
        ("rv_outlier_probability", pa.float32()), ("rv_outlier_condition", pa.float32()), ("outlier_status", pa.int32()),
        ("vbroad", pa.float32()), ("vbroad_error", pa.float32()), ("grvs_flux", pa.float32()),
        ("grvs_flux_error", pa.float32()), ("grvs_mag", pa.float32()), ("grvs_mag_error", pa.float32()),
        ("grvs_zero_point", pa.float32()), ("expected_sig_to_noise", pa.float32()), ("rv_systematic_corr", pa.float32())]
DCOLS = [("solution_id", pa.int64()), ("source_id", pa.int64()), ("transit_id", pa.int64()),
         ("radial_velocity_primary", pa.float32())]
REGIONS = ["000", "001", "0020", "0021", "A13"]
PLAN = {}
INFL = {"now": 0, "max": 0, "n": 0}
LK = threading.Lock()
passed = failed = 0


def check(name, ok, extra=""):
    global passed, failed
    if ok:
        passed += 1; print(f"  PASS {name}")
    else:
        failed += 1; print(f"  FAIL {name} {extra}")


def sid_for(region, k):
    base = "0123456789AB".index(region[0])
    tail = list(region[1:]) + [str((k >> (2 * i)) & 3) for i in range(12)]
    digs = tail[:12]
    h = base << 24
    for i, d in enumerate(digs):
        h |= int(d) << (2 * (11 - i))
    return (h << 35) + 1 + k


def build(root, missing=True):
    """Synthetic repository + a DataLink-like rv folder. Returns (ids, info)."""
    shutil.rmtree(root, ignore_errors=True)
    repo, rv = root / "repo", root / "rv"
    (rv / "raw").mkdir(parents=True)
    rng = random.Random(7)
    ids = sorted(sid_for(REGIONS[i % len(REGIONS)], 1000 + i) for i in range(120))
    no_rs = {ids[60], ids[101]} if missing else set()     # remaining stars with no SINGLE record
    sb2 = {ids[3], ids[75]}                     # one fetched, one remaining star with DOUBLE records
    rows = {}
    for s in ids:
        rows[s] = [] if s in no_rs else [dict(transit_id=s % 100000 * 10 + j, t=1500.0 + 300.0 * j) for j in range(5)]
    by_region = {}
    for s in ids:
        r = next(x for x in sorted(REGIONS, key=len, reverse=True) if hpx(s).startswith(x))
        by_region.setdefault(r, []).append(s)
    for prod, cols in (("RvsEpochParametersSingle", COLS), ("RvsEpochParametersDouble", DCOLS)):
        sizes, md5 = [], []
        for r in REGIONS:
            mem = sorted(by_region.get(r, []))
            parts = [mem[:len(mem) // 2], mem[len(mem) // 2:]] if r == "000" and prod.endswith("Single") else [mem]
            for pi, part in enumerate(parts, 1):
                recs = []
                for s in part + [sid_for(r, 9000 + pi)]:          # plus one star of no interest in every file
                    if prod.endswith("Single"):
                        for t in (rows.get(s) or ([] if s in no_rs else [dict(transit_id=s % 997, t=2000.0)])):
                            recs.append({c: None for c, _ in cols} | dict(
                                solution_id=1, source_id=s, transit_id=t["transit_id"], rv_validity_flag=True,
                                rv_invalid_reason=0, rv_assumed_sb2=False, radial_velocity=rng.gauss(0, 5),
                                radial_velocity_error=0.9, obs_time_rv=t["t"], obs_time_bary_corr=123,
                                els_probability=[0.1, 0.2], emission_lines=False))
                    elif s in sb2:
                        recs.append(dict(solution_id=1, source_id=s, transit_id=s % 1000, radial_velocity_primary=1.0))
                schema = pa.schema(cols)
                tab = pa.Table.from_pylist(recs, schema=schema)
                rel = f"data/region={r}/sector_001/{prod}_{r}_001_{pi:03d}.parquet"
                out = repo / prod / rel; out.parent.mkdir(parents=True, exist_ok=True)
                pq.write_table(tab, out)
                b = out.read_bytes()
                sizes.append(f"./{rel}\t{len(b)}"); md5.append(f"{hashlib.md5(b).hexdigest()}  ./{rel}")
        (repo / prod / "_data_file_sizes.txt").write_text("\n".join(sizes) + "\n")
        (repo / prod / "_MD5SUM.txt").write_text("\n".join(md5) + "\n")
    # DataLink-like batch 0 (already fetched): ECSV with the same 32 columns and the same transit ids
    names = [c for c, _ in COLS]
    b0 = ids[:50]
    lines = ["# %ECSV 1.0", "# ---", ",".join(names)]
    for s in b0:
        for t in rows[s]:
            d = dict.fromkeys(names, ""); d.update(solution_id="1", source_id=str(s), transit_id=str(t["transit_id"]),
                                                   rv_validity_flag="True", rv_invalid_reason="0", rv_assumed_sb2="False",
                                                   radial_velocity="1.0", radial_velocity_error="0.9",
                                                   obs_time_rv=str(t["t"]))
            lines.append(",".join(d[c] for c in names))
    with gzip.open(rv / "raw" / "RS_00000.ecsv.gz", "wt") as g:
        g.write("\n".join(lines) + "\n")
    dl = [f"{ids[3]},{ids[3] % 1000},1.0"]
    with gzip.open(rv / "raw" / "RD_00000.ecsv.gz", "wt") as g:
        g.write("# %ECSV 1.0\nsource_id,transit_id,radial_velocity_primary\n" + "\n".join(dl) + "\n")
    man = [dict(queue="RS", batch=0, ids=b0, missing=[], file="RS_00000.ecsv.gz", n_ids=50, n_found=50, rows=250),
           dict(queue="RD", batch=0, ids=b0, missing=[s for s in b0 if s != ids[3]], file="RD_00000.ecsv.gz", n_ids=50,
                n_found=1, rows=1)]
    (rv / "manifest.jsonl").write_text("".join(json.dumps(m) + "\n" for m in man))
    (rv / "FETCH_STATE").write_text("STOPPED: STOP_REQUEST file present\n")
    (root / "ids.txt").write_text("\n".join(map(str, ids)) + "\n")
    return ids, dict(no_rs=no_rs, sb2=sb2, repo=repo, rv=rv)


def hpx(sid):
    h = int(sid) >> 35
    base, sub = h >> 24, h & ((1 << 24) - 1)
    return "0123456789AB"[base] + "".join(str((sub >> (2 * (11 - i))) & 3) for i in range(12))


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def do_GET(self):
        rel = self.path.split("/", 2)[-1]
        f = PLAN["repo"] / rel
        with LK:
            INFL["now"] += 1; INFL["max"] = max(INFL["max"], INFL["now"]); INFL["n"] += 1
        try:
            time.sleep(PLAN.get("delay", 0))
            fails = PLAN.setdefault("fail", {})
            if fails.get(rel, 0) > 0:
                fails[rel] -= 1; self.send_response(503); self.end_headers(); return
            if not f.exists():
                self.send_response(404); self.end_headers(); return
            b = f.read_bytes()
            if rel in PLAN.get("corrupt", ()):
                b = b[:-20] + bytes(20)
            self.send_response(200); self.send_header("Content-Length", str(len(b))); self.end_headers()
            self.wfile.write(b)
        finally:
            with LK:
                INFL["now"] -= 1


srv = ThreadingHTTPServer(("127.0.0.1", 0), H)
threading.Thread(target=srv.serve_forever, daemon=True).start()
BASEURL = f"http://127.0.0.1:{srv.server_address[1]}/x"


def bulk(root, *args, env_extra=None):
    env = dict(os.environ, EA1RVB_URL=BASEURL, EA1RVB_RV=str(root / "rv"), EA1RVB_IDS=str(root / "ids.txt"),
               EA1RVB_SCALE="0.002", EA1RVB_NO_GIT="1", **(env_extra or {}))
    p = subprocess.run([sys.executable, "-I", "-B", str(BULKPY), *args], env=env, capture_output=True, text=True,
                       timeout=600)
    return p.returncode, p.stdout + p.stderr


def fresh(name, missing=True, **plan):
    root = T / name
    ids, info = build(root, missing)
    PLAN.clear(); PLAN.update(plan, repo=info["repo"]); INFL.update(now=0, max=0, n=0)
    return root, ids, info


print("B1 plan, check, run, assemble, then the converter")
root, ids, info = fresh("B1", delay=0.05)
rc, out = bulk(root, "plan")
P = json.loads((root / "rv/bulk/plan.json").read_text()) if rc == 0 else {}
rs = P.get("products", {}).get("RS", {})
want_regs = {next(x for x in sorted(REGIONS, key=len, reverse=True) if hpx(s).startswith(x)) for s in ids[50:]}
check(f"B1 plan: 70 target stars (batches 1-2) in {len(want_regs)} regions, one SINGLE file each, none unmapped",
      rc == 0 and rs.get("target_stars") == 70 and rs.get("regions") == len(want_regs)
      and len(rs.get("files", [])) == len(want_regs) and not rs.get("unmapped"), out[-300:])
rc, out = bulk(root, "run", "--d8", "x")
check("B1 run refuses before the check has passed", rc == 3 and "row-selection check has not passed" in out, out[-200:])
rc, out = bulk(root, "check")
C = json.loads((root / "rv/bulk/check.json").read_text()) if (root / "rv/bulk/check.json").exists() else {}
check("B1 check passes: 50 already-fetched stars compared, all identical", rc == 0 and C.get("pass")
      and C.get("stars_compared") == 50 and C.get("identical") == 50, out[-300:])
n0 = INFL["n"]
rc, out = bulk(root, "run", "--d8", "x")
man = [json.loads(x) for x in (root / "rv/bulk/manifest.jsonl").read_text().splitlines()] if rc == 0 else []
check("B1 run: every planned file done, MD5 ok, cache emptied, <= 4 downloads at once",
      rc == 0 and len(man) == len(rs["files"]) + len(P["products"]["RD"]["files"]) and all(m["md5_ok"] for m in man)
      and not list((root / "rv/bulk/cache").glob("*")) and INFL["max"] <= 4, out[-300:])
reused = len(set(json.loads((root / "rv/bulk/check.json").read_text())["regions"]) & want_regs)
check(f"B1 run reused the {reused} check file(s) in planned regions (downloads = files - reused)",
      reused >= 1 and INFL["n"] - n0 == len(man) - reused, f"{INFL['n'] - n0} vs {len(man)} - {reused}")
L = json.loads((root / "rv/transfer_ledger.json").read_text())
check("B1 ledger counts the bulk bytes", L.get("bulk_bytes", 0) > 0)
n1 = INFL["n"]
rc, out = bulk(root, "run", "--d8", "x")
check("B1 run again: nothing downloaded (resumable)", rc == 0 and INFL["n"] == n1, out[-200:])
rc, out = bulk(root, "assemble")
M = [json.loads(x) for x in (root / "rv/manifest.jsonl").read_text().splitlines()]
bk = [m for m in M if m.get("source") == "bulk"]
rsb = [m for m in bk if m["queue"] == "RS"]
check("B1 assemble: RS and RD for batches 1-2; 2 of 70 without SINGLE rows (> 1 %) -> not DONE (DR4RVV1 D9 item 4)",
      rc == 0 and sorted((m["queue"], m["batch"]) for m in bk) == [("RD", 1), ("RD", 2), ("RS", 1), ("RS", 2)]
      and (root / "rv/FETCH_STATE").read_text().startswith("STOPPED: DR4RVV1 D9 item 4: 2 of 70"), out[-300:])
check("B1 assemble: the two remaining stars without SINGLE rows are missing; 68 found",
      sorted(s for m in rsb for s in m["missing"]) == sorted(info["no_rs"]) and sum(m["n_found"] for m in rsb) == 68)
SS = list(csv.DictReader(open(root / "rv/star_source.csv"))) if (root / "rv/star_source.csv").exists() else []
check("B1 star_source.csv names every star's source (50 datalink, 70 bulk; D8 item 1)",
      len(SS) == 120 and sum(r["source"] == "datalink" for r in SS) == 50 and sum(r["source"] == "bulk" for r in SS) == 70)
check("B1 assemble: no star of no interest written", all(
    int(r["source_id"]) in set(ids) for m in rsb for r in csv.DictReader(
        [l for l in gzip.open(root / "rv/raw" / m["file"], "rt").read().splitlines() if not l.startswith("#")])))
(root / "rv/requested.txt").write_text("\n".join(map(str, ids)) + "\n")
p = subprocess.run([sys.executable, "-I", "-B", str(CONV), "test", str(root / "rv"), str(root / "out")],
                   capture_output=True, text=True)
rep = json.loads((root / "out/convert_report.json").read_text()) if p.returncode == 0 else {}
dlines = set((root / "out/double_lined.txt").read_text().split()) if p.returncode == 0 else set()
check("B1 the committed converter reads DataLink and bulk batches together: 118 stars with rows, both DOUBLE stars",
      p.returncode == 0 and rep.get("stars_with_rows") == 118 and dlines == {str(s) for s in info["sb2"]},
      (p.stdout + p.stderr)[-300:])

print("B2 check fails when a DataLink transit list differs")
root, ids, info = fresh("B2")
txt = gzip.open(root / "rv/raw/RS_00000.ecsv.gz", "rt").read().replace(f"{ids[7]},{ids[7] % 100000 * 10 + 2},",
                                                                         f"{ids[7]},999999,", 1)
with gzip.open(root / "rv/raw/RS_00000.ecsv.gz", "wt") as g:
    g.write(txt)
bulk(root, "plan")
rc, out = bulk(root, "check")
C = json.loads((root / "rv/bulk/check.json").read_text())
check("B2 check exit 2, one star differing, no pass", rc == 2 and C["n_differing"] == 1 and not C["pass"], out[-200:])

print("B3 D8 guard: a commit without DR4RVV1's D8 refuses")
root, ids, info = fresh("B3")
bulk(root, "plan"); bulk(root, "check")
env = dict(os.environ, EA1RVB_URL=BASEURL, EA1RVB_RV=str(root / "rv"), EA1RVB_IDS=str(root / "ids.txt"))
p = subprocess.run([sys.executable, "-I", "-B", str(BULKPY), "run", "--d8", "0000000"], env=env, capture_output=True,
                   text=True)
check("B3 STOPPED: D8 not in that commit", p.returncode == 3 and "D8 is not in commit" in p.stdout, p.stdout[-200:])

print("B4 an MD5 mismatch twice: STOP, that file not extracted")
root, ids, info = fresh("B4")
bulk(root, "plan"); bulk(root, "check")
bad = json.loads((root / "rv/bulk/plan.json").read_text())["products"]["RS"]["files"][-1]
PLAN["corrupt"] = {f"RvsEpochParametersSingle/{bad}"}
rc, out = bulk(root, "run", "--d8", "x")
done = [json.loads(x)["file"] for x in (root / "rv/bulk/manifest.jsonl").read_text().splitlines()] \
    if (root / "rv/bulk/manifest.jsonl").exists() else []
check("B4 STOPPED on MD5 mismatch twice; the bad file not in the manifest",
      rc == 3 and "MD5 mismatch twice" in out and bad not in done, out[-200:])

print("B5 the transfer cap and the disk floor stop before a download")
root, ids, info = fresh("B5")
bulk(root, "plan")
rc, out = bulk(root, "check", env_extra={"EA1RVB_CAP_GB": "0.000001"})
check("B5 STOPPED on the transfer cap", rc == 3 and "transfer cap" in out, out[-200:])
rc, out = bulk(root, "check", env_extra={"EA1RVB_MIN_FREE_GB": "100000000"})
check("B5 STOPPED on the disk floor", rc == 3 and "free disk" in out, out[-200:])

print("B6 HTTP 503 twice on one file: retried, then done")
root, ids, info = fresh("B6")
bulk(root, "plan"); bulk(root, "check")
f6 = json.loads((root / "rv/bulk/plan.json").read_text())["products"]["RD"]["files"][0]
PLAN["fail"] = {f"RvsEpochParametersDouble/{f6}": 2}
rc, out = bulk(root, "run", "--d8", "x")
lg = (root / "rv/bulk/bulk.log").read_text()
check("B6 two 503s logged, run completes", rc == 0 and lg.count("HTTP 503") == 2, out[-200:])

print("B7 STOP_REQUEST stops the run")
root, ids, info = fresh("B7")
bulk(root, "plan"); bulk(root, "check")
(root / "rv/bulk/STOP_REQUEST").touch()
rc, out = bulk(root, "run", "--d8", "x")
check("B7 STOPPED: STOP_REQUEST", rc == 3 and "STOP_REQUEST" in out, out[-200:])

print("B8 the second check (DR4RVV1 D9): pick rule, pass, a differing star, the byte limit, the commit guard")
root, ids, info = fresh("B8")
E8 = {"EA1RVB_CHECK_MIN": "20"}
bulk(root, "plan"); rc, out = bulk(root, "check", env_extra=E8)
first = json.loads((root / "rv/bulk/check.json").read_text())["regions"]
rc, out = bulk(root, "check2-select")
R = json.loads((root / "rv/bulk/check2_regions.json").read_text()) if rc == 0 else {}
fetched_regs = {next(x for x in sorted(REGIONS, key=len, reverse=True) if hpx(s).startswith(x)) for s in ids[:50]}
rest = sorted(fetched_regs - set(first),
              key=lambda r: (-sum(1 for s in ids[:50] if hpx(s).startswith(r) and not any(
                  hpx(s).startswith(x) for x in REGIONS if len(x) > len(r) and x.startswith(r))), r))
check("B8 select: the regions not in the first check, most fetched stars first", rc == 0 and len(first) == 1
      and R.get("picked") == rest and R.get("run"), f"{first} {R.get('picked')} {rest}")
env = dict(os.environ, EA1RVB_URL=BASEURL, EA1RVB_RV=str(root / "rv"), EA1RVB_IDS=str(root / "ids.txt"))
p = subprocess.run([sys.executable, "-I", "-B", str(BULKPY), "check2"], env=env, capture_output=True, text=True)
check("B8 check2 refuses while the region list is not committed", p.returncode == 3 and "not committed" in p.stdout,
      p.stdout[-200:])
rc, out = bulk(root, "check2")
C2 = json.loads((root / "rv/bulk/check2.json").read_text()) if (root / "rv/bulk/check2.json").exists() else {}
check("B8 check2 passes on the picked regions (identifiers only)", rc == 0 and C2.get("pass")
      and C2.get("stars_compared") == 50 - sum(1 for s in ids[:50] if any(hpx(s).startswith(x) for x in first)),
      out[-300:])
txt = gzip.open(root / "rv/raw/RS_00000.ecsv.gz", "rt").read()
victim = next(s for s in ids[:50] if not any(hpx(s).startswith(x) for x in first))
txt = txt.replace(f"{victim},{victim % 100000 * 10 + 1},", f"{victim},888888,", 1)
with gzip.open(root / "rv/raw/RS_00000.ecsv.gz", "wt") as g:
    g.write(txt)
rc, out = bulk(root, "check2")
C2 = json.loads((root / "rv/bulk/check2.json").read_text())
check("B8 check2 fails on one differing star (exit 2)", rc == 2 and C2["n_differing"] == 1 and not C2["pass"], out[-200:])
rc, out = bulk(root, "check2-select", env_extra={"EA1RVB_CHECK2_MAX_GB": "0.000000001"})
R = json.loads((root / "rv/bulk/check2_regions.json").read_text())
rc2, out2 = bulk(root, "check2")
C2 = json.loads((root / "rv/bulk/check2.json").read_text())
check("B8 no room for one region: nothing picked, check2 not run, stated", rc == 0 and R["picked"] == [] and not R["run"]
      and "stopped before region" in R["stop"] and rc2 == 0 and C2["run"] is False, out[-200:])

print("B9 no remaining star without a SINGLE row: assemble writes DONE")
root, ids, info = fresh("B9", missing=False)
bulk(root, "plan"); bulk(root, "check"); bulk(root, "run", "--d8", "x")
rc, out = bulk(root, "assemble")
check("B9 FETCH_STATE DONE, rs_no_single_row 0", rc == 0 and (root / "rv/FETCH_STATE").read_text().strip() == "DONE"
      and json.loads((root / "rv/bulk/assemble.json").read_text())["rs_no_single_row"] == 0, out[-200:])

print(f"RESULT: {passed} PASS, {failed} FAIL")
srv.shutdown()
