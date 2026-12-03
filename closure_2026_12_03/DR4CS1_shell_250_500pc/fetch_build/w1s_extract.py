#!/usr/bin/env python3
"""DR4CS1 W1-shell: PATCHED COPY of closure_2026_12_02/DR4BLK1_bulk_transport/w1_extract.py (diff: w1s_extract.diff),
written by make_w1s.py. Shell base extract for 250 <= d < 500 pc: WHERE as W1 with parallax > 1.75 mas (GO DR4CS1 FETCH
2026-12-03); new output folder; per-product cap 250 GB inside the GO line's 300 GB total; four extra phase-2 columns
(parallax_pmra_corr, parallax_pmdec_corr, rv_nb_transits, rv_renormalised_gof) kept in separate files; memory guard 3 GB.
Original docstring follows.

DR4BLK1 product W1: the G3 base extract from ESA's bulk Parquet files (criteria FROZEN_CRITERIA.md, section 2 W1).

Transport only. For every GaiaSource data file: read the footer and the needed column chunks by byte ranges, apply the
frozen WHERE with SQL semantics (strict inequalities; a NULL in a compared column fails the row), keep the 16 SELECT
columns of passing rows, assign rows to the 12 printed source_id ranges, and count the Sigma_18 query's GROUP BY.
The query text is read from the frozen G3_queries.adql and checked against the clauses implemented here.

Two phases per row group (transfer saving, no effect on the result): phase 1 reads source_id and the five compared
columns; phase 2 reads the other 11 SELECT columns only for a row group where at least one row passes the W1 WHERE.

Departure D1 (w1_DEPARTURES.md): ipd_frac_multi_peak is int32 in the bulk files and short in the archive table; it is
cast to int16 after proving every value fits (footer min/max per file, then the kept values); any failure is a stop.

Subcommands (run from the repository root):
  python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w1_extract.py b4         # schema audit on one footer
  python3 -B ... pilot                     # 3 files, timed, extrapolated
  python3 -B ... audit                     # B2/B3/B5 on >= 20 seeded files (+ T1 on real files)
  python3 -B ... run [--workers 8]         # full run, resumable
  python3 -B ... assemble                  # chunk files, Sigma_18 file, manifest, completeness

Twin T2 (W1_MUTATE=2): `>=` in place of `>` in the parallax clause (1.75 in this copy).
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, random, re, resource, threading, time, traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pyarrow as pa

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))   # w1_reader, unedited
import w1_reader as R  # noqa: E402

ADQL = HERE / "CS1_queries.adql"
VOSI = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/datamodel/vosi_tables.xml"
SHELL = REPO / "real_research/data/widebinaries/dr4cs1_shell"
OUT = SHELL / "side/real_research/data/widebinaries/dr4_extract"
PARTS = SHELL / "w1s_parts"
LISTING = SHELL / "w1s_listing"
CAP = 250 * 10 ** 9            # 250 GB per product, decimal (GO DR4CS1 FETCH: 300 GB total over all products)
TOTAL_CAP = 300 * 10 ** 9
LEDGER = SHELL / "transfer_ledger.json"   # bytes of the lane's OTHER products
MUTATE = os.environ.get("W1_MUTATE", "")
LEVEL0 = 2 ** 35 * 4 ** 12

# the clauses implemented below, as text; checked against the frozen file's text before anything runs
WHERE_IMPL = ("parallax > 1.75 AND parallax_over_error > 5 AND parallax_error < 2 "
              "AND phot_g_mean_mag IS NOT NULL AND ABS(b) > 10")
SIGMA_IMPL = "parallax > 1 AND parallax_over_error > 5 AND parallax_error < 2 AND phot_g_mean_mag < 18"
SIGMA_SELECT_IMPL = "GAIA_HEALPIX_INDEX(7, source_id) AS hpx7, COUNT(*) AS n"
HPX7_SHIFT = 35 + 2 * (12 - 7)     # source_id // 2^35 = level-12 nested index; level 7 = level 12 // 4^5
INT16 = (-32768, 32767)
FILTER_COLS = ["source_id", "parallax", "parallax_over_error", "parallax_error", "phot_g_mean_mag", "b"]
D1_COL = "ipd_frac_multi_peak"
EXTRA_COLS = ["parallax_pmra_corr", "parallax_pmdec_corr", "rv_nb_transits", "rv_renormalised_gof"]


def _sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------ specification from the frozen query text
def load_spec():
    raw = [x.strip() for x in ADQL.read_text().splitlines() if x.strip()]
    # the file as rewritten on release day carries a log line from the login hook ("DP9: Gaia archive login OK")
    # before the queries; only lines that are queries are read (w1_DEPARTURES.md, note N1)
    lines = [x for x in raw if x.startswith("SELECT ")]
    for x in raw:
        if not x.startswith("SELECT "):
            assert not re.search(r"\bSELECT\b|\bWHERE\b", x), f"unexpected non-query line with query text: {x!r}"
    chunks, cols, where = [], None, None
    for k, q in enumerate(lines[:12]):
        m = re.fullmatch(r"SELECT (.+) FROM gaiadr4\.gaia_source WHERE (.+) AND source_id >= (\d+) AND source_id < (\d+)", q)
        assert m, f"query {k} not in the expected form"
        c, w, lo, hi = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
        assert cols in (None, c) and where in (None, w), "queries differ in columns or WHERE"
        cols, where = c, w
        assert lo == k * LEVEL0 and hi == (k + 1) * LEVEL0, f"range {k} is not level-0 pixel {k}"
        chunks.append(dict(k=k, lo=lo, hi=hi, query=q))
    assert where == WHERE_IMPL, f"frozen WHERE differs from the implemented one: {where!r}"
    assert len(lines) == 13, f"expected 13 queries, found {len(lines)}"
    m = re.fullmatch(r"SELECT (.+) FROM gaiadr4\.gaia_source WHERE (.+) GROUP BY hpx7", lines[12])
    assert m and m.group(1) == SIGMA_SELECT_IMPL and m.group(2) == SIGMA_IMPL, "Sigma_18 query not as implemented"
    columns = [x.strip() for x in cols.split(",")]
    assert len(columns) == 16
    return dict(columns=columns, columns_text=cols, where=where, chunks=chunks, sigma18_query=lines[12],
                sigma18_where=SIGMA_IMPL, adql_sha256=_sha_file(ADQL))


def vosi_columns(names):
    import xml.etree.ElementTree as ET
    root = ET.parse(VOSI).getroot()
    for tab in root.iter("table"):
        if tab.findtext("name") == "gaiadr4.gaia_source":
            out = {}
            for c in tab.findall("column"):
                n = c.findtext("name")
                if n in names:
                    out[n] = dict(datatype=c.findtext("dataType"), unit=c.findtext("unit"), ucd=c.findtext("ucd"),
                                  description=(c.findtext("description") or "").strip())
            return out, int(tab.attrib["{http://esa.int/xml/EsaTapPlus}size"])
    raise SystemExit("gaiadr4.gaia_source not in vosi_tables.xml")


VO2ARROW = {"long": pa.int64(), "double": pa.float64(), "float": pa.float32(), "short": pa.int16(), "int": pa.int32()}
VO2NP = {"long": np.int64, "double": np.float64, "float": np.float32, "short": np.int16, "int": np.int32}
VO2FITS = {"long": "K", "double": "D", "float": "E", "short": "I", "int": "J"}


def needed_columns(spec):
    return spec["columns"] + [c for c in FILTER_COLS if c not in spec["columns"]] + EXTRA_COLS


def b4_check(rp, spec, vosi):
    """Every needed column exists under its archive name with the archive datatype (D1: ipd_frac_multi_peak int32
    accepted, cast to short after the range proof). Returns list of problems."""
    probs = []
    for c in needed_columns(spec):
        if c not in rp.names:
            probs.append(f"{c}: absent")
            continue
        got = rp.schema.field(c).type
        want = VO2ARROW[vosi[c]["datatype"]]
        if got != want:
            if (c == D1_COL or c in EXTRA_COLS) and got == pa.int32() and want == pa.int16():
                continue          # departure D1, proved per file below
            probs.append(f"{c}: bulk {got}, archive {vosi[c]['datatype']}")
    return probs


# ------------------------------------------------------------------ WHERE with SQL semantics
def _vals(tab, c):
    a = tab.column(c).combine_chunks()
    valid = np.asarray(a.is_valid().to_numpy(zero_copy_only=False), dtype=bool)
    t = a.type
    if pa.types.is_floating(t):
        v = a.fill_null(float("nan")).to_numpy(zero_copy_only=False)
    else:
        v = a.fill_null(0).to_numpy(zero_copy_only=False)
    return v, valid


def where_masks(cols):
    """cols: {name: (values, valid)}. Returns dict of per-clause masks, the W1 mask and the Sigma_18 mask."""
    (p, vp), (q, vq), (e, ve), (g, vg), (b, vb) = (cols[c] for c in
                                                   ("parallax", "parallax_over_error", "parallax_error",
                                                    "phot_g_mean_mag", "b"))
    with np.errstate(invalid="ignore"):
        c1 = vp & ((p >= 1.75) if MUTATE == "2" else (p > 1.75))
        c2 = vq & (q > 5)
        c3 = ve & (e < 2)
        c4 = vg
        c5 = vb & (np.abs(b) > 10)
        s1 = vp & (p > 1)
        s4 = vg & (g < 18)
    w1 = c1 & c2 & c3 & c4 & c5
    s18 = s1 & c2 & c3 & s4
    return dict(c1=c1, c2=c2, c3=c3, c4=c4, c5=c5, s1=s1, s4=s4), w1, s18


# ------------------------------------------------------------------ one file
def process_file(rel, size, counter, spec, vosi, parts_dir, src=None):
    t0 = time.time()
    src = src or R.HttpSource(rel, size, counter)
    rp = R.RemoteParquet(src)
    probs = b4_check(rp, spec, vosi)
    if probs:
        raise SystemExit(f"B4 STOP in {rel}: {probs}")
    # D1 proof (i): footer min/max of ipd_frac_multi_peak inside int16
    d1 = rp.rg_stats(D1_COL)
    for st in d1:
        if st["min"] is None or st["max"] is None or st["min"] < INT16[0] or st["max"] > INT16[1]:
            raise SystemExit(f"D1 STOP in {rel}: footer statistics of {D1_COL} {st} not inside int16")
    sid_stats = rp.rg_stats("source_id")
    other = [c for c in spec["columns"] if c not in FILTER_COLS] + EXTRA_COLS
    los = np.array([c["lo"] for c in spec["chunks"]], dtype=np.int64)
    his = np.array([c["hi"] for c in spec["chunks"]], dtype=np.int64)
    rec = dict(file=rel, listed_size=size, footer_sha256=rp.footer_sha256, num_rows_footer=rp.md.num_rows,
               num_row_groups=rp.md.num_row_groups, row_groups={}, transport="byte ranges")
    counts = {k: 0 for k in ("scanned", "c1", "c2", "c3", "c4", "c5", "w1", "s1", "s4", "s18",
                             "phase2_row_groups")}
    nulls = {c: 0 for c in FILTER_COLS}
    nan_nonnull = {c: 0 for c in FILTER_COLS if c != "source_id"}
    keep_parts, s18_ids, rg_recs = [], [], []
    kept_nulls = {c: 0 for c in spec["columns"]}
    kept_nan_nonnull = {c: 0 for c in spec["columns"]}
    for g in rp.selected_row_groups():
        t1, h1 = rp.read_columns(g, FILTER_COLS)
        cols = {c: _vals(t1, c) for c in FILTER_COLS}
        n = t1.num_rows
        del t1
        assert n == rp.md.row_group(g).num_rows
        counts["scanned"] += n
        for c in FILTER_COLS:
            nulls[c] += int((~cols[c][1]).sum())
            if c != "source_id":
                nan_nonnull[c] += int((cols[c][1] & np.isnan(cols[c][0])).sum())
        if nulls["source_id"]:
            raise SystemExit(f"NULL source_id in {rel}")
        cl, w1, s18 = where_masks(cols)
        for k, m in cl.items():
            counts[k] += int(m.sum())
        counts["w1"] += int(w1.sum())
        counts["s18"] += int(s18.sum())
        sid = cols["source_id"][0]
        s18_ids.append(sid[s18] >> HPX7_SHIFT)
        rgrec = dict(rows=n, source_id_min=sid_stats[g]["min"], source_id_max=sid_stats[g]["max"],
                     sha256=h1, phase2=False)
        if w1.any():
            counts["phase2_row_groups"] += 1
            t2, h2 = rp.read_columns(g, other)
            assert t2.num_rows == n
            rgrec["sha256"].update(h2)
            rgrec["phase2"] = True
            idx = np.flatnonzero(w1)
            row = {}
            for c in spec["columns"]:
                v, valid = cols[c] if c in cols else _vals(t2, c)
                v, valid = v[idx], valid[idx]
                kept_nulls[c] += int((~valid).sum())
                if v.dtype.kind == "f":
                    kept_nan_nonnull[c] += int((valid & np.isnan(v)).sum())
                if c == D1_COL:
                    # D1 proof (ii) and (iii): values inside int16, NULLs counted (a NULL here is a stop: see D1)
                    if (~valid).any():
                        raise SystemExit(f"D1 STOP in {rel}: NULL {D1_COL} in a kept row; archive encoding not established")
                    if v.min() < INT16[0] or v.max() > INT16[1]:
                        raise SystemExit(f"D1 STOP in {rel}: {D1_COL} outside int16")
                    v = v.astype(np.int16)
                elif v.dtype.kind in "iu" and (~valid).any():
                    raise SystemExit(f"NULL in integer column {c} of a kept row in {rel}: encoding not established")
                want = VO2NP[vosi[c]["datatype"]] if c != D1_COL else np.int16
                assert v.dtype == want, (c, v.dtype, want)
                row[c] = v
            for c in EXTRA_COLS:                       # W1-shell extras: kept rows only, bulk type, NULL mask kept
                v, valid = _vals(t2, c)
                row["x_" + c], row["xv_" + c] = v[idx], valid[idx]
            del t2
            keep_parts.append(row)
        rg_recs.append(dict(group=g, **rgrec))
        del cols
    rec["row_groups"] = rg_recs
    # chunk assignment
    if keep_parts:
        allrows = {c: np.concatenate([p[c] for p in keep_parts]) for c in keep_parts[0]}
    else:
        allrows = {c: np.zeros(0, dtype=(VO2NP[vosi[c]["datatype"]] if c != D1_COL else np.int16))
                   for c in spec["columns"]}
        allrows.update({"x_" + c: np.zeros(0, VO2NP[vosi[c]["datatype"]]) for c in EXTRA_COLS})
        allrows.update({"xv_" + c: np.zeros(0, bool) for c in EXTRA_COLS})
    sid = allrows["source_id"]
    kidx = np.searchsorted(his, sid, side="right")
    inrange = (kidx < 12)
    inrange[inrange] &= sid[inrange] >= los[kidx[inrange]]
    kidx = np.where(inrange, kidx, -1).astype(np.int8)
    per_chunk = {str(k): int((kidx == k).sum()) for k in range(12) if (kidx == k).any()}
    hp, hn = np.unique(np.concatenate(s18_ids) if s18_ids else np.zeros(0, np.int64), return_counts=True)
    stem = rel.split("/")[-1].replace(".parquet", "")
    part = parts_dir / f"{stem}.npz"
    tmp = parts_dir / f"{stem}.tmp.npz"
    np.savez(tmp, chunk=kidx, s18_hpx7=hp.astype(np.int64), s18_n=hn.astype(np.int64), **allrows)
    os.replace(tmp, part)
    rec.update(counts=counts, nulls=nulls, nan_nonnull=nan_nonnull, kept_nulls=kept_nulls,
               kept_nan_nonnull=kept_nan_nonnull, rows_per_chunk=per_chunk,
               rows_in_no_range=int((kidx < 0).sum()), d1_footer_minmax=[[s["min"], s["max"]] for s in d1],
               d1_footer_nulls=[s["nulls"] for s in d1],
               source_id_footer=[[s["min"], s["max"]] for s in sid_stats],
               bytes=src.bytes, requests=src.n_requests, cache_misses=rp.f.misses,
               seconds=round(time.time() - t0, 2), part=part.name, part_sha256=_sha_file(part),
               done_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               row_groups_read=len(rp.selected_row_groups()))
    return rec


# ------------------------------------------------------------------ listing, done-records, byte ledger
def get_listing(counter):
    LISTING.mkdir(parents=True, exist_ok=True)
    out = {}
    import requests
    for name in ("_data_file_sizes.txt", "_MD5SUM.txt"):
        p = LISTING / name
        if not p.exists():
            r = requests.get(R.BASE + name, headers={"User-Agent": R.UA}, timeout=120)
            r.raise_for_status()
            counter.add(len(r.content))
            add_other_bytes(len(r.content), f"listing {name}")
            p.write_bytes(r.content)
        out[name] = _sha_file(p)
    files = []
    for line in (LISTING / "_data_file_sizes.txt").read_text().splitlines():
        rel, sz = line.split("\t")
        files.append((rel, int(sz)))
    return files, out


def other_bytes():
    p = OUT / "w1_other_bytes.json"
    return json.loads(p.read_text()) if p.exists() else []


_ob_lock = threading.Lock()


def add_other_bytes(n, what):
    with _ob_lock:
        led = other_bytes()
        led.append(dict(bytes=n, what=what, utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())))
        (OUT / "w1_other_bytes.json").write_text(json.dumps(led, indent=1) + "\n")


def done_path(rel):
    return PARTS / (rel.split("/")[-1].replace(".parquet", "") + ".done.json")


def load_done(rel):
    p = done_path(rel)
    if not p.exists():
        return None
    rec = json.loads(p.read_text())
    part = PARTS / rec["part"]
    if not part.exists() or _sha_file(part) != rec["part_sha256"]:
        return None
    return rec


def bytes_so_far():
    n = sum(json.loads(p.read_text())["bytes"] for p in PARTS.glob("*.done.json")) if PARTS.exists() else 0
    return n + sum(x["bytes"] for x in other_bytes())


def rss_now():
    import subprocess
    try:
        return int(subprocess.check_output(["ps", "-o", "rss=", "-p", str(os.getpid())]).strip()) * 1024
    except Exception:
        return -1


def maxrss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss  # bytes on macOS


def run_files(files, workers, spec, vosi, counter, log=print):
    PARTS.mkdir(parents=True, exist_ok=True)
    todo = [(r, s) for r, s in files if load_done(r) is None]
    log(f"{len(files) - len(todo)} files already done; {len(todo)} to do; workers {workers}; "
        f"bytes so far {counter.n:,d}; cap {counter.cap:,d}")
    stop = threading.Event()
    recs = []

    def one(rel, size):
        if stop.is_set():
            return None
        rec = process_file(rel, size, counter, spec, vosi, PARTS)
        tmp = done_path(rel).with_suffix(".tmp")
        tmp.write_text(json.dumps(rec, indent=1) + "\n")
        os.replace(tmp, done_path(rel))
        return rec

    t0 = time.time()
    n_done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(one, r, s): r for r, s in todo}
        for f in as_completed(futs):
            try:
                rec = f.result()
            except BaseException as exc:
                stop.set()
                for g in futs:
                    g.cancel()
                log(f"STOP on {futs[f]}: {type(exc).__name__}: {exc}")
                log(traceback.format_exc())
                raise
            if rec is None:
                continue
            recs.append(rec)
            n_done += 1
            if rss_now() > 3_000_000_000:      # W1-shell: guard raised to 3 GB (more kept rows per file)
                stop.set()
                for g in futs:
                    g.cancel()
                log(f"STOP: resident memory {rss_now():,d} bytes above the 3.0 GB guard; restart with fewer workers")
                raise SystemExit(5)
            el = time.time() - t0
            log(f"[{n_done}/{len(todo)}] {rec['file'].split('/')[-1]} rows {rec['counts']['scanned']:,d} "
                f"w1 {rec['counts']['w1']:,d} s18 {rec['counts']['s18']:,d} bytes {rec['bytes']:,d} "
                f"{rec['seconds']} s | total {counter.n / 1e9:.2f} GB, {el / 60:.1f} min, "
                f"rss {rss_now() / 1e6:.0f} MB (max {maxrss() / 1e6:.0f} MB)")
    return recs


# ------------------------------------------------------------------ subcommands
def cmd_b4(spec, vosi, counter, files):
    rel, size = files[0]
    src = R.HttpSource(rel, size, counter)
    rp = R.RemoteParquet(src)
    add_other_bytes(src.bytes, f"B4 footer {rel}")
    vt = rp.md.metadata[b"IVOA.VOTable-Parquet.content"].decode()
    print(f"B4 column audit on the footer of {rel} ({src.bytes:,d} bytes fetched)")
    print(f"{'column':24s} {'parquet':8s} {'VOParquet':10s} {'archive(vosi)':14s} result")
    bad = []
    for c in needed_columns(spec):
        if c not in rp.names:
            print(f"{c:24s} ABSENT"); bad.append(c); continue
        m = re.search(r'<FIELD[^>]*name="%s"[^>]*datatype="(\w+)"' % re.escape(c), vt)
        vod = m.group(1) if m else "?"
        got, want = rp.schema.field(c).type, vosi[c]["datatype"]
        ok = got == VO2ARROW[want]
        res = "PASS" if ok else ("FAIL (departure D1: cast to short after range proof)" if c == D1_COL else "FAIL")
        if not ok:
            bad.append(c)
        print(f"{c:24s} {str(got):8s} {vod:10s} {want:14s} {res}")
    print(f"B4 as frozen: {'PASS' if not bad else 'FAIL: ' + ', '.join(bad)}")
    print("latitude clause column: bulk column 'b' (double), read as stored, never recomputed")


def cmd_pilot(spec, vosi, counter, files):
    srt = sorted(files, key=lambda x: x[1])
    pick = [srt[int(0.10 * len(srt))], srt[len(srt) // 2], srt[-1]]
    print("pilot files (10th percentile, median, largest by listed size):")
    tot_listed = sum(s for _, s in files)
    PARTS.mkdir(parents=True, exist_ok=True)
    recs = []
    for rel, size in pick:
        r0 = rss_now()
        rec = load_done(rel)
        if rec is None:
            rec = process_file(rel, size, counter, spec, vosi, PARTS)
            done_path(rel).write_text(json.dumps(rec, indent=1) + "\n")
        recs.append(rec)
        c = rec["counts"]
        print(f"  {rel}: listed {size / 1e6:.1f} MB, rows {c['scanned']:,d}, row groups {rec['num_row_groups']}, "
              f"phase-2 groups {c['phase2_row_groups']}, transferred {rec['bytes'] / 1e6:.1f} MB "
              f"({rec['bytes'] / size:.3f} of file), {rec['seconds']} s, {rec['requests']} requests, "
              f"cache misses {rec['cache_misses']}, w1 rows {c['w1']:,d}, s18 rows {c['s18']:,d}, "
              f"rss {r0 / 1e6:.0f} -> {rss_now() / 1e6:.0f} MB, max rss {maxrss() / 1e6:.0f} MB")
    by = sum(r["bytes"] for r in recs)
    ls = sum(r["listed_size"] for r in recs)
    sec = sum(r["seconds"] for r in recs)
    frac = by / ls
    est = frac * tot_listed
    rate1 = by / sec
    # upper bound on transfer: phase 2 read on every row group
    print(f"pilot: {by / 1e6:.1f} MB in {sec:.1f} s (one stream {rate1 / 1e6:.1f} MB/s); fraction of listed bytes {frac:.4f}")
    print(f"extrapolated full-run transfer: {est / 1e9:.1f} GB of {tot_listed / 1e9:.1f} GB listed (cap {CAP / 1e9:.0f} GB)")
    for w in (8, 4):
        print(f"extrapolated wall time at {w} streams (if the rate scales): {est / (rate1 * w) / 3600:.2f} h")
    print("PILOT", "WITHIN CAP" if est <= CAP else "EXCEEDS CAP: STOP")
    return est


def independent_read(rel, size, cols):
    """A second read of the same file's columns in one piece, through fsspec + pyarrow (pre-buffered, coalesced),
    with no code shared with w1_reader."""
    import fsspec
    import pyarrow.parquet as pq
    fs = fsspec.filesystem("https", client_kwargs={"headers": {"User-Agent": R.UA}})
    url = R.BASE + rel[2:]
    n = [0]

    class Counting:
        def __init__(self, f):
            self.f = f
        def read(self, k=-1):
            b = self.f.read(k)
            n[0] += len(b)
            return b
        def seek(self, *a):
            return self.f.seek(*a)
        def tell(self):
            return self.f.tell()
        def seekable(self):
            return True
        def readable(self):
            return True
        @property
        def closed(self):
            return False
        def close(self):
            pass
        def size(self):
            return size

    with fs.open(url, "rb", cache_type="none", size=size) as f:
        t = pq.read_table(Counting(f), columns=cols, pre_buffer=True)
    return t, n[0]


def independent_where(t):
    import pyarrow.compute as pc
    import pyarrow.dataset as ds
    f = ds.field
    w1 = ((f("parallax") > 1.75) & (f("parallax_over_error") > 5) & (f("parallax_error") < 2)
          & f("phot_g_mean_mag").is_valid() & (pc.abs(f("b")) > 10))
    s18 = (f("parallax") > 1) & (f("parallax_over_error") > 5) & (f("parallax_error") < 2) & (f("phot_g_mean_mag") < 18)
    a = t.filter(w1)
    s = t.filter(s18).select(["source_id"])
    hp = pc.shift_right(s.column("source_id"), HPX7_SHIFT)
    g = pa.table({"hpx7": hp}).group_by("hpx7").aggregate([("hpx7", "count")])
    return a, g


def compare_file(rec, t_ind, spec, vosi):
    """Rows from the row-group pipeline (the part file) against the independent read. Returns list of problems."""
    probs = []
    if t_ind.num_rows != rec["counts"]["scanned"] or t_ind.num_rows != rec["num_rows_footer"]:
        probs.append(f"rows scanned {rec['counts']['scanned']} vs independent {t_ind.num_rows} vs footer {rec['num_rows_footer']}")
    a, g = independent_where(t_ind)
    part = np.load(PARTS_FOR_COMPARE / rec["part"]) if PARTS_FOR_COMPARE else None
    mine = {c: part[c] for c in spec["columns"]}
    if len(mine["source_id"]) != a.num_rows:
        probs.append(f"W1 rows: pipeline {len(mine['source_id'])}, independent {a.num_rows}")
    else:
        o1 = np.argsort(mine["source_id"], kind="stable")
        ind_sid = a.column("source_id").to_numpy()
        o2 = np.argsort(ind_sid, kind="stable")
        for c in spec["columns"]:
            x = mine[c][o1]
            col = a.column(c).combine_chunks()
            dt = np.int16 if c == D1_COL else VO2NP[vosi[c]["datatype"]]
            if col.null_count and not pa.types.is_floating(col.type):
                probs.append(f"{c}: {col.null_count} NULLs in an integer column (independent)")
                continue
            y = (col.fill_null(float("nan")) if pa.types.is_floating(col.type) else col).to_numpy(zero_copy_only=False)[o2].astype(dt)
            x = x.astype(dt)
            eq = np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y)
            if not eq:
                probs.append(f"{c}: values differ")
        for c in EXTRA_COLS:                           # W1-shell extras against the independent read
            col = a.column(c).combine_chunks()
            valid = np.asarray(col.is_valid().to_numpy(zero_copy_only=False), bool)[o2]
            y = (col.fill_null(float("nan")) if pa.types.is_floating(col.type) else col.fill_null(0)).to_numpy(zero_copy_only=False)[o2]
            x, xv = part["x_" + c][o1], part["xv_" + c][o1]
            if not (np.array_equal(xv, valid) and np.array_equal(x[xv], y[valid])):
                probs.append(f"extra {c}: values differ")
    hp = part["s18_hpx7"]; hn = part["s18_n"]
    gi = g.column("hpx7").to_numpy(); gn = g.column("hpx7_count").to_numpy()
    o = np.argsort(gi)
    if not (np.array_equal(hp, gi[o]) and np.array_equal(hn, gn[o])):
        probs.append("Sigma_18 counts differ")
    return probs


PARTS_FOR_COMPARE = None


def cmd_audit(spec, vosi, counter, files, n=20, seed=20261202):
    global PARTS_FOR_COMPARE
    import pyarrow.parquet as pq  # noqa: F401
    rng = random.Random(seed)
    sample = rng.sample(files, n)
    print(f"B2/B3/B5 audit: {n} files drawn with random.Random({seed}).sample from the {len(files)} listed")
    cols = needed_columns(spec)
    PARTS.mkdir(parents=True, exist_ok=True)
    tot = {k: 0 for k in ("scanned", "c1", "c2", "c3", "c4", "c5", "w1", "s1", "s4", "s18")}
    nulls, nan_nn, per_chunk = {}, {}, {}
    fails, ind_bytes = 0, 0
    recs = []
    for rel, size in sample:
        rec = load_done(rel)
        if rec is None:
            rec = process_file(rel, size, counter, spec, vosi, PARTS)
            done_path(rel).write_text(json.dumps(rec, indent=1) + "\n")
        recs.append(rec)
        t, nb = independent_read(rel, size, cols)
        counter.add(nb); add_other_bytes(nb, f"B3 independent read {rel}")
        ind_bytes += nb
        PARTS_FOR_COMPARE = PARTS
        probs = compare_file(rec, t, spec, vosi)
        del t
        fails += bool(probs)
        for k in tot:
            tot[k] += rec["counts"][k]
        for k, v in rec["nulls"].items():
            nulls[k] = nulls.get(k, 0) + v
        for k, v in rec["nan_nonnull"].items():
            nan_nn[k] = nan_nn.get(k, 0) + v
        for k, v in rec["rows_per_chunk"].items():
            per_chunk[k] = per_chunk.get(k, 0) + v
        sf = rec["source_id_footer"]
        print(f"  {rel.split('/')[-1]}: row groups {rec['num_row_groups']}, footer source_id "
              f"[{sf[0][0]}, {sf[-1][1]}], rows {rec['counts']['scanned']:,d}, w1 {rec['counts']['w1']:,d}, "
              f"s18 {rec['counts']['s18']:,d}, chunks {rec['rows_per_chunk']}, in no range {rec['rows_in_no_range']}, "
              f"B3 {'PASS' if not probs else 'FAIL ' + '; '.join(probs)}")
    # B2 on the sample footers: row groups and files disjoint and ordered in source_id
    spans = []
    b2 = []
    for rec in recs:
        sf = rec["source_id_footer"]
        for i in range(len(sf) - 1):
            if not sf[i][1] < sf[i + 1][0]:
                b2.append(f"{rec['file']}: row groups {i},{i + 1} overlap")
        spans.append((sf[0][0], sf[-1][1], rec["file"]))
    spans.sort()
    for x, y in zip(spans, spans[1:]):
        if not x[1] < y[0]:
            b2.append(f"overlap {x[2]} / {y[2]}")
    print(f"B2 partition map (sample footers): {'PASS' if not b2 else 'FAIL ' + '; '.join(b2)} "
          f"({len(spans)} files, every row group's source_id span read from its footer)")
    print(f"B3 selection audit: {n - fails} of {n} files PASS; independent-read bytes {ind_bytes:,d}")
    print(f"B5 WHERE audit, summed over the {n} files (bulk column 'b' used for the latitude clause):")
    names = dict(c1="parallax > 1.75", c2="parallax_over_error > 5", c3="parallax_error < 2",
                 c4="phot_g_mean_mag IS NOT NULL", c5="ABS(b) > 10", w1="all five (W1)",
                 s1="parallax > 1", s4="phot_g_mean_mag < 18", s18="Sigma_18 WHERE")
    print(f"  rows scanned {tot['scanned']:,d}")
    for k, v in names.items():
        print(f"  {v:30s} {tot[k]:>14,d}")
    print(f"  NULLs per compared column (each fails its clause): {nulls}")
    print(f"  stored NaN (non-NULL) per compared column: {nan_nn}")
    print(f"  W1 rows per chunk range: {dict(sorted(per_chunk.items(), key=lambda x: int(x[0])))}")
    b5 = all(tot[k] <= tot["scanned"] for k in tot)
    # T1 on real files: the reader drops the last selected row group; B3 must fail
    import tempfile
    t1_fail = 0
    tmpd = Path(tempfile.mkdtemp(prefix="w1_t1_", dir=str(OUT)))
    R.MUTATE = "1"
    try:
        for rel, size in sample[:2]:
            rec = process_file(rel, size, counter, spec, vosi, tmpd)
            add_other_bytes(rec["bytes"], f"T1 twin read {rel}")
            t, nb = independent_read(rel, size, cols)
            counter.add(nb); add_other_bytes(nb, f"T1 independent read {rel}")
            PARTS_FOR_COMPARE = tmpd
            probs = compare_file(rec, t, spec, vosi)
            t1_fail += bool(probs)
            print(f"  T1 twin on {rel.split('/')[-1]}: B3 {'FAILED as designed: ' + probs[0] if probs else 'PASSED (twin does not bite)'}")
    finally:
        R.MUTATE = ""
        for p in tmpd.glob("*"):
            p.unlink()
        tmpd.rmdir()
    print(f"T1: {'BITES' if t1_fail == 2 else 'DOES NOT BITE'} ({t1_fail} of 2)")
    ok = (not b2) and fails == 0 and b5 and t1_fail == 2
    print("AUDIT", "PASS" if ok else "FAIL")
    return ok


def write_fits(path, cols, units, comms, ucds, forms):
    from astropy.io import fits
    fc = [fits.Column(name=c, format=forms[c], unit=units.get(c), array=a) for c, a in cols.items()]
    hdu = fits.BinTableHDU.from_columns(fc, name="votable")
    for i, c in enumerate(cols, 1):
        if comms.get(c):
            hdu.header[f"TCOMM{i}"] = comms[c][:68]
        if ucds.get(c):
            hdu.header[f"TUCD{i}"] = ucds[c]
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)


def cmd_assemble(spec, vosi, counter, files, listing_sha, table_rows):
    t0 = time.time()
    missing = [r for r, _ in files if load_done(r) is None]
    print(f"done-records: {len(files) - len(missing)} of {len(files)} listed files")
    if missing:
        print("MISSING:", missing[:20])
        raise SystemExit("not complete")
    recs = [load_done(r) for r, _ in files]
    scanned = sum(r["counts"]["scanned"] for r in recs)
    footer = sum(r["num_rows_footer"] for r in recs)
    print(f"rows scanned {scanned:,d}; sum of footer row counts {footer:,d}; vosi table size {table_rows:,d}")
    complete = scanned == footer == table_rows
    # B2 over all files
    spans = sorted((r["source_id_footer"][0][0], r["source_id_footer"][-1][1], r["file"]) for r in recs)
    ov = [(x[2], y[2]) for x, y in zip(spans, spans[1:]) if not x[1] < y[0]]
    print(f"B2 over all {len(spans)} files: {len(ov)} overlapping source_id spans")
    vcols = {c: vosi[c] for c in spec["columns"]}
    forms = {c: VO2FITS[v["datatype"]] for c, v in vcols.items()}
    units = {c: v["unit"] for c, v in vcols.items() if v["unit"]}
    comms = {c: v["description"] for c, v in vcols.items()}
    ucds = {c: v["ucd"] for c, v in vcols.items()}
    man = dict(table="gaiadr4.gaia_source", columns=spec["columns_text"], where=spec["where"],
               sigma18_where=spec["sigma18_where"], spec_json=None, spec_json_sha256=None,
               transport="bulk-download byte ranges",
               transport_source=("ESA bulk-download repository https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/ "
                                 "(departure, owner 2026-12-02, decision 2026-12-02c)"),
               owner_go='GO DR4CS1 FETCH 2026-12-03 (OWNER_APPROVAL_DR4.md; decision 2026-12-03)',
               tool="closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/w1s_extract.py (patched copy of W1)",
               query_text_file="closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/CS1_queries.adql",
               query_text_sha256=spec["adql_sha256"], listing_sha256=listing_sha,
               departures="closure_2026_12_02/DR4BLK1_bulk_transport/w1_DEPARTURES.md",
               row_order="ascending source_id within a chunk (archive query has no ORDER BY)",
               chunks={})
    dup_total = 0
    for k in range(12):
        parts = []
        for r in recs:
            if str(k) in r["rows_per_chunk"]:
                z = np.load(PARTS / r["part"])
                m = z["chunk"] == k
                parts.append({c: z[c][m] for c in spec["columns"]})
        cols = {c: np.concatenate([p[c] for p in parts]) for c in spec["columns"]}
        o = np.argsort(cols["source_id"], kind="stable")
        cols = {c: v[o] for c, v in cols.items()}
        dup = int(len(cols["source_id"]) - len(np.unique(cols["source_id"])))
        dup_total += dup
        path = OUT / f"chunk_{k:02d}.fits"
        write_fits(path, cols, units, comms, ucds, forms)
        n = len(cols["source_id"])
        assert n == sum(r["rows_per_chunk"].get(str(k), 0) for r in recs)
        man["chunks"][str(k)] = dict(query=spec["chunks"][k]["query"], rows=n, sha256=_sha_file(path),
                                     seconds=None, fetched_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                     repeated_source_id_rows=dup)
        print(f"chunk {k:02d}: {n:,d} rows, repeated source_id rows {dup}")
        del cols, parts
    ex = {k: [] for k in ["source_id"] + ["x_" + c for c in EXTRA_COLS] + ["xv_" + c for c in EXTRA_COLS]}
    for r in recs:
        z = np.load(PARTS / r["part"])
        for k in ex:
            ex[k].append(z[k])
    ex = {k: np.concatenate(v) for k, v in ex.items()}
    o = np.argsort(ex["source_id"], kind="stable")
    ex = {k: v[o] for k, v in ex.items()}
    assert len(np.unique(ex["source_id"])) == len(ex["source_id"]), "repeated source_id among the extras"
    for c in ("parallax_pmra_corr", "parallax_pmdec_corr"):
        assert ex["x_" + c].dtype == np.float32, (c, ex["x_" + c].dtype)
    np.savez(OUT / "corr_extract.npz", source_id=ex["source_id"], parallax_pmra_corr=ex["x_parallax_pmra_corr"],
             parallax_pmdec_corr=ex["x_parallax_pmdec_corr"], parallax_pmra_corr_valid=ex["xv_parallax_pmra_corr"],
             parallax_pmdec_corr_valid=ex["xv_parallax_pmdec_corr"])
    np.savez(OUT / "vet1_gs_extract.npz", source_id=ex["source_id"], rv_nb_transits=ex["x_rv_nb_transits"],
             rv_nb_transits_valid=ex["xv_rv_nb_transits"], rv_renormalised_gof=ex["x_rv_renormalised_gof"],
             rv_renormalised_gof_valid=ex["xv_rv_renormalised_gof"])
    man["extras"] = {f: dict(sha256=_sha_file(OUT / f), rows=int(len(ex["source_id"])),
                             nulls={c: int((~ex["xv_" + c]).sum()) for c in EXTRA_COLS},
                             dtypes={c: str(ex["x_" + c].dtype) for c in EXTRA_COLS})
                     for f in ("corr_extract.npz", "vet1_gs_extract.npz")}
    del ex
    npix = 12 * 4 ** 7
    acc = np.zeros(npix, np.int64)
    for r in recs:
        z = np.load(PARTS / r["part"])
        assert (z["s18_hpx7"] < npix).all() and (z["s18_hpx7"] >= 0).all()
        np.add.at(acc, z["s18_hpx7"], z["s18_n"])
    nz = np.flatnonzero(acc)
    path = OUT / "sigma18_hpx7.fits"
    write_fits(path, {"hpx7": nz.astype(np.float64), "n": acc[nz]}, {}, {}, {}, {"hpx7": "D", "n": "K"})
    man["sigma18"] = dict(query=spec["sigma18_query"], sha256=_sha_file(path), rows=int(len(nz)),
                          sources_counted=int(acc.sum()))
    man["total_rows"] = sum(c["rows"] for c in man["chunks"].values())
    tb = sum(r["bytes"] for r in recs) + sum(x["bytes"] for x in other_bytes())
    man["bulk"] = dict(files_read=len(recs), files_listed=len(files), rows_scanned=scanned,
                       footer_rows=footer, vosi_table_rows=table_rows, bytes_transferred_run=sum(r["bytes"] for r in recs),
                       bytes_transferred_total=tb, cap_bytes=CAP, read_mode="byte ranges (no whole-file read; MD5 not applicable)",
                       rows_in_no_range=sum(r["rows_in_no_range"] for r in recs),
                       phase2_row_groups=sum(r["counts"]["phase2_row_groups"] for r in recs),
                       row_groups=sum(r["num_row_groups"] for r in recs),
                       d1_ipd_footer_min=min(m[0] for r in recs for m in r["d1_footer_minmax"]),
                       d1_ipd_footer_max=max(m[1] for r in recs for m in r["d1_footer_minmax"]),
                       d1_ipd_footer_nulls=sum((x or 0) for r in recs for x in r["d1_footer_nulls"]),
                       d1_ipd_kept_nulls=sum(r["kept_nulls"][D1_COL] for r in recs),
                       nulls_compared=_sumd(recs, "nulls"), nan_nonnull_compared=_sumd(recs, "nan_nonnull"),
                       kept_nulls=_sumd(recs, "kept_nulls"), kept_nan_nonnull=_sumd(recs, "kept_nan_nonnull"),
                       clause_counts=_sumd(recs, "counts"), b2_overlaps=len(ov), complete=complete,
                       assembled_seconds=round(time.time() - t0, 1))
    (OUT / "manifest_dr4_bulk.json").write_text(json.dumps(man, indent=2) + "\n")
    print(f"total rows {man['total_rows']:,d}; Sigma_18 pixels {len(nz):,d}, sources {acc.sum():,d}")
    print(f"bytes: run {man['bulk']['bytes_transferred_run'] / 1e9:.2f} GB, total {tb / 1e9:.2f} GB (cap {CAP / 1e9:.0f} GB)")
    print("COMPLETE" if complete else "INCOMPLETE")
    for p in sorted(OUT.glob("*.fits")) + [OUT / "manifest_dr4_bulk.json"]:
        print(f"sha256 {_sha_file(p)}  {p.relative_to(REPO)}")


def _sumd(recs, key):
    out = {}
    for r in recs:
        for k, v in r[key].items():
            out[k] = out.get(k, 0) + v
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["b4", "pilot", "audit", "run", "assemble"])
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    assert 1 <= a.workers <= 8
    spec = load_spec()
    vosi, table_rows = vosi_columns(set(needed_columns(spec)))
    assert set(vosi) == set(needed_columns(spec)), "a needed column is missing from vosi_tables.xml"
    OUT.mkdir(parents=True, exist_ok=True)
    gi = OUT / ".gitignore"
    if not gi.exists():
        gi.write_text("*\n!.gitignore\n")
    import json as _j
    other_products = sum(_j.loads(LEDGER.read_text()).values()) if LEDGER.exists() else 0
    cap = min(CAP, TOTAL_CAP - other_products)
    print(f"W1-shell cap: min(250 GB, 300 GB - {other_products:,d} bytes of other products) = {cap:,d} bytes", flush=True)
    counter = R.ByteCounter(start=bytes_so_far(), cap=cap)
    files, listing_sha = get_listing(counter)
    print(f"spec: {len(spec['columns'])} columns, 12 ranges + Sigma_18 from {ADQL.relative_to(REPO)} "
          f"(sha256 {spec['adql_sha256'][:16]}...); {len(files)} listed files; bytes so far {counter.n:,d}")
    if a.cmd == "b4":
        cmd_b4(spec, vosi, counter, files)
    elif a.cmd == "pilot":
        est = cmd_pilot(spec, vosi, counter, files)
        return 0 if est <= CAP else 3
    elif a.cmd == "audit":
        return 0 if cmd_audit(spec, vosi, counter, files) else 4
    elif a.cmd == "run":
        run_files(files, a.workers, spec, vosi, counter, log=lambda s: print(s, flush=True))
        print(f"RUN FINISHED: {counter.n:,d} bytes in total", flush=True)
    elif a.cmd == "assemble":
        cmd_assemble(spec, vosi, counter, files, listing_sha, table_rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
