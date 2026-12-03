#!/usr/bin/env python3
"""DR4CS1 fetch-and-build lane, product W2: the identifier columns of the 19 multiple-star tables counted on 12-02
("A, every table": the 16 counted by A17_primary plus the diagnostics nss_masses, nss_multiplicity, optical_pair), read
from ESA's bulk-download repository instead of archive in-list queries (BUILD_PLAN 1.5; GO DR4CS1 FETCH 2026-12-03).

  python3 -B .../w2s_nss_ids.py fetch [--workers 2]                      every row's id columns -> <DATA>/w2/rows/<table>.npz
  python3 -B .../w2s_nss_ids.py check1202                                transport check against the 12-02 archive id files
  python3 -B .../w2s_nss_ids.py filter --ids <npy> --out-dir <dir> --manifest-out <json>   id files for a sample

Columns read per table are those `cut12_nss_union.adql_nss()` / `fetch_nss_dr4.select_cols()` select: source_id,
source_id_secondary (the four two-source tables), solution_type (where the table has it), acceleration_flag
(optical_pair). Filtering is local, with fetch_nss_dr4's matching: rows whose source_id is a sample id, plus (two-source
tables) rows whose source_id_secondary is one; union; rows identical in every selected column counted once.

Reading: footer by a byte range, then every row group's selected column chunks (W1's reader classes, unedited, over a
range source for these product folders). Anonymous HTTPS GETs with a Range header to cdn.gea.esac.esa.int under
/Gaia/gdr4/ only, generic client name, at most --workers connections. Every byte counted against a hard cap.
kappa = 1/2 FITTED; footings never pooled; adopts nothing. Transport only: no pair, no velocity.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, threading, time, traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pyarrow as pa

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))
import w1_reader as R  # noqa: E402  (CachedRangeFile, RemoteParquet, ByteCounter; unedited)

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
UA = "generic-parquet-range-reader/1.0"
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4cs1_shell" / "w2"
REL = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02"
CAP = 20 * 10 ** 9
FOLDER = {
    "nss_acceleration_astro": "Non-single_stars/NssAccelerationAstro",
    "nss_acceleration_astro_supp": "Non-single_stars/NssAccelerationAstroSupp",
    "nss_multiple_orbits": "Non-single_stars/NssMultipleOrbits",
    "nss_multiple_orbits_supp": "Non-single_stars/NssMultipleOrbitsSupp",
    "nss_non_linear_spectro": "Non-single_stars/NssNonLinearSpectro",
    "nss_resolved_pair": "Non-single_stars/NssResolvedPair",
    "nss_resolved_pair_supp": "Non-single_stars/NssResolvedPairSupp",
    "nss_two_body_orbit": "Non-single_stars/NssTwoBodyOrbit",
    "nss_two_body_orbit_supp": "Non-single_stars/NssTwoBodyOrbitSupp",
    "nss_vim_fl": "Non-single_stars/NssVimFl",
    "nss_masses": "Non-single_stars/NssMasses",
    "nss_multiplicity": "Non-single_stars/NssMultiplicity",
    "optical_pair": "Non-single_stars/OpticalPair",
    "bh_two_body_orbit": "Performance_verification/BhTwoBodyOrbit",
    "resolved_pair_orbit": "Performance_verification/ResolvedPairOrbit",
    "rv_combined_orbital_solutions": "Performance_verification/RvCombinedOrbitalSolutions",
    "rv_constrained_multiple_systems": "Performance_verification/RvConstrainedMultipleSystems",
    "rv_constrained_single_systems": "Performance_verification/RvConstrainedSingleSystems",
    "rvs_two_body_orbit": "Spectroscopy/RvsTwoBodyOrbit",
}


def manifest_c12():
    return json.loads((REL / "manifest_dr4.json").read_text())["cut12_nss"]


def columns_of(table, c12):
    two = table in set(c12["two_source_tables"])
    typed = table not in set(c12["no_solution_type_tables"])
    extra = [c12["diagnostic"]["optical_pair_flag_column"]] if table == c12["diagnostic"]["optical_pair_table"] else []
    return ["source_id"] + (["source_id_secondary"] if two else []) + (["solution_type"] if typed else []) + extra


class RangeSource:
    _tls = threading.local()

    def __init__(self, url, size, counter):
        assert url.startswith(BASE) and url.endswith(".parquet"), url
        self.url, self.size, self.counter = url, size, counter
        self.n_requests = self.bytes = 0

    def _session(self):
        s = getattr(self._tls, "s", None)
        if s is None:
            import requests
            s = requests.Session(); s.headers["User-Agent"] = UA
            self._tls.s = s
        return s

    def get(self, start, end):
        assert 0 <= start < end <= self.size
        self.counter.check(end - start)
        wait = 5
        for att in range(8):
            try:
                r = self._session().get(self.url, headers={"Range": f"bytes={start}-{end - 1}"}, timeout=120)
                if r.status_code == 206:
                    b = r.content
                    if len(b) != end - start:
                        raise IOError(f"short range {len(b)} != {end - start}")
                    self.n_requests += 1; self.bytes += len(b); self.counter.add(len(b))
                    return b
                if r.status_code == 200:
                    raise IOError("server ignored the Range header (200); refusing a whole-file read")
                raise IOError(f"HTTP {r.status_code}")
            except R.CapReached:
                raise
            except Exception:
                if att == 7:
                    raise
                time.sleep(wait); wait = min(2 * wait, 300)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def get_listing(table, counter):
    d = DATA / "listing" / table
    d.mkdir(parents=True, exist_ok=True)
    import requests
    for name in ("_data_file_sizes.txt", "_MD5SUM.txt"):
        p = d / name
        if not p.exists():
            r = requests.get(BASE + FOLDER[table] + "/" + name, headers={"User-Agent": UA}, timeout=120)
            r.raise_for_status()
            counter.add(len(r.content))
            p.write_bytes(r.content)
    files = []
    for line in (d / "_data_file_sizes.txt").read_text().splitlines():
        if line.strip():
            rel, sz = line.split("\t")
            files.append((rel, int(sz)))
    return files, {n: sha((d / n).read_bytes()) for n in ("_data_file_sizes.txt", "_MD5SUM.txt")}


def read_file(table, rel, size, cols, counter):
    assert rel.startswith("./") and rel.endswith(".parquet"), rel
    src = RangeSource(BASE + FOLDER[table] + "/" + rel[2:], size, counter)
    rp = R.RemoteParquet(src)
    missing = [c for c in cols if c not in rp.names]
    if missing:
        raise SystemExit(f"B4 STOP {table} {rel}: absent {missing}")
    types = {c: str(rp.schema.field(c).type) for c in cols}
    for c in ("source_id", "source_id_secondary"):
        if c in cols and types[c] != "int64":
            raise SystemExit(f"B4 STOP {table} {rel}: {c} is {types[c]}")
    parts = []
    nrows = 0
    for g in range(rp.md.num_row_groups):
        t, _ = rp.read_columns(g, cols)
        assert t.num_rows == rp.md.row_group(g).num_rows
        nrows += t.num_rows
        parts.append(t)
    t = pa.concat_tables(parts) if parts else None
    out = {}
    for c in cols:
        a = t.column(c).combine_chunks() if t is not None else pa.array([], pa.int64())
        if c in ("source_id", "source_id_secondary"):
            valid = np.asarray(a.is_valid().to_numpy(zero_copy_only=False), bool)
            out[c] = a.fill_null(-1).to_numpy(zero_copy_only=False).astype(np.int64)
            out[c + "_valid"] = valid
        elif c == "solution_type":
            vals, codes = np.unique(np.array([("" if v is None else v) for v in a.to_pylist()], dtype=object).astype(str), return_inverse=True)
            out[c] = codes.astype(np.int32)
            out[c + "_vocab"] = vals.astype("U64")
            out[c + "_valid"] = np.asarray(a.is_valid().to_numpy(zero_copy_only=False), bool)
        else:
            valid = np.asarray(a.is_valid().to_numpy(zero_copy_only=False), bool)
            out[c] = a.fill_null(0).to_numpy(zero_copy_only=False)
            out[c + "_valid"] = valid
    return out, dict(file=rel, rows=nrows, rows_footer=rp.md.num_rows, bytes=src.bytes, requests=src.n_requests,
                     footer_sha256=rp.footer_sha256, types=types)


def cmd_fetch(a):
    c12 = manifest_c12()
    tables = sorted(FOLDER)
    led = DATA / "ledger.json"
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "rows").mkdir(exist_ok=True)
    prev = json.loads(led.read_text()) if led.exists() else {}
    counter = R.ByteCounter(start=sum(v.get("bytes", 0) for v in prev.values()), cap=CAP)
    t0 = time.time()
    for table in tables:
        outp = DATA / "rows" / f"{table}.npz"
        if table in prev and prev[table].get("done") and outp.exists() and sha(outp.read_bytes()) == prev[table]["rows_sha256"]:
            print(f"{table}: kept ({prev[table]['rows']:,} rows)", flush=True)
            continue
        b0 = counter.n
        files, lsha = get_listing(table, counter)
        cols = columns_of(table, c12)
        recs, chunks = [], []
        with ThreadPoolExecutor(max_workers=a.workers) as ex:
            futs = {ex.submit(read_file, table, rel, sz, cols, counter): rel for rel, sz in files}
            for f in as_completed(futs):
                try:
                    o, r = f.result()
                except BaseException as exc:
                    print(f"STOP {table} {futs[f]}: {type(exc).__name__}: {exc}", flush=True)
                    traceback.print_exc()
                    for g in futs:
                        g.cancel()
                    raise
                recs.append(r); chunks.append((r["file"], o))
        chunks.sort(key=lambda x: x[0])
        if "solution_type" in cols:                          # per-file vocabularies -> one dictionary
            vocab = np.unique(np.concatenate([o["solution_type_vocab"] for _, o in chunks]))
            for _, o in chunks:
                o["solution_type"] = np.searchsorted(vocab, o["solution_type_vocab"])[o["solution_type"]].astype(np.int16) if len(o["solution_type"]) else o["solution_type"].astype(np.int16)
                del o["solution_type_vocab"]
        allc = {k: np.concatenate([o[k] for _, o in chunks]) for k in chunks[0][1]} if chunks else {}
        if "solution_type" in cols:
            allc["solution_type_dict"] = vocab
        np.savez(outp, **allc)
        nrows = sum(r["rows"] for r in recs)
        assert nrows == sum(r["rows_footer"] for r in recs)
        types = sorted({json.dumps(r["types"], sort_keys=True) for r in recs})
        prev[table] = dict(done=True, folder=FOLDER[table], files=len(files), rows=int(nrows), bytes=int(counter.n - b0),
                           columns=cols, types_seen=[json.loads(x) for x in types], listing_sha256=lsha,
                           rows_sha256=sha(outp.read_bytes()),
                           nulls={k[:-6]: int((~v).sum()) for k, v in allc.items() if k.endswith("_valid")},
                           utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        led.write_text(json.dumps(prev, indent=1) + "\n")
        tl = DATA.parent / "transfer_ledger.json"
        tot = json.loads(tl.read_text()) if tl.exists() else {}
        tot["w2_nss_ids"] = int(sum(v.get("bytes", 0) for v in prev.values()))
        tl.write_text(json.dumps(tot, indent=1) + "\n")
        print(f"{table}: {len(files)} files, {nrows:,} rows, {(counter.n - b0) / 1e6:.1f} MB, types {types}; "
              f"total {counter.n / 1e9:.2f} GB, {time.time() - t0:.0f} s", flush=True)
    print(f"W2 FETCH DONE: {counter.n:,} bytes", flush=True)


def load_rows(table):
    z = np.load(DATA / "rows" / f"{table}.npz", allow_pickle=False)
    d = {k: z[k] for k in z.files}
    if "solution_type" in d:
        d["solution_type"] = d["solution_type_dict"][d["solution_type"]]
    return d


def select(table, ids, c12):
    """fetch_nss_dr4's matching on local rows: source_id IN ids (+ source_id_secondary IN ids for two-source tables),
    union, identical rows once; returns {col: array} in the selected-column order."""
    d = load_rows(table)
    cols = columns_of(table, c12)
    if not len(d.get("source_id", [])):
        return {c: np.zeros(0) for c in cols}
    for c in ("source_id", "source_id_secondary"):
        if c in cols and not d[c + "_valid"].all():
            if c == "source_id":
                raise SystemExit(f"{table}: NULL source_id in bulk rows")
    m = np.isin(d["source_id"], ids)
    parts = [np.flatnonzero(m)]
    if "source_id_secondary" in cols:
        ms = d["source_id_secondary_valid"] & np.isin(d["source_id_secondary"], ids)
        parts.append(np.flatnonzero(ms))
    idx = np.concatenate(parts)
    rows = []
    seen = set()
    keep = []
    for i in idx.tolist():
        key = tuple((None if (c + "_valid" in d and not d[c + "_valid"][i]) else (d[c][i].item() if hasattr(d[c][i], "item") else d[c][i])) for c in cols)
        if key not in seen:
            seen.add(key); keep.append(i)
    keep = np.array(keep, int)
    out = {}
    for c in cols:
        v = d[c][keep] if len(keep) else d[c][:0]
        out[c] = v
        if c + "_valid" in d and c != "solution_type":
            out[c + "_valid"] = d[c + "_valid"][keep] if len(keep) else d[c + "_valid"][:0]
    return out


def read_idfile(path):
    from astropy.table import Table
    t = Table.read(path, format="fits")
    return {c: np.asarray(t[c]) for c in t.colnames}, t.colnames


def row_set(d, cols):
    out = []
    n = len(d[cols[0]]) if cols else 0
    for i in range(n):
        k = []
        for c in cols:
            v = d[c][i]
            if c + "_valid" in d and not d[c + "_valid"][i]:
                v = None
            elif isinstance(v, (bytes, np.bytes_)):
                v = v.decode().strip()
            elif isinstance(v, str):
                v = v.strip()
            else:
                v = v.item() if hasattr(v, "item") else v
            k.append(v)
        out.append(tuple(k))
    return sorted(out, key=repr)


def cmd_check1202(a):
    c12 = manifest_c12()
    ids = np.unique(np.load(REL / "G5_superset_ids.npz")["source_id"] if "source_id" in np.load(REL / "G5_superset_ids.npz").files
                    else np.load(REL / "G5_superset_ids.npz")[np.load(REL / "G5_superset_ids.npz").files[0]])
    res, ok_all = {}, True
    for table in sorted(FOLDER):
        cols = columns_of(table, c12)
        mine = select(table, ids, c12)
        ref, rcols = read_idfile(REPO / c12["id_files"][table])
        same_cols = [c.lower() for c in rcols] == cols
        a_rows, b_rows = row_set(mine, cols), row_set({c.lower(): v for c, v in ref.items()}, [c.lower() for c in rcols])
        eq = same_cols and a_rows == b_rows
        ok_all &= eq
        res[table] = dict(bulk_rows=len(a_rows), archive_rows=len(b_rows), columns_equal=same_cols, rows_equal=eq,
                          only_bulk=len(set(a_rows) - set(b_rows)), only_archive=len(set(b_rows) - set(a_rows)))
        print(f"{table:32s} bulk {len(a_rows):6d} archive {len(b_rows):6d} equal {eq}", flush=True)
    rec = dict(check="W2 transport check: bulk id rows filtered to the 12-02 G5 superset (45,944 ids) against the 12-02 archive id files",
               n_ids=int(len(ids)), tables=res, word="TRANSPORT IDENTICAL" if ok_all else "TRANSPORT DIFFERS")
    (HERE / "w2s_check1202.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(rec["word"])
    return 0 if ok_all else 2


def cmd_filter(a):
    from astropy.table import Table
    c12 = manifest_c12()
    ids = np.unique(np.load(a.ids))
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    man = json.loads((REL / "manifest_dr4.json").read_text())
    files, rows, shas = {}, {}, {}
    for table in sorted(FOLDER):
        cols = columns_of(table, c12)
        d = select(table, ids, c12)
        cols_out = {}
        for c in cols:
            v = d[c]
            if c == "solution_type":
                v = np.asarray(v, dtype=str) if len(v) else np.array([], dtype="U1")
            elif c + "_valid" in d and not d[c + "_valid"].all():
                raise SystemExit(f"{table}: NULL in {c} among selected rows; encoding not established (stop)")
            cols_out[c] = v
        p = out / f"{table}_ids.fits"
        Table(cols_out).write(str(p), overwrite=True)
        files[table] = str(p.resolve().relative_to(REPO)); rows[table] = int(len(d[cols[0]])); shas[table] = sha(p.read_bytes())
    man["cut12_nss"]["id_files"] = files
    man["cut12_nss"]["id_file_rows"] = rows
    man["cut12_nss"]["id_file_sha256"] = shas
    man["cut12_nss"]["id_files_note"] = (f"DR4CS1 W2 (bulk, GO DR4CS1 FETCH 2026-12-03): every bulk row of the 19 tables, filtered locally to "
                                         f"{len(ids):,} sample ids ({Path(a.ids).name}); fetch_nss_dr4's matching and union")
    Path(a.manifest_out).write_text(json.dumps(man, indent=1) + "\n")
    print(json.dumps(dict(n_ids=int(len(ids)), rows=rows), indent=1))


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    f = sp.add_parser("fetch"); f.add_argument("--workers", type=int, default=2)
    sp.add_parser("check1202")
    g = sp.add_parser("filter"); g.add_argument("--ids", required=True); g.add_argument("--out-dir", required=True); g.add_argument("--manifest-out", required=True)
    a = ap.parse_args()
    if a.cmd == "fetch":
        assert 1 <= a.workers <= 4
        return cmd_fetch(a)
    if a.cmd == "check1202":
        return cmd_check1202(a)
    return cmd_filter(a)


if __name__ == "__main__":
    sys.exit(main())
