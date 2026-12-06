"""DR4EA1 epoch-RV bulk route (owner decision 2026-12-06, prep_2026/gaia_dr4_prep/
OWNER_DECISION_2026-12-06_DR4EA1_RV_BULK_ROUTE.md, origin f7442c2a6d). DEPARTURES D-EA1-L15.

The sample stars that the DataLink epoch-RV fetch (ea1rv_fetch.py) has not delivered are taken from ESA's bulk
repository: Spectroscopy/RvsEpochParametersSingle ("RS") and RvsEpochParametersDouble ("RD"), Parquet files partitioned
by an adaptive HEALPix tree. A file's path is `data/region=<base pixel 0-B><base-4 digits>/...`; a star's region is the
longest listed region that prefixes its HEALPix level-12 nested path (source_id >> 35).

Modes (run in this order):
  plan      read the two size listings and MD5 lists (metadata), map the stars to files -> bulk/plan.json (counts only)
  check     row-selection check: download the SINGLE files of a few regions rich in stars ALREADY fetched through DataLink
            and compare, star by star, the multiset of transit_id in the bulk file with that in the DataLink files
            (columns source_id and transit_id only; no other column, no value) -> bulk/check.json. Any difference: exit 2.
            The files stay cached for `run`.
  run --d8 HASH   needs check.json "pass", and DR4RVV1's departure D8 at commit HASH. For every planned file, with at most
            4 downloads at once: download (or reuse the cache), verify the MD5 from the repository's _MD5SUM.txt (one
            re-download, then STOP), read the rows of the target stars (all columns), write them to a per-file extract,
            delete the file. Resumable (bulk/manifest.jsonl).
  assemble  when every planned file is done: per DataLink batch k still missing, write RS_k / RD_k batch files (CSV
            with the 32-column header, rows of that batch's stars) into rv/raw and append their records to
            rv/manifest.jsonl ("source": "bulk"); rv/FETCH_STATE := DONE once every batch of both products exists.
STOP on: bulk/STOP_REQUEST; free disk below 150 GB after the download; the lane's transfer cap (90 GB, DataLink + bulk;
owner decision 2026-12-06); HTTP failures (retries 30 / 120 / 300 / 600 s, then STOP); an MD5 mismatch twice.
Values are written, never printed or summarised (DR4RVV1: no value is read before the fetch reads DONE).
Test overrides: EA1RVB_URL, EA1RVB_RV (the rv folder), EA1RVB_IDS, EA1RVB_SCALE, EA1RVB_CAP_GB, EA1RVB_MIN_FREE_GB,
EA1RVB_NO_GIT (skip the D8 git check; tests only).
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import csv, gzip, hashlib, io, json, os, re, shutil, subprocess, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
RV = Path(os.environ.get("EA1RVB_RV", BASE / "rv"))
BULK = RV / "bulk"
URL = os.environ.get("EA1RVB_URL", "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy").rstrip("/")
PROD = {"RS": "RvsEpochParametersSingle", "RD": "RvsEpochParametersDouble"}
UA = "datalink-epoch-client/1.0"
LEDGER = BASE / "transfer_ledger.json" if "EA1RVB_RV" not in os.environ else RV / "transfer_ledger.json"
CAP = float(os.environ.get("EA1RVB_CAP_GB", "90")) * 1e9
MIN_FREE = float(os.environ.get("EA1RVB_MIN_FREE_GB", "150")) * 1e9
SCALE = float(os.environ.get("EA1RVB_SCALE", "1"))
WAIT = tuple(w * SCALE for w in (30, 120, 300, 600))
CONN, BATCH = 4, 50
CHECK_MIN_STARS = int(os.environ.get("EA1RVB_CHECK_MIN", "300"))   # tests may lower it
CHECK_MAX_BYTES = 3e9
CHECK2_MAX_BYTES = float(os.environ.get("EA1RVB_CHECK2_MAX_GB", "3.0")) * 1e9   # DR4RVV1 D9 item 2
MISSING_MAX = 0.01                                     # DR4RVV1 D9 item 4
LOCK = threading.Lock()

sys.path.insert(0, str(HERE))
import ea1a_core as C                                    # noqa: E402  (ledger only)


class Stop(Exception):
    pass


def utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def log(s):
    BULK.mkdir(parents=True, exist_ok=True)
    with LOCK:
        with open(BULK / "bulk.log", "a") as f:
            f.write(f"{utc()} {s}\n")


def stars():
    if "EA1RVB_IDS" in os.environ:
        return [int(x) for x in Path(os.environ["EA1RVB_IDS"]).read_text().split()]
    import ea1rv_fetch as F
    return F.stars()


def records(path):
    return [json.loads(x) for x in path.read_text().splitlines() if x.strip()] if path.exists() else []


def hpx_path(sid):
    h = int(sid) >> 35
    base, sub = h >> 24, h & ((1 << 24) - 1)
    return "0123456789AB"[base] + "".join(str((sub >> (2 * (11 - i))) & 3) for i in range(12))


def curl(url, out, rng=None):
    cmd = ["curl", "-sS", "--fail", "-A", UA, "-o", str(out), "-w", "%{http_code} %{size_download}", "--max-time", "3600",
           "--connect-timeout", "60", url]
    p = subprocess.run(cmd, capture_output=True, text=True)
    try:
        code, size = p.stdout.split(); return int(code), int(float(size)), p.returncode, p.stderr[-200:]
    except ValueError:
        return 0, 0, p.returncode, p.stderr[-200:]


def get(url, out):
    """Download with the retry ladder; returns bytes downloaded. Counts the bytes in the ledger."""
    n = 0
    while True:
        if (BULK / "STOP_REQUEST").exists():
            raise Stop("STOP_REQUEST file present")
        code, size, rc, err = curl(url, out)
        with LOCK:
            C.ledger_update(LEDGER, "bulk_bytes", size)
        if rc == 0 and code == 200:
            return size
        if n >= len(WAIT):
            raise Stop(f"{url.rsplit('/', 1)[-1]} failed {n + 1} times (last HTTP {code}, curl exit {rc}, {err.strip()})")
        log(f"{url.rsplit('/', 1)[-1]}: HTTP {code}, curl exit {rc}; retry in {WAIT[n]:.0f} s")
        time.sleep(WAIT[n]); n += 1


def meta():
    """Sizes and MD5 per file, per product (downloads the two small text files once)."""
    BULK.mkdir(parents=True, exist_ok=True)
    out = {}
    for p, name in PROD.items():
        for kind in ("_data_file_sizes.txt", "_MD5SUM.txt"):
            f = BULK / f"{p}{kind}"
            if not f.exists():
                get(f"{URL}/{name}/{kind}", f)
        sizes = {}
        for ln in (BULK / f"{p}_data_file_sizes.txt").read_text().splitlines():
            if ln.strip():
                a, b = ln.split("\t"); sizes[a.strip().lstrip("./")] = int(b)
        md5 = {}
        for ln in (BULK / f"{p}_MD5SUM.txt").read_text().splitlines():
            if ln.strip():
                h, a = ln.split(None, 1); md5[a.strip().lstrip("*").lstrip("./")] = h.lower()
        out[p] = (sizes, md5)
    return out


def region_of_file(path):
    return re.search(r"region=([^/]+)/", path).group(1)


def targets():
    """Stars of the DataLink batches not yet delivered, per product: {product: {batch: [ids]}}."""
    ids = stars()
    man = records(RV / "manifest.jsonl")
    done = {(r["queue"], r["batch"]) for r in man}
    nb = (len(ids) + BATCH - 1) // BATCH
    return ids, {p: {k: ids[k * BATCH:(k + 1) * BATCH] for k in range(nb) if (p, k) not in done} for p in PROD}


def plan():
    M = meta()
    ids, T = targets()
    P = {"utc": utc(), "products": {}}
    for p, (sizes, md5) in M.items():
        regs = sorted({region_of_file(f) for f in sizes}, key=len, reverse=True)
        want = {s for b in T[p].values() for s in b}

        def reg(s):
            q = hpx_path(s)
            return next((r for r in regs if q.startswith(r)), None)
        smap = {s: reg(s) for s in want}
        need = sorted({r for r in smap.values() if r})
        files = sorted(f for f in sizes if region_of_file(f) in set(need))
        missing_md5 = [f for f in files if f not in md5]
        if missing_md5:
            raise Stop(f"{p}: {len(missing_md5)} planned file(s) have no MD5 (first {missing_md5[0]})")
        P["products"][p] = dict(target_stars=len(want), batches=len(T[p]), regions=len(need), files=files,
                                bytes=sum(sizes[f] for f in files), unmapped=sorted(s for s, r in smap.items() if not r),
                                star_region={str(s): r for s, r in smap.items()})
    (BULK / "plan.json").write_text(json.dumps(P, indent=1) + "\n")
    print(json.dumps({p: {k: v for k, v in d.items() if k in ("target_stars", "batches", "regions", "bytes")}
                      | {"files": len(d["files"]), "unmapped": len(d["unmapped"])} for p, d in P["products"].items()}))
    return P


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_file(p, rel, size, md5):
    """Cached, MD5-verified local copy of one bulk file (one re-download on a mismatch)."""
    cache = BULK / "cache"; cache.mkdir(parents=True, exist_ok=True)
    loc = cache / rel.replace("/", "__")
    for attempt in range(2):
        if not loc.exists():
            with LOCK:
                L = json.loads(LEDGER.read_text()) if LEDGER.exists() else {"bulk_bytes": 0, "datalink_bytes": 0}
            if L.get("bulk_bytes", 0) + L.get("datalink_bytes", 0) + size > CAP:
                raise Stop(f"transfer cap: {(L.get('bulk_bytes', 0) + L.get('datalink_bytes', 0)) / 1e9:.2f} GB used, "
                           f"{size / 1e9:.2f} GB more would pass {CAP / 1e9:.0f} GB")
            if shutil.disk_usage(str(BULK)).free - size < MIN_FREE:
                raise Stop(f"free disk would fall below {MIN_FREE / 1e9:.0f} GB")
            tmp = loc.with_suffix(f".{threading.get_ident()}.part")
            get(f"{URL}/{PROD[p]}/{rel}", tmp)
            os.replace(tmp, loc)
        if md5_of(loc) == md5:
            return loc
        log(f"{rel}: MD5 mismatch (attempt {attempt + 1}); re-downloading")
        loc.unlink()
    raise Stop(f"{rel}: MD5 mismatch twice")


def read_cols(path, cols, ids):
    import pyarrow.parquet as pq
    t = pq.read_table(str(path), columns=cols, filters=[("source_id", "in", [int(i) for i in ids])])
    return t


def datalink_transits(sids):
    """{source_id: sorted transit_id list} from the DataLink RS files (source_id, transit_id columns only)."""
    out = {int(s): [] for s in sids}
    for r in records(RV / "manifest.jsonl"):
        if r["queue"] not in ("RS", "RR") or not r.get("file") or r.get("source") == "bulk":
            continue
        if not set(r["ids"]) & set(out):
            continue
        text = gzip.open(RV / "raw" / r["file"], "rt").read()
        lines = [ln for ln in io.StringIO(text) if not ln.startswith("#")]
        if not lines:
            continue
        rd = csv.reader(lines); head = next(rd)
        i, j = head.index("source_id"), head.index("transit_id")
        for row in rd:
            if row and int(row[i]) in out:
                out[int(row[i])].append(int(row[j]))
    return {s: sorted(v) for s, v in out.items()}


def check():
    M = meta()
    sizes, md5 = M["RS"]
    ids, T = targets()
    fetched = [s for s in ids if not any(s in b for b in T["RS"].values())]
    regs = sorted({region_of_file(f) for f in sizes}, key=len, reverse=True)
    by = {}
    for s in fetched:
        q = hpx_path(s)
        r = next((x for x in regs if q.startswith(x)), None)
        if r:
            by.setdefault(r, []).append(s)
    rbytes = {r: sum(v for f, v in sizes.items() if region_of_file(f) == r) for r in by}
    order = sorted(by, key=lambda r: (-len(by[r]) / max(rbytes[r], 1), r))
    pick, n, b = [], 0, 0
    for r in order:
        if n >= CHECK_MIN_STARS or b + rbytes[r] > CHECK_MAX_BYTES:
            continue
        pick.append(r); n += len(by[r]); b += rbytes[r]
    sel = [s for r in pick for s in by[r]]
    bulk = {s: [] for s in sel}
    for r in pick:
        for f in sorted(x for x in sizes if region_of_file(x) == r):
            loc = fetch_file("RS", f, sizes[f], md5[f])
            t = read_cols(loc, ["source_id", "transit_id"], by[r])
            for s, tr in zip(t.column("source_id").to_pylist(), t.column("transit_id").to_pylist()):
                bulk[int(s)].append(int(tr))
    bulk = {s: sorted(v) for s, v in bulk.items()}
    dl = datalink_transits(sel)
    diff = [s for s in sel if bulk[s] != dl[s]]
    res = dict(utc=utc(), regions=pick, bytes=b, stars_compared=len(sel), identical=len(sel) - len(diff),
               differing=diff[:50], n_differing=len(diff), rows_bulk=sum(len(v) for v in bulk.values()),
               rows_datalink=sum(len(v) for v in dl.values()), stars_with_no_rows_either=sum(
                   1 for s in sel if not bulk[s] and not dl[s]), pass_=not diff and len(sel) > 0)
    res["pass"] = res.pop("pass_")
    (BULK / "check.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "differing"}))
    return res


def compare(regions, by, sizes, md5):
    """Identifier-only comparison of the fetched stars in `regions` (shared by both checks)."""
    sel = [s for r in regions for s in by[r]]
    bulk = {s: [] for s in sel}
    for r in regions:
        for f in sorted(x for x in sizes if region_of_file(x) == r):
            loc = fetch_file("RS", f, sizes[f], md5[f])
            t = read_cols(loc, ["source_id", "transit_id"], by[r])
            for s, tr in zip(t.column("source_id").to_pylist(), t.column("transit_id").to_pylist()):
                bulk[int(s)].append(int(tr))
            loc.unlink()
    bulk = {s: sorted(v) for s, v in bulk.items()}
    dl = datalink_transits(sel)
    diff = [s for s in sel if bulk[s] != dl[s]]
    return sel, bulk, dl, diff


def fetched_by_region(sizes):
    ids, T = targets()
    done_bulk = {s for r in records(RV / "manifest.jsonl") if r.get("source") == "bulk" for s in r["ids"]}
    fetched = [s for s in ids if s not in done_bulk and not any(s in b for b in T["RS"].values())]
    regs = sorted({region_of_file(f) for f in sizes}, key=len, reverse=True)
    by = {}
    for s in fetched:
        q = hpx_path(s)
        r = next((x for x in regs if q.startswith(x)), None)
        if r:
            by.setdefault(r, []).append(s)
    return by


def check2_select():
    """DR4RVV1 D9 item 2: the second check's regions, from plan metadata alone."""
    M = meta()
    sizes, md5 = M["RS"]
    first = set(json.loads((BULK / "check.json").read_text())["regions"])
    by = fetched_by_region(sizes)
    rbytes = {r: sum(v for f, v in sizes.items() if region_of_file(f) == r) for r in by}
    cand = {r: v for r, v in by.items() if r not in first}
    pix = {}
    for r, v in cand.items():
        pix.setdefault(min((int(s) >> 35) >> 24 for s in v), []).append(r)
    for p in pix:                                   # most fetched stars first; ties: the lower region name
        pix[p].sort(key=lambda r: (-len(cand[r]), r))
    L = json.loads(LEDGER.read_text()) if LEDGER.exists() else {"bulk_bytes": 0, "datalink_bytes": 0}
    used = L.get("bulk_bytes", 0) + L.get("datalink_bytes", 0)
    pick, b, why = [], 0, "every candidate region taken"
    order = sorted(pix)
    while any(pix[p] for p in order) and why == "every candidate region taken":
        for p in order:
            if not pix[p]:
                continue
            r = pix[p][0]
            if b + rbytes[r] > CHECK2_MAX_BYTES:
                why = f"stopped before region {r}: the check's download would pass {CHECK2_MAX_BYTES / 1e9:.1f} GB"; break
            if used + b + rbytes[r] > CAP:
                why = f"stopped before region {r}: the lane's transfer would pass its {CAP / 1e9:.0f} GB cap"; break
            pix[p].pop(0); pick.append(r); b += rbytes[r]
    res = dict(utc=utc(), rule="DR4RVV1 D9 item 2", first_check_regions=sorted(first), candidates=len(cand),
               picked=pick, picked_stars=sum(len(cand[r]) for r in pick), bytes=b, ledger_before=used, stop=why,
               run=bool(pick))
    (BULK / "check2_regions.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res))
    return res


def check2():
    """DR4RVV1 D9 item 2: needs check2_regions.json committed (unchanged) before any download."""
    sel_file = BULK / "check2_regions.json"
    R = json.loads(sel_file.read_text())
    lane_copy = HERE / "ea1rv_bulk_check2_regions.json"
    if not os.environ.get("EA1RVB_NO_GIT"):
        rel = os.path.relpath(lane_copy, REPO)
        a = subprocess.run(["git", "-C", str(REPO), "ls-files", "--error-unmatch", rel], capture_output=True)
        b = subprocess.run(["git", "-C", str(REPO), "diff", "--quiet", "HEAD", "--", rel])
        if a.returncode or b.returncode or json.loads(lane_copy.read_text())["picked"] != R["picked"]:
            raise Stop("the second check's region list is not committed unchanged (ea1rv_bulk_check2_regions.json)")
    if not R["picked"]:
        res = dict(utc=utc(), run=False, why=R["stop"], stars_compared=0, **{"pass": None})
    else:
        M = meta()
        sizes, md5 = M["RS"]
        by = fetched_by_region(sizes)
        sel, bulk, dl, diff = compare(R["picked"], by, sizes, md5)
        res = dict(utc=utc(), run=True, regions=R["picked"], stars_compared=len(sel), identical=len(sel) - len(diff),
                   differing=diff[:50], n_differing=len(diff), rows_bulk=sum(len(v) for v in bulk.values()),
                   rows_datalink=sum(len(v) for v in dl.values()), **{"pass": not diff and len(sel) > 0})
    (BULK / "check2.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "differing"}))
    return res


def d8_ok(h):
    if os.environ.get("EA1RVB_NO_GIT"):
        return True
    rel = "closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg/DEPARTURES.md"
    p = subprocess.run(["git", "-C", str(REPO), "show", f"{h}:{rel}"], capture_output=True, text=True)
    return p.returncode == 0 and "## D8" in p.stdout


def write_extract(p, rel, table):
    ex = BULK / "extract"; ex.mkdir(parents=True, exist_ok=True)
    out = ex / (rel.replace("/", "__") + ".csv.gz")
    cols = table.column_names
    data = table.to_pylist()

    def fmt(v):
        if v is None:
            return ""
        if isinstance(v, bool):
            return "True" if v else "False"
        if isinstance(v, float):
            return repr(v)
        if isinstance(v, list):
            return " ".join(fmt(x) for x in v)
        return str(v)
    tmp = out.with_suffix(f".{threading.get_ident()}.tmp")
    with gzip.open(tmp, "wt", newline="") as g:
        w = csv.writer(g); w.writerow(cols)
        for row in data:
            w.writerow([fmt(row[c]) for c in cols])
    os.replace(tmp, out)
    return out, cols, len(data)


def run(d8):
    chk = json.loads((BULK / "check.json").read_text()) if (BULK / "check.json").exists() else {}
    if not chk.get("pass"):
        raise Stop("the row-selection check has not passed (bulk/check.json): run `check` first")
    if not d8_ok(d8):
        raise Stop(f"DR4RVV1's departure D8 is not in commit {d8!r}")
    P = json.loads((BULK / "plan.json").read_text())
    M = meta()
    done = {(r["product"], r["file"]) for r in records(BULK / "manifest.jsonl")}
    jobs = [(p, f) for p in ("RS", "RD") for f in P["products"][p]["files"] if (p, f) not in done]
    log(f"run: {len(jobs)} files to do, {len(done)} done before; D8 {d8}; check pass")
    stop = []

    def one(job):
        if stop:
            return
        p, rel = job
        sizes, md5 = M[p]
        want = [int(s) for s, r in P["products"][p]["star_region"].items() if r == region_of_file(rel)]
        try:
            t0 = time.time()
            loc = fetch_file(p, rel, sizes[rel], md5[rel])
            import pyarrow.parquet as pq
            t = pq.read_table(str(loc), filters=[("source_id", "in", want)])
            out, cols, n = write_extract(p, rel, t)
            rec = dict(product=p, file=rel, region=region_of_file(rel), bytes=sizes[rel], md5=md5[rel], md5_ok=True,
                       target_stars=len(want), rows=n, stars_found=len(set(t.column("source_id").to_pylist())),
                       extract=out.name, columns=cols, utc=utc(), wall_s=round(time.time() - t0, 1))
            with LOCK:
                with open(BULK / "manifest.jsonl", "a") as f:
                    f.write(json.dumps(rec) + "\n")
            loc.unlink()
            log(f"{p} {rel}: {len(want)} target stars, {rec['stars_found']} found, {n} rows, MD5 ok, deleted")
        except Stop as e:
            stop.append(str(e))
        except Exception as e:  # noqa: BLE001
            stop.append(f"unexpected error {e!r}"[:300])

    with ThreadPoolExecutor(max_workers=CONN) as ex:
        list(ex.map(one, jobs))
    if stop:
        raise Stop(stop[0])
    for leftover in (BULK / "cache").glob("*"):        # files cached for the check only (no remaining star)
        leftover.unlink()
    log("run: every planned file done; cache emptied")


def assemble():
    P = json.loads((BULK / "plan.json").read_text())
    man = records(BULK / "manifest.jsonl")
    have = {(r["product"], r["file"]) for r in man}
    miss = [(p, f) for p in P["products"] for f in P["products"][p]["files"] if (p, f) not in have]
    if miss:
        raise Stop(f"{len(miss)} planned file(s) not done (first {miss[0]})")
    ids, T = targets()
    head = None
    rows = {p: {} for p in PROD}
    for r in man:
        text = gzip.open(BULK / "extract" / r["extract"], "rt", newline="").read()
        rd = csv.reader(io.StringIO(text)); h = next(rd)
        if r["product"] == "RS":
            head = head or h
            if h != head:
                raise Stop(f"{r['extract']}: columns differ from the other SINGLE extracts")
        for row in rd:
            if row:
                rows[r["product"]].setdefault(int(row[h.index("source_id")]), []).append((h, row))
    RAW = RV / "raw"; RAW.mkdir(parents=True, exist_ok=True)
    recs = []
    for p in ("RS", "RD"):
        for k, sids in sorted(T[p].items()):
            out = RAW / f"{p}_{k:05d}.bulk.csv.gz"
            body = io.StringIO(); w = csv.writer(body)
            hh = None; n = 0; found = []
            for s in sids:
                for h, row in rows[p].get(int(s), []):
                    if hh is None:
                        hh = h; w.writerow(h)
                    if h != hh:
                        raise Stop(f"{p} batch {k}: columns differ between files")
                    w.writerow(row); n += 1
                if rows[p].get(int(s)):
                    found.append(int(s))
            text = (f"# DR4EA1 epoch-RV batch {p} {k} from ESA's bulk repository ({PROD[p]}); D-EA1-L15\n"
                    + body.getvalue()) if hh else ""
            raw = text.encode()
            with gzip.open(out, "wb") as g:
                g.write(raw)
            recs.append({"queue": p, "product": "EPOCH_PARAMETERS_RVS_" + ("SINGLE" if p == "RS" else "DOUBLE"),
                         "batch": k, "utc": utc(), "n_ids": len(sids),
                         "ids_sha256": hashlib.sha256(np.asarray(sids, np.int64).tobytes()).hexdigest(),
                         "ids": [int(s) for s in sids], "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                         "rows": n, "n_found": len(found), "missing": [int(s) for s in sids if int(s) not in found],
                         "wall_s": 0.0, "file": out.name, "gz_bytes": out.stat().st_size, "source": "bulk"})
    with open(RV / "manifest.jsonl", "a") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")
    man2 = records(RV / "manifest.jsonl")
    nb = (len(ids) + BATCH - 1) // BATCH
    complete = all((p, k) in {(r["queue"], r["batch"]) for r in man2} for p in PROD for k in range(nb))
    src = {}                                         # DR4RVV1 D8 item 1: the source of every star, by name
    for r in man2:
        if r["queue"] == "RS":
            for s in r["ids"]:
                src[int(s)] = (r["batch"], r.get("source", "datalink"))
    with open(RV / "star_source.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["source_id", "batch", "source"])
        for s in sorted(src):
            w.writerow([s, src[s][0], src[s][1]])
    rs_t = sum(r["n_ids"] for r in recs if r["queue"] == "RS")
    rs_m = sum(len(r["missing"]) for r in recs if r["queue"] == "RS")
    d9_ok = rs_m <= MISSING_MAX * rs_t
    if complete and d9_ok:
        (RV / "FETCH_STATE").write_text("DONE\n")
    elif complete:
        (RV / "FETCH_STATE").write_text(f"STOPPED: DR4RVV1 D9 item 4: {rs_m} of {rs_t} bulk-source stars have "
                                        f"no SINGLE row (more than 1 %); no bulk record used until a departure\n")
    res = dict(utc=utc(), batches_written=len(recs), complete=complete, rs_no_single_row=rs_m, d9_item4_ok=d9_ok,
               stars_by_source={k: sum(1 for v in src.values() if v[1] == k) for k in ("datalink", "bulk")},
               rs_found=sum(r["n_found"] for r in recs if r["queue"] == "RS"),
               rs_target=sum(r["n_ids"] for r in recs if r["queue"] == "RS"),
               rd_found=sum(r["n_found"] for r in recs if r["queue"] == "RD"))
    (BULK / "assemble.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res))
    return res


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    try:
        if cmd == "plan":
            plan()
        elif cmd == "check":
            r = check()
            if not r["pass"]:
                sys.exit(2)
        elif cmd == "run":
            run(sys.argv[sys.argv.index("--d8") + 1] if "--d8" in sys.argv else "")
        elif cmd == "check2-select":
            check2_select()
        elif cmd == "check2":
            r = check2()
            if r.get("pass") is False:
                sys.exit(2)
        elif cmd == "assemble":
            assemble()
        else:
            raise SystemExit(__doc__)
    except Stop as e:
        log(f"STOPPED: {e}")
        print(f"STOPPED: {e}")
        sys.exit(3)


if __name__ == "__main__":
    main()
