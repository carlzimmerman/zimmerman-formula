"""DR4EA1 phase A fetch (S4): DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA, ECSV) for the phase A stars.

Order (lead's priority rule; the frozen criteria fix the sets, not the order):
  K0  the first 20 stars of the field fetch order (fetched first so the K checks can run on field stars early; they
      belong to the field sample anyway, so the set is unchanged)
  A1  the 14,832 catalogue components (sorted by source_id)
  A2  the positive controls in their capped random order (waits for samples_controls.npz)
  A3  the 20,000 field stars (owner decision 2026-12-03f; was 200,000) in the frozen seed's permutation order
A star already delivered in an earlier queue is not requested again.

Transport: anonymous HTTPS POST to gea.esac.esa.int/data-server/data, at most 2 connections (2 worker threads, one curl
process each), a generic client name, at most 50 ids per request (ESA's anonymous DataLink quota). Each response is
written to a .part file, gzip-compressed, hashed, parsed; a batch is done only when curl exits 0, HTTP 200, the body
parses, and every returned source_id was requested; ids missing from a response are re-requested once in a later
batch ('R' queue) and then recorded as without epoch data. HTTP 429: back-off 60 / 180 / 420 / 900 s (30 minutes in
all), then STOP. An early connection reset with no byte (the service refusing a further concurrent request): back-off
60 ... 1200 s (about 70 minutes in all), then STOP (DEPARTURES D-EA1-04). A login request (HTTP 401 / 403, or an HTML login page) STOPS at once. Other failures: up to 4 retries
per batch with back-off, then STOP. STOP also when the transfer ledger (DataLink + bulk) would pass CAP_BYTES (100 GB), when free disk
falls below MIN_FREE (25 GB), or when the file STOP_REQUEST exists in the data directory. Resumable: manifest.jsonl.

SPLIT (owner decision 2026-12-04 "Split batch 176", DEPARTURES D-EA1-L10): the batches listed in SPLIT only (phase A's A1
176) are requested in groups of 5 ids; a group still refused after the full refusal back-off is requested one star at a
time; a star refused on its own is recorded as without epoch data (`missing`, `refused_alone`) and not re-requested (no
queue R retry). A group or star counts as refused on its own only if another request of ours was delivered during its
back-off; otherwise the usual refusal STOP. Every other rule above applies to each split request unchanged. Split records
carry `split` (the request's size); their (queue, batch) does not mark the batch done, the ids they cover do.

    nohup caffeinate -i nice -n 10 python3 -B ea1a_fetch.py run [--batch 25] [--conn 2] &
    python3 -B ea1a_fetch.py status
"""
import sys
sys.dont_write_bytecode = True
import argparse, gzip, hashlib, json, os, shutil, subprocess, threading, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
RAW = DATA / "raw"
MAN = DATA / "manifest.jsonl"
LEDGER = DATA / "transfer_ledger.json"
STATUS = HERE / "fetch_status.txt"
URL = "https://gea.esac.esa.int/data-server/data"
UA = "datalink-epoch-client/1.0"
CAP_BYTES = 100e9                                       # owner 2026-12-07 (D-EA1-L17); was 60e9, then 90 GB for the RV bulk route
MIN_FREE = 25e9                                         # Carl's decision 2026-12-25 (D-EA1-L18); was 150e9
MAX_IDS = 50
WAIT_429 = (60, 180, 420, 900)
WAIT_ERR = (30, 120, 300, 600)
WAIT_REFUSED = (60, 120, 240, 480, 900, 1200, 1200)      # about 70 minutes in all, then STOP
SPLIT = {("A1", 176): "OWNER_DECISION_2026-12-04_DR4EA1_SPLIT_BATCH_176.md"}    # D-EA1-L10; phase B queues never match
SPLIT_SIZE = 5
LAST_OK = [0.0]                                          # time of the last delivered request (any worker)

sys.path.insert(0, str(HERE))
import ea1a_core as C                                    # noqa: E402

LOCK = threading.Lock()


def utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def free_bytes():
    return shutil.disk_usage(str(DATA)).free


def ledger():
    if LEDGER.exists():
        return json.loads(LEDGER.read_text())
    return {"bulk_bytes": 0, "datalink_bytes": 0, "events": []}


def ledger_add_datalink(n):
    with LOCK:
        C.ledger_update(LEDGER, "datalink_bytes", n)


def done_records():
    recs = []
    if MAN.exists():
        for line in MAN.read_text().splitlines():
            if line.strip():
                recs.append(json.loads(line))
    return recs


class Stop(Exception):
    pass


class Refused(Stop):
    """the refusal STOP (a Stop: every caller outside do_split treats it exactly as before)"""


def queues():
    B = np.load(DATA / "samples_base.npz")
    q = [("K0", B["field_order"][:20]), ("A1", B["cat"])]
    cp = DATA / "samples_controls.npz"
    q.append(("A2", np.load(cp)["ctrl_order"] if cp.exists() else None))
    q.append(("A3", B["field_order"]))
    return q


def request(ids, out_part, log):
    """One POST via curl. Returns (http_code, bytes, wall_s, curl_exit, stderr)."""
    data = ("RETRIEVAL_TYPE=EPOCH_ASTROMETRY&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=ecsv&RELEASE=Gaia%20DR4&ID="
            + ",".join(str(int(i)) for i in ids))
    cmd = ["curl", "-sS", "-A", UA, "-X", "POST", "--data-binary", "@-", "-H",
           "Content-Type: application/x-www-form-urlencoded", "-o", str(out_part), "-w", "%{http_code} %{size_download}",
           "--max-time", "7200", "--connect-timeout", "60", URL]
    t0 = time.time()
    p = subprocess.run(cmd, input=data.encode(), capture_output=True)
    wall = time.time() - t0
    try:
        code, size = p.stdout.decode().split()
        code, size = int(code), int(float(size))
    except Exception:  # noqa: BLE001
        code, size = 0, 0
    return code, size, wall, p.returncode, p.stderr.decode()[-300:]


def looks_like_login(path):
    try:
        head = open(path, "rb").read(2048).lower()
    except OSError:
        return False
    return b"<html" in head and (b"login" in head or b"sign in" in head or b"password" in head)


def do_batch(qname, k, ids, log, tag=""):
    RAW.mkdir(parents=True, exist_ok=True)
    part = RAW / f"{qname}_{k:05d}{tag}.ecsv.part"
    final = RAW / f"{qname}_{k:05d}{tag}.ecsv.gz"
    n429 = nerr = nref = 0
    while True:
        if (DATA / "STOP_REQUEST").exists():
            raise Stop("STOP_REQUEST file present")
        if free_bytes() < MIN_FREE:
            raise Stop(f"free disk {free_bytes() / 1e9:.1f} GB < {MIN_FREE / 1e9:.0f} GB")
        L = ledger()
        if L["datalink_bytes"] + L["bulk_bytes"] > CAP_BYTES - 50e6:
            raise Stop(f"transfer cap: {(L['datalink_bytes'] + L['bulk_bytes']) / 1e9:.2f} GB of {CAP_BYTES / 1e9:.0f} GB used")
        code, size, wall, rc, err = request(ids, part, log)
        ledger_add_datalink(size)
        if code == 0 and size == 0 and wall < 60 and rc in (52, 56):
            # an early connection reset with no byte: the service refusing a further concurrent request (seen while
            # another request from this machine was being served); DEPARTURES D-EA1-04
            if nref >= len(WAIT_REFUSED):
                raise Refused(f"DataLink refused the connection (reset before any byte) for {sum(WAIT_REFUSED)} s "
                              f"({qname} batch {k})")
            log(f"{qname} {k}{tag}: refused (reset after {wall:.0f} s, no byte); back-off {WAIT_REFUSED[nref]} s")
            time.sleep(WAIT_REFUSED[nref]); nref += 1
            continue
        if code == 429:
            if n429 >= len(WAIT_429):
                raise Stop(f"HTTP 429 persisted over {sum(WAIT_429)} s of back-off ({qname} batch {k})")
            log(f"{qname} {k}: HTTP 429; back-off {WAIT_429[n429]} s"); time.sleep(WAIT_429[n429]); n429 += 1
            continue
        if code in (401, 403) or (code == 200 and looks_like_login(part)) or (code in (301, 302, 303, 307)):
            raise Stop(f"DataLink asked for a login or redirected (HTTP {code}); no session handles the owner's login")
        if rc == 0 and code == 200:
            body = part.read_bytes()
            sha = hashlib.sha256(body).hexdigest()
            try:
                P = C.parse_ecsv(body.decode("utf-8", "replace"))
            except Exception as e:  # noqa: BLE001
                P = None; err = f"parse error {e!r}"[:300]
            if P is not None:
                got = np.array(sorted(P), dtype=np.int64)
                extra = np.setdiff1d(got, ids)
                if len(extra) == 0:
                    with gzip.open(str(final) + ".tmp", "wb", compresslevel=6) as g:
                        g.write(body)
                    os.replace(str(final) + ".tmp", final)
                    part.unlink()
                    rows = sum(int(v["n_rows"]) for v in P.values())
                    missing = np.setdiff1d(np.asarray(ids, np.int64), got)
                    LAST_OK[0] = time.time()
                    return {"queue": qname, "batch": k, "utc": utc(), "n_ids": int(len(ids)),
                            "ids_sha256": hashlib.sha256(np.asarray(ids, np.int64).tobytes()).hexdigest(),
                            "ids": [int(i) for i in ids], "bytes": int(len(body)), "sha256": sha, "rows": rows,
                            "n_found": int(len(got)), "missing": [int(i) for i in missing], "wall_s": round(wall, 1),
                            "file": final.name, "gz_bytes": int(final.stat().st_size)}
                err = f"returned ids not requested: {extra[:5].tolist()}"
            else:
                err = err
        if nerr >= len(WAIT_ERR):
            raise Stop(f"{qname} batch {k} failed {nerr + 1} times (last: HTTP {code}, curl exit {rc}, {err.strip()[:200]})")
        log(f"{qname} {k}: failed (HTTP {code}, curl exit {rc}, {size} bytes, {wall:.0f} s, {err.strip()[:160]}); "
            f"retry in {WAIT_ERR[nerr]} s")
        time.sleep(WAIT_ERR[nerr]); nerr += 1


def do_split(qname, k, ids, log, commit):
    """SPLIT (D-EA1-L10): the batch's remaining ids in groups of SPLIT_SIZE; a group still refused, one star at a time; a
    star still refused on its own is recorded as without epoch data. Each record is committed as it lands (resumable)."""
    decision = SPLIT[(qname, k)]

    def one(sub):
        t0 = time.time()
        try:
            r = do_batch(qname, k, np.asarray(sub, np.int64), log, tag=f"_n{len(sub)}_{int(sub[0])}")
        except Refused as e:
            if LAST_OK[0] <= t0:                          # nothing of ours was delivered meanwhile: the service, not this request
                raise Refused(f"{e}; split request of {len(sub)} id(s), nothing else delivered during its back-off")
            return None, time.time() - t0
        r["split"] = len(sub); r["split_decision"] = decision
        return r, 0.0

    ids = [int(i) for i in ids]
    log(f"{qname} {k}: SPLIT ({decision}): {len(ids)} ids in groups of {SPLIT_SIZE}")
    for g in range(0, len(ids), SPLIT_SIZE):
        sub = ids[g:g + SPLIT_SIZE]
        r, _ = one(sub)
        if r is not None:
            commit(r); continue
        log(f"{qname} {k}: group of {len(sub)} from {sub[0]} refused while others were delivered; one star at a time")
        for sid in sub:
            r, wall = one([sid])
            if r is None:
                r = {"queue": qname, "batch": k, "utc": utc(), "n_ids": 1,
                     "ids_sha256": hashlib.sha256(np.asarray([sid], np.int64).tobytes()).hexdigest(), "ids": [sid],
                     "bytes": 0, "sha256": None, "rows": 0, "n_found": 0, "missing": [sid], "wall_s": round(wall, 1),
                     "file": None, "gz_bytes": 0, "split": 1, "split_decision": decision, "refused_alone": True}
                log(f"{qname} {k}: star {sid} refused on its own while others were delivered; recorded as without epoch data")
            commit(r)


def write_status(pid, recs, t_start, n_total_planned, note=""):
    by_q = {}
    for r in recs:
        q = by_q.setdefault(r["queue"], {"batches": 0, "stars": 0, "bytes": 0})
        q["batches"] += 1; q["stars"] += r["n_ids"]; q["bytes"] += r["bytes"]
    L = ledger()
    recent = [r for r in recs if r.get("_session") == t_start]
    rate = None; eta = None
    if recent:
        el = time.time() - t_start
        stars = sum(r["n_ids"] for r in recent)
        rate = stars / el * 3600
        left = max(0, n_total_planned - sum(r["n_ids"] for r in recs))
        eta = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(time.time() + left / max(rate, 1e-9) * 3600))
        bps = sum(r["bytes"] for r in recent) / max(stars, 1)
    lines = [f"DR4EA1 phase A fetch status, {utc()}", f"PID {pid}", f"state {note or 'RUNNING'}",
             f"per queue (batches / stars / bytes): {json.dumps(by_q)}",
             f"transfer ledger: DataLink {L['datalink_bytes'] / 1e9:.3f} GB, bulk {L['bulk_bytes'] / 1e9:.3f} GB, cap {CAP_BYTES / 1e9:.0f} GB",
             f"free disk {free_bytes() / 1e9:.0f} GB (stop below {MIN_FREE / 1e9:.0f} GB); data kept {dir_bytes(DATA) / 1e9:.2f} GB"]
    if rate:
        lines.append(f"rate this session {rate:.0f} stars/h; planned stars {n_total_planned:,}; projected finish {eta}; "
                     f"projected DataLink GB for all planned stars {bps * n_total_planned / 1e9:.1f}")
    with LOCK:                       # D-EA1-L14: two workers committing at once must not share one tmp file
        tmp = STATUS.with_suffix(f".{threading.get_ident()}.tmp")
        tmp.write_text("\n".join(lines) + "\n"); os.replace(tmp, STATUS)


def dir_bytes(p):
    """D-EA1-L14: a file another worker renames or deletes during the walk (.part, .tmp) is skipped, not an error."""
    n = 0
    for f in Path(p).rglob("*"):
        try:
            if f.is_file():
                n += f.stat().st_size
        except FileNotFoundError:
            pass
    return n


def run(batch, conn):
    assert batch <= MAX_IDS and conn <= 2
    DATA.mkdir(parents=True, exist_ok=True)
    logf = open(DATA / "fetch.log", "a")
    def log(s):
        with LOCK:
            logf.write(f"{utc()} {s}\n"); logf.flush()
    pid = os.getpid()
    t_start = time.time()
    recs = done_records()
    have = set()
    for r in recs:
        have.update(set(r["ids"]) - set(r["missing"]))
    missing_once = set()
    for r in recs:
        if r["queue"] != "R":
            missing_once.update(r["missing"])
    retried = set()
    for r in recs:
        if r["queue"] == "R":
            retried.update(r["ids"])
    done_keys = {(r["queue"], r["batch"]) for r in recs if "split" not in r}      # a split batch is done by its ids
    refused_alone = {i for r in recs if r.get("refused_alone") for i in r["ids"]}
    log(f"start pid {pid}; {len(recs)} batches done before; batch {batch}; connections {conn}")
    stop_reason = [None]
    jobs_lock = threading.Lock()

    delivered = set(have)                                   # ids delivered (found) so far, all queues

    def batches_of(name, ids):
        out = []
        for k in range((len(ids) + batch - 1) // batch):
            if (name, k) in done_keys:
                continue
            out.append((name, k, [int(i) for i in ids[k * batch:(k + 1) * batch]]))
        return out

    def plan_jobs():
        jobs, planned = [], 0
        for name, ids in queues():
            if ids is None:
                jobs.append((name, None, None)); planned += 20_000; continue
            planned += len(ids)
            jobs += batches_of(name, ids)
        return jobs, planned

    jobs, planned = plan_jobs()
    state = {"i": 0, "jobs": jobs}

    def controls_ready():
        cp = DATA / "samples_controls.npz"
        if not cp.exists() and (DATA / "nss_p1p2.npz").exists():
            try:                                            # the controls list is built as soon as the NSS ids exist
                import ea1a_samples
                ea1a_samples.controls()
                log("built samples_controls.npz from nss_p1p2.npz")
            except Exception as e:  # noqa: BLE001
                log(f"controls build failed: {e!r}"[:300])
        return cp.exists()

    def next_job():
        with jobs_lock:
            while state["i"] < len(state["jobs"]):
                j = state["jobs"][state["i"]]
                if j[1] is None:                          # A2 placeholder: controls list not ready yet
                    if not controls_ready():
                        return ("WAIT", None, None)
                    ids = np.load(DATA / "samples_controls.npz")["ctrl_order"]
                    state["jobs"][state["i"]:state["i"] + 1] = batches_of("A2", ids)
                    continue
                state["i"] += 1
                with LOCK:
                    chunk = [i for i in j[2] if i not in delivered and i not in refused_alone]
                if not chunk:
                    continue
                return (j[0], j[1], chunk)
            return None

    def worker():
        while stop_reason[0] is None:
            j = next_job()
            if j is None:
                return
            if j[0] == "WAIT":
                time.sleep(60); continue
            name, k, ids = j
            try:
                if (name, k) in SPLIT:
                    do_split(name, k, ids, log, commit)
                else:
                    commit(do_batch(name, k, np.asarray(ids, np.int64), log))
            except Stop as e:
                stop_reason[0] = str(e); log(f"STOP: {e}"); return
            except Exception as e:  # noqa: BLE001
                stop_reason[0] = f"unexpected error {e!r}"[:300]; log(f"STOP: {stop_reason[0]}"); return

    def commit(rec):
        rec["_session"] = t_start
        with LOCK:
            with open(MAN, "a") as f:
                f.write(json.dumps(rec) + "\n")
            delivered.update(set(rec["ids"]) - set(rec["missing"]))
            if rec.get("refused_alone"):
                refused_alone.update(rec["ids"])
            recs_now = done_records()        # D-EA1-L14: read under the lock, never during the other worker's append
        name, k = rec["queue"], rec["batch"]
        sp = f" (split {rec['split']})" if "split" in rec else ""
        log(f"{name} {k}:{rec['n_ids']} ids, {rec['n_found']} found, {rec['rows']} rows, {rec['bytes'] / 1e6:.2f} MB, "
            f"{rec['wall_s']:.0f} s{sp}")
        write_status(pid, recs_now, t_start, planned)

    th = [threading.Thread(target=worker, daemon=True) for _ in range(conn)]
    for t in th:
        t.start(); time.sleep(5)
    for t in th:
        t.join()
    recs = done_records()
    # missing ids: one retry each (queue R), then final
    if stop_reason[0] is None:
        refused_alone = {i for r in recs if r.get("refused_alone") for i in r["ids"]}     # SPLIT: never re-requested
        miss = (sorted(set().union(*[set(r["missing"]) for r in recs if r["queue"] != "R"]) - retried - refused_alone)
                if recs else [])
        k0 = 1 + max([r["batch"] for r in recs if r["queue"] == "R"], default=-1)
        for j, k in enumerate(range(0, len(miss), batch)):
            try:
                rec = do_batch("R", k0 + j, np.asarray(miss[k:k + batch], np.int64), log)
            except Stop as e:
                stop_reason[0] = str(e); break
            rec["_session"] = t_start
            with open(MAN, "a") as f:
                f.write(json.dumps(rec) + "\n")
    note = "DONE" if stop_reason[0] is None else f"STOPPED: {stop_reason[0]}"
    write_status(pid, done_records(), t_start, planned, note)
    (DATA / "FETCH_STATE").write_text(note + "\n")
    log(note)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("run", "status"))
    ap.add_argument("--batch", type=int, default=25)
    ap.add_argument("--conn", type=int, default=2)
    a = ap.parse_args()
    if a.cmd == "run":
        (DATA / "FETCH_STATE").write_text("RUNNING\n")
        run(a.batch, a.conn)
    else:
        print(STATUS.read_text() if STATUS.exists() else "no status")


if __name__ == "__main__":
    main()
