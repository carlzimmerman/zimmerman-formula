"""DR4EA1 epoch-RV fetch (owner decision 2026-12-05e "RV first", prep_2026/gaia_dr4_prep/
OWNER_DECISION_2026-12-05e_DR4EA1_EPOCH_RV_FIRST.md; GO 2026-12-05d, closure_2026_12_05/
OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md). DEPARTURES D-EA1-L13.

Stars: the registered-sample stars (the 14,832 components of the 7,416 pairs inside 250 pc) with
external_apparent_grvs <= 14 (sizing ea1rv_size.py: 10,535), in source_id order. DR4 computes epoch RVs only for those.
Products: EPOCH_PARAMETERS_RVS_SINGLE ("RS") and EPOCH_PARAMETERS_RVS_DOUBLE ("RD"), both requested for every batch (RS k,
then RD k).

Transport and failure rules: as phase A's ea1a_fetch.py. Anonymous HTTPS POST to the DataLink server, at most 2
connections (2 worker threads), at most 50 ids per request (ESA's anonymous cap), a generic client name; nothing else of
this lane uses DataLink while it runs (phase A is paused by its STOP_REQUEST file).
- A response is kept only when curl exits 0, HTTP 200, the body parses, and every returned source_id was requested.
- Ids with no RS record are re-requested once at the end (queue "RR"); RD ids with no record are final (most stars have
  no double-lined transit).
- An early connection reset with no byte: back-off 60 ... 1200 s (70 minutes), then a refusal stop.
- HTTP 429: back-off 60 / 180 / 420 / 900 s, then STOP.
- A login request or redirect (HTTP 401 / 403 / 30x, or an HTML login page): STOP at once.
- Other failures: 4 retries per batch with back-off, then STOP.
- STOP also on: free disk below 150 GB; the lane's 60 GB transfer ledger (shared with phase A); the file
  rv/STOP_REQUEST.

After a refusal stop this process does what phase A's watchdog does (owner decisions 2026-12-04, 2026-12-05,
2026-12-05c):
- It waits 1,800 s and resumes, at most 8 times in any 24 hours; at that cap it waits until the oldest resume is 24 hours
  old.
- If the same batch caused the previous refusal stop too, and something was delivered in the 4,200 s before this stop,
  it STOPS for the owner instead.
- The resume count is rebuilt from rv/fetch.log on start.
- Every other STOP ends the process with "STOPPED: ..." in rv/FETCH_STATE.

Reading: only each response's source_id column is parsed (to record which stars returned records and how many rows). No
RV value is parsed, printed or summarised. Raw responses are kept gzip-compressed and unread until DR4RVV1's converter is
committed (coordinating chat, origin 77cfaa3f9e).

    nohup caffeinate -i nice -n 10 python3 -B ea1rv_fetch.py run &
    python3 -B ea1rv_fetch.py status
Test overrides (stand-in service only): EA1RV_URL, EA1RV_DATA, EA1RV_IDS (a file of ids), EA1RV_STATUS, EA1RV_SCALE
(multiplies every wait), EA1RV_MIN_FREE_GB.
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import argparse, calendar, csv, gzip, hashlib, io, json, os, re, shutil, subprocess, threading, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
DATA = Path(os.environ.get("EA1RV_DATA", BASE / "rv"))
RAW = DATA / "raw"
MAN = DATA / "manifest.jsonl"
LEDGER = BASE / "transfer_ledger.json" if "EA1RV_DATA" not in os.environ else DATA / "transfer_ledger.json"
STATUS = Path(os.environ.get("EA1RV_STATUS", HERE / "rv_fetch_status.txt"))
URL = os.environ.get("EA1RV_URL", "https://gea.esac.esa.int/data-server/data")
UA = "datalink-epoch-client/1.0"
PRODUCTS = {"RS": "EPOCH_PARAMETERS_RVS_SINGLE", "RD": "EPOCH_PARAMETERS_RVS_DOUBLE"}
CAP_BYTES = 60e9
MIN_FREE = float(os.environ.get("EA1RV_MIN_FREE_GB", "150")) * 1e9
MAX_IDS = 50
SCALE = float(os.environ.get("EA1RV_SCALE", "1"))
WAIT_429 = tuple(w * SCALE for w in (60, 180, 420, 900))
WAIT_ERR = tuple(w * SCALE for w in (30, 120, 300, 600))
WAIT_REFUSED = tuple(w * SCALE for w in (60, 120, 240, 480, 900, 1200, 1200))
COOL = 1800 * SCALE
WINDOW = 4200 * SCALE
MAXDAY, DAY = 8, 86400 * SCALE
EXPECTED_STARS = 10535
LAST_OK = [0.0]
LOCK = threading.Lock()

sys.path.insert(0, str(HERE))
import ea1a_core as C                                    # noqa: E402  (ledger only)


def utc(t=None):
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))


class Stop(Exception):
    pass


class Refused(Stop):
    def __init__(self, msg, tok):
        super().__init__(msg); self.tok = tok


def stars():
    if "EA1RV_IDS" in os.environ:
        return [int(x) for x in Path(os.environ["EA1RV_IDS"]).read_text().split()]
    g = {}
    with open(BASE / "rv_sizing_grvs.csv") as fh:
        for r in csv.DictReader(fh):
            g[int(r["source_id"])] = float(r["external_apparent_grvs"]) if r["external_apparent_grvs"] else float("nan")
    cat = np.load(BASE / "samples_base.npz")["cat"].astype(np.int64)
    out = sorted(int(s) for s in cat if g.get(int(s), float("nan")) <= 14.0)
    if len(out) != EXPECTED_STARS:
        raise SystemExit(f"star list has {len(out)} ids, the sizing (ea1rv_size.json) has {EXPECTED_STARS}")
    return out


def free_bytes():
    return shutil.disk_usage(str(DATA)).free


def records():
    return [json.loads(x) for x in MAN.read_text().splitlines() if x.strip()] if MAN.exists() else []


def request(prod, ids, out_part):
    data = (f"RETRIEVAL_TYPE={PRODUCTS[prod]}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=ecsv&RELEASE=Gaia%20DR4&ID="
            + ",".join(str(int(i)) for i in ids))
    cmd = ["curl", "-sS", "-A", UA, "-X", "POST", "--data-binary", "@-", "-H",
           "Content-Type: application/x-www-form-urlencoded", "-o", str(out_part), "-w", "%{http_code} %{size_download}",
           "--max-time", "3600", "--connect-timeout", "60", URL]
    t0 = time.time()
    p = subprocess.run(cmd, input=data.encode(), capture_output=True)
    wall = time.time() - t0
    try:
        code, size = p.stdout.decode().split(); code, size = int(code), int(float(size))
    except Exception:  # noqa: BLE001
        code, size = 0, 0
    return code, size, wall, p.returncode, p.stderr.decode()[-300:]


def looks_like_login(path):
    try:
        head = open(path, "rb").read(2048).lower()
    except OSError:
        return False
    return b"<html" in head and (b"login" in head or b"sign in" in head or b"password" in head)


def source_ids(body):
    """Rows per source_id from an ECSV / CSV body, reading the source_id column ONLY. An empty body = no rows."""
    text = body.decode("utf-8", "replace")
    if not text.strip():
        return {}
    lines = [ln for ln in io.StringIO(text) if not ln.startswith("#")]
    if not lines:
        return {}
    rd = csv.reader(lines)
    head = next(rd)
    if "source_id" not in head:
        raise ValueError(f"no source_id column (first columns {head[:4]})")
    i = head.index("source_id")
    n = {}
    for row in rd:
        if row:
            s = int(row[i]); n[s] = n.get(s, 0) + 1
    return n


def do_batch(prod, k, ids, log, qname=None):
    """prod: the product key (RS / RD); qname: the queue name for files and records (RR for the RS retry)."""
    qname = qname or prod
    RAW.mkdir(parents=True, exist_ok=True)
    part = RAW / f"{qname}_{k:05d}.{os.getpid()}.{threading.get_ident()}.part"   # unique: an orphan curl of a killed
                                                                         # process never shares a file with this one
    final = RAW / f"{qname}_{k:05d}.ecsv.gz"
    n429 = nerr = nref = 0
    tok = f"{qname} batch {k}"
    while True:
        if (DATA / "STOP_REQUEST").exists():
            raise Stop("STOP_REQUEST file present")
        if free_bytes() < MIN_FREE:
            raise Stop(f"free disk {free_bytes() / 1e9:.1f} GB < {MIN_FREE / 1e9:.0f} GB")
        with LOCK:
            L = json.loads(LEDGER.read_text()) if LEDGER.exists() else {"bulk_bytes": 0, "datalink_bytes": 0}
        if L.get("datalink_bytes", 0) + L.get("bulk_bytes", 0) > CAP_BYTES - 50e6:
            raise Stop("transfer cap reached (60 GB, shared with phase A)")
        code, size, wall, rc, err = request(prod, ids, part)
        with LOCK:
            C.ledger_update(LEDGER, "datalink_bytes", size)
        if code == 0 and size == 0 and wall < 60 and rc in (52, 56):
            if nref >= len(WAIT_REFUSED):
                raise Refused(f"DataLink refused the connection (reset before any byte) for {sum(WAIT_REFUSED):.0f} s "
                              f"({tok})", tok)
            log(f"{tok}: refused (reset after {wall:.0f} s, no byte); back-off {WAIT_REFUSED[nref]:.0f} s")
            time.sleep(WAIT_REFUSED[nref]); nref += 1
            continue
        if code == 429:
            if n429 >= len(WAIT_429):
                raise Stop(f"HTTP 429 persisted over {sum(WAIT_429):.0f} s of back-off ({tok})")
            log(f"{tok}: HTTP 429; back-off {WAIT_429[n429]:.0f} s"); time.sleep(WAIT_429[n429]); n429 += 1
            continue
        if code in (401, 403, 301, 302, 303, 307) or (code == 200 and looks_like_login(part)):
            raise Stop(f"DataLink asked for a login or redirected (HTTP {code}); the owner's login is not used")
        if rc == 0 and code == 200:
            body = part.read_bytes()
            try:
                got = source_ids(body); perr = None
            except Exception as e:  # noqa: BLE001
                got = None; perr = f"parse error {e!r}"[:200]
            if got is not None:
                extra = sorted(set(got) - set(int(i) for i in ids))
                if not extra:
                    tmp = f"{final}.{os.getpid()}.tmp"
                    with gzip.open(tmp, "wb", compresslevel=6) as g:
                        g.write(body)
                    os.replace(tmp, final)
                    part.unlink()
                    LAST_OK[0] = time.time()
                    missing = [int(i) for i in ids if int(i) not in got]
                    return {"queue": qname, "product": PRODUCTS[prod], "batch": k, "utc": utc(), "n_ids": len(ids),
                            "ids_sha256": hashlib.sha256(np.asarray(ids, np.int64).tobytes()).hexdigest(),
                            "ids": [int(i) for i in ids], "bytes": len(body),
                            "sha256": hashlib.sha256(body).hexdigest(), "rows": int(sum(got.values())),
                            "n_found": len(got), "missing": missing, "wall_s": round(wall, 1), "file": final.name,
                            "gz_bytes": final.stat().st_size}
                perr = f"returned ids not requested: {extra[:5]}"
            err = perr
        if nerr >= len(WAIT_ERR):
            raise Stop(f"{tok} failed {nerr + 1} times (last: HTTP {code}, curl exit {rc}, {str(err).strip()[:200]})")
        log(f"{tok}: failed (HTTP {code}, curl exit {rc}, {size} bytes, {wall:.0f} s, {str(err).strip()[:160]}); "
            f"retry in {WAIT_ERR[nerr]:.0f} s")
        time.sleep(WAIT_ERR[nerr]); nerr += 1


def write_status(state, recs, planned):
    by = {}
    for r in recs:
        q = by.setdefault(r["queue"], {"batches": 0, "stars": 0, "found": 0, "bytes": 0})
        q["batches"] += 1; q["stars"] += r["n_ids"]; q["found"] += r["n_found"]; q["bytes"] += r["bytes"]
    lines = [f"DR4EA1 epoch-RV fetch status, {utc()}", f"PID {os.getpid()}", f"state {state}",
             f"planned stars {planned}; requests planned {2 * ((planned + MAX_IDS - 1) // MAX_IDS)} (RS + RD)",
             f"per product (batches / stars requested / stars with records / bytes): {json.dumps(by)}",
             f"free disk {free_bytes() / 1e9:.0f} GB (stop below {MIN_FREE / 1e9:.0f} GB)",
             "RV values: not read (DR4RVV1 order: converter committed first)"]
    with LOCK:                                           # two workers committing at once must not share a tmp file
        tmp = STATUS.with_suffix(f".{threading.get_ident()}.tmp")
        tmp.write_text("\n".join(lines) + "\n"); os.replace(tmp, STATUS)


def set_state(s):
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "FETCH_STATE").write_text(s + "\n")


def run_once(ids_all, batch, conn, log):
    """One pass over the job list. Returns None when every job is done, else raises Stop / Refused."""
    recs = records()
    done = {(r["queue"], r["batch"]) for r in recs}
    nb = (len(ids_all) + batch - 1) // batch
    jobs = [(p, k) for k in range(nb) for p in ("RS", "RD") if (p, k) not in done]
    st = {"i": 0}; stop = [None]; jl = threading.Lock()

    def commit(rec):
        with LOCK:
            with open(MAN, "a") as f:
                f.write(json.dumps(rec) + "\n")
            recs_now = records()            # read under the lock, never during the other worker's append
        log(f"{rec['queue']} {rec['batch']}: {rec['n_ids']} ids, {rec['n_found']} with records, {rec['rows']} rows, "
            f"{rec['bytes'] / 1e6:.2f} MB, {rec['wall_s']:.0f} s")
        write_status("RUNNING", recs_now, len(ids_all))

    def worker():
        while stop[0] is None:
            with jl:
                if st["i"] >= len(jobs):
                    return
                p, k = jobs[st["i"]]; st["i"] += 1
            try:
                commit(do_batch(p, k, ids_all[k * batch:(k + 1) * batch], log))
            except Stop as e:
                with jl:
                    if stop[0] is None:
                        stop[0] = e
                return
            except Exception as e:  # noqa: BLE001
                with jl:
                    if stop[0] is None:
                        stop[0] = Stop(f"unexpected error {e!r}"[:300])
                return

    th = [threading.Thread(target=worker, daemon=True) for _ in range(conn)]
    for t in th:
        t.start(); time.sleep(5 * min(SCALE, 1))
    for t in th:
        t.join()
    if stop[0] is not None:
        raise stop[0]
    # RS ids with no record: one retry each (queue RR), then final
    recs = records()
    rs_missing = sorted(set(i for r in recs if r["queue"] == "RS" for i in r["missing"]))
    retried = set(i for r in recs if r["queue"] == "RR" for i in r["ids"])
    todo = [i for i in rs_missing if i not in retried]
    k0 = 1 + max([r["batch"] for r in recs if r["queue"] == "RR"], default=-1)
    for j, k in enumerate(range(0, len(todo), batch)):
        commit(do_batch("RS", k0 + j, todo[k:k + batch], log, qname="RR"))
    return None


def run(batch, conn):
    assert batch <= MAX_IDS and conn <= 2
    DATA.mkdir(parents=True, exist_ok=True)
    logf = open(DATA / "fetch.log", "a")

    def log(s):
        with LOCK:
            logf.write(f"{utc()} {s}\n"); logf.flush()

    ids_all = stars()
    resumes, last_tok = [], None                         # rebuilt from the log (resume times, last refusal batch)
    for ln in (DATA / "fetch.log").read_text().splitlines():
        m = re.match(r"(\S+) RESUME \d+ in 24 h after: .*\((RS|RD|RR) batch (\d+)\)", ln)
        if m:
            resumes.append(calendar.timegm(time.strptime(m.group(1), "%Y-%m-%dT%H:%M:%SZ")))
            last_tok = f"{m.group(2)} batch {m.group(3)}"
    log(f"start pid {os.getpid()}; {len(ids_all)} stars, batch {batch}, connections {conn}; {len(records())} records "
        f"before; from the log: {len([t for t in resumes if time.time() - t < DAY])} resumes in 24 h, last refusal batch "
        f"'{last_tok}'")
    set_state("RUNNING"); write_status("RUNNING", records(), len(ids_all))
    while True:
        try:
            run_once(ids_all, batch, conn, log)
            note = "DONE"; break
        except Refused as e:
            t_stop = time.time()
            if last_tok == e.tok and t_stop - LAST_OK[0] < WINDOW:
                note = (f"STOPPED: the same batch ({e.tok}) caused two refusal stops in a row while other requests were "
                        f"delivered ({t_stop - LAST_OK[0]:.0f} s before the stop); {e}")
                break
            resumes = [t for t in resumes if time.time() - t < DAY]
            if len(resumes) >= MAXDAY:
                free_at = sorted(resumes)[len(resumes) - MAXDAY] + DAY
                log(f"refusal stop ({e}); {len(resumes)} resumes in the last 24 h (cap {MAXDAY}): waiting until "
                    f"{utc(free_at)}, then the usual cool-down")
                set_state(f"WAITING: 24 h cap, until {utc(free_at)}"); write_status("WAITING (24 h cap)", records(),
                                                                                    len(ids_all))
                while time.time() < free_at:
                    if (DATA / "STOP_REQUEST").exists():
                        break
                    time.sleep(max(0.05, min(300 * SCALE, free_at - time.time())))
            if (DATA / "STOP_REQUEST").exists():
                note = "STOPPED: STOP_REQUEST file present"; break
            log(f"refusal stop ({e}); resume after a {COOL:.0f} s cool-down")
            set_state(f"WAITING: cool-down after a refusal stop ({e.tok})")
            write_status("WAITING (cool-down)", records(), len(ids_all))
            t_end = time.time() + COOL
            while time.time() < t_end and not (DATA / "STOP_REQUEST").exists():
                time.sleep(max(0.05, min(60 * SCALE, t_end - time.time())))
            if (DATA / "STOP_REQUEST").exists():
                note = "STOPPED: STOP_REQUEST file present"; break
            resumes = [t for t in resumes if time.time() - t < DAY] + [time.time()]
            last_tok = e.tok
            log(f"RESUME {len(resumes)} in 24 h after: {e}")
            set_state("RUNNING")
        except Stop as e:
            note = f"STOPPED: {e}"; break
    set_state(note); write_status(note, records(), len(ids_all)); log(note)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("run", "status"))
    ap.add_argument("--batch", type=int, default=50)
    ap.add_argument("--conn", type=int, default=2)
    a = ap.parse_args()
    if a.cmd == "run":
        run(a.batch, a.conn)
    else:
        print(STATUS.read_text() if STATUS.exists() else "no status")


if __name__ == "__main__":
    main()
