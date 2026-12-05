"""Stand-in tests for ea1rv_fetch.py (DEPARTURES D-EA1-L13). A local HTTP service plays DataLink with SYNTHETIC rows
(random numbers, no Gaia data); scratch directories only; no network beyond 127.0.0.1. Waits are scaled by EA1RV_SCALE.

    python3 -I -B test_ea1rv_fetch.py <scratch dir>
"""
import json, os, random, signal, socket, subprocess, sys, threading, time, urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
FETCH = Path(os.environ.get("EA1RV_TEST_FETCH", HERE / "ea1rv_fetch.py"))   # a mutant copy for the twin runs
T = Path(sys.argv[1]).resolve()
SCALE = 0.002                      # ladder 8.4 s, cool-down 3.6 s, window 8.4 s, day 172.8 s
PLAN = {}
REQ = []
INFL = {"now": 0, "max": 0}
LK = threading.Lock()


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def do_POST(self):
        n = int(self.headers.get("Content-Length", 0))
        q = urllib.parse.parse_qs(self.rfile.read(n).decode())
        prod = q["RETRIEVAL_TYPE"][0]; ids = [int(x) for x in q["ID"][0].split(",")]
        p = dict(PLAN)
        refuse = time.time() < p.get("refuse_until", 0) or (
            prod.endswith("SINGLE") and p.get("refuse_rs_with") in ids)
        with LK:
            INFL["now"] += 1; INFL["max"] = max(INFL["max"], INFL["now"])
            REQ.append(dict(t=time.time(), prod=prod, n=len(ids), first=ids[0], refused=refuse))
        try:
            if refuse:
                self.connection.shutdown(socket.SHUT_RDWR); self.close_connection = True; return
            time.sleep(p.get("delay", 0))
            mode = p.get("mode", "ok")
            if mode == "login":
                self.send_response(302); self.send_header("Location", "/login"); self.end_headers(); return
            if mode == "429":
                self.send_response(429); self.end_headers(); return
            rng = random.Random(ids[0])
            rows = []
            for s in ids:
                k = (0 if s in p.get("no_rs", []) else 3) if prod.endswith("SINGLE") else (2 if s in p.get("sb2", []) else 0)
                rows += [f"{s},{s * 10 + j},{rng.gauss(0, 5):.3f}" for j in range(k)]
            if mode == "extra":
                rows.append(f"{ids[-1] + 1},1,0.0")
            body = ("# %ECSV 1.0\n# ---\n# datatype:\n# - {name: source_id, datatype: int64}\n"
                    "# - {name: transit_id, datatype: int64}\n# - {name: synthetic, datatype: float64}\n"
                    "source_id,transit_id,synthetic\n" + "".join(r + "\n" for r in rows)).encode()
            self.send_response(200); self.send_header("Content-Type", "text/plain")
            self.send_header("Content-Length", str(len(body))); self.end_headers(); self.wfile.write(body)
        finally:
            with LK:
                INFL["now"] -= 1


srv = ThreadingHTTPServer(("127.0.0.1", 0), H)
threading.Thread(target=srv.serve_forever, daemon=True).start()
URL = f"http://127.0.0.1:{srv.server_address[1]}/data"
passed = failed = 0


def check(name, ok, d=None):
    global passed, failed
    if ok:
        passed += 1; print(f"  PASS {name}")
    else:
        failed += 1; print(f"  FAIL {name}")
        if d is not None and (d / "fetch.log").exists():
            print("      " + "\n      ".join((d / "fetch.log").read_text().splitlines()[-12:]))


def setup(name, n_ids, seed_log=""):
    d = T / name
    if d.exists():
        for f in sorted(d.rglob("*"), reverse=True):
            f.unlink() if f.is_file() else f.rmdir()
    d.mkdir(parents=True)
    ids = list(range(5_000_000_000_000_001, 5_000_000_000_000_001 + 7 * n_ids, 7))
    (d / "ids.txt").write_text("\n".join(map(str, ids)) + "\n")
    (d / "fetch.log").write_text(seed_log)
    return d, ids


def run(d, extra_env=None, timeout=300, background=False):
    env = dict(os.environ, EA1RV_URL=URL, EA1RV_DATA=str(d), EA1RV_IDS=str(d / "ids.txt"),
               EA1RV_STATUS=str(d / "status.txt"), EA1RV_SCALE=str(SCALE), **(extra_env or {}))
    cmd = [sys.executable, "-B", str(FETCH), "run"]
    if background:
        return subprocess.Popen(cmd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
    try:
        subprocess.run(cmd, env=env, timeout=timeout, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
    except subprocess.TimeoutExpired:                  # the child is killed by subprocess.run; the test then FAILs
        (d / "FETCH_STATE").write_text(f"TIMEOUT after {timeout} s\n")


def state(d):
    return (d / "FETCH_STATE").read_text().strip()


def recs(d):
    return [json.loads(x) for x in (d / "manifest.jsonl").read_text().splitlines()] if (d / "manifest.jsonl").exists() else []


def reset(**plan):
    PLAN.clear(); PLAN.update(plan); REQ.clear(); INFL["max"] = 0


print("T1 normal run: 120 ids, two with no RS record, two double-lined")
d, ids = setup("T1", 120)
reset(no_rs=[ids[5], ids[77]], sb2=[ids[3], ids[60]])
run(d)
R = recs(d)
rs = [r for r in R if r["queue"] == "RS"]; rd = [r for r in R if r["queue"] == "RD"]; rr = [r for r in R if r["queue"] == "RR"]
check("T1 DONE", state(d) == "DONE", d)
check("T1 3 RS + 3 RD batches, every id requested once per product",
      len(rs) == 3 and len(rd) == 3 and sorted(i for r in rs for i in r["ids"]) == ids
      and sorted(i for r in rd for i in r["ids"]) == ids, d)
check("T1 RS missing = the two ids, retried once (RR), still missing",
      sorted(i for r in rs for i in r["missing"]) == sorted([ids[5], ids[77]]) and len(rr) == 1
      and sorted(rr[0]["missing"]) == sorted([ids[5], ids[77]]), d)
check("T1 RD found exactly the two double-lined ids", sorted(set(ids) - set(i for r in rd for i in r["missing"]))
      == sorted([ids[3], ids[60]]), d)
check("T1 rows counted from source_id (RS 3 per star found)", sum(r["rows"] for r in rs) == 3 * 118, d)
check("T1 raw files gzip-kept, no .part left", all((d / "raw" / r["file"]).exists() for r in R)
      and not list((d / "raw").glob("*.part")), d)
check("T1 <= 50 ids per request and <= 2 requests at once", max(q["n"] for q in REQ) <= 50 and INFL["max"] <= 2, d)

print("T2 the service refuses everything for 10 s: refusal stop, cool-down, resume, DONE")
d, ids = setup("T2", 100)
reset(refuse_until=time.time() + 10)
run(d)
log = (d / "fetch.log").read_text()
check("T2 refusal stop, cool-down, RESUME 1, then DONE",
      "resume after a 4 s cool-down" in log and "RESUME 1 in 24 h after:" in log and state(d) == "DONE", d)

print("T3 the cap: 8 resumes in the last 24 h (rebuilt from the log), the oldest leaving in about 25 s")
now = time.time()
seed = "".join(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(t))} RESUME {i + 1} in 24 h after: DataLink refused "
               f"the connection (reset before any byte) for 8 s (RS batch {i})\n"
               for i, t in enumerate([now - 86400 * SCALE + 25] + [now - 10 * j for j in range(1, 8)]))
d, ids = setup("T3", 50, seed)
reset(refuse_until=time.time() + 9)
t0 = time.time(); run(d); el = time.time() - t0
log = (d / "fetch.log").read_text()
check("T3 start line counts 8 resumes", "8 resumes in 24 h" in log, d)
check("T3 waits for the window (no stop), then resumes as the 8th and ends DONE",
      "resumes in the last 24 h (cap 8): waiting until" in log and "RESUME 8 in 24 h after:" in log
      and state(d) == "DONE" and el >= 25, d)

print("T4 login redirect: STOP at once, nothing kept")
d, ids = setup("T4", 50)
reset(mode="login")
run(d)
check("T4 STOPPED on the login, no manifest", state(d).startswith("STOPPED: DataLink asked for a login") and not recs(d), d)

print("T5 STOP_REQUEST during the cool-down: STOPPED, no resume")
d, ids = setup("T5", 50)
reset(refuse_until=time.time() + 3600)
p = run(d, background=True)
for _ in range(600):
    if (d / "FETCH_STATE").exists() and state(d).startswith("WAITING: cool-down"):
        break
    time.sleep(0.1)
(d / "STOP_REQUEST").touch(); p.wait(timeout=120)
log = (d / "fetch.log").read_text()
check("T5 STOPPED on STOP_REQUEST, no RESUME", state(d) == "STOPPED: STOP_REQUEST file present" and "RESUME" not in log, d)

print("T6 the same batch causes two refusal stops while other requests are delivered: STOP for the owner")
d, ids = setup("T6", 1000)
reset(refuse_rs_with=ids[60], delay=0.7)
run(d, timeout=150)
log = (d / "fetch.log").read_text()
check("T6 one resume, then STOPPED naming the same batch (RS batch 1)",
      log.count("RESUME 1 in 24 h") == 1 and state(d).startswith("STOPPED: the same batch (RS batch 1)"), d)

print("T7 killed mid-run, restarted: no delivered batch is requested again; DONE")
d, ids = setup("T7", 1000)
reset(delay=0.3)
p = run(d, background=True)
for _ in range(300):
    if len(recs(d)) >= 8:
        break
    time.sleep(0.1)
p.send_signal(signal.SIGTERM); p.wait(timeout=60)
before = {(r["queue"], r["batch"]) for r in recs(d)}
n_before = len(REQ); run(d)
again = [q for q in REQ[n_before:] if any(r["queue"] == ("RS" if q["prod"].endswith("SINGLE") else "RD")
                                          and r["ids"][0] == q["first"] for r in recs(d)
                                          if (r["queue"], r["batch"]) in before)]
R = recs(d)
check("T7 DONE after restart; 20 RS + 20 RD batches, none requested twice after the restart",
      state(d) == "DONE" and len({(r['queue'], r['batch']) for r in R if r['queue'] in ('RS', 'RD')}) == 40
      and not again and len(before) >= 8, d)

print("T8 HTTP 429 persisting: STOP")
d, ids = setup("T8", 50)
reset(mode="429")
run(d)
check("T8 STOPPED on persistent 429", state(d).startswith("STOPPED: HTTP 429 persisted"), d)

print("T9 a response with an id not requested: retried, then STOP; nothing kept")
d, ids = setup("T9", 50)
reset(mode="extra")
run(d)
check("T9 STOPPED (failed 5 times, returned ids not requested), no manifest",
      state(d).startswith("STOPPED: R") and "batch 0 failed 5 times" in state(d) and "returned ids not requested" in state(d)
      and not recs(d), d)

print("T10 free disk below the floor: STOP before any request")
d, ids = setup("T10", 50)
reset()
run(d, {"EA1RV_MIN_FREE_GB": "1000000"})
check("T10 STOPPED on free disk, no request", state(d).startswith("STOPPED: free disk") and not REQ, d)

print(f"RESULT: {passed} PASS, {failed} FAIL")
srv.shutdown()
