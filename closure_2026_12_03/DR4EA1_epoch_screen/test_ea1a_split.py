"""Stand-in tests for the SPLIT mode of ea1a_fetch.py (D-EA1-L10). No network: request() is replaced by a fake service built
from rows of already-delivered phase A files (raw/A1_00000-00019). Scratch data dirs only. Run from the repository root:
    python3 -I -B closure_2026_12_03/DR4EA1_epoch_screen/test_ea1a_split.py closure_2026_12_03/DR4EA1_epoch_screen \
        real_research/data/widebinaries/dr4ea1 <scratch dir>
Output of the run before the restart: test_ea1a_split.out (23 of 23 PASS). kappa = 1/2 FITTED; nothing adopted."""
import sys, os, gzip, json, shutil, threading, time, re
from pathlib import Path
import numpy as np

LANE = Path(sys.argv[1]); REALDATA = Path(sys.argv[2]); OUT = Path(sys.argv[3])
sys.path.insert(0, str(LANE))
import ea1a_fetch as F

# ---- stand-in service rows from 20 delivered files
HDR = None; ROWS = {}
for k in range(20):
    L = gzip.open(REALDATA / "raw" / f"A1_{k:05d}.ecsv.gz", "rt").readlines()
    h = [l for l in L if l.startswith("#")]; b = [l for l in L if not l.startswith("#")]
    if HDR is None:
        HDR = (h, b[0])
    for r in b[1:]:
        ROWS.setdefault(int(r.split(",", 2)[1]), []).append(r)
IDS = np.array(sorted(ROWS), dtype=np.int64)[:500]
GHOST = 7                                                        # no rows at the service -> missing -> R retry once
IDS = np.sort(np.concatenate([IDS[:499], [GHOST]]))             # ghost sorts first: batch 0
print(f"stand-in ids {len(IDS)}; batches of 25: {len(IDS) // 25}")

SC = {}
LOG = []
INFL = [0, 0]; ILOCK = threading.Lock()


def fake_request(ids, out_part, log):
    ids = [int(i) for i in ids]
    with ILOCK:
        INFL[0] += 1; INFL[1] = max(INFL[1], INFL[0])
    try:
        refuse = bool(set(ids) & SC["poison"]) or SC["all"][0]
        if SC.get("all_from") and set(ids) & SC["all_from"]:
            SC["all"][0] = True; refuse = True
        LOG.append((tuple(ids), refuse))
        if SC.get("stop_on") is not None and tuple(ids) == SC["stop_on"]:
            (F.DATA / "STOP_REQUEST").write_text("test\n")
        time.sleep(0.05 if refuse else SC["delay"])
        if refuse:
            return 0, 0, 0.05, 56, "curl: (56) Recv failure: Connection reset by peer"
        body = "".join(HDR[0]) + HDR[1] + "".join(r for i in ids for r in ROWS.get(i, []))
        Path(out_part).write_text(body)
        return 200, len(body.encode()), SC["delay"], 0, ""
    finally:
        with ILOCK:
            INFL[0] -= 1


def setup(name):
    d = OUT / name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    F.DATA = d; F.RAW = d / "raw"; F.MAN = d / "manifest.jsonl"; F.LEDGER = d / "transfer_ledger.json"
    F.STATUS = d / "fetch_status.txt"
    F.queues = lambda: [("A1", IDS)]
    F.request = fake_request
    F.WAIT_REFUSED = (0.5,) * 7
    F.WAIT_ERR = (0.1,) * 4
    F.WAIT_429 = (0.1,) * 4
    F.LAST_OK[0] = 0.0
    LOG.clear(); INFL[0] = INFL[1] = 0
    return d


def go(d):
    (d / "FETCH_STATE").write_text("RUNNING\n")
    F.run(25, 2)
    return (d / "FETCH_STATE").read_text().strip()


def recs(d):
    return [json.loads(x) for x in (d / "manifest.jsonl").read_text().splitlines() if x.strip()] if (d / "manifest.jsonl").exists() else []


def k2(d):
    """ea1a_detect.py's K2 logic, verbatim in effect."""
    asked = set(); miss = set(); retried = set(); got_r = set()
    for r in recs(d):
        if r["queue"] == "R":
            retried.update(r["ids"]); got_r.update(set(r["ids"]) - set(r["missing"]))
        else:
            asked.update(r["ids"]); miss.update(r["missing"])
    cat = set(IDS.tolist())
    return dict(n_requested=len(cat & asked), without=sorted((miss & cat) - got_r))


RES = {}
def check(name, cond, info=""):
    RES[name] = bool(cond)
    print(f"  {'PASS' if cond else 'FAIL'} {name} {info}")


SPLITK = 8
b8 = [int(i) for i in IDS[SPLITK * 25:(SPLITK + 1) * 25]]
P = b8[12]                                                      # group 2 of the split batch

# T1: one star refused on its own while the other worker delivers
print("T1 star-specific refusal in the split batch")
d = setup("T1"); F.SPLIT = {("A1", SPLITK): "TEST"}; SC.update(poison={P}, all=[False], delay=1.0, stop_on=None, all_from=None)
st = go(d); R = recs(d)
s = [r for r in R if r.get("split")]
check("T1 DONE", st == "DONE", st)
check("T1 4 groups of 5 + 4 singles + 1 refused alone",
      sorted(r["split"] for r in s) == [1] * 5 + [5] * 4 and sum(1 for r in s if r.get("refused_alone")) == 1, [r["split"] for r in s])
check("T1 refused-alone record is the poison star", [r["ids"] for r in s if r.get("refused_alone")] == [[P]])
req_ids = [i for ids, _ in LOG for i in ids]
check("T1 poison never in an R request", all(not (r["queue"] == "R" and P in r["ids"]) for r in R))
check("T1 ghost retried once in R", [r["ids"] for r in R if r["queue"] == "R"] == [[GHOST]])
dl = [i for r in R for i in set(r["ids"]) - set(r["missing"])]
check("T1 every other id delivered exactly once", sorted(dl) == sorted(set(IDS.tolist()) - {P, GHOST}) and len(dl) == len(set(dl)))
check("T1 at most 2 requests in flight, at most 25 ids each", INFL[1] <= 2 and max(len(i) for i, _ in LOG) <= 25, INFL[1])
check("T1 split files named apart", sorted(p.name for p in (d / "raw").glob(f"A1_{SPLITK:05d}*")) and
      all(re.match(rf"A1_{SPLITK:05d}_n[15]_\d+\.ecsv\.gz$", p.name) for p in (d / "raw").glob(f"A1_{SPLITK:05d}*")))
check("T1 no unsplit file for the split batch", not (d / "raw" / f"A1_{SPLITK:05d}.ecsv.gz").exists())
kk = k2(d)
check("T1 K2: all requested, without = poison + ghost", kk["n_requested"] == len(IDS) and kk["without"] == sorted([P, GHOST]), kk)
import ea1a_core as C
ok = all(set(C.read_batch(str(p))) <= set(IDS.tolist()) for p in (d / "raw").glob("*.ecsv.gz"))
check("T1 every raw file parses with the S5 reader", ok)
# T6: re-run on the finished manifest -> nothing requested again
n0 = len(LOG); (d / "FETCH_STATE").write_text("RUNNING\n"); F.run(25, 2)
check("T6 re-run requests nothing (refused-alone star not re-requested)", len(LOG) == n0 and (d / "FETCH_STATE").read_text().strip() == "DONE", len(LOG) - n0)

# T2: service-wide refusal from the split batch on -> usual refusal STOP, no star dropped
print("T2 service-wide refusal")
d = setup("T2"); F.SPLIT = {("A1", SPLITK): "TEST"}; SC.update(poison=set(), all=[False], delay=1.0, stop_on=None, all_from=set(b8))
st = go(d)
check("T2 STOPPED on a refusal (keepalive-restartable)", re.match(r"^STOPPED: (DataLink refused the connection)", st) is not None, st)
check("T2 token names a batch", re.search(r"[A-Z0-9]+ batch [0-9]+", st) is not None)
check("T2 no star recorded as refused alone", not any(r.get("refused_alone") for r in recs(d)))

# T3: stop mid-split (STOP_REQUEST after group 1), then resume
print("T3 stop mid-split, resume")
d = setup("T3"); F.SPLIT = {("A1", SPLITK): "TEST"}; F.WAIT_REFUSED = (1.0,) * 7   # > the 5 s worker stagger on resume
SC.update(poison={P}, all=[False], delay=1.0, stop_on=tuple(b8[5:10]), all_from=None)
st = go(d)
check("T3 first run stopped on STOP_REQUEST", st.startswith("STOPPED: STOP_REQUEST"), st)
done_before = {i for r in recs(d) for i in set(r["ids"]) - set(r["missing"])}
(d / "STOP_REQUEST").unlink(); SC["stop_on"] = None
n0 = len(LOG); st = go(d); R = recs(d)
again = [i for ids, _ in LOG[n0:] for i in ids if i in done_before]
check("T3 resume DONE", st == "DONE", st)
check("T3 no delivered id requested again", not again, again[:5])
dl = [i for r in R for i in set(r["ids"]) - set(r["missing"])]
check("T3 every other id delivered exactly once", sorted(dl) == sorted(set(IDS.tolist()) - {P, GHOST}) and len(dl) == len(set(dl)))
check("T3 poison refused alone once", sum(1 for r in R if r.get("refused_alone")) == 1)

# T4: a refused non-split batch behaves exactly as before
print("T4 non-split batch")
d = setup("T4"); F.SPLIT = {("A1", SPLITK): "TEST"}; P4 = int(IDS[3 * 25 + 4])
SC.update(poison={P4}, all=[False], delay=1.0, stop_on=None, all_from=None)
st = go(d)
check("T4 usual STOP message", st == "STOPPED: DataLink refused the connection (reset before any byte) for 3.5 s (A1 batch 3)", st)
check("T4 nothing split", not any("split" in r for r in recs(d)))

# T7: the real SPLIT table names phase A's A1 176 only
import importlib
importlib.reload(F)
check("T7 SPLIT = {('A1', 176)} only", set(F.SPLIT) == {("A1", 176)}, F.SPLIT)
print(json.dumps({"all_pass": all(RES.values()), "n": len(RES), "results": RES}))
