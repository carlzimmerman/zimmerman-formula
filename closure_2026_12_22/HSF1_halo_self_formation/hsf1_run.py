"""HSF1 runs. python3 -B hsf1_run.py <set> <part> <of>. Sets: vote (360 runs, reading S), H, M, fine (six voting runs, twice the shells), brackets. One line of JSON per run, HSF1_SCRATCH/<set>_<part>.jsonl; a run already there is not repeated."""
import sys, json, itertools, time; sys.dont_write_bytecode = True
from hsf1_lib import *
HIST = [(tg, Tg, s) for tg in (1.5, 6.0) for Tg in (0.3, 2.5) for s in ("none", "X1", "X3")]; CASES = ["4", "6.3", "10", "STEP", "POWER"]
def jobs(w):
    full = [dict(lgM=m, foot=f, mu=c, tg=a, Tg=b, start_kind=s) for f in A0 for c in CASES for m in (10, 9, 11) for a, b, s in HIST]; ten = [j for j in full if j["lgM"] == 10 and j["mu"] in ("6.3", "STEP")]; pick = lambda c, m, h: [dict(lgM=m, foot=f, mu=c, tg=h[0], Tg=h[1], start_kind=h[2]) for f in A0]
    if w == "vote": return sorted(full, key=lambda j: ("STEP", "POWER", "10", "6.3", "4").index(j["mu"]))      # the kindest cases first, in case the night is too short
    if w == "H": return [dict(j, reading=w) for j in ten]
    if w == "M": return [dict(j, reading=w, cfl=0.1, rmin=1.0) for j in ten]
    six = [j for c, m, h in (("STEP", 10, (1.5, 0.3, "X1")), ("STEP", 9, (6.0, 2.5, "X3")), ("6.3", 11, (6.0, 0.3, "X3"))) for j in pick(c, m, h)]
    if w == "fine": return [dict(j, dl=0.015, coarse=0.04, ng=600) for j in six]
    st = [j for j in ten if j["mu"] == "STEP" and j["Tg"] == 0.3]; od = [j for j in st if j["start_kind"] == "X1"]
    if w == "brackets": return [dict(j, theta=0.5) for j in st] + [dict(j, X=10) for j in od] + [dict(j, zi=40.0) for j in st] + [dict(j, body=2.0) for j in st] + [dict(j, rmin=0.6) for j in od] + [dict(j, cfl=0.1) for j in od]
    raise SystemExit(w)
if __name__ == "__main__":
    w, i, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); fn = f"{SC}/{w}_{i}.jsonl"; done = set()
    for k in range(9):                                                            # restartable: a line cut off by a crash does not count
        if os.path.exists(f"{SC}/{w}_{k}.jsonl"):
            for l in open(f"{SC}/{w}_{k}.jsonl"):
                try: done.add(json.dumps(json.loads(l)["job"], sort_keys=True))
                except ValueError: pass
    for j in jobs(w)[i::n]:
        if json.dumps(j, sort_keys=True) in done: continue
        t0 = time.process_time(); R = run(**j); q = measure(R, j["lgM"], j["foot"], j["mu"], j["tg"], j.get("theta", 0.8), j.get("reading", "S"), j.get("body", 1.0)); 
        with open(fn, "a") as F: F.write(("\n" if F.tell() and open(fn).read()[-1:] != "\n" else "") + json.dumps(dict(job=j, cpu=round(time.process_time() - t0, 1), **q)) + "\n"); F.flush(); os.fsync(F.fileno())
