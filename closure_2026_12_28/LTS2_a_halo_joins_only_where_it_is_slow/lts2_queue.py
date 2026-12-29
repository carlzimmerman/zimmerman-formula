"""LTS2: every run of part 1, in order; a run that is there is skipped.   python3 -B lts2_queue.py LANES GROUP [GROUP ...]    groups: known vote rows change2 hard"""
import sys, os, subprocess, time; from concurrent.futures import ThreadPoolExecutor
ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts2"; os.makedirs(BOX + "/logs", exist_ok=True)
OR, GAL, N = ("round500", "o1500_300", "o1000_150"), ("1e11", "3e10"), 80000; J = dict(known=[], vote=[], rows=[], change2=[], hard=[]); HARD_PAIR = (("1e11", "o1000_150"), ("3e10", "round500"))
def add(g, s, gal, orb, tag="", n=N, **k): J[g].append([s, gal, orb, str(n)] + (["tag=%r" % tag] if tag else []) + ["%s=%r" % q for q in k.items()])
for s in "PJ":
    for g in GAL: add("known", s, g, "alone"); add("known", s, g, "alone", "_d3", draw=3)
add("known", "P", "1e11", "round500", "_K2a"); add("known", "P", "3e10", "round500", "_K2b", over=0); add("known", "J", "1e11", "o1000_150", "_K3")
add("known", "J", "3e10", "o1500_300", "_K4a", town=dict(part=.5)); add("known", "J", "3e10", "o1500_300", "_K4b", over=0, town=dict(part=.5, loosepush=False))
for o in OR:
    for g in GAL:
        for s in "PJ": add("vote", s, g, o, "_c1", join=1); add("vote", s, g, o, "_c1d3", join=1, draw=3); add("change2", s, g, o, "_c2", join=2)
for t, n, k in (("_r1", 240000, {}), ("_r2", N, dict(L=8)), ("_r3", N, dict(dt=.00025))):
    for s in "PJ":
        for g, o in HARD_PAIR: add("rows", s, g, o, t, n, join=1, **k); add("rows", s, g, "alone", t, n, join=1, **k)
for t, k in (("_h1", dict(wb=900.)), ("_h2", dict(line=1 / 3)), ("_h5", dict(town=dict(full=False))), ("_h6", dict(still=0.)), ("_h7", dict(ten=1))):
    for s in "PJ":
        for o in ("round500", "o1000_150") + (("alone",) if t in ("_h1", "_h2") else ()): add("hard", s, "1e11", o, t, join=1, **k)
def run(a):
    tag = [q[5:-1] for q in a if q.startswith("tag=")]; nm = "_".join(a[:4]) + (tag[0] if tag else ""); t = time.time()
    if os.path.exists("%s/%s.json" % (BOX, nm)): return
    try: os.close(os.open("%s/logs/%s.taken" % (BOX, nm), os.O_CREAT | os.O_EXCL))
    except FileExistsError: return
    r = subprocess.run([sys.executable, "-W", "ignore", "-B", ME + "/lts2.py", "run"] + a, stdout=open("%s/logs/%s.log" % (BOX, nm), "w"), stderr=subprocess.STDOUT, env={**os.environ, "NT": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}); print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), nm, time.time() - t, r.returncode), flush=True)
if __name__ == "__main__":
    A = [a for g in sys.argv[2:] for a in J[g]]; print("%d runs" % len(A), flush=True); list(ThreadPoolExecutor(int(sys.argv[1])).map(run, A)); print("QUEUE DONE", *sys.argv[2:])
