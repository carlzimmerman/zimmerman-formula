"""LTS3: every run of part 1, in order; a run that is there is skipped.   python3 -B lts3_queue.py LANES GROUP [GROUP ...]    groups: known vote slide rows hard"""
import sys, os, subprocess, time; from concurrent.futures import ThreadPoolExecutor
ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts3"; os.makedirs(BOX + "/logs", exist_ok=True)
OR, GAL, N = ("round500", "o1500_300", "o1000_150"), ("1e11", "3e10"), 80000; J = dict(known=[], vote=[], slide=[], rows=[], hard=[]); HARD_PAIR = (("1e11", "o1000_150"), ("3e10", "round500"))
def add(g, s, gal, orb, tag="", n=N, **k): J[g].append([s, gal, orb, str(n)] + (["tag=%r" % tag] if tag else []) + ["%s=%r" % q for q in k.items()])
for s in "PJ":
    for g in GAL: add("known", s, g, "alone", join=3); add("known", s, g, "alone", "_d3", draw=3, join=3)
for o in OR:
    for g in GAL:
        for s in "PJ": add("vote", s, g, o, "_v2", join=3); add("vote", s, g, o, "_v3", join=3, draw=3)
for q in (4, 5, 6, 7):
    for s in "PJ": add("slide", s, "3e10", "round500", "_v%d" % q, join=3, draw=q); add("slide", s, "3e10", "alone", "_d%d" % q, join=3, draw=q)
for t, n, k in (("_r1", 240000, {}), ("_r2", N, dict(L=8)), ("_r3", N, dict(dt=.00025))):
    for s in "PJ":
        for g, o in HARD_PAIR: add("rows", s, g, o, t, n, join=3, **k); add("rows", s, g, "alone", t, n, join=3, **k)
for t, k in (("_h1", dict(wb=900.)), ("_h2", dict(line=1 / 3)), ("_h5", dict(town=dict(full=False))), ("_h6", dict(still=0.))):
    for s in "PJ":
        for o in ("round500", "o1000_150") + (("alone",) if t in ("_h1", "_h2") else ()): add("hard", s, "1e11", o, t, join=3, **k)
def run(a):
    tag = [q[5:-1] for q in a if q.startswith("tag=")]; nm = "_".join(a[:4]) + (tag[0] if tag else ""); t = time.time()
    if os.path.exists("%s/%s.json" % (BOX, nm)): return
    try: os.close(os.open("%s/logs/%s.taken" % (BOX, nm), os.O_CREAT | os.O_EXCL))
    except FileExistsError: return
    r = subprocess.run([sys.executable, "-W", "ignore", "-B", ME + "/lts3.py", "run"] + a, stdout=open("%s/logs/%s.log" % (BOX, nm), "w"), stderr=subprocess.STDOUT, env={**os.environ, "NT": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}); print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), nm, time.time() - t, r.returncode), flush=True)
if __name__ == "__main__":
    A = [a for g in sys.argv[2:] for a in J[g]]; print("%d runs" % len(A), flush=True); list(ThreadPoolExecutor(int(sys.argv[1])).map(run, A)); print("QUEUE DONE", *sys.argv[2:])
