"""LTF1: the runs of the frozen page, side by side, one thread each; finished ones are skipped.   nice -n 10 python3 -B final_queue.py LANES GROUP...   groups: known (20), alone (20), vote (56), rows (8) = 104 runs. Prints times and exit codes only"""
import os, sys, time, subprocess; from concurrent.futures import ThreadPoolExecutor; ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/ltf1"; [os.makedirs(BOX + "/" + d, exist_ok=True) for d in ("runs", "logs")]
G, O = ("1e11", "3e10"), ("round500", "o1500_300", "o1000_150"); ND = dict(round500=4, o1500_300=6, o1000_150=4); J = {}
J["known"] = [(s, g, "alone", 80000, 1, "") for s in "PJ" for g in G] + [("P", g, o, 80000, d, "nomeet") for d in (1, 2) for g in G for o in ("alone",) + O]; J["alone"] = [(s, g, "alone", 80000, d, "") for d in range(2, 7) for s in "PJ" for g in G]
J["vote"] = [(s, g, o, 80000, d, "") for d in range(1, 7) for o in O if d <= ND[o] for g in G for s in "PJ"]; J["rows"] = [(s, g, o, 160000, 1, "") for s in "PJ" for g, o in (("1e11", "o1000_150"), ("1e11", "alone"), ("3e10", "round500"), ("3e10", "alone"))]
def one(j):
    n = "%s_%s_%s_%d_d%d%s" % (*j[:5], "_nomeet" * bool(j[5])); p = BOX + "/runs/" + n + ".json"
    if os.path.exists(p): return
    t = time.time(); e = {**os.environ, **{k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}}; c = subprocess.call([sys.executable, "-W", "ignore", "-B", ME + "/second.py", *map(str, j[:5]), p] + ["nomeet"] * bool(j[5]), stdout=open(BOX + "/logs/" + n + ".log", "w"), stderr=subprocess.STDOUT, env=e); print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), n, time.time() - t, c), flush=True)
if __name__ == "__main__": Q = [j for g in sys.argv[2:] for j in J[g]]; print("%d runs" % len(Q), flush=True); list(ThreadPoolExecutor(int(sys.argv[1])).map(one, Q)); print("QUEUE DONE", *sys.argv[2:], flush=True)
