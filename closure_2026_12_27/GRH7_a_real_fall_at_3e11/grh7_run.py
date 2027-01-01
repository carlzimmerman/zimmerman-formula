"""GRH7 runs. python3 -B grh7_run.py WORKERS SETS   (sets: lone, falls, controls, fine, finefalls). Runs go on from their saves. Information only; adopts nothing; footings never pooled."""
import os, re, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); RUNS = os.path.join(ROOT, "_external_data", "grh7", "runs")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "OWH9_a_push_that_sees_every_lump")); import saves
saves.exe = lambda n: os.path.join(ROOT, "_external_data", "grh7", "grh7")
A0 = dict(canonical="9.3603e-11", alt="1.1312e-10"); GRID = " nref=3 bl=.57 bv=.4 em=2.5 ep=8 rc=8"; LAW = " bag=0.0752216184 wb=750 heal=1"; HALF = " h=2.5e-4 eta=.15 hmin=1e-5"
FINE = " nref=2 bl=.65 bv=.4 em=2.5 ep=8 rc=8" + HALF
ORB = dict(head_on="rp=0 seed=1 tend=6.5", tenth="rp=.1 seed=2 tend=6.5", fifth="rp=.2 seed=4 tend=6.5", rest="rp=0 vf=0 seed=5 tend=10")
FALLS = [("equal", q) for q in ORB] + [("small", q) for q in ("head_on", "fifth")]
B = lambda f: "tr=.25 mb=3e11 a0=%s resp=1 " % A0[f]
def fall(f, h, q): return B(f) + ORB[q] + (" f=.15" if h == "small" else "") + " nc=4000 ns=2000"
J = {}
for f in A0: J["lone_" + f] = B(f) + "tend=6.5 one=1 nc=8000 ns=4000" + GRID + LAW
for h, q in FALLS:
    for f in A0: J["fall_%s_%s_%s" % (f, h, q)] = fall(f, h, q) + " size=1 alpha=0" + GRID + LAW
def control(n): _, f, h, q = n.split("_", 3); return "control_%s_%s_%s" % (f, h, q), fall(f, h, q) + " joint=1" + GRID + " wb=750 heal=1"
for n in ("fall_canonical_equal_tenth", "fall_canonical_equal_fifth", "fall_alt_equal_tenth", "fall_alt_equal_fifth"): J.update([control(n)])
def fine_control(n): _, f, h, q = n.split("_", 3); return "fine_control_%s_%s_%s" % (f, h, q), fall(f, h, q) + " joint=1" + FINE + " wb=750 heal=1"   # DEPARTURES.md, D1: smaller cubes and half of every step, once
for n in ("fall_canonical_equal_tenth", "fall_canonical_equal_fifth", "fall_alt_equal_tenth", "fall_alt_equal_fifth"): J.update([fine_control(n)])
for n in ("fall_canonical_equal_rest", "fall_canonical_equal_tenth", "fall_alt_equal_tenth", "fall_alt_small_head_on"): _, f, h, q = n.split("_", 3); J["fine_" + n] = fall(f, h, q) + " size=1 alpha=0" + FINE + LAW   # DEPARTURES.md, D2: the page's finer falls after the vote, once
def stray(p): s = open(p).read(); return max([abs(float(x)) for x in re.findall(r"strays (\S+)", s) + re.findall(r"\bstray=(\S+)", s)] + [0])
def one(j):
    n, a = j
    for q, z in ((("", ""),) if n.startswith("fine") else (("", ""), ("_half", HALF))):
        p = os.path.join(RUNS, n + q)
        if not (os.path.exists(p + ".txt") and "\nRUN" in open(p + ".txt").read()): t = time.time(); saves.run("grh7", a + z, p); print(time.strftime("%H:%M"), n + q, "in, %.0f min" % ((time.time() - t) / 60), flush=True)
        if stray(p + ".txt") < .05: return
if __name__ == "__main__":
    K = [j for s in sys.argv[2:] for j in J.items() if j[0].startswith(dict(lone="lone", falls="fall", controls="control", fine="fine_control", finefalls="fine_fall")[s])]
    print(len(K), "runs", flush=True)
    with ThreadPoolExecutor(int(sys.argv[1])) as p: list(p.map(one, K))
    print("all in", flush=True)
