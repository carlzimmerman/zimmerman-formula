"""GRH8 runs. python3 -B grh8_run.py WORKERS SETS   (sets: lone, falls, controls). Runs go on from their saves.
GRH7's runs, settings and lines, with close=1 (the books close at each cut of the cubes) and new draws (every seed 100 higher).
A control is run for each fall that misses with a reading, once the falls are in. Information only; adopts nothing; footings never pooled."""
import os, re, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); RUNS = os.path.join(ROOT, "_external_data", "grh8", "runs")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "OWH9_a_push_that_sees_every_lump")); import saves
saves.exe = lambda n: os.path.join(ROOT, "_external_data", "grh8", "grh8")
A0 = dict(canonical="9.3603e-11", alt="1.1312e-10"); GRID = " nref=3 bl=.57 bv=.4 em=2.5 ep=8 rc=8"; LAW = " bag=0.0752216184 wb=750 heal=1"; HALF = " h=2.5e-4 eta=.15 hmin=1e-5"
FINE = " nref=2 bl=.65 bv=.4 em=2.5 ep=8 rc=8" + HALF; CLOSE = " close=1"
ORB = dict(head_on="rp=0 seed=101 tend=6.5", tenth="rp=.1 seed=102 tend=6.5", fifth="rp=.2 seed=104 tend=6.5", rest="rp=0 vf=0 seed=105 tend=10")
FALLS = [("equal", q) for q in ORB] + [("small", q) for q in ("head_on", "fifth")]
B = lambda f: "tr=.25 mb=3e11 a0=%s resp=1 " % A0[f]
def fall(f, h, q): return B(f) + ORB[q] + (" f=.15" if h == "small" else "") + " nc=4000 ns=2000"
J = {}
for f in A0: J["lone_" + f] = B(f) + "tend=6.5 one=1 nc=8000 ns=4000 seed=103" + GRID + LAW + CLOSE
for h, q in FALLS:
    for f in A0: J["fall_%s_%s_%s" % (f, h, q)] = fall(f, h, q) + " size=1 alpha=0" + GRID + LAW + CLOSE
def control(n): _, f, h, q = n.split("_", 3); return "control_%s_%s_%s" % (f, h, q), fall(f, h, q) + " joint=1" + GRID + " wb=750 heal=1" + CLOSE
def stray(p): s = open(p).read(); return max([abs(float(x)) for x in re.findall(r"strays (\S+)", s) + re.findall(r"\bstray=(\S+)", s)] + [0])
def done(p): return os.path.exists(p) and "\nRUN" in open(p).read()
def reading(n):
    """the page's reading of a finished run: the half-step run if the full one strays by 0.05 or more. None if not in."""
    for q in ("", "_half"):
        p = os.path.join(RUNS, n + q + ".txt")
        if not done(p): return None
        if stray(p) < .05 or q: break
    s = open(p).read(); r = s[s.index("\nRUN"):]; g = lambda k: float(re.search(r"\b%s=(\S+)" % k, r).group(1))
    m = [float(x) for x in re.search(r"lm=(\S+)", r).group(1).split(",")]
    return dict(file=p, m=m, minor=g("minor"), broken=g("broken"), stray=stray(p), apart=float(re.findall(r"apart (\S+)", s)[-1]),
                on=max(map(abs, m)) <= .10 and g("minor") <= .05 and g("broken") <= .10)
def one(j):
    n, a = j
    for q, z in (("", ""), ("_half", HALF)):
        p = os.path.join(RUNS, n + q)
        if not done(p + ".txt"): t = time.time(); saves.run("grh8", a + z, p); print(time.strftime("%H:%M"), n + q, "in, %.0f min" % ((time.time() - t) / 60), flush=True)
        if stray(p + ".txt") < .05: return
if __name__ == "__main__":
    K = []
    for s in sys.argv[2:]:
        if s == "controls":
            for n in [k for k in J if k.startswith("fall_")]:
                a = reading(n)
                if a is None: print(n, "not in: no control yet", flush=True)
                elif a["stray"] < .05 and not a["on"]: K.append(control(n))
        else: K += [j for j in J.items() if j[0].startswith(dict(lone="lone", falls="fall")[s])]
    print(len(K), "runs", flush=True)
    with ThreadPoolExecutor(int(sys.argv[1])) as p: list(p.map(one, K))
    print("all in", flush=True)
