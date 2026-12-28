"""LTS1: every run of part 1, in order; a run that is already there is skipped.   python3 -B lts1_queue.py LANES GROUP [GROUP ...]    groups: known vote kind hard form base, and for set J (ltsj.py) Jknown Jvote Jkind Jhard Jform; own_halo: rows k5 and k6 of both sets"""
import sys, os, subprocess, time; from concurrent.futures import ThreadPoolExecutor
ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts1"; os.makedirs(BOX + "/logs", exist_ok=True)
OR, BIG, GAL = ("round500", "o1500_300", "o1000_150"), ("round500", "o1000_150"), ("1e11", "3e10"); J = dict(known=[], vote=[], kind=[], hard=[], form=[], base=[]); N = 80000
def add(g, s, gal, orb, n=N, tag="", **k): J[g].append([s, gal, orb, str(n)] + (["tag=%r" % tag] if tag else []) + ["%s=%r" % q for q in k.items()])
OLD = dict(form="S", wb=900., heal=0, pay=0, old=1, over=0); GIC = dict(town=dict(full=False, loosepush=False))
KIND = dict(_k1=dict(town=dict(part=.5)), _k2=dict(heal=2), _k3=dict(town=dict(part=.5), heal=2), _k5=dict(over=0), _k6=dict(over=0, town=dict(part=.5, loosepush=False)))
HARD = dict(_h1=dict(wb=900.), _h2=dict(line=1 / 3), _h3=dict(), _h4=dict(dt=.00025), _h5=dict(town=dict(full=False)), _h6=dict(still=0.), _h7=dict(ten=1))
# known answers 1 (GIC3's own run comes back), 2 (galaxies alone), 6 (sabotage)
add("known", "B", "1e11", "alone", tag="_old", **OLD); add("known", "B", "1e11", "round500", tag="_old", **OLD, **GIC)
J["again"] = []; add("again", "B", "1e11", "alone", tag="_old2", dt=.002, **OLD); add("again", "B", "1e11", "round500", tag="_old2", dt=.002, **OLD, **GIC)      # addendum A3
for s in "PB":
    for g in GAL: add("known", s, g, "alone")
add("known", "P", "1e11", "round500", tag="_sab", over=0, heal=0, town=dict(allloose=True, loosepush=False))
for o in OR:
    for g in GAL: add("vote", "P", g, o)
for t, k in KIND.items():
    for o in OR:
        for g in GAL: add("kind", "P", g, o, tag=t, **k)
for t, k in HARD.items():
    n = 160000 if t == "_h3" else N
    if t in ("_h1", "_h2", "_h3", "_h4"): add("hard", "P", "1e11", "alone", n, t, **k)
    for o in BIG: add("hard", "P", "1e11", o, n, t, **k)
# form S against form Q in the same reading: the galaxy keeps its own halo, loose charge not in the push
for g in GAL: add("form", "P", g, "alone", tag="_S", form="S")
for o in OR:
    for g in GAL: add("form", "P", g, o, tag="_S5", form="S", over=0, town=dict(loosepush=False)); add("form", "P", g, o, tag="_Q5", over=0, town=dict(loosepush=False))
# what both sets share: set J with stiffness 0
for o in OR:
    for g in GAL: add("base", "B", g, o); add("base", "B", g, o, tag="_k5", over=0)
# set J: the same runs
for g in ("vote", "kind", "hard", "form"): J["J" + g] = [["J"] + a[1:] for a in J[g]]
J["Jknown"] = [["J", g, "alone", str(N)] for g in GAL]; J["own_halo"] = [a for t in ("_k5", "_k6") for g in ("kind", "Jkind") for a in J[g] if "tag=%r" % t in a]
# addendum A4, the checks of the second reading: half the step and another draw under GIC3's rules; half the step under each set's own law
J["second"] = [["B", "1e11", o, str(N), "tag=%r" % t] + ["%s=%r" % q for q in {**k, **OLD, **(GIC if o != "alone" else {})}.items()] for t, k in (("_old4", dict(dt=.00025)), ("_old3", dict(draw=3))) for o in ("alone", "round500")] + [a for g in ("hard", "Jhard") for a in J[g] if "tag='_h4'" in a]
def run(a):
    tag = [q[5:-1] for q in a if q.startswith("tag=")]; nm = "_".join(a[:4]) + (tag[0] if tag else ""); t = time.time()
    if os.path.exists("%s/%s.json" % (BOX, nm)): return
    try: os.close(os.open("%s/logs/%s.taken" % (BOX, nm), os.O_CREAT | os.O_EXCL))      # another queue has it
    except FileExistsError: return
    r = subprocess.run([sys.executable, "-W", "ignore", "-B", ME + ("/ltsj.py" if a[0] == "J" else "/lts1.py"), "run"] + a, stdout=open("%s/logs/%s.log" % (BOX, nm), "w"), stderr=subprocess.STDOUT, env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}); print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), nm, time.time() - t, r.returncode), flush=True)
if __name__ == "__main__":
    A = [a for g in sys.argv[2:] for a in J[g]]; print("%d runs" % len(A), flush=True); list(ThreadPoolExecutor(int(sys.argv[1])).map(run, A)); print("QUEUE DONE", *sys.argv[2:])
