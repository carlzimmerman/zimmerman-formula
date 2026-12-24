"""HOP1B, beside the vote: is the miss at 3e11 Msun the program's fault? X 20 and 34, history 1, over the whole time: another seed, steps half as long, softer middle, twice the shells. python3 -W ignore -B hop1b_heavy.py N -> hop1b_heavy.out. Information only; adopts nothing."""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hop1b_lib as B; from multiprocessing import Pool
K = dict(seed2=dict(seed=2), fine=dict(cdt=.1), soft4=dict(soft=.4), many=dict(n1=16000)); P = lambda a: B.BIG + "/gal/heavy_%s_%s_%g.json" % a
def job(a):
    if not os.path.exists(P(a)): r = B.galaxy(a[1], 3e11, a[2], 1, **K[a[0]]); json.dump(r, open(P(a), "w"))
if __name__ == "__main__":
    J = [(t, f, x) for t in ("seed2", "soft4", "fine", "many") for f in B.Q.A0 for x in ((20.,) if t in ("fine", "many") else (20., 34.))]; L = []
    with Pool(int(sys.argv[1])) as p: p.map(job, J, chunksize=1)
    for a in J: r = json.load(open(P(a))); L.append("%-6s %s X%g h1: %s %+.3f at %.0f kpc, free %.2f, strangers left %.2f" % (*a, "on" if r["on"] else "OFF", r["worst"], r["at"], r["free"], r["str_in"]))
    L.append("HOP1B; beside, no vote; adopts nothing; footings never pooled"); print("\n".join(L)); open(HERE + "/hop1b_heavy.out", "w").write("\n".join(L) + "\n")
