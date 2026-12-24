"""OWH2B, checks beside the vote on its closest runs (1e11 Msun, histories 4 and 5): another seed, steps half as long, twice the shells, softer and harder middle. python3 -W ignore -B owh2b_harder.py N -> owh2b_harder.out. Information only; adopts nothing."""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import owh2b as O; from multiprocessing import Pool
O.SET.update(soft4=dict(soft=.4), soft1=dict(soft=.1))
if __name__ == "__main__":
    J = [(t, f, 1e11, x, 4) for t in ("seed2", "fine", "soft4", "soft1") for f in O.Q.A0 for x in (20., 34.)] + [("seed3", f, 1e11, 20., i) for f in O.Q.A0 for i in (4, 5)] + [("many", f, 1e11, 20., 4) for f in O.Q.A0]; L = []
    with Pool(int(sys.argv[1])) as p: p.map(O.job, J, chunksize=1)
    for a in J: r, v = json.load(open(O.path(a))), json.load(open(O.path(("vote",) + a[1:]))); L.append("%-6s %s X%g h%d: %s %+.3f at %.0f kpc; in the vote %s %+.3f at %.0f kpc%s" % (a[0], a[1], a[3], a[4], "on" if r["on"] else "OFF", r["worst"], r["at"], "on" if v["on"] else "OFF", v["worst"], v["at"], "" if r["on"] == v["on"] else "  CHANGES SIDES"))
    L.append("OWH2B; beside, no vote; adopts nothing; footings never pooled"); print("\n".join(L)); open(HERE + "/owh2b_harder.out", "w").write("\n".join(L) + "\n")
