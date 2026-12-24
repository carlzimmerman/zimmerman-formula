"""HOP2B, checks beside the vote at 1e11 Msun: steps half as long, twice the shells, softer middle. python3 -W ignore -B hop2b_harder.py N -> hop2b_harder.out. Information only; adopts nothing."""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hop2b as O; from multiprocessing import Pool
O.SET.update(fine=dict(cdt=.1), soft4=dict(soft=.4))
if __name__ == "__main__":
    J = [(t, f, 1e11, x, i) for t in ("fine", "soft4") for f in O.Q.A0 for x in (20., 34.) for i in (1, 4)] + [("big", f, 1e11, 20., 1) for f in O.Q.A0]; L = []
    with Pool(int(sys.argv[1])) as p: p.map(O.job, J, chunksize=1)
    for a in J: r, v = json.load(open(O.path(a))), json.load(open(O.path(("vote",) + a[1:]))); L.append("%-6s %s X%g h%d: %s %+.3f at %.0f kpc; in the vote %s %+.3f at %.0f kpc%s" % (a[0], a[1], a[3], a[4], "on" if r["on"] else "OFF", r["worst"], r["at"], "on" if v["on"] else "OFF", v["worst"], v["at"], "" if r["on"] == v["on"] else "  CHANGES SIDES"))
    L.append("HOP2B; beside, no vote; adopts nothing; footings never pooled"); print("\n".join(L)); open(HERE + "/hop2b_harder.out", "w").write("\n".join(L) + "\n")
