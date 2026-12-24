"""OWH2B, beside, no vote: 1e11 Msun with "zero gain does not change the mark" in rules 3 and 4. A patched copy of owh2b_gal.c in the data folder. python3 -W ignore -B owh2b_side.py N -> owh2b_side.out. Information only; adopts nothing."""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import owh2b as O; from multiprocessing import Pool
s = open(O.SRC).read()
for a, b in (("if (Y < 0 || P->noover > .5) continue;", "if (Y <= 0 || P->noover > .5) continue;"), ("if (Y < 0 || Wi < Y * u4[o]) continue;", "if (Y <= 0 || Wi < Y * u4[o]) continue;")): assert s.count(a) == 1; s = s.replace(a, b)
c = O.BIG + "/owh2b_side.c"
if not os.path.exists(c) or open(c).read() != s: open(c, "w").write(s)
O.B.X_ = O.lib(c); O.SET["nozero"] = {}
if __name__ == "__main__":
    J = [("nozero", f, 1e11, x, i) for f in O.Q.A0 for x in (20., 34.) for i in (1, 4)]; L = []
    with Pool(int(sys.argv[1])) as p: p.map(O.job, J, chunksize=1)
    for a in J:
        r, v = json.load(open(O.path(a))), json.load(open(O.path(("vote",) + a[1:]))); L.append("%s X%g h%d: %s %+.3f at %.0f kpc; in the vote %s %+.3f at %.0f kpc; gone over slowly %.1e against %.1e Msun; losing mark inside R at the end %.3f against %.3f%s" % (a[1], a[3], a[4], "on" if r["on"] else "OFF", r["worst"], r["at"], "on" if v["on"] else "OFF", v["worst"], v["at"], r["nslow"], v["nslow"], min(r["track"][-1][4:6]), min(v["track"][-1][4:6]), "" if r["on"] == v["on"] else "  CHANGES SIDES"))
    L.append("OWH2B; beside, no vote; adopts nothing; footings never pooled"); print("\n".join(L)); open(HERE + "/owh2b_side.out", "w").write("\n".join(L) + "\n")
