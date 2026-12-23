"""KWH1B after the reading, no vote: how much hangs on one reading of the page at theta 0.5. There charge can rest at once beyond the soft part (gap of width zero). If the page is read as asking for a real gap, those halos do not exist and the largest core alone stands in (choice 4 of PLAN.md).
python3 -B kwh1b_after.py -> kwh1b_after.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = ["x", "after"]
from kwh1b_halos import *; sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")); import clf5_fit as F5, kwh1b_tables as TB
L = []; NB, V = F5.NB, F5.V
def P(s=""): print(s, flush=True); L.append(s)
D = F5.Data(); c = D.c; ORD = ("ORD", None, None); K = {}
ROWS = {"main": {}, "A 1 +- 0.3": dict(sA=.3), "no rings inside 84 kpc": dict(r=V[2:]), "no rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
P("KWH1B after the reading, no vote. S_light against ordinary halos alone, main row and weakest row: as graded; and with a real gap demanded")
for ft in FT:
    for k, mu in (("WHOLE", 6.3), ("WHOLE", 10.), ("HALF", 3.5), ("HALF", 5.), ("HALF", 6.3)):
        o, q, inf = TB.load(k, ft, mu); F5._c[(k, ft, mu)] = o; z = o.copy(); n = 0
        for i in range(len(o)):
            alone = np.flatnonzero(q[i, :, 2] <= q[i, :, 0] * (1 + 1e-12)); j = alone[-1]; at = (q[i, :, 2] > q[i, :, 0] * (1 + 1e-12)) & (q[i, :, 1] <= q[i, :, 0] * (1 + 1e-9)); z[i, at] = o[i, j]; n += int(at.sum())
        F5._c[(k + "gap", ft, mu)] = z; K[ft, k, mu] = n / o[:, :, 0].size
S = {}
for nm, row in ROWS.items():
    B = [D.bin(b, 0, row.get("sel"), row.get("src", "0.2"), row.get("scat", .15)) for b in range(NB)]; r = row.get("r", V); F = F5.Fit([x["y"] for x in B], [F5.inv(x["C"], x["n"], r) for x in B], r, F5.CP["CO"][row.get("co", 0)], row.get("sA", .15)); o = F([F5.model(*ORD, x["h"]) for x in B])
    for ft, k, mu in K:
        for g in ("", "gap"): S.setdefault((ft, k, mu, g), {})[nm] = math.sqrt(max(F([F5.model(k + g, ft, mu, x["h"]) for x in B]) - o, 0))
for ft, k, mu in K:
    a, b = S[ft, k, mu, ""], S[ft, k, mu, "gap"]; P(f"  {ft} theta {dict(WHOLE=.8, HALF=.5)[k]:g} mu {mu:g}: as graded main {a['main']:.2f}, weakest {min(a.values()):.2f}; a real gap demanded: main {b['main']:.2f}, weakest {min(b.values()):.2f}; {K[ft, k, mu]*100:.1f} per cent of the asked halos have a gap of width zero")
P(END); open(os.path.join(HERE, "kwh1b_after.out"), "w").write("\n".join(L) + "\n")
