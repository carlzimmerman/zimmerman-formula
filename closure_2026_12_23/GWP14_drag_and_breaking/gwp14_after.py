"""GWP14, after the vote, changes no word: the blind program's choice in this program. Charge that still spreads and never turned does not meet other charge that still spreads (one cold stream has no motion against itself).
python3 -W ignore -B gwp14_after.py N -> gwp14_after.out. Galaxies of 3e11 Msun, twelve histories, and one known answer: with the choice switched off a voting run comes back.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys, time; from concurrent.futures import ProcessPoolExecutor
from gwp14_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); BA = T.ROOT + "/_external_data/gwp14/after"; os.makedirs(BA, exist_ok=True); LAW = dict(k=75., wb=900., graze=.15)
P.MEET = rep(rep(P.MEET, "double GRAZE = 0,", "double NOSP = 0, GRAZE = 0,"), "int ca_ = CF[a_] > .5, cd_ = CF[d_] > .5; if (!ca_ && !cd_) continue;", "int ca_ = CF[a_] > .5, cd_ = CF[d_] > .5; if (!ca_ && !cd_) continue; if (NOSP > .5 && SPR[a_] && SPR[d_]) continue;"); P.BIG = BA
g_ = P.build("gwp_galaxy.c", "gal14s.dylib", []); g_.slow.argtypes, g_.slow.restype = NEW[1].slow.argtypes, C.c_long; g_.sg_now.restype = C.POINTER(C.c_double); g_.sct_now.restype = C.c_double; g_.books_reset.argtypes = [C.c_ulonglong]; g_.th_now.restype = C.POINTER(C.c_int)
for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(g_, k).restype = C.POINTER(C.c_double)
for k in ("books_lost", "books_thrown", "books_pool"): getattr(g_, k).restype = C.c_double
P.NEW = S.NEW = (NEW[0], g_)
def job(a):
    f, M, i, no, seed, bins = a; p = "%s/%s_%g_%d_%d_%d_%g.json" % (BA, *a)
    if not os.path.exists(p): put(g_, NOSP=float(no)); z = galaxy(f, M, i, equal=1, seed=seed, **({"bins": 2., "nodes": 2.5} if bins > 1 else {}), **LAW); json.dump({k: z[k] for k in ("on", "worst", "at", "R", "rr", "d")}, open(p, "w"))
    return a, json.load(open(p))
if __name__ == "__main__":
    J = [("canonical", 1e9, 3, 0, 1, 1.)] + [(f, 3e11, i, 1, 1, 1.) for f in ("canonical", "alt") for i in range(12)]; L = []
    def P_(s): print(s, flush=True); L.append(s)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(ex.map(job, J))
    b = json.load(open(BIG + "/gal/canonical_1e+09_3_main.json")); a = R[J[0]]; P_("%s the choice switched off: 1e9 Msun, history 3, worst miss %+.6f, voting run %+.6f" % ("PASS" if abs(a["worst"] - b["worst"]) < 1e-9 else "FAIL", a["worst"], b["worst"]))
    for f in ("canonical", "alt"):
        x = [R[f, 3e11, i, 1, 1, 1.] for i in range(12)]; y = [json.load(open(BIG + "/gal/%s_3e+11_%d_main.json" % (f, i))) for i in range(12)]; half = lambda z: min(zip([abs(r - z["R"] / 2) for r in z["rr"]], z["d"]))[1]
        for t, q in (("the vote: all charge may meet", y), ("spreading charge does not meet its own stream", x)): P_("[%s] 3e11 Msun, %-46s on the law %2d of 12 (%d of histories 0 to 5); worst miss by history %s; miss at R/2 %s" % (f, t, sum(z["on"] for z in q), sum(z["on"] for z in q[:6]), " ".join("%+.3f" % z["worst"] for z in q), " ".join("%+.3f" % half(z) for z in q)))
    P_("GWP14, after the vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "gwp14_after.out"), "w").write("\n".join(L) + "\n")
