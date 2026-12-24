"""GWP13 library: the law of meetings, second form (FROZEN_CRITERIA.md section 2). GWP12's library with three lines of its law text replaced, each found exactly once:
  the odds of a meeting are density x KX x W0, whatever the speed (W0 = 200 km/s only names k); POW 0 brings GWP12's odds back (density x KX x w).
Free charge breaks calm charge at WB or faster too (GWP12's own switch CHAIN, here on). Everything else is GWP12's.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP12_law_of_meetings"))
import gwp12_lib as P; from gwp12_lib import *; HERE = os.path.dirname(os.path.abspath(__file__))
BIG = T.ROOT + "/_external_data/gwp13"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]; END = "GWP13; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MEET = rep(P.MEET, "double KX = 0,", "double POW = 1, W0 = 200; static inline double gw(double w) { return POW > .5 ? W0 : w; }\ndouble KX = 0,")
MEET = rep(MEET, "if (4 * left_ * um_ / N_ > ODDS) ODDS = 4 * left_ * um_ / N_;", "if (2 * left_ * gw(2 * um_) / N_ > ODDS) ODDS = 2 * left_ * gw(2 * um_) / N_;")
MEET = rep(MEET, "while (left_ > 0 && um_ > 0) { double wm_ = 2 * um_;", "while (left_ > 0 && um_ > 0) { double wm_ = gw(2 * um_);")
MEET = rep(MEET, "if (rnd() * wm_ * mm_ > w_ * m[d_]) continue;", "if (rnd() * wm_ * mm_ > gw(w_) * m[d_]) continue;")
ch_ = P.change; P.change = lambda name, s: rep(ch_(name, s), "#define NN 700", "#define NN 1400")  # room for nodes 1.5 per cent apart out to 1e6 kpc (GWP12's row with half-wide nodes ran out of room at 336 kpc)
P.MEET, P.BIG = MEET, BIG; NEW = P.NEW = P.build("gwp_cluster.c", "cl13.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal13.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = P.OLD[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
S.NEW = NEW; OPT = dict(k=200., wb=800., rest=0., chain=1., bins=1., frees=1., pow=1.)
def law(x, o): p = {**OPT, **o}; put(x, KX=p["k"] * CM2G, WB=p["wb"], REST=p["rest"], CHAIN=p["chain"], BINS=p["bins"], FREES=p["frees"], POW=p["pow"]); x.meet0()
P.law = law; galaxy, cluster = P.galaxy, P.cluster
