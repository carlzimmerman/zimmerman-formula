"""GWP14 library: the law of meetings, final form (FROZEN_CRITERIA.md section 2): every meeting ends in warmth. GWP13's library (its departure D1 included) with these places of its law text replaced, each found exactly once:
  a slow meeting takes the share GRAZE of the motion of the two against each other, along that motion, and meetings come 1/GRAZE times as often: many small losses, a drag;
  a breaking changes no motion, the two fly on: the energy that the push had lent the charge stays inside it as warmth. BOUNCE 1: they part in a direction at random, as fast as they came. KICK 1 with BOUNCE 1: the breaking of GWP12 and GWP13, that energy goes into the motion of the two against each other;
  BORN 0 starts with all charge free: ordinary halos, made by this very program.
GRAZE 0, KICK 1, BOUNCE 1 with k 200 and w_b 800 bring GWP13's law back. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP13_one_rate_one_speed"))
import gwp13_lib as P3; from gwp13_lib import *; HERE = os.path.dirname(os.path.abspath(__file__))
BIG = T.ROOT + "/_external_data/gwp14"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]; END = "GWP14; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MEET = rep(P3.MEET, "double KX = 0,", "double GRAZE = 0, BORN = 1, BOUNCE = 1, BOOK = 1; double KX = 0,")
MEET = rep(MEET, "p2_ = w2_ + 4 * y_ * FREES; GAIN += m[a_] * y_;", "p2_ = w2_ + 4 * y_ * FREES; GAIN += m[a_] * y_; HEAT += m[a_] * y_ * (1 - FREES) * BOOK;")
MEET = rep(MEET, "else { p2_ = REST * REST * w2_;", "else { double kp_ = GRAZE > 0 ? 1 - GRAZE : REST; p2_ = kp_ * kp_ * w2_;")
MEET = rep(MEET, "n2_ = sn_ * sin(ps_); \\", "n2_ = sn_ * sin(ps_); if (GRAZE > 0 && w_ > 0 && (!br_ || BOUNCE < .5)) { mu_ = x_ / w_; n1_ = (ta_ - t1_) / w_; n2_ = -t2_ / w_; } \\")
MEET = rep(MEET, "o_ = .5 * DF[i] * (YI[i] - YB[i]) * FREES;", "g_ = .5 * DF[i] * (YI[i] - YB[i]), o_ = g_ * FREES; if (FREES < 1) { GAIN -= g_ * (1 - FREES); HEAT -= g_ * (1 - FREES) * BOOK; }")
c13 = P.change; P.change = lambda name, s: rep(c13(name, s), "CF[j] = 1; CF0 = 0;", "CF[j] = BORN; CF0 = 0;")
P.MEET, P.BIG = MEET, BIG; NEW = P.NEW = P.build("gwp_cluster.c", "cl14.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal14.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = P.OLD[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
S.NEW = NEW; OPT = dict(k=75., wb=900., graze=.15, kick=0., bounce=0., book=1., born=1., rest=0., chain=1., bins=1., pow=1., fix=1.)
def law(x, o):
    """k: strength of the drag in cm^2/g at 200 km/s, a meeting's size times the share of the motion it takes; graze: that share; wb: speed from which charge breaks, km/s"""
    p = {**OPT, **o}; put(x, KX=p["k"] / (p["graze"] or 1.) * CM2G, GRAZE=p["graze"], BORN=p["born"], BOUNCE=p["bounce"], BOOK=p["book"], WB=p["wb"], REST=p["rest"], CHAIN=p["chain"], BINS=p["bins"], FREES=p["kick"], POW=p["pow"], FIXL=p["fix"]); x.meet0()
P.law = law; galaxy, cluster = P.galaxy, P.cluster; OLD13 = dict(k=200., wb=800., graze=0., kick=1., bounce=1.)  # GWP13's law
