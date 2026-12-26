"""HOD3 library: GWP14's law of meetings (through DHC2's library, read only) with HOD1's speed limit added to the text of a meeting: two calm charges slower against each other than the floor pass without loss.
Floor^2 = FLV^2 + FLY y + (FLS y / 900)^2, y the depth of the push at the place, mean of the two. LETTER 1: they pass also at w_b and more; 0: only below w_b (FROZEN_CRITERIA.md section 1). NPASS counts passes, NFAST meetings at w_b or more that lie below the floor.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "DHC2_law_of_meetings_once_more"))
import dhc2_lib as D2; from dhc2_lib import *; HERE = os.path.dirname(os.path.abspath(__file__))
BIG = T.ROOT + "/_external_data/hod3"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal", "/sat")]; END = "HOD3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MEET = rep(D2.MEET, "double STILL = 0,", "double FLV = 0, FLY = 0, FLS = 0, LETTER = 1, NPASS = 0, NFAST = 0, STILL = 0,")
MEET = rep(MEET, "int br_ = w_ >= WB; ", "int br_ = w_ >= WB; if (ca_ && cd_ && (FLV > 0 || FLY > 0 || FLS > 0)) { double yb_ = .5 * (fmax(YI[a_], 0) + fmax(YI[d_], 0)), cs_ = FLS * yb_ / 900; if (w2_ < FLV * FLV + FLY * yb_ + cs_ * cs_) { if (br_) NFAST++; if (!br_ || LETTER > .5) { NPASS++; continue; } } } ")
P.MEET, P.BIG = MEET, BIG; NEW = P.NEW = P.build("gwp_cluster.c", "cl3.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal3.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = P.OLD[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
S.NEW = NEW; D2.NEW = NEW; law2 = P.law; num = lambda x, k: C.c_double.in_dll(x, k).value
FLOOR = {"0": {}, "Y0.1": dict(fly=.1), "Y0.2": dict(fly=.2), "S2": dict(fls=2.), "F1e+06": dict(flv=1e6)}
def law(x, o):
    o = dict(o); a = [o.pop(k, d) for k, d in (("flv", 0.), ("fly", 0.), ("fls", 0.), ("letter", 1.))]; o.setdefault("hold", 0.); law2(x, o); put(x, FLV=a[0], FLY=a[1], FLS=a[2], LETTER=a[3], NPASS=0., NFAST=0.)
P.law = law
def cluster(kind, foot, e, **o): z = P.cluster(kind, foot, e, **{**W0, **o}); z.update(npass=num(NEW[0], "NPASS"), nfast=num(NEW[0], "NFAST")); return z
def galaxy(foot, M, i, **o): z = P.galaxy(foot, M, i, equal=1, **{**W0, **o}); z.update(npass=num(NEW[1], "NPASS"), nfast=num(NEW[1], "NFAST")); return z
