"""OBY1, after the fact, no vote, a look ahead: what if only streams meet streams, so that nothing at all rubs on a body? Do galaxies still settle on the law? GWP14's program, read only, with one line added: a meeting is dropped if either of the two is slower than SLO (30 km/s for 7.5e10 Msun, going as the fourth root of the mass).
  python3 -W ignore -B oby1_streams.py <foot> <mass> <history 0-11> <K q, 75 as frozen> <w_b> <1: streams only, 0: GWP14's law>   -> one line.   Information only; adopts nothing; footings never pooled."""
import os, sys, math, time, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "GWP14_drag_and_breaking"))
foot, M, i, qK, wb, only = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]); t0 = time.time()
import numpy as np; from gwp14_lib import *; import gwp14_lib as W; BA = T.ROOT + "/_external_data/oby1"; os.makedirs(BA, exist_ok=True)
P.MEET = rep(rep(P.MEET, "double GRAZE = 0,", "double SLO = 0, GRAZE = 0,"), "if (rnd() * wm_ * mm_ > gw(w_) * m[d_]) continue;", "if (rnd() * wm_ * mm_ > gw(w_) * m[d_]) continue; if (SLO > 0 && (v[a_] * v[a_] + ta_ * ta_ < SLO * SLO || v[d_] * v[d_] + td_ * td_ < SLO * SLO)) continue;"); P.BIG = BA
g_ = P.build("gwp_galaxy.c", "gal_streams.dylib", []); g_.slow.argtypes, g_.slow.restype = NEW[1].slow.argtypes, C.c_long; g_.sg_now.restype = C.POINTER(C.c_double); g_.sct_now.restype = C.c_double; g_.books_reset.argtypes = [C.c_ulonglong]; g_.th_now.restype = C.POINTER(C.c_int)
for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(g_, k).restype = C.POINTER(C.c_double)
for k in ("books_lost", "books_thrown", "books_pool"): getattr(g_, k).restype = C.c_double
P.NEW = S.NEW = (NEW[0], g_); slo = 30 * (M / 7.5e10) ** .25; put(g_, SLO=slo * only); keep = {}; fol = Q.follow
def follow(s, *z, **y): keep["s"] = s; return fol(s, *z, **y)
Q.follow = follow; o = W.galaxy(foot, M, i, equal=1, k=qK, wb=wb, graze=.15); s = keep["s"]; sp = np.sqrt(s.v ** 2 + np.maximum(s.L2, 0) / np.maximum(s.R, 1e-6) ** 2); Re = math.sqrt(12.5 * 4.30091e-6 * M / (.0741 * dict(canonical=9.3603e-11, alt=1.1312e-10)[foot] * 3.0856776e13)); e = Re * np.array([.05, .1, .2, .35, .6, 1.])
mv = [float(s.m[(s.R > a) & (s.R < b) & (sp > slo)].sum() / s.m[(s.R > a) & (s.R < b)].sum()) for a, b in zip(e[:-1], e[1:])]
r = dict(foot=foot, M=M, i=i, qK=qK, wb=wb, only=only, on=bool(o["on"]), worst=float(o["worst"]), at=float(o["at"]), R=float(o["R"]), free=o["free"], moving=mv, edge=Re, rr=[float(x) for x in o["rr"]], d=[float(x) for x in o["d"]], sec=time.time() - t0)
print(json.dumps({k: ([float("%.3g" % x) for x in v] if isinstance(v, list) else float("%.4g" % v) if isinstance(v, float) else v) for k, v in r.items()}), flush=True)
