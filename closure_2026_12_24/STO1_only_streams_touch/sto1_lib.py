"""STO1 library: GWP14's law of meetings (read only) with one clause added to the text of a meeting (FROZEN_CRITERIA.md section 1): a touch slower than w_b needs two streams. If either of the two is slower than STILL times the round speed of its place, nothing happens. Breaking, from w_b on, is untouched.
Round speed squared: galaxies root(G M a0), M today's ordinary mass; clusters and groups G M(<r) / r, all mass. STILL 0 brings GWP14 back. TOUCH 0 switches every slow touch off (sabotage).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14_drag_and_breaking"))
import gwp14_lib as W14; from gwp14_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); BIG14 = W14.BIG
BIG = T.ROOT + "/_external_data/sto1"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal", "/logs")]; END = "STO1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"
A0SI = dict(canonical=9.3603e-11, alt=1.1312e-10); vf2 = lambda foot, M: math.sqrt(4.301969e-6 * M * A0SI[foot] * 3.0856776e13)  # flat speed squared, (km/s)^2
MEET = rep(P.MEET, "double GRAZE = 0,", "double STILL = 0, TOUCH = 1, VF2 = 0, GRAZE = 0,")
MEET = rep(MEET, "int br_ = w_ >= WB;", "int br_ = w_ >= WB; if (!br_ && (TOUCH < .5 || (STILL > 0 && (v[a_] * v[a_] + ta_ * ta_ < STILL * STILL * VC2(a_) || v[d_] * v[d_] + td_ * td_ < STILL * STILL * VC2(d_))))) continue;")
c14 = P.change; P.change = lambda name, s: ("#define VC2(i) (G * Mi[i] / r[i])\n" if name == "gwp_cluster.c" else "#define VC2(i) VF2\n") + c14(name, s)
P.MEET, P.BIG = MEET, BIG; NEW = P.NEW = P.build("gwp_cluster.c", "cls.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gals.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = P.OLD[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
S.NEW = NEW; law14 = P.law; W0 = dict(k=75., wb=900., graze=.15); KEEP = {}
def law(x, o): o = dict(o); st, to = o.pop("still", 1 / 6), o.pop("touch", 1.); law14(x, o); put(x, STILL=st, TOUCH=to)
P.law = law; g14, f14 = P.galaxy, Q.follow
def follow(s, *z, **y): KEEP["s"] = s; return f14(s, *z, **y)
def galaxy(foot, M, i, **o):
    """GWP14's galaxy; also the share of the charge that still streams (faster than a sixth of the flat speed) between 0.05, 0.1, 0.2, 0.35, 0.6 and 1 times R"""
    put(NEW[1], VF2=vf2(foot, M)); Q.follow = follow
    try: z = g14(foot, M, i, equal=1, **{**W0, **o})
    finally: Q.follow = f14
    s = KEEP["s"]; sp = np.sqrt(s.v ** 2 + np.maximum(s.L2, 0) / np.maximum(s.R, 1e-6) ** 2); e = z["R"] * np.array([.05, .1, .2, .35, .6, 1.]); z["moving"] = [float(s.m[(s.R > a) & (s.R < b) & (sp > math.sqrt(vf2(foot, M)) / 6)].sum() / max(s.m[(s.R > a) & (s.R < b)].sum(), 1e-9)) for a, b in zip(e[:-1], e[1:])]; return z
def cluster(kind, foot, e, **o): return P.cluster(kind, foot, e, **{**W0, **o})
