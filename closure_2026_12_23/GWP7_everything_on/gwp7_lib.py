"""GWP7 library: GWP6's whole action and GWP5's exchange in one program (FROZEN_CRITERIA.md section 3, 47f31e6a84). Both lanes' lists of replaced lines are laid on GWP4's programs, one after the other, each line found exactly once.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("GWP5_where_the_motion_goes", "GWP6_the_whole_action"): sys.path.insert(0, os.path.join(HERE, "..", d))
import gwp5_lib as W5, gwp6_lib as W6, numpy as np; W4, W3, L, T, Q, FT, SC, fine = W6.W4, W6.W3, W6.L, W6.T, W6.Q, W6.FT, W6.SC, W6.fine
import gwp_groups as GG; BIG = T.ROOT + "/_external_data/gwp7"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GWP7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
VS = {f: SC["OWN", f] * math.sqrt(2) for f in FT}  # form B's dividing speed today, km/s
def build(name, so, flags):
    s = W3.sub(W3.sub(W3.sub(W3.source(name), W4.CH[name]), W5.CH[name]), W6.CH[name]); c, o = BIG + "/" + name.replace("gwp_", "gwp7_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
NEW = build("gwp_cluster.c", "cl7.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal7.dylib", []); N4, N5, N6 = W6.NEW4, W5.NEW, W6.NEW
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = N4[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int); x.tr_now.restype = C.POINTER(C.c_double); x.node_calm.restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
def use(p): W4.NEW = p; L.CL, L.GA = p; return p
use(NEW); start, books, put = W5.start, W5.books, W6.put
def cluster(kind, foot, e, x, nodes=3., vtf=1., seed=1, tau=2., sc=None):
    """a cluster or a group (group1: gas alone, group2: stars equal to gas); x: the switch over v*(z)"""
    c = use(NEW)[0]; put(c, HN=math.log(1 + nodes / 100), STP=6 / fine(nodes)); start(c, vtf, seed); o = W4.cluster(GG.body(int(kind[-1])) if kind.startswith("group") else kind, foot, e, "OWN", x=x * math.sqrt(2), tau=tau, scale=2, step=.5 * fine(nodes), sc=sc)
    r, m = W5.LAST["r"], W5.LAST["m"]; th = np.ctypeslib.as_array(c.th_now(), (len(r),)) > 0; i = r < 300.; o.update(books=books(c), in300=float(m[i & th].sum() / m[i].sum())); return o
def galaxy(foot, M, i, x, nodes=5., vtf=1., seed=1, tau=2., each=6, sc=None, y0=.08, j=.35):
    g_ = use(NEW)[1]; put(g_, HN=math.log(1 + nodes / 100), STP=6 / fine(nodes)); W4.fall(1); start(g_, vtf, seed); s, t = Q.grown(foot, M, "HUBBLE", Q.REAL[i], streams=True, j=j, y0=y0, each=each, cdt=.1 * fine(nodes)); s.p.Ec, s.p.sc, s.p.form = 1e30, sc or x * VS[foot], 1; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); B, R_ = [], Q.edge(M, foot, y0)
    def go(ta, tb): s.steps += g_.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone); assert np.isfinite(s.R).all(); B.append([tb * Q.TU] + W4.band(s, R_))
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); g = S[:, 3].mean(0); d = np.log10(g / (Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]))); n = len(s.R); th = np.ctypeslib.as_array(g_.th_now(), (n,)) > 0; at = np.ctypeslib.as_array(g_.tr_now(), (n,)).copy(); k = s.R <= R; y, w, a = L.on_law(rr, R, d)
    left = th & (at <= R) & ~k; return dict(on=y, worst=w, at=a, R=R, rr=rr.tolist(), d=d.tolist(), g=g.tolist(), band=B, books=books(g_), inR=float(s.m[k & th].sum() / s.m[k].sum()), left=float(s.m[left].sum() / s.m[k].sum()), far=float(np.median(s.R[left] / R)) if left.any() else 0.)
