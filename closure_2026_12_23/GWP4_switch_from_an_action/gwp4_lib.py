"""GWP4 library: GWP3's two programs with action and reaction kept: the flux of the clock counts each charge inside times its own F (stirred charge makes no push). Lines below replaced, each found exactly once; nothing else changed.
Settings: OWN and SCALED as in GWP3 (falling as H0/H(z)), FIXED = GWP2's 250 km/s.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP3_switch_at_own_speed"))
import gwp3_lib as W3, numpy as np; L, T, Q, FT, TAU = W3.L, W3.T, W3.L.Q, W3.FT, W3.TAU; BIG = T.ROOT + "/_external_data/gwp4"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GWP4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
CH = {"gwp_cluster.c": [("Mc = 0, Mo = 0, dmin = 1e30;", "Mc = 0, Mq = 0, Mo = 0, dmin = 1e30;"), ("double c = Mc + .5 * m[i], M = c + Mo", "double Fi = p->sc < 1e8 ? 1 / (1 + p8(sg[i] / SCT)) : 1, cq = Mq + .5 * m[i] * Fi, c = Mc + .5 * m[i], M = c + Mo"),
        ("D = G * (c - mean * x * x * x) / (p->a0 * x * x)", "D = G * (cq - mean * x * x * x) / (p->a0 * x * x)"), ("if (d2 < dmin) dmin = d2; Mc += m[i];", "if (d2 < dmin) dmin = d2; Mc += m[i]; Mq += m[i] * Fi;")],
      "gwp_galaxy.c": [("static double FAC = 1;", "static double DQ = -1; static double FAC = 1;"), ("D = P->G * (q - 4 * M_PI / 3 * rho * r * r * r) / (P->a0 * r * r);", "D = P->G * ((DQ >= 0 ? DQ : q) - 4 * M_PI / 3 * rho * r * r * r) / (P->a0 * r * r);"),
        ("c = 0, cr = 0, om = 0; \\", "c = 0, cq = 0, cr = 0, om = 0; \\"), ("FAC = 1 / (1 + pow(SG[i] / SCT, 8)); ac[i] = acc(", "FAC = 1 / (1 + pow(SG[i] / SCT, 8)); DQ = cq + .5 * m[i] * FAC; ac[i] = acc("), ("c += m[i]; if (reg[i]) cr += m[i];", "c += m[i]; cq += m[i] * FAC; if (reg[i]) cr += m[i];"),
        ("static double SG[NM];", "static double SG[NM]; double *sg_now(void) { return SG; }")]}
def build(name, so, flags):
    s = W3.sub(W3.source(name), CH[name]); c, o = BIG + "/" + name.replace("gwp_", "gwp4_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
OLD = L.CL, L.GA; NEW = build("gwp_cluster.c", "cl4.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal4.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = OLD[1].slow.argtypes, C.c_long; L.CL, L.GA = NEW; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW: x.sct_now.restype = C.c_double
def fall(q):
    for x in NEW: C.c_double.in_dll(x, "QZ").value = float(q)
SC = {**W3.SC, ("FIXED", "canonical"): 250., ("FIXED", "alt"): 250.}
def cluster(kind, foot, e, s, x=1., tau=TAU, j=.35, sc=None, **k): fall(s != "FIXED"); return L.cluster(kind, foot, tau, j, e, sc=sc or SC[s, foot] * x, form=1, **k)
MM = lambda y, q, c2: 1 + 2 / 3 * y * (-16 * (q / c2) ** 3 * (1 - (q / c2) ** 4) / (1 + (q / c2) ** 4) ** 3) / c2
def band(s, R):
    """at this moment: M (section 3) at every charge from 2 kpc to R: its smallest value, the deepest push over s_c^2, the fastest random speed over s_c, and the share of the galaxy's own charge that lies in the band M < 0"""
    n = len(s.R); o = np.argsort(s.R, kind="stable"); r, c = s.R[o], NEW[1].sct_now(); sg = np.ctypeslib.as_array(NEW[1].sg_now(), (n,)).copy()[o]; f = 1 / (1 + (sg / c) ** 8); E = np.where(f > 1e-9, s.E[o] / np.maximum(f, 1e-9), 0.)
    g = s.p.a0 * E; y = np.concatenate([np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1], [0.]]); M = MM(y, sg ** 2, c * c); k = (r >= 2) & (r <= R); reg = s.reg[o] > 0; return [float(M[k].min()), float(y[k].max() / c ** 2), float(sg[k].max() / c), float((s.m[o] * (M < 0) * reg).sum() / (s.m[o] * reg).sum())] if k.any() else [9., 0., 0., 0.]
def galaxy(foot, M, i, s_, x=1., tau=TAU, y0=.08, j=.35, each=6, sc=None):
    """gwp_lib's galaxy() with band() looked at after every stretch"""
    fall(s_ != "FIXED"); s, t = Q.grown(foot, M, "HUBBLE", Q.REAL[i], streams=True, j=j, y0=y0, each=each); s.p.Ec, s.p.sc, s.p.form = 1e30, sc or SC[s_, foot] * x, 1; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); B, R_ = [], Q.edge(M, foot, y0)
    def go(ta, tb):
        s.steps += NEW[1].slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone); assert np.isfinite(s.R).all(); B.append([tb * Q.TU] + band(s, R_))
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); g = S[:, 3].mean(0); return rr, R, np.log10(g / (Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]))), g, B
