"""GWP5 library: GWP4's two programs with the books kept (FROZEN_CRITERIA.md section 2, cf19557363). The energy that calm charge loses at a place goes into a pool there (10 per cent steps in radius);
a pool that can pay throws one shell of its place, picked at random, at root(3) s_c(z) against the common motion, in a random direction. Lines below replaced, each found exactly once; nothing else changed.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP4_switch_from_an_action"))
import gwp4_lib as W4, numpy as np; W3, L, T, Q, FT, SC = W4.W3, W4.L, W4.T, W4.Q, W4.FT, W4.SC; BIG4, BIG = W4.BIG, T.ROOT + "/_external_data/gwp5"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GWP5; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
BOOKS = r"""
#include <string.h>
#define NBK 260
#define NSH 200000
static double POOL[NBK], EDG[NBK], DE[NSH], TR[NSH], LOST_E = 0, THROWN_E = 0; static int TH[NSH]; static unsigned long long RS = 1; double VTF = 1, PAY = 1;
static double rnd(void) { RS ^= RS >> 12; RS ^= RS << 25; RS ^= RS >> 27; return (double)((RS * 2685821657736338717ULL) >> 11) / 9007199254740992.0; }
void books_reset(unsigned long long seed) { for (int i = 0; i < NBK; i++) { POOL[i] = 0; EDG[i] = .02 * pow(1.1, i + 1); } LOST_E = THROWN_E = 0; RS = 88172645463325252ULL ^ (seed * 0x9E3779B97F4A7C15ULL); memset(TH, 0, sizeof TH); for (int i = 0; i < 20; i++) rnd(); }
double books_lost(void) { return LOST_E; } double books_thrown(void) { return THROWN_E; } double books_pool(void) { double s = 0; for (int i = 0; i < NBK; i++) s += POOL[i]; return s; }
int *th_now(void) { return TH; } double *tr_now(void) { return TR; }
/* id: shells in order of radius; V, DE by place in that order. SIDE2: sideways speed squared; SET: gives the thrown shell its sideways motion */
#define KEEP(n, id, r, v, m, V, vt, SIDE2, SET) { int b = 0; for (int s = 0; s < n; ) { while (b < NBK - 1 && r[id[s]] >= EDG[b]) b++; int e = s; while (e < n && (b == NBK - 1 || r[id[e]] < EDG[b])) { POOL[b] += DE[e]; LOST_E += DE[e]; e++; } \
    for (int g = 0; g < 1000; g++) { int z = s + (int)(rnd() * (e - s)), i = id[z]; double vm = fabs(V[z]) + (vt); if (POOL[b] < .5 * m[i] * vm * vm) break; double mu = 2 * rnd() - 1, w = V[z] + (vt) * mu, l2 = (vt) * (vt) * (1 - mu * mu), c = .5 * m[i] * (w * w + l2 - v[i] * v[i] - (SIDE2)); \
      if (c <= 0) continue; POOL[b] -= c * PAY; THROWN_E += c; v[i] = w; SET; if (!TH[i]++) TR[i] = r[i]; } s = e; } }
"""
CH = {"gwp_cluster.c": [("static const double G = 4.301969083190199e-06;", "static const double G = 4.301969083190199e-06;" + BOOKS),
        ("lost += .5 * m[i] * (v[i] * v[i] - w * w); v[i] = w; if (st[i] == 2) L[i] *= fi; }", "DE[s] = .5 * m[i] * (v[i] * v[i] - w * w); lost += DE[s]; v[i] = w; if (st[i] == 2) { DE[s] += .5 * m[i] * L[i] * L[i] * (1 - fi * fi) / (r[i] * r[i]); L[i] *= fi; } }\n                KEEP(nc, o, r, v, m, V, 1.7320508075688772 * SCT * VTF, L[i] * L[i] / (r[i] * r[i]), { L[i] = r[i] * sqrt(l2); st[i] = 2; })")],
      "gwp_galaxy.c": [("#define NM 20000", BOOKS + "#define NM 20000"),
        ("*lost += .5 * m[i] * (v[i] * v[i] - u * u);", "DE[k] = .5 * m[i] * (v[i] * v[i] - u * u); *lost += DE[k];"),
        ("{ *lost += .5 * m[i] * L2[i] * (1 - fi * fi) / (R[i] * R[i]); L2[i] *= fi * fi; }\n      v[i] = u;\n    }", "{ double d2 = .5 * m[i] * L2[i] * (1 - fi * fi) / (R[i] * R[i]); *lost += d2; DE[k] += d2; L2[i] *= fi * fi; }\n      v[i] = u;\n    }\n    KEEP(n, id, R, v, m, V, 1.7320508075688772 * SCT * VTF, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, { L2[i] = R[i] * R[i] * l2; met[i] = 1; })")]}
def build(name, so, flags):
    s = W3.sub(W3.sub(W3.source(name), W4.CH[name]), CH[name]); c, o = BIG + "/" + name.replace("gwp_", "gwp5_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
NEW4 = W4.NEW; NEW = build("gwp_cluster.c", "cl5.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal5.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = NEW4[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int); x.tr_now.restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
W4.NEW = NEW; L.CL, L.GA = NEW; LAST = {}
def start(x, vtf, seed, pay=1.): x.books_reset(seed); C.c_double.in_dll(x, "VTF").value = vtf; C.c_double.in_dll(x, "PAY").value = pay
def books(x): return dict(lost=x.books_lost(), thrown=x.books_thrown(), pool=x.books_pool())
_call = L.call
def call(par, r, v, L_, m, *a, **k): o = _call(par, r, v, L_, m, *a, **k); LAST.update(r=r, m=m); return o
L.call = call
def cluster(kind, foot, e, tau=2., vtf=1., seed=1, **k):
    start(NEW[0], vtf, seed); o = W4.cluster(kind, foot, e, "OWN", tau=tau, **k); r, m = LAST["r"], LAST["m"]; th = np.ctypeslib.as_array(NEW[0].th_now(), (len(r),)) > 0; i = r < 300.
    o.update(books=books(NEW[0]), in300=float(m[i & th].sum() / m[i].sum()), all=float(m[th].sum() / m.sum())); return o
def galaxy(foot, M, i, tau=2., vtf=1., seed=1, y0=.08, j=.35, each=6):
    """GWP4's galaxy(), with the books; what is on the law is read by GWP2's line"""
    W4.fall(1); start(NEW[1], vtf, seed); s, t = Q.grown(foot, M, "HUBBLE", Q.REAL[i], streams=True, j=j, y0=y0, each=each); s.p.Ec, s.p.sc, s.p.form = 1e30, SC["OWN", foot], 1; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); B, R_ = [], Q.edge(M, foot, y0)
    def go(ta, tb): s.steps += NEW[1].slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone); assert np.isfinite(s.R).all(); B.append([tb * Q.TU] + W4.band(s, R_))
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); g = S[:, 3].mean(0); d = np.log10(g / (Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]))); n = len(s.R); th = np.ctypeslib.as_array(NEW[1].th_now(), (n,)) > 0; at = np.ctypeslib.as_array(NEW[1].tr_now(), (n,)).copy(); i = s.R <= R; y, w, a = L.on_law(rr, R, d)
    left = th & (at <= R) & ~i; return dict(on=y, worst=w, at=a, R=R, rr=rr.tolist(), d=d.tolist(), g=g.tolist(), band=B, books=books(NEW[1]), inR=float(s.m[i & th].sum() / s.m[i].sum()), left=float(s.m[left].sum() / s.m[i].sum()), far=float(np.median(s.R[left] / R)) if left.any() else 0.)
