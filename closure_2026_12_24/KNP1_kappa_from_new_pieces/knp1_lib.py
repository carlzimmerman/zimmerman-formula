"""KNP1 library (FROZEN_CRITERIA.md sections 2 to 4). GWP14's programs with two switches, each replaced line found exactly once:
  AFOL 1: a0 follows the expansion e = H/H0. The threshold comes into the force as (its share today) x e, so e is read from it; the push over today's a0 for a flux over today's a0 is then e E(D/e), with the threshold a fixed share;
  BFOL 1: the rate of meetings falls as 1/e.
Both 0: GWP14. Attempt A (one area, full stops) needs neither: it runs on GWP14's own compiled programs with pow 0, graze 1.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14_drag_and_breaking"))
import subprocess, gwp14_lib as P4; from gwp14_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); import math
BIG14, BIG = P4.BIG, T.ROOT + "/_external_data/knp1"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]; END = "KNP1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"
G_SI, A0_SI = 6.6743e-11, dict(canonical=9.3603e-11, alt=1.1312e-10); AREA = {f: 40 * math.pi * G_SI / a for f, a in A0_SI.items()}  # 4 pi G / a0 in cm^2/g
SW = """double AFOL = 0, BFOL = 0, DNOW = 1, EAH = 1, MUTA = 0;
#define KXN (BFOL == 0 ? KX : KX * pow(EAH, -BFOL))
"""
GAL = """static double push_0(double D, double D0, double eps, double *dE);
double push_of(double D, double D0, double eps, double *dE) { EAH = D0 / DNOW; if (AFOL < .5) return push_0(D, D0, eps, dE); double e = EAH; return e * push_0(D / e, MUTA ? D0 : D0 / e, eps, dE); }
static double push_0(double D, double D0, double eps, double *dE) {"""
CLU = """static double Epush_0(const Par *p, double D, double D0);
static double Epush(const Par *p, double D, double D0) { EAH = p->still ? 1 : D0 / p->D0; if (AFOL < .5) return Epush_0(p, D, D0); double e = EAH; return e * Epush_0(p, D / e, MUTA ? D0 : D0 / e); }
double epush_at(double D, double D0, double Dnow, double eta) { Par p; memset(&p, 0, sizeof p); p.D0 = Dnow; p.eta = eta; return Epush(&p, D, D0); }
static double Epush_0(const Par *p, double D, double D0) {"""
c14 = P.change
def change(name, s):
    s = rep(c14(name, s), ".5 * N_ * (N_ - 1.) * KX * mm_ * (h)", ".5 * N_ * (N_ - 1.) * KXN * mm_ * (h)"); gal = name == "gwp_galaxy.c"
    a = "double push_of(double D, double D0, double eps, double *dE) {" if gal else "static double Epush(const Par *p, double D, double D0) {"; s = rep(s, a, GAL if gal else CLU)
    b = "/* PUSHOF(D): the clock's push over a0 for a flux D; T2: sideways speed squared of shell i */"; return rep(s, b, SW + b)
P.change, P.BIG = change, BIG; NEWK = P.build("gwp_cluster.c", "clk_strict.dylib", []), P.build("gwp_galaxy.c", "galk.dylib", []); P.change, P.BIG = c14, BIG14  # clusters in strict arithmetic (departure D1)
NEWK[0].gwp_run.restype = C.c_long; NEWK[1].slow.argtypes, NEWK[1].slow.restype = P4.NEW[1].slow.argtypes, C.c_long; NEWK[1].sg_now.restype = C.POINTER(C.c_double)
def strict14():
    """GWP14's own cluster program, word for word, in strict arithmetic: what the switches-off run is held against (departure D1)"""
    o = BIG + "/cl14_strict.dylib"
    if not os.path.exists(o): subprocess.check_call(["clang", "-O3", "-shared", "-fPIC", "-o", o + str(os.getpid()), BIG14 + "/gwp12_cluster.c", "-lm"]); os.replace(o + str(os.getpid()), o)
    x = C.CDLL(o); x.gwp_run.restype = C.c_long; proto(x); return x
def proto(x):
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
[proto(x) for x in NEWK]; NEWK[1].push_of.argtypes, NEWK[1].push_of.restype = [C.c_double] * 3 + [C.POINTER(C.c_double)], C.c_double; NEWK[0].epush_at.argtypes, NEWK[0].epush_at.restype = [C.c_double] * 4, C.c_double
D0N = .08 / 1.08; law14 = P4.law
def law(x, o):
    o = dict(o); a, b, u = o.pop("afol", 0.), o.pop("bfol", 0.), o.pop("muta", 0.); law14(x, o)
    if x in NEWK: put(x, AFOL=a, BFOL=b, DNOW=D0N, EAH=1., MUTA=u)
    else: assert not (a or b or u)
P.law = law
def use(new): P.NEW = S.NEW = new if isinstance(new, tuple) else NEWK if new else P4.NEW; return P.NEW
def galaxy(foot, M, i, **o): use(bool(o.get("afol") or o.get("bfol") or o.pop("newlib", 0))); return P.galaxy(foot, M, i, equal=1, **o)
def cluster(kind, foot, e, **o): n = o.pop("newlib", 0); use(n if isinstance(n, tuple) else bool(o.get("afol") or o.get("bfol") or n)); return P.cluster(kind, foot, e, **o)
ONE = lambda f, x=1.: dict(k=AREA[f] * x, graze=1., pow=0., wb=900.)
LAWS = dict(A=lambda f: ONE(f), B=lambda f: dict(k=75., graze=.15, wb=900., afol=1., bfol=1.), C=lambda f: dict(ONE(f), afol=1., bfol=1.), I=lambda f: dict(k=75., graze=.15, wb=500 / 10. * 2e5 * A0_SI[f] / (4 * math.pi * G_SI) / 1e3))
