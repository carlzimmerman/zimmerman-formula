"""SZE1 library: GWP14's program (read only) with one change (FROZEN_CRITERIA.md section 2): a breaking has to pay for leaving the halo. Each replaced place is found exactly once.
  alpha: c(N) = alpha (G a0 N)^(1/2), N the calm mass that belongs to the halo now; reading 1 (B, the vote): what has come to rest belongs; 0 (A): all that has turned round.
  nfix: N held fixed (known answer); take 0: the price is asked and not taken (sabotage). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); G14 = os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14_drag_and_breaking"); sys.path.insert(0, G14)
import gwp14_lib as X4; from gwp14_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); BIG14 = X4.BIG
BIG = T.ROOT + "/_external_data/sze1"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]; END = "SZE1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MEET = rep(X4.MEET, "double GRAZE = 0,", r"""double ALPHA = 0, RDG = 1, NFIX = 0, TAKE = 1, LINE = 1. / 6, GA0 = 0, CNOW = 0, HELD = 0, UNB = 0, COST = 0, PAIDM = 0;
#define CSET (CNOW = ALPHA * sqrt(GA0 * (NFIX > 0 ? NFIX : NHALO > 0 ? NHALO : 0)))
/* who belongs to the halo now: has turned and moved out again once, lies where the push acts, and is slower than LINE of the flat speed of the ordinary mass (reading B); or has turned (reading A) */
#define BELONG(n, v, m, T2, Mord, ga) if (ALPHA > 0) { GA0 = ga; double ln_ = LINE * LINE * sqrt(GA0 * (Mord)); NHALO = 0; for (int i = 0; i < n; i++) { if (TRN[i] && v[i] > 0) INN[i] = 1; if (!BEL[i] && CF[i] > .5 && (RDG < .5 ? TRN[i] : INN[i] && YI[i] > 0 && v[i] * v[i] + (T2) < ln_)) BEL[i] = 1; if (BEL[i] && CF[i] > .5) NHALO += m[i]; } CSET; }
double GRAZE = 0,""")
MEET = rep(MEET, "int br_ = w_ >= WB;", "int br_ = w_ >= WB; double le_ = 0; if (br_ && ALPHA > 0) { le_ = (ca_ ? BEL[a_] * CNOW - YI[a_] : 0) + (cd_ ? BEL[d_] * CNOW - YI[d_] : 0); if (.25 * w2_ < le_) { br_ = 0; HELD += m[a_]; } }")
MEET = rep(MEET, "HEAT += m[a_] * y_ * (1 - FREES) * BOOK;", "if (ALPHA > 0) { HEAT += m[a_] * (le_ < 0 ? -le_ : 0); COST += m[a_] * (le_ + y_); if (le_ > 0) { p2_ -= 4 * le_ * TAKE; PAIDM += m[a_] * le_; } } else HEAT += m[a_] * y_ * (1 - FREES) * BOOK;")
MEET = rep(MEET, "CF[i] = 0; DF[i] = -m[i]; RBR[i] = r[i];", "CF[i] = 0; DF[i] = -m[i]; RBR[i] = r[i]; if (ALPHA > 0) { if (BEL[i]) { NHALO -= m[i]; CSET; } else UNB += m[i]; }")
c14 = P.change
def change(name, s):
    s = rep(c14(name, s), "void state_reset(void) {", "extern double HELD, UNB, COST, PAIDM; double NHALO = 0; static unsigned char BEL[NSH], INN[NSH]; void state_reset0(void);\nvoid state_reset(void) { state_reset0(); NHALO = 0; HELD = UNB = COST = PAIDM = 0; memset(BEL, 0, sizeof BEL); memset(INN, 0, sizeof INN); }\nvoid state_reset0(void) {")
    if name == "gwp_cluster.c": return rep(s, "                TURN(nc, o, r, v, m, V, sg, dt,", "                BELONG(nc, v, m, L[i] * L[i] / (r[i] * r[i]), Mj, G * p->a0)\n                TURN(nc, o, r, v, m, V, sg, dt,")
    s = rep(s, "    TURN(n, id, R, v, m, V, SG, h, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, { L2[i] = R[i] * R[i] * l2; met[i] = 1; })\n    EVAL", "    BELONG(n, v, m, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, MORD, P->G * P->a0)\n    TURN(n, id, R, v, m, V, SG, h, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, { L2[i] = R[i] * R[i] * l2; met[i] = 1; })\n    EVAL")
    return rep(rep(s, "double GRAZE = 0,", "double MORD = 1, BOXB = 0; double GRAZE = 0,"), "CF[i] = cf[i]; YI[i] = y[i]; NPU[i] = 0; }", "CF[i] = cf[i]; YI[i] = y[i]; NPU[i] = 0; BEL[i] = BOXB > .5; } CSET;")
P.change = change; P.MEET, P.BIG = MEET, BIG; NEW = P.NEW = P.build("gwp_cluster.c", "cl_sze1.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal_sze1.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = P.OLD[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
S.NEW = NEW; law14 = X4.law; MINE = dict(alpha=3., reading=1., nfix=0., take=1.)
def law(x, o): p = {**MINE, **{k: o[k] for k in MINE if k in o}}; law14(x, {k: v for k, v in o.items() if k not in MINE}); put(x, ALPHA=p["alpha"], RDG=p["reading"], NFIX=p["nfix"], TAKE=p["take"])
P.law = law; tell13 = P.tell
def tell(x, r, m, Rs): return dict(tell13(x, r, m, Rs), **{k.lower(): num(x, k) for k in ("HELD", "UNB", "COST", "PAIDM", "NHALO", "CNOW")})
P.tell = tell; cluster = P.cluster
def galaxy(foot, M, i, **k): put(NEW[1], MORD=float(M)); return P.galaxy(foot, M, i, **k)
