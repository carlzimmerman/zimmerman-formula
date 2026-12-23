"""GWP9 second try (AMENDMENT_A1.md): each charge carries its state CF, 1 calm to 0 stirred. The action is GWP4's at a given state; the state goes toward F(q/s_c^2) in the time to cross 0.1 r, and every change is paid: depth times change, from the pool of the place, then from own random motion.
GWP7's two programs with the lines below replaced, each found exactly once. FREE 1: changes cost nothing; FAST 1: at once.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP7_everything_on"))
import gwp7_lib as W7, numpy as np; W3, W4, W5, W6, L, T, Q, FT, SC, fine, GG, VS = W7.W3, W7.W4, W7.W5, W7.W6, W7.L, W7.T, W7.Q, W7.FT, W7.SC, W7.fine, W7.GG, W7.VS
BIG = T.ROOT + "/_external_data/gwp9"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GWP9; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
STATE = r"""
double FREE = 0, FAST = 0, SPAN = .1, OWNF = 0, GOT = 0, PAID = 0, OWNP = 0, SHORT = 0; static double CF[NSH], YI[NSH], YB[NSH], DF[NSH], nC[NN]; static int CF0 = 1;
void state_reset(void) { for (int i = 0; i < NSH; i++) { CF[i] = 1; YI[i] = 0; } CF0 = 1; GOT = PAID = OWNP = SHORT = 0; for (int j = 0; j < NN; j++) nY[j] = 0; }
double *cf_now(void) { return CF; } double *y_now(void) { return YI; } double *node_y(void) { return nY; } double *node_q(void) { return nQ; } double *node_n(void) { return nN; } double *al_now(void) { return AL; }
/* every shell goes toward the state its place asks for; DE: what the pool of the place gets */
#define TURN(n, id, r, v, m, V, sg, h, SIDE2, SCALE) { int b = 0; for (int s = 0; s < n; s++) { int i = id[s]; while (b < NBK - 1 && r[i] >= EDG[b]) b++; double g = (1 / (1 + pow(sg[i] / SCT, 8)) - CF[i]) * (FAST ? 1 : 1 - exp(-(h) * sg[i] / (SPAN * r[i]))), c = FREE ? 0 : m[i] * g * YI[i]; \
  if (c > 0) { double u = v[i] - V[s], kin = .5 * m[i] * (u * u + (SIDE2)), have = POOL[b] > 0 ? POOL[b] : 0, a, o; if (OWNF) { o = fmin(kin, c); a = fmin(have, c - o); } else { a = fmin(have, c); o = fmin(kin, c - a); } g *= fmin(1, (a + o) / c); POOL[b] -= a; PAID += a; OWNP += o; SHORT += c - a - o; \
    if (o > 0) { double z = sqrt(fmax(0, 1 - o / kin)), e0 = v[i] * v[i] + (SIDE2); v[i] = V[s] + u * z; SCALE; DE[s] += .5 * m[i] * (e0 - v[i] * v[i] - (SIDE2)) - o; } } else { DE[s] -= c; GOT -= c; } \
  CF[i] += g; DF[i] = m[i] * g; YB[i] = YI[i]; A1_[i] = NPU[i]; } }
/* the depth itself moved while the states changed: half of that is owed too */
#define EVEN(n, id, r) { if (!FREE) { int b = 0; for (int s = 0; s < n; s++) { int i = id[s]; while (b < NBK - 1 && r[i] >= EDG[b]) b++; POOL[b] -= .5 * DF[i] * (YI[i] - YB[i]); } } }
"""
SOLVE = [("for (int j = 0; j < NND; j++) nN[j] = nP[j] = nT[j] = 0;", "for (int j = 0; j < NND; j++) nN[j] = nP[j] = nT[j] = nC[j] = 0;"), ("nT[j + k] += g * z; } }", "nT[j + k] += g * z; nC[j + k] += g * CF[i]; } }"),
         ("nF[j] = 1 / (1 + x3 * x); nG[j] = -4 * x3 / (c2) * nF[j] * nF[j];", "nF[j] = 1 / (1 + x3 * x);"), ("nS[j] = nN[j] * nF[j];", "nS[j] = nC[j];"),
         ("p = 0, al = 0, be = 0, z = PT[i]; for (int k = 0; k < 3; k++) { int g = j + k; double du", "p = 0, al = 0, be = 0, yi = 0, z = PT[i]; for (int k = 0; k < 3; k++) { int g = j + k; yi += w[k] * nY[g]; double du"),
         ("p -= nY[g] * nF[g] * d[k] +", "p -= nY[g] * CF[i] * d[k] +"), ("NPU[i] = p; AL[i] = al; BE[i] = be; } }", "NPU[i] = p; AL[i] = al; BE[i] = be; YI[i] = yi; } }")]
def rep(s, a, b, n=1):
    assert s.count(a) == n, (a[:70], s.count(a), n); return s.replace(a, b)
def change(name, s):
    for a, b in SOLVE: s = rep(s, a, b)
    a = "/* PUSHOF(D): the clock's push over a0 for a flux D; T2: sideways speed squared of shell i */"; s = rep(s, a, STATE.split("/* every shell")[0] + a); TN = "/* every shell" + STATE.split("/* every shell")[1]
    if name == "gwp_galaxy.c":
        s = rep(s, "#define NM 20000", TN + "#define NM 20000"); s = rep(s, "FAC = 1 / (1 + pow(SG[i] / SCT, 8));", "FAC = CF[i];"); s = rep(s, "exp(-h / tau / (1 + pow(SG[i] / SCT, 8)))", "exp(-h / tau * CF[i])")
        s = rep(s, "    SCT = QZ == 0 ? P->sc : P->sc * pow(P->Om / a3_of(P, t) + 1 - P->Om, -.5 * QZ); double D0 = tab(TD, P, t), w =", "    SCT = QZ == 0 ? P->sc : P->sc * pow(P->Om / a3_of(P, t) + 1 - P->Om, -.5 * QZ); if (CF0 && P->sc < 1e8) { for (int j = 0; j < n; j++) CF[j] = 1 / (1 + pow(SG[j] / SCT, 8)); CF0 = 0; } double D0 = tab(TD, P, t), w =")
        s = rep(s, "    if (tau > 1e8) continue; /*", "    if (tau > 1e8 && P->sc > 1e8) continue; /*")
        return rep(s, "    KEEP(n, id, R, v, m, V,", "    TURN(n, id, R, v, m, V, SG, h, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, if (L2[i] > 0) L2[i] *= z * z)\n    EVAL(t); EVEN(n, id, R) for (i = 0; i < n; i++) ac[i] += NPU[i] - A1_[i];\n    KEEP(n, id, R, v, m, V,")
    s = rep(s, "static inline double p8(double x)", TN + "static inline double p8(double x)"); s = rep(s, "double Fi = p->sc < 1e8 ? 1 / (1 + p8(sg[i] / SCT)) : 1,", "double Fi = CF[i],"); s = rep(s, "if (p->sc < 1e8) E /= 1 + p8(sg[i] / SCT);", "E *= CF[i];"); s = rep(s, "exp(-dt / p->tau / (1 + p8(sg[i] / SCT)))", "exp(-dt / p->tau * CF[i])")
    s = rep(s, "        D0_ = D0; mean_ = mean; WHOLE(", "        if (CF0 && p->sc < 1e8) { for (int j = 0; j < nc; j++) CF[j] = 1 / (1 + p8(sg[j] / SCT)); CF0 = 0; }\n        D0_ = D0; mean_ = mean; WHOLE(")
    return rep(s, "                KEEP(nc, o, r, v, m, V,", "                TURN(nc, o, r, v, m, V, sg, dt, L[i] * L[i] / (r[i] * r[i]), L[i] *= z)\n                WHOLE(nc, r, v, m, L[i] * L[i] / (r[i] * r[i]), SCT * SCT, p->a0, G, mean_, Epush(p, D, D0_) * p->push) EVEN(nc, o, r) for (int i = 0; i < nc; i++) a[i] += NPU[i] - A1_[i];\n                KEEP(nc, o, r, v, m, V,")
def build(name, so, flags):
    s = change(name, open(W7.BIG + "/" + name.replace("gwp_", "gwp7_")).read()); c, o = BIG + "/" + name.replace("gwp_", "gwp9s_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
N7 = W7.NEW; NEW = build("gwp_cluster.c", "cl9s.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal9s.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = N7[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
put = W6.put; num = lambda x, k, t=C.c_double: t.in_dll(x, k).value; arr = lambda x, k, n: np.ctypeslib.as_array(getattr(x, k)(), (n,)).copy()
def rule(free=0, fast=0, span=.1, ownf=0):
    W7.NEW = NEW; W7.use(NEW)
    for x in NEW: put(x, FREE=free, FAST=fast, SPAN=span, OWNF=ownf); x.state_reset()
def note(x): return dict(got=num(x, "GOT"), paid=num(x, "PAID"), own=num(x, "OWNP"), short=num(x, "SHORT"))
def band(s, R):
    """from 2 kpc to R: deepest push over s_c^2, fastest random speed over s_c, calm share of the charge, share of it that is half way (state 0.1 to 0.9)"""
    x = NEW[1]; n = len(s.R); y, sg, f = arr(x, "y_now", n), arr(x, "sg_now", n), arr(x, "cf_now", n); c = x.sct_now(); k = (s.R > 2) & (s.R < R); m = s.m[k]
    return [float(y[k].max() / c ** 2), float(sg[k].max() / c), float((m * f[k]).sum() / m.sum()), float(m[(f[k] > .1) & (f[k] < .9)].sum() / m.sum())] if k.any() else [0., 0., 0., 0.]
OPT = ("free", "fast", "span", "ownf")
def galaxy(foot, M, i, x, **k):
    rule(**{a: k.pop(a) for a in OPT if a in k}); old, W4.band = W4.band, band
    try: o = W7.galaxy(foot, M, i, x, **k)
    finally: W4.band = old
    return {**o, **note(NEW[1])}
def cluster(kind, foot, e, x, **k): rule(**{a: k.pop(a) for a in OPT if a in k}); return {**W7.cluster(kind, foot, e, x, **k), **note(NEW[0])}
