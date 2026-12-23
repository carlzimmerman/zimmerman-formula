"""GWP9 library: GWP7's two programs with a switch whose speed rises with the depth of the push (FROZEN_CRITERIA.md section 2, 2b4f8ea8a1): s_eff^2 = s_c^2 + lam y, y the depth on the nodes, solved together with the calm charge N dG/dy that makes it.
Lines below replaced, each found exactly once; with LAM 0 and KEEPB 0 it is GWP7's program.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP7_everything_on"))
import gwp7_lib as W7, numpy as np; W3, W4, W5, W6, L, T, Q, FT, SC, fine, GG, VS = W7.W3, W7.W4, W7.W5, W7.W6, W7.L, W7.T, W7.Q, W7.FT, W7.SC, W7.fine, W7.GG, W7.VS
BIG = T.ROOT + "/_external_data/gwp9"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GWP9; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
LAMS = {4: 1.5, 3: 1., 2: .6}  # power 2n in the speed: the smallest round lam above 1.477, 0.955, 0.580
FIELD = r"""
/* PWN: n of F = 1/(1 + x^n); LAM: rise of s_eff^2 with the depth; KEEPB: the pools get the field energy too; WRONG: calm charge N F (sabotage); HOLDY: keep the depth (known answer d) */
double LAM = 0, PWN = 4, KEEPB = 0, WRONG = 0, HOLDY = 0, FLD = 0, FAR = 0; long ITS = 0, CALLS = 0, OPEN = 0; long FOLD = 0; static double nW[NN], nZ[NN], nK[NN], YI[NSH], nX[NN], nD[NN], nH[NN], nM[NN], nA[NN], nO[NN];
static inline double tn(double x) { if (PWN == 4) { double x3 = x * x * x; return x3 * x; } return PWN == 3 ? x * x * x : x * x; }
static inline double tm(double x) { return PWN == 4 ? x * x * x : PWN == 3 ? x * x : x; }
/* calm charge per charge, dG/dy, and its slope in y */
#define CALM(s2, x) { double t = tn(x), f = nF[j], u1 = -PWN * t * f * f, u2 = -PWN * (PWN - 1) * t * f * f + 2 * PWN * PWN * t * t * f * f * f, l = LAM / s2; if (WRONG) { nX[j] = -u1 * l; nW[j] = f; } else { nW[j] = f - u1 * l * nY[j]; nX[j] = -2 * u1 * l + nY[j] * l * l * (u2 + 2 * u1); } }
/* one Newton step for the depth y on the nodes: y_j - y_(j+1) = I_j(Q_j), Q_j = sum of N dG/dy up to j. den at or below 0: this answer is not (or no longer) a steady one: then the field is let relax (FOLD counts it) */
#define SETTLE(c2) { double y = 0; int J = NND - 1, sing = 0; nY[J] = 0; for (int j = J - 1; j >= 0; j--) { y += nI[j]; nM[j] = y; double z = fabs(y - nY[j]); if (z > big) big = z; } if (big < 1e-6 * (c2)) break; if (it > 400) { OPEN++; if (big / (c2) > FAR) FAR = big / (c2); break; } \
  if (big > pres && half < 7) { half++; wt *= .5; for (int j = 0; j < J; j++) nY[j] = fmax(0, nZZ[j] + wt * nH[j]); continue; } double a = 0, b = 0; \
  for (int j = 0; j < J; j++) { double B = b + nN[j] * nX[j], den = 1 - nD[j] * B, rB = nY[j] - nY[j + 1] - nI[j]; if (den < 1e-4) { sing = 1; break; } nA[j] = nD[j] * a - rB; nO[j] = den; a += B * nA[j] / den; b = B / den; } \
  half = 0; wt = 1; if (sing) { FOLD++; pres = 1e300; for (int j = 0; j < J; j++) nY[j] += .5 * (nM[j] - nY[j]); continue; } \
  double d = 0; pres = big; for (int j = J - 1; j >= 0; j--) { d = (d + nA[j]) / nO[j]; nH[j] = d; nZZ[j] = nY[j]; nY[j] = fmax(0, nY[j] + d); } }
static double nZZ[NN];
void field_reset(void) { for (int j = 0; j < NN; j++) nY[j] = 0; FLD = 0; ITS = CALLS = OPEN = FOLD = 0; FAR = 0; }
double *node_y(void) { return nY; } double *node_q(void) { return nQ; } double *node_n(void) { return nN; } double *node_f(void) { return nF; } double *al_now(void) { return AL; } double *y_now(void) { return YI; }
#define WORTH(c2) { for (int j = 0; j < NND; j++) if (nN[j] > 0) { double y = .5 * (nZ[j] + nY[j]), s = (c2) + LAM * y, d = nN[j] * y * (1 / (1 + tn(nQ[j] / s)) - 1 / (1 + tn(nK[j] / s))); int b = (int)(log(RN0 * exp(HN * j) / .02) / log(1.1)); if (b < 0) b = 0; if (b > NBK - 1) b = NBK - 1; POOL[b] -= d; FLD += d; } }
#define MARK { for (int j = 0; j < NND; j++) { nZ[j] = nY[j]; nK[j] = nQ[j]; } }
"""
SOLVE = [("  double Qs = 0, R1 = RN0, f1 = exp(HN); static double nI[NN]; for (int j = 0; j < NND; j++) { nF[j] = 1; nG[j] = nU[j] = nQ[j] = 0; if (nN[j] > 0) { nU[j] = nP[j] / nN[j]; double q = (nT[j] / nN[j] - nU[j] * nU[j]) / 3; if (q < 0) q = 0; nQ[j] = q; double x = q / (c2), x3 = x * x * x; nF[j] = 1 / (1 + x3 * x); nG[j] = -4 * x3 / (c2) * nF[j] * nF[j]; } \\\n",
          "  double f1 = exp(HN), pres = 1e300, wt = 1; int half = 0; static double nI[NN]; for (int j = 0; j < NND; j++) { nF[j] = nW[j] = 1; nG[j] = nU[j] = nQ[j] = nX[j] = 0; if (nN[j] > 0) { nU[j] = nP[j] / nN[j]; double q = (nT[j] / nN[j] - nU[j] * nU[j]) / 3; if (q < 0) q = 0; nQ[j] = q; } } CALLS++; \\\n"
          "  for (int it = 0; ; it++) { double Qs = 0, R1 = RN0, big = 0; ITS++; for (int j = 0; j < NND; j++) { if (nN[j] > 0) { double s2 = (c2) + LAM * nY[j], x = nQ[j] / s2; nF[j] = 1 / (1 + tn(x)); nG[j] = -PWN * tm(x) / s2 * nF[j] * nF[j]; nW[j] = nF[j]; if (LAM > 0) CALM(s2, x) } \\\n"),
         ("nS[j] = nN[j] * nF[j];", "nS[j] = nN[j] * nW[j];"),
         ("s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); } nI[j] = a0 * s * h2;", "s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); if (LAM > 0) { double E1_ = PUSHOF, st_ = 1e-6 * (fabs(D) + .01); D += st_; ds += (k ? 5. / 9 : 8. / 9) * ((PUSHOF) - E1_) / st_ * Gn / (a0 * x * x); } } nI[j] = a0 * s * h2; nD[j] = a0 * ds * h2;"),
         ("double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0;", "double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0, ds = 0;"),
         ("  nY[NND - 1] = 0; ACT = 0; for (int j = NND - 2; j >= 0; j--) { nY[j] = nY[j + 1] + nI[j]; if (fabs(nY[j] * nG[j]) > 1.5e-3) ACT = 1; } \\\n",
          "  if (HOLDY) break; if (LAM == 0) { nY[NND - 1] = 0; for (int j = NND - 2; j >= 0; j--) nY[j] = nY[j + 1] + nI[j]; break; } \\\n"
          "  SETTLE(c2) } \\\n"
          "  ACT = 0; for (int j = NND - 2; j >= 0; j--) if (fabs(nY[j] * nG[j]) > 1.5e-3) ACT = 1; \\\n"),
         ("p = 0, al = 0, be = 0, z = PT[i]; for (int k = 0; k < 3; k++) { int g = j + k; double du", "p = 0, al = 0, be = 0, yi = 0, z = PT[i]; for (int k = 0; k < 3; k++) { int g = j + k; yi += w[k] * nY[g]; double du"),
         ("NPU[i] = p; AL[i] = al; BE[i] = be; } }", "NPU[i] = p; AL[i] = al; BE[i] = be; YI[i] = yi; } }")]
VT = ("1.7320508075688772 * SCT * VTF", "1.7320508075688772 * sqrt(SCT * SCT + LAM * YI[i]) * VTF")
def rep(s, a, b, n):
    assert s.count(a) == n, (a[:60], s.count(a), n); return s.replace(a, b)
def change(name, s):
    for a, b in SOLVE: s = rep(s, a, b, 1)
    s = rep(s, *VT, 1); a = "/* PUSHOF(D): the clock's push over a0 for a flux D; T2: sideways speed squared of shell i */"; s = rep(s, a, FIELD.split("#define WORTH")[0] + a, 1)
    if name == "gwp_galaxy.c":
        s = rep(s, "#define NM 20000", "#define WORTH" + FIELD.split("#define WORTH")[1] + "#define SEF(i) sqrt(SCT * SCT + LAM * YI[i])\n#define NM 20000", 1); s = rep(s, "pow(SG[i] / SCT, 8)", "pow(SG[i] / SEF(i), 2 * PWN)", 2)
        s = rep(s, "    sm[0] = sv[0] = sr[0] = srr[0] = srv[0] = 0;", "    int was = ACT && KEEPB; if (was) MARK\n    sm[0] = sv[0] = sr[0] = srr[0] = srv[0] = 0;", 1)
        return rep(s, "{ L2[i] = R[i] * R[i] * l2; met[i] = 1; })", "{ L2[i] = R[i] * R[i] * l2; met[i] = 1; })\n    if (was) { for (i = 0; i < n; i++) A1_[i] = NPU[i]; EVAL(t); WORTH(SCT * SCT) for (i = 0; i < n; i++) ac[i] += NPU[i] - A1_[i]; }", 1)
    s = rep(s, "static inline double p8(double x) { x *= x; x *= x; return x * x; }", "static inline double p8(double x) { if (PWN != 4) return pow(x, 2 * PWN); x *= x; x *= x; return x * x; }\n#define WORTH" + FIELD.split("#define WORTH")[1] + "#define SEF(i) sqrt(SCT * SCT + LAM * YI[i])", 1)
    s = rep(s, "p8(sg[i] / SCT)", "p8(sg[i] / SEF(i))", 3); s = rep(s, "                S[0] = Sv[0] = 0; for (int s = 0;", "                int was = ACT && KEEPB; if (was) MARK\n                S[0] = Sv[0] = 0; for (int s = 0;", 1)
    return rep(s, "{ L[i] = r[i] * sqrt(l2); st[i] = 2; })", "{ L[i] = r[i] * sqrt(l2); st[i] = 2; })\n                if (was) { for (int i = 0; i < nc; i++) A1_[i] = NPU[i]; WHOLE(nc, r, v, m, L[i] * L[i] / (r[i] * r[i]), SCT * SCT, p->a0, G, mean_, Epush(p, D, D0_) * p->push) WORTH(SCT * SCT) for (int i = 0; i < nc; i++) a[i] += NPU[i] - A1_[i]; }", 1)
def build(name, so, flags):
    s = change(name, open(W7.BIG + "/" + name.replace("gwp_", "gwp7_")).read()); c, o = BIG + "/" + name.replace("gwp_", "gwp9_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
N7 = W7.NEW; NEW = build("gwp_cluster.c", "cl9.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal9.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = N7[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "node_f", "al_now", "y_now"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
put = W6.put; num = lambda x, k, t=C.c_double: t.in_dll(x, k).value
def rule(n=4, lam=None, keep=1, wrong=0):
    """the switch of the next runs, in both programs; the field starts from no push"""
    W7.NEW = NEW; W7.use(NEW)
    for x in NEW: put(x, PWN=n, LAM=LAMS[n] if lam is None else lam, KEEPB=keep, WRONG=wrong, HOLDY=0); x.field_reset()
def note(x): return dict(field=num(x, "FLD"), its=num(x, "ITS", C.c_long) / max(1, num(x, "CALLS", C.c_long)), open=num(x, "OPEN", C.c_long), fold=num(x, "FOLD", C.c_long), far=num(x, "FAR"))
arr = lambda x, k, n: np.ctypeslib.as_array(getattr(x, k)(), (n,)).copy()
def band(s, R):
    """on the nodes from 2 kpc to R: smallest M, deepest push over s_c^2, fastest random speed over s_c and over the local switch speed, share of the charge there with M below 0"""
    x = NEW[1]; N = x.node_count(); r = .01 * np.exp(num(x, "HN") * np.arange(N)); y, q, n = (arr(x, k, N) for k in ("node_y", "node_q", "node_n")); c, lam, p = x.sct_now() ** 2, num(x, "LAM"), num(x, "PWN"); s2 = c + lam * y; X = q / s2; t = X ** p; M = 1 - 2 / 3 * y / s2 * p * p * X ** (p - 1) * (1 - t) / (1 + t) ** 3; k = (r > 2) & (r < R) & (n > 0)
    return [float(M[k].min()), float(y[k].max() / c), float((q[k].max() / c) ** .5), float(X[k].max() ** .5), float(n[k & (M < 0)].sum() / n[k].sum())] if k.any() else [9., 0., 0., 0., 0.]
def galaxy(foot, M, i, x, n=4, lam=None, keep=1, **k):
    rule(n, lam, keep); old, W4.band = W4.band, band
    try: o = W7.galaxy(foot, M, i, x, **k)
    finally: W4.band = old
    return {**o, **note(NEW[1])}
def cluster(kind, foot, e, x, n=4, lam=None, keep=1, **k): rule(n, lam, keep); return {**W7.cluster(kind, foot, e, x, **k), **note(NEW[0])}
