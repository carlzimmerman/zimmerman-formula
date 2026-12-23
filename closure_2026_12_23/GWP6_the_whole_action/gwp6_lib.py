"""GWP6 library: GWP4's two programs with the whole action (FROZEN_CRITERIA.md section 2, 05b9fe1d8a): the push and the change of the speed are the exact derivatives of one energy that lives on nodes in ln r.
Lines below replaced, each found exactly once; gravity, supply, histories and the loss by hand are GWP4's.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP4_switch_from_an_action"))
import gwp4_lib as W4, numpy as np; W3, L, T, Q, FT, SC = W4.W3, W4.L, W4.T, W4.Q, W4.FT, W4.SC; BIG4, BIG = W4.BIG, T.ROOT + "/_external_data/gwp6"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GWP6; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
NODES = r"""
#include <string.h>
#define NN 700
#define NSH 200000
double HN = .04879016416943201, BAND = 1, STP = 6; /* nodes 5 per cent apart; BAND 0: the change of the speed left out; STP: how finely a crossing is stepped */
static double nN[NN], nP[NN], nT[NN], nS[NN], nF[NN], nG[NN], nY[NN], nU[NN], nQ[NN], NPU[NSH], AL[NSH], BE[NSH]; static int NND = 0, ACT = 0; static const double RN0 = .01; static double RO_[NSH], DR_[NSH], A1_[NSH], PW[NSH][3], PD[NSH][3], PT[NSH]; static int PJ[NSH]; long EXTRA = 0;
double *node_calm(void) { return nS; } int node_count(void) { return NND; }
static inline int place(double r, double *w, double *d) { double s = log(r / RN0) / HN; if (s < 1) s = 1; if (s > NND - 2) s = NND - 2; int j = (int)(s + .5); s -= j; double g = 1 / (HN * r); w[0] = .5 * (.5 - s) * (.5 - s); w[1] = .75 - s * s; w[2] = .5 * (.5 + s) * (.5 + s); d[0] = -(.5 - s) * g; d[1] = -2 * s * g; d[2] = (.5 + s) * g; return j - 1; }
/* PUSHOF(D): the clock's push over a0 for a flux D; T2: sideways speed squared of shell i */
#define WHOLE(n, r, v, m, T2, c2, a0, Gn, mean, PUSHOF) { NND = (int)(log(1e6 / RN0) / HN) + 3; if (NND > NN) NND = NN; for (int j = 0; j < NND; j++) nN[j] = nP[j] = nT[j] = 0; \
  for (int i = 0; i < n; i++) { double *w = PW[i]; int j = PJ[i] = place(r[i], w, PD[i]); double z = v[i] * v[i] + (PT[i] = (T2)); for (int k = 0; k < 3; k++) { double g = m[i] * w[k]; nN[j + k] += g; nP[j + k] += g * v[i]; nT[j + k] += g * z; } } \
  double Qs = 0, R1 = RN0, f1 = exp(HN); static double nI[NN]; for (int j = 0; j < NND; j++) { nF[j] = 1; nG[j] = nU[j] = nQ[j] = 0; if (nN[j] > 0) { nU[j] = nP[j] / nN[j]; double q = (nT[j] / nN[j] - nU[j] * nU[j]) / 3; if (q < 0) q = 0; nQ[j] = q; double x = q / (c2), x3 = x * x * x; nF[j] = 1 / (1 + x3 * x); nG[j] = -4 * x3 / (c2) * nF[j] * nF[j]; } \
    nS[j] = nN[j] * nF[j]; Qs += nS[j]; double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0; for (int k = -1; k < 2; k++) { double x = rm + k * .7745966692414834 * h2, D = Gn * (Qs - (mean) * x * x * x) / (a0 * x * x); s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); } nI[j] = a0 * s * h2; R1 *= f1; } \
  nY[NND - 1] = 0; ACT = 0; for (int j = NND - 2; j >= 0; j--) { nY[j] = nY[j + 1] + nI[j]; if (fabs(nY[j] * nG[j]) > 1.5e-3) ACT = 1; } \
  for (int i = 0; i < n; i++) { int j = PJ[i]; double *w = PW[i], *d = PD[i], p = 0, al = 0, be = 0, z = PT[i]; for (int k = 0; k < 3; k++) { int g = j + k; double du = v[i] - nU[g], yG = nY[g] * nG[g]; p -= nY[g] * nF[g] * d[k] + yG * (d[k] * ((du * du + z) / 3 - nQ[g]) - 2. / 3 * w[k] * z / r[i]); al += 2. / 3 * w[k] * yG; be += 2. / 3 * w[k] * yG * nU[g]; } NPU[i] = p; AL[i] = al; BE[i] = be; } }
"""
CH = {"gwp_cluster.c": [("static const double G = 4.301969083190199e-06;", "static const double G = 4.301969083190199e-06;" + NODES),
        ("for (int i = 0; i < nc; i++) { v[i] += .5 * dt * a[i]; r[i] += dt * v[i]; if (r[i] < p->rmin)", """for (int i = 0; i < nc; i++) v[i] += .5 * dt * a[i];
            if (ACT) WHOLE(nc, r, v, m, L[i] * L[i] / (r[i] * r[i]), SCT * SCT, p->a0, G, mean_, Epush(p, D, D0_) * p->push)
            for (int i = 0; i < nc; i++) { RO_[i] = r[i]; DR_[i] = v[i] + BAND * (AL[i] * v[i] - BE[i]); r[i] += dt * DR_[i]; }
            if (ACT) { EXTRA++; for (int i = 0; i < nc; i++) if (r[i] < p->rmin) r[i] = p->rmin; WHOLE(nc, r, v, m, L[i] * L[i] / (r[i] * r[i]), SCT * SCT, p->a0, G, mean_, Epush(p, D, D0_) * p->push) for (int i = 0; i < nc; i++) r[i] = RO_[i] + .5 * dt * (DR_[i] + v[i] + BAND * (AL[i] * v[i] - BE[i])); }
            for (int i = 0; i < nc; i++) { if (r[i] < p->rmin)"""),
        ("            for (int kk = 0; kk < nf; kk++) vb[q[kk]] += .5 * dt * ab[q[kk]];", """            if (ACT) { for (int i = 0; i < nc; i++) A1_[i] = NPU[i]; WHOLE(nc, r, v, m, L[i] * L[i] / (r[i] * r[i]), SCT * SCT, p->a0, G, mean_, Epush(p, D, D0_) * p->push) for (int i = 0; i < nc; i++) { double z = NPU[i] - A1_[i]; v[i] += .5 * dt * z; a[i] += z; } }
            for (int kk = 0; kk < nf; kk++) vb[q[kk]] += .5 * dt * ab[q[kk]];"""),
        ("double Emax = 0; int first = 1;", "double Emax = 0, D0_ = 0, mean_ = 0; int first = 1;"),
        ("        for (int s = 0; s < nc; s++) {\n            int i = o[s]; double x = r[i]; while (k < nf", "        D0_ = D0; mean_ = mean; WHOLE(nc, r, v, m, L[i] * L[i] / (r[i] * r[i]), SCT * SCT, p->a0, G, mean, Epush(p, D, D0) * p->push)\n        for (int s = 0; s < nc; s++) {\n            int i = o[s]; double x = r[i]; while (k < nf"),
        ("L[i] * L[i] / (x * x * x) + p->a0 * E;", "L[i] * L[i] / (x * x * x) + NPU[i];"),
        ("d2 = p->c2 * x / (fabs(v[i]) + 1e-9);", "d2 = p->c2 * (ACT ? 2 / STP : 1) * x / (fabs(v[i]) + 1e-9);")],
      "gwp_galaxy.c": [("#define NM 20000", NODES + "#define NM 20000"),
        ("c = 0, cq = 0, cr = 0, om = 0; \\", "c = 0, cq = 0, cr = 0, om = 0, dE_; WHOLE(n, R, v, m, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, SCT * SCT, P->a0, P->G, 4 * M_PI / 3 * rho, push_of(D, D0, P->eps, &dE_) * P->push) \\"),
        ("if (L2[i] > 0) { ac[i] += L2[i] / (R[i] * R[i] * R[i]); o +=", "ac[i] += NPU[i] - P->a0 * E[i]; if (L2[i] > 0) { ac[i] += L2[i] / (R[i] * R[i] * R[i]); o +="),
        ("double s = fabs(v[i]) / (R[i] + .05) * 2; if (s > om) om = s; } hn", "double s = fabs(v[i]) / (R[i] + .05) * (ACT ? STP : 2); if (s > om) om = s; } hn"),
        ("for (i = 0; i < n; i++) { v[i] += .5 * h * ac[i]; R[i] += h * v[i]; if (R[i] < P->rmin) { R[i] = 2 * P->rmin - R[i]; if (R[i] < P->rmin) R[i] = P->rmin; v[i] = fabs(v[i]); } }\n    t += h; st++;\n    AC2;\n    for (i = 0; i < n; i++) v[i] += .5 * h * ac[i];\n    if (tau > 1e8)", """for (i = 0; i < n; i++) v[i] += .5 * h * ac[i];
    if (ACT) EVAL(t); /* the fields at the new momentum */
    for (i = 0; i < n; i++) { RO_[i] = R[i]; DR_[i] = v[i] + BAND * (AL[i] * v[i] - BE[i]); R[i] += h * DR_[i]; }
    if (ACT) { EXTRA++; for (i = 0; i < n; i++) if (R[i] < P->rmin) R[i] = P->rmin; EVAL(t + h); for (i = 0; i < n; i++) R[i] = RO_[i] + .5 * h * (DR_[i] + v[i] + BAND * (AL[i] * v[i] - BE[i])); }
    for (i = 0; i < n; i++) { if (R[i] < P->rmin) { R[i] = 2 * P->rmin - R[i]; if (R[i] < P->rmin) R[i] = P->rmin; v[i] = fabs(v[i]); } }
    t += h; st++;
    AC2;
    for (i = 0; i < n; i++) v[i] += .5 * h * ac[i];
    if (ACT) { for (i = 0; i < n; i++) A1_[i] = NPU[i]; EVAL(t); for (i = 0; i < n; i++) { double z = NPU[i] - A1_[i]; v[i] += .5 * h * z; ac[i] += z; } }
    if (tau > 1e8)"""),
        ("long slow(const Par *P,", """#define EVAL(tt) { double D0 = tab(TD, P, tt), rho = mean_c(P, tt), dE_; SCT = QZ == 0 ? P->sc : P->sc * pow(P->Om / a3_of(P, tt) + 1 - P->Om, -.5 * QZ); WHOLE(n, R, v, m, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, SCT * SCT, P->a0, P->G, 4 * M_PI / 3 * rho, push_of(D, D0, P->eps, &dE_) * P->push) }
long slow(const Par *P,""")]}
def build(name, so, flags):
    s = W3.sub(W3.sub(W3.source(name), W4.CH[name]), CH[name]); c, o = BIG + "/" + name.replace("gwp_", "gwp6_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
NEW4 = W4.NEW; NEW = build("gwp_cluster.c", "cl6.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal6.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = NEW4[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW: x.sct_now.restype = C.c_double; x.node_calm.restype = C.POINTER(C.c_double)
W4.NEW = NEW; L.CL, L.GA = NEW; H5 = .04879016416943201
def put(x, **k): [setattr(C.c_double.in_dll(x, a), "value", float(b)) for a, b in k.items()]
fine = lambda nodes: min(1., nodes / 5)  # steps are finer by as much as the nodes are closer than 5 per cent
def cluster(kind, foot, e, nodes=3., scale=2, sc=None, step=None, tau=2.): put(NEW[0], HN=math.log(1 + nodes / 100), STP=6 / fine(nodes)); return W4.cluster(kind, foot, e, "OWN", tau=tau, scale=scale, step=step or .5 * fine(nodes), sc=sc)
_grown = Q.grown
def galaxy(foot, M, i, nodes=5., each=6, sc=None, tau=2.):
    put(NEW[1], HN=math.log(1 + nodes / 100), STP=6 / fine(nodes)); Q.grown = lambda *a, **k: _grown(*a, **{**k, "cdt": .1 * fine(nodes)}); rr, R, d, g, B = W4.galaxy(foot, M, i, "OWN", tau=tau, each=each, sc=sc); Q.grown = _grown; y, w, a = L.on_law(rr, R, d); return dict(on=y, worst=w, at=a, R=R, rr=rr.tolist(), d=d.tolist(), g=g.tolist(), band=B)
