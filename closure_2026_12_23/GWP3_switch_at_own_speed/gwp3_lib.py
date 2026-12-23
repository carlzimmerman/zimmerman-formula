"""GWP3 library: GWP2's programs with the switch speed s_c(z) = s_c(0) (H0/H(z))^QZ. QZ = 0 is GWP2 (the known answer), QZ = 1 this lane. The two C cores are GWP1's files with GWP2's loss lines and the lines below replaced (each must be found exactly once).
OWN: s_c(0) = v*(0)/sqrt 2, v*(z) = a0/(10 (1 + 5.41) H(z)). SCALED: 0.3094 v*(z).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); G2 = os.path.join(HERE, "..", "GWP2_one_switch"); sys.path.insert(0, G2)
import gwp2_lib as W; L, G1, T = W.L, W.G1, W.L.T; BIG = T.ROOT + "/_external_data/gwp3"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
FT = ("canonical", "alt"); END = "GWP3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def sub(s, ab):
    for a, b in ab: assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    return s
OUT_ = "\ndouble sct_now(void) { return SCT; }\n"
def source(name):
    s = sub(open(os.path.join(G1, name)).read(), W.CHANGE[name])
    if name == "gwp_cluster.c":
        return sub(s, [("static const double G = 4.301969083190199e-06;", "static const double G = 4.301969083190199e-06; double QZ = 0; static double SCT = 0;" + OUT_),
                       ("double D0 = p->still ? p->D0 : p->D0 * H / p->H0,", "SCT = p->still || QZ == 0 ? p->sc : p->sc * pow(p->H0 / H, QZ); double D0 = p->still ? p->D0 : p->D0 * H / p->H0,"),
                       ("E /= 1 + p8(sg[i] / p->sc);", "E /= 1 + p8(sg[i] / SCT);"), ("(1 + p8(sg[i] / p->sc)))", "(1 + p8(sg[i] / SCT)))")])
    h = sub(open(os.path.join(G1, "gwp_heq4.c")).read(), [("static double FAC = 1;", "double QZ = 0; static double SCT = 0;" + OUT_ + "static double FAC = 1;"),
        ("double D0 = tab(TD, P, t), w = tab(Tw, P, t), rho = mean_c(P, t), at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, cr = 0, om = 0; \\", "SCT = QZ == 0 ? P->sc : P->sc * pow(P->Om / a3_of(P, t) + 1 - P->Om, -.5 * QZ); double D0 = tab(TD, P, t), w = tab(Tw, P, t), rho = mean_c(P, t), at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, cr = 0, om = 0; \\"),
        ("FAC = 1 / (1 + pow(SG[i] / P->sc, 8));", "FAC = 1 / (1 + pow(SG[i] / SCT, 8));")])
    return sub(s, [('#include "gwp_heq4.c"', h), ("pow(SG[i] / P->sc, 8)", "pow(SG[i] / SCT, 8)")])
def build(name, so, flags):
    s = source(name); c, o = BIG + "/" + name.replace("gwp_", "gwp3_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
NEW = build("gwp_cluster.c", "cl3.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal3.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = L.GA.slow.argtypes, C.c_long; L.CL, L.GA = NEW
for x in NEW: x.sct_now.restype = C.c_double
def fall(q):
    for x in NEW: C.c_double.in_dll(x, "QZ").value = float(q)
fall(1)
H0SI = 67.4e3 / 3.0856775814913673e22; vstar = lambda f: {"canonical": 9.3603e-11, "alt": 1.1312e-10}[f] / (10 * 6.41 * H0SI) / 1e3
Q = dict(OWN=1 / math.sqrt(2), SCALED=.3094); SC = {(s, f): Q[s] * vstar(f) for s in Q for f in FT}; TAU = 2.
def cluster(kind, foot, e, sc, tau=TAU, j=.35, **k): assert sc < 1e8; return L.cluster(kind, foot, tau, j, e, sc=sc, form=1, **k)
def galaxy(foot, M, i, sc, tau=TAU, j=.35, **k): assert sc < 1e8; return L.galaxy(foot, M, i, tau, sc=sc, form=1, j=j, **k)
