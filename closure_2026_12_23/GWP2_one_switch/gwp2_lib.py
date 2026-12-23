"""GWP2 library: GWP1's programs with one switch for push and loss. The two C cores are GWP1's files with the loss lines below replaced (each must be found exactly once); nothing else is changed.
F = 1/(1 + (s/s_c)^8) multiplies the push (GWP1's rule B) and the rate of the loss, 1/tau, whether there is a push or not.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, ctypes as C; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); G1 = os.path.join(HERE, "..", "..", "closure_2026_12_22", "GWP1_push_that_gives_way"); sys.path.insert(0, G1)
import gwp_lib as L
BIG = L.T.ROOT + "/_external_data/gwp2"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
CHANGE = {"gwp_cluster.c": [("if (!hold[i]) continue; double w = V[s] + (v[i] - V[s]) * f;", "double fi = exp(-dt / p->tau / (1 + p8(sg[i] / p->sc))), w = V[s] + (v[i] - V[s]) * fi;"), ("if (st[i] == 2) L[i] *= f;", "if (st[i] == 2) L[i] *= fi;")],
          "gwp_galaxy.c": [("double u = hold ? V[k] + (v[i] - V[k]) * f : v[i];", "double fi = exp(-h / tau / (1 + pow(SG[i] / P->sc, 8))), u = V[k] + (v[i] - V[k]) * fi;"), ("(1 - f * f) / (R[i] * R[i]); L2[i] *= f * f;", "(1 - fi * fi) / (R[i] * R[i]); L2[i] *= fi * fi;")]}
def build(name, so, flags):
    s = open(os.path.join(G1, name)).read()
    for a, b in CHANGE[name]: assert s.count(a) == 1, (name, a); s = s.replace(a, b)
    c, o = BIG + "/" + name.replace("gwp_", "gwp2_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-I", G1, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
OLD = L.CL, L.GA                                    # GWP1's own cores, for the known answers
NEW = build("gwp_cluster.c", "cl2.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal2.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = L.GA.slow.argtypes, C.c_long; L.CL, L.GA = NEW
END = "GWP2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; FT, SC, TAU = ("canonical", "alt"), 250., 2.
def cluster(kind, foot, e, sc=SC, tau=TAU, j=.35, **k): assert sc < 1e8; return L.cluster(kind, foot, tau, j, e, sc=sc, form=1, **k)
def galaxy(foot, M, i, sc=SC, tau=TAU, j=.35, **k): assert sc < 1e8; return L.galaxy(foot, M, i, tau, sc=sc, form=1, j=j, **k)
