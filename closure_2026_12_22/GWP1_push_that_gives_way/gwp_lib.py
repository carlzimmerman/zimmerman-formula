"""GWP1 library: TCL2's clusters and HEQ5's galaxies with a push that gives way. FROZEN_CRITERIA.md cb38fd54eb. Starts, bodies and histories come from tcl2_lib and heq4_lib unchanged; only the two C cores are this folder's.
Rule A: E <= Ec (sc 1e30). Rule B: E times 1/(1 + (s/sc)^8) (Ec 1e30). form 1: loss everywhere; 2: only where the push holds.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, ctypes as C, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("TCL2_growing_cluster", "HEQ4_threshold_halo_forms", "TCL1_threshold_clock_in_clusters"): sys.path.insert(0, os.path.join(HERE, "..", d))
import numpy as np, tcl2_lib as T, heq4_lib as Q
BIG = T.ROOT + "/_external_data/gwp1"; os.makedirs(BIG + "/cl", exist_ok=True); os.makedirs(BIG + "/gal", exist_ok=True)
END = "GWP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; FT = ("canonical", "alt")
def build(src, name, flags):
    so = BIG + "/" + name; s = [HERE + "/" + x for x in src]
    if not os.path.exists(so) or os.path.getmtime(so) < max(os.path.getmtime(x) for x in s): subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", so + str(os.getpid()), s[0], "-lm"]); os.replace(so + str(os.getpid()), so)
    return C.CDLL(so)
CL = build(["gwp_cluster.c"], "cl.dylib", ["-ffast-math"]); CL.gwp_run.restype = C.c_long
GA = build(["gwp_galaxy.c", "gwp_heq4.c"], "gal.dylib", [])
# ---------------------------------------------------------------- clusters
KEYS = ("a0", "D0", "eta", "tau", "H0", "Om", "OL", "rhoc0", "j", "Mt", "Hobs", "t0", "t1", "rmin", "c1", "c2", "still", "Mbfix", "push", "Ec", "sc", "form")
def call(par, r, v, L, m, st, rb, vb, mb, body, ts, rad, maxstep=20000000):
    lr, lm = np.log(np.array(body["r"], float)), np.log(np.array(body["m"], float) / body["m"][-1]); out = np.zeros((len(ts), len(rad), 2)); info = np.zeros(8); par = {"Ec": 1e30, "sc": 1e30, "form": 1, **par}
    pr = np.array([float(par[k]) for k in KEYS]); ts = np.ascontiguousarray(ts, float); rad = np.ascontiguousarray(rad, float); p_, pi_ = T.p_, T.pi_
    n = CL.gwp_run(p_(pr), len(r), p_(r), p_(v), p_(L), p_(m), pi_(st), len(rb), p_(rb), p_(vb), p_(mb), len(lr), p_(lr), p_(lm), len(ts), p_(ts), len(rad), p_(rad), p_(out), p_(info), C.c_long(maxstep)); return out, info, n
def cluster(kind, foot, tau, j, e, Ec=1e30, sc=1e30, form=1, y0=.08, eta=.003, push=1., scale=2, step=.5, span=2., rad=None):
    B = T.BODY[kind] if isinstance(kind, str) else kind; name = kind if isinstance(kind, str) else B["name"]; rad = T.RAD if rad is None else np.array(rad, float)
    ai, aobs, (r, v, m, rb, vb, mb) = (T.start if isinstance(kind, str) else start_of)(kind, e, (12000 * scale, 4000 * scale), (2250 * scale, 750 * scale)); t1 = T.tofa(aobs); ts = np.arange(t1 - span / T.TU, t1 + 1e-9, .02 / T.TU); st = np.zeros(len(r), np.int32); L = np.zeros(len(r))
    par = dict(a0=T.A0[foot], D0=y0 / (1 + y0), eta=eta, tau=tau / T.TU if tau else 0, H0=T.H0, Om=T.OM, OL=T.OL, rhoc0=T.RCOLD, j=j, Mt=B["Mt"], Hobs=T.Hof(aobs), t0=T.tofa(ai), t1=t1, rmin=10., c1=.05 * step, c2=.1 * step, still=0, Mbfix=0, push=push, Ec=Ec, sc=sc, form=form)
    out, info, n = call(par, r, v, L, m, st, rb, vb, mb, B, ts, rad); K = T.G * out[..., 0] / (T.A0[foot] * rad ** 2); b = T.G * out[..., 1] / (T.A0[foot] * rad ** 2); q = K / T.KL(b)
    return dict(kind=name, foot=foot, tau=tau, j=j, e=e, Ec=Ec, sc=sc, form=form, y0=y0, push=push, scale=scale, step=step, q=q.mean(0).tolist(), qmin=q.min(0).tolist(), qmax=q.max(0).tolist(), K=K.mean(0).tolist(), b=b.mean(0).tolist(), body=info[0] / B["Mt"], Emax=info[2], steps=int(n), done=bool(info[3] >= t1 - 1e-6))
def start_of(B, *a):
    """TCL2's start for a body that is not one of its two"""
    T.BODY["__x"] = B; return T.start("__x", *a)
# ---------------------------------------------------------------- galaxies
class Par(C.Structure):
    _fields_ = Q.Par._fields_ + [(k, C.c_double) for k in ("Ec", "sc", "form")]
Q.Par = Par; Q.RH[3e11] = 11.; V, VI, F, PP = Q.V, Q.VI, Q.F, C.POINTER(Par)
GA.slow.argtypes, GA.slow.restype = [PP, F, F] + [V] * 3 + [VI] + [V] * 4 + [F] * 3 + [V] * 2, C.c_long
def galaxy(foot, M, i, tau, Ec=1e30, sc=1e30, form=1, y0=.08, j=.35, each=6, lim="HUBBLE"):
    """HEQ5's run i. Radii from 2 kpc, the let-go radius R, log10 of the mean pull of the last 1 Gyr over the law's, that pull, the run"""
    s, t = Q.grown(foot, M, lim, Q.REAL[i], streams=True, j=j, y0=y0, each=each); s.p.Ec, s.p.sc, s.p.form = Ec, sc, form; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1)
    def go(ta, tb):
        s.steps += GA.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone); assert np.isfinite(s.R).all()
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); g = S[:, 3].mean(0); return rr, R, np.log10(g / (Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]))), g, s
def on_law(rr, R, d, line=.10):
    """every read radius from 2 kpc to R/2, and R: inside the line?, the worst miss, where"""
    k = rr <= R / 2 * 1.001; k[-1] = True; w = int(np.argmax(np.abs(d[k]))); return bool((np.abs(d[k]) <= line).all()), float(d[k][w]), float(rr[k][w])
