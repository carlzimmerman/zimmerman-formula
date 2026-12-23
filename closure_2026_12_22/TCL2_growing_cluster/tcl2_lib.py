"""TCL2 library: starts, runs and reads the growing clusters (tcl2.c). FROZEN_CRITERIA.md 5b7a639488, section 2. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, math, ctypes, json, subprocess; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/tcl2"; os.makedirs(BIG, exist_ok=True)
SO = BIG + "/tcl2.dylib"
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(HERE + "/tcl2.c"): subprocess.check_call(["clang", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", SO + str(os.getpid()), HERE + "/tcl2.c", "-lm"]); os.replace(SO + str(os.getpid()), SO)
LIB = ctypes.CDLL(SO); LIB.tcl2_run.restype = ctypes.c_long
G = 4.301969083190199e-06; TU = .977792221; H0 = .0674; F = 5.41; OM = .0224 * (1 + F) / .674 ** 2; OL = 1 - OM; RC = 3 * H0 ** 2 / (8 * math.pi * G); RM = OM * RC; RCOLD = RM * F / (1 + F)
A0 = {"canonical": 2888.307771, "alt": 3490.54384}; FT = ("canonical", "alt"); RAD = np.array([50., 100., 150., 200., 300., 500., 700., 1000.])
BODY = {"xcop": dict(z=.06, Mt=144.0e12, r=[20, 30, 50, 70, 100, 150, 200, 300, 400, 500, 600, 700, 1000, 1200, 2000], m=[.276, .462, .799, 1.158, 1.812, 3.242, 5.152, 10.11, 16.42, 23.87, 32.04, 40.81, 68.18, 86.41, 144.0]),
        "clash": dict(z=.35, Mt=184.7e12, r=[20, 30, 50, 70, 100, 150, 200, 300, 400, 500, 600, 2000], m=[.260, .509, 1.140, 1.940, 3.407, 6.154, 9.361, 18.09, 28.86, 41.31, 55.42, 184.7])}
KL = lambda b: (-b + np.sqrt(b * b + 4 * b)) / 2
aoft = lambda t: (OM / OL) ** (1 / 3) * np.sinh(1.5 * math.sqrt(OL) * H0 * t) ** (2 / 3); tofa = lambda a: math.asinh((a ** 3 * OL / OM) ** .5) / (1.5 * math.sqrt(OL) * H0); Hof = lambda a: H0 * math.sqrt(OM / a ** 3 + OL)
def grow(a):
    x = np.linspace(1e-4, a, 20001)[1:]; y = 1 / (x * np.sqrt(OM / x ** 3 + OL)) ** 3; I = np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)) + 0.4 * x[0] ** 2.5 / OM ** 1.5; return 2.5 * OM * math.sqrt(OM / a ** 3 + OL) * I
p_ = lambda x: x.ctypes.data_as(ctypes.POINTER(ctypes.c_double)); pi_ = lambda x: x.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
def call(par, r, v, L, m, st, rb, vb, mb, body, ts, rad, maxstep=20000000):
    lr, lm = np.log(np.array(body["r"], float)), np.log(np.array(body["m"], float) / body["m"][-1]); out = np.zeros((len(ts), len(rad), 2)); info = np.zeros(8); keys = ("a0", "D0", "eta", "tau", "H0", "Om", "OL", "rhoc0", "j", "Mt", "Hobs", "t0", "t1", "rmin", "c1", "c2", "still", "Mbfix", "push"); P = np.array([float(par[k]) for k in keys]); ts = np.ascontiguousarray(ts, float); rad = np.ascontiguousarray(rad, float)
    n = LIB.tcl2_run(p_(P), len(r), p_(r), p_(v), p_(L), p_(m), pi_(st), len(rb), p_(rb), p_(vb), p_(mb), len(lr), p_(lr), p_(lm), len(ts), p_(ts), len(rad), p_(rad), p_(out), p_(info), ctypes.c_long(maxstep)); return out, info, n
def start(kind, e, nc=(12000, 4000), nb=(2250, 750), zi=30.):
    B = BODY[kind]; M0 = (1 + F) * B["Mt"]; ai = 1 / (1 + zi); aobs = 1 / (1 + B["z"]); g = grow(ai) / grow(aobs); f = OM / ai ** 3 / (OM / ai ** 3 + OL); f = f ** .55
    def sh(n):
        ed = np.concatenate([np.linspace(0, M0, n[0] + 1), np.linspace(M0, 6 * M0, n[1] + 1)[1:]]); M = .5 * (ed[1:] + ed[:-1]); d = 1.686 * (np.maximum(M, .02 * M0) / M0) ** -e * g; r = (3 * M / (4 * math.pi * RM / ai ** 3 * (1 + d))) ** (1 / 3); return r, Hof(ai) * r * (1 - f * d / 3), np.diff(ed)
    r, v, m = sh(nc); rb, vb, mb = sh(nb); return ai, aobs, [np.ascontiguousarray(x) for x in (r, v, m * F / (1 + F), rb, vb, mb / (1 + F))]
def run(kind, foot, tau, j, e, y0=.08, eta=.003, push=1., scale=2, step=.5, span=2., D0=None):
    B = BODY[kind]; ai, aobs, (r, v, m, rb, vb, mb) = start(kind, e, (12000 * scale, 4000 * scale), (2250 * scale, 750 * scale)); t1 = tofa(aobs); ts = np.arange(t1 - span / TU, t1 + 1e-9, .02 / TU); st = np.zeros(len(r), np.int32); L = np.zeros(len(r))
    par = dict(a0=A0[foot], D0=y0 / (1 + y0) if D0 is None else D0, eta=eta, tau=tau / TU if tau else 0, H0=H0, Om=OM, OL=OL, rhoc0=RCOLD, j=j, Mt=B["Mt"], Hobs=Hof(aobs), t0=tofa(ai), t1=t1, rmin=10., c1=.05 * step, c2=.1 * step, still=0, Mbfix=0, push=push)
    out, info, n = call(par, r, v, L, m, st, rb, vb, mb, B, ts, RAD); K = G * out[..., 0] / (A0[foot] * RAD ** 2); b = G * out[..., 1] / (A0[foot] * RAD ** 2); q = K / KL(b)
    return dict(kind=kind, foot=foot, tau=tau, j=j, e=e, y0=y0, eta=eta, push=push, scale=scale, step=step, q=q.mean(0).tolist(), qmax=q.max(0).tolist(), q100=q[:, 1].tolist(), K=K.mean(0).tolist(), b=b.mean(0).tolist(), body=info[0] / B["Mt"], Emax=info[2], steps=int(n), done=bool(info[3] >= t1 - 1e-6), M1000=float(out[..., 0].mean(0)[-1]))
