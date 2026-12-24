"""HOP1B, part A: set-up and reading of the shell program hop1b_gal.c (PLAN.md). Growth histories and constants from HEQ4's library, read-only.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, ctypes as C, numpy as np; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, ROOT + "/closure_2026_12_22/HEQ4_threshold_halo_forms"); BIG = ROOT + "/_external_data/hop1b"
import heq4_lib as Q; Q.RH[3e11] = 11.
KS = "G a0 Mb ah lam ratio xR Om H0 rhoc0 rhob0 tc dt D0 eps soft cdt dtmax KX q wb jj sm expand alone half nopay every".split()
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in KS]
FINE = int(os.environ.get("HOP1B_FINE", "2"))  # 2: edges 2.5, places 5 per cent wide (votes, DEPARTURES.md D1); 1: twice as wide
def build():
    c, so = HERE + "/hop1b_gal.c", BIG + "/gal%d.dylib" % FINE; os.makedirs(BIG + "/gal", exist_ok=True)
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(c): t = so + str(os.getpid()); subprocess.check_call(["clang", "-O3", "-ffast-math", "-mcpu=native", "-DFINE=%d" % FINE, "-shared", "-fPIC", "-o", t, c, "-lm"]); os.replace(t, so)
    return C.CDLL(so)
X_ = build(); D_ = np.ctypeslib.ndpointer(float, flags="C"); I_ = np.ctypeslib.ndpointer(np.int32, flags="C"); F = C.c_double; PP = C.POINTER(Par)
X_.start.argtypes = [C.c_uint64]; X_.run.argtypes = [PP, F, F, C.c_int, D_, D_, D_, I_, D_, D_, I_]; X_.run.restype = C.c_long; X_.books.argtypes = [PP, F, C.c_int, D_, D_, D_, I_, D_, D_, D_]; X_.depths.argtypes = [C.c_int, D_]
X_.box.argtypes = [C.c_int, D_, D_, D_, D_, I_, D_, I_, PP, F, C.c_int, D_]
num = lambda k: F.in_dll(X_, k).value; CM2G = 2.0891e-10; TU, T0 = Q.TU, Q.T0
HIST = [(a, g) for a in (.5, 1.) for g in ((1.5, .3), (3., 1.5), (6., 2.5))]
class S: pass
def par(foot, **k): p = dict(G=Q.G, a0=Q.A0[foot], Mb=0., ah=1., lam=0., ratio=0., xR=1., Om=Q.OM, H0=Q.H0, rhoc0=0., rhob0=0., tc=0., dt=1., D0=.08 / 1.08, eps=.003, soft=.2, cdt=.2, dtmax=2 / TU / 1e3, KX=500 * CM2G, q=.15, wb=900., jj=0., sm=1., expand=0., alone=0., half=0., nopay=0., every=4.); p.update(k); return Par(**p)
def halo(foot, M, X, i, s=.5, seed=1, n1=8000, **kw):
    """charge in the Hubble flow at redshift 40, each shell set to turn round when the growth history says (HEQ4's grown, its rule, on my shells)"""
    a, (tc, dt) = HIST[i]; zi = 40.; ti = Q.t_of_z(zi); XM = X * M; n2 = n1 // 2; n3 = 300 * n1 // 8000; m = np.concatenate([np.full(n1 + n2, XM / n1), np.full(n3, 3.5 * XM / n3)]); q = np.cumsum(m) - .5 * m
    z = np.clip(-np.log(np.minimum(q / XM, 1)) / a, 0, 10); de = Q.delta_of(np.array([Q.t_of_z(x) for x in z]) / 2, zi); de0 = float(Q.delta_of(T0 / 2, zi)); de = np.where(q > XM, 1 + (de0 - 1) * np.maximum(q / XM, 1) ** -.6, de)
    o = S(); o.R = (3 * q * (1 + Q.RAT) / Q.RAT / (4 * np.pi * Q.RHO0 * (1 + zi) ** 3 * de)) ** (1 / 3); assert (np.diff(o.R) > 0).all(); n = len(m); o.m, o.v, o.t = m, Q.Hz(zi) * o.R, ti
    rs = np.random.default_rng(1000 + seed); o.mk = (rs.random(n) >= s).astype(np.int32); o.L2 = np.full(n, -1.); o.W = np.zeros(n); o.tr = np.zeros(n, np.int32)
    o.p = par(foot, Mb=M, ah=Q.ah(M), lam=Q.H0 ** 2 * Q.OL, ratio=Q.RAT, xR=(3 * X * M * (1 + Q.RAT) / Q.RAT / (4 * np.pi * Q.RHO0)) ** (1 / 3), rhoc0=Q.RHO0 * Q.RAT / (1 + Q.RAT), rhob0=Q.RHO0 / (1 + Q.RAT), tc=tc / TU, dt=dt / TU, jj=.35, sm=1 - s, expand=1., **kw); o.M, o.X, o.foot = M, X, foot; X_.start(seed); return o
def go(o, tb): X_.run(C.byref(o.p), o.t, tb, len(o.m), o.R, o.v, o.m, o.mk, o.L2, o.W, o.tr); o.t = tb; assert np.isfinite(o.R).all()
def pull(o, rr):
    k = np.argsort(o.R); c = np.cumsum(o.m[k]) - .5 * o.m[k]; q = np.interp(rr, o.R[k], c, left=0.); q = np.where(rr < o.R[k][0], 0, q); z = Q.z_of_t(o.t); c = rr * (1 + z); p = o.p; t = (o.t - p.tc) / p.dt + .5; w = 0. if t <= 0 else 1. if t >= 1 else .5 * (1 - np.cos(np.pi * t)); f = rr / (rr + p.ah)
    return p.G * (q + w * p.Mb * f * f + (1 - w) * q / p.ratio + w * (4 * np.pi / 3 * p.rhob0 * c ** 3 - p.Mb * np.minimum(1, c / p.xR) ** 3)) / rr ** 2
def galaxy(foot, M, X, i, last=1., extra=None, **kw):
    import time; w = time.time(); o = halo(foot, M, X, i, **kw); R = Q.edge(M, foot, .08); rr = np.unique(np.concatenate([np.geomspace(2., R, 40), [R / 4, R / 2]])); xr = np.array(extra) if extra is not None else rr; te = T0 - last / TU; tk = []
    for t in np.append(np.arange(1., te * TU, 1.) / TU, te): go(o, t); k = o.R < R; tk.append([round(o.t * TU, 2)] + [float(o.m[k & (o.mk == j)].sum() / max(o.m[k].sum(), 1e-9)) for j in (0, 1, 2)])
    G, H = [pull(o, rr)], [pull(o, xr)]
    for t in np.linspace(te, T0, 26)[1:]: go(o, t); G.append(pull(o, rr)); H.append(pull(o, xr))
    lw = lambda r: Q.A0[foot] * Q.law(Q.gb(M, r) / Q.A0[foot]); d = np.log10(np.mean(G, 0) / lw(rr)); k = rr <= R / 2 * 1.001; k[-1] = True; j = int(np.argmax(np.abs(np.where(k, d, 0)))); I = o.R < R; mi = o.m[I].sum(); yy = np.zeros(len(o.m)); X_.depths(len(o.m), yy)
    b = np.histogram(o.R[I & (o.mk == 0)], [0, 2, 5, 10, 20, 50, 100, 400], weights=o.m[I & (o.mk == 0)])[0]; a = np.histogram(o.R[I], [0, 2, 5, 10, 20, 50, 100, 400], weights=o.m[I])[0]
    return dict(foot=foot, M=M, X=X, i=i, on=bool((np.abs(d[k]) <= .1).all()), worst=float(d[j]), at=float(rr[j]), half=float(d[np.argmin(abs(rr - R / 2))]), edge=float(d[-1]), R=R, rr=rr.tolist(), d=d.tolist(), dx=np.log10(np.mean(H, 0) / lw(xr)).tolist(), str_in=float(o.m[I & (o.mk == 0)].sum() / mi), free=float(o.m[I & (o.mk == 2)].sum() / mi), str_by_r=(b / np.maximum(a, 1)).round(4).tolist(), warm=float((o.m * o.W)[I].sum() / mi), track=tk, turned=float(o.m[o.tr > 0].sum()), over=num("nover"), paid=num("paid"), minw=num("minw") * float(o.m[0]), nbrk=num("nbrk"), touch=num("ntouch"), steps=num("nstep"), sec=time.time() - w)
