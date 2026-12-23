"""OPR8 step 2: two equal galaxies with halos soft where held, solved together in axial symmetry (criteria section 3, checks a, c, d). python3 -B opr8_two.py check | table <theta> -> opr8_two_<...>.out, tables in OPR8_SCRATCH/two_<theta>.npz.
Finite volumes in (rho, z >= 0), mirror plane at z = 0, charge Q at z = d/2 inside R, spread as the law asks round a point of baryons (uniform ball in the linear checks); the key is forced off only inside 0.3 R, where the pull is far above the switch. Solved by repeated linear solves (the conduction F/u and the stiffness share W from the last field). Force 1: pressure on the mid-plane, integral of e. Force 2: charge times the slope of S (own field cancels on a mesh symmetric about the ball). Units: 1/mu, a0, Coulomb force = Q^2/d^2."""
import os, sys, time; from opr8_amp import *; import scipy.sparse as sp; from scipy.sparse.linalg import splu
def stretch(h0, hmax, n0, g, end):
    """edges from 0: n0 cells of h0, then growing by g up to hmax, until end"""
    e = [0.]; h = h0
    while e[-1] < end: e.append(e[-1] + h); h = h if len(e) <= n0 else min(h * g, hmax)
    return np.array(e)
def en(v, s, th):
    J = lambda w: w * w / 2 - w + np.log1p(w); o = v * v / 2 - J(v)
    if th is None: return o + s * s / 2
    a = u1of(s, th); X = a * a / (1 + a); g = lambda w: Jp(a) * (a - w) - (J(a) - J(w)); return o + np.where(v >= a, 0, th * np.where(v >= X, g(v), g(X) + X - np.log1p(X) - v + np.log1p(v)))
HOLD = .3                                                                                       # the key is forced off only this far out; beyond, the term decides
def solve(q, d, R, th, fine=1., linear=False, itmax=500, tol=2e-5):
    n = 9 * fine; far = d / 2 + 9.; h0 = R / n; g = 1 + .09 / fine; hm = .22 / fine; re = stretch(h0, hm, int(1.3 * n), g, far); up = stretch(h0, hm, int(1.3 * n), g, far - d / 2 + 0.); dn = stretch(h0, hm, int(1.3 * n), g, d / 2); dn = dn * 1.; k = np.searchsorted(dn, d / 2); lo = dn[:k]; lo = lo if len(lo) > 1 and d / 2 - lo[-1] > .4 * (lo[-1] - lo[-2]) else lo[:-1]; ze = np.unique(np.r_[0., d / 2 - lo[::-1], d / 2 + up[1:]])
    r, z = (re[1:] + re[:-1]) / 2, (ze[1:] + ze[:-1]) / 2; dr, dz = np.diff(re), np.diff(ze); nr, nz = len(r), len(z); ar = (re[1:] ** 2 - re[:-1] ** 2) / 2; V = ar[:, None] * dz[None]                       # volumes over 2 pi
    law_ = th is not None
    if law_: m = q * q / (R * R - q); rg_ = np.linspace(.02 * R, R, 400); U_ = law(m / rg_ ** 2); Qr = rg_ ** 2 * U_ / (1 + U_); den = np.gradient(Qr, rg_) / rg_ ** 2           # the charge that holds the law round a point of baryons m, R^2 = q (q + m)/m
    s2 = 6; off = (np.arange(s2) + .5) / s2; inb = np.zeros((nr, nz)); ZZ = 0.
    for a in off:
        for b in off: x = re[:-1] + a * dr; y = ze[:-1] + b * dz; w_ = np.sqrt(x[:, None] ** 2 + (y[None] - d / 2) ** 2); inb += (w_ < R) * (np.interp(w_, rg_, den) if law_ else 1.) * x[:, None] / r[:, None] / s2 ** 2
    src = inb * V; src *= 2 * q / src.sum()                                                    # 2 pi sum = 4 pi q
    ins = (r[:, None] ** 2 + (z[None] - d / 2) ** 2) < (R * (HOLD if law_ else 1.)) ** 2; ds = np.sqrt(r[:, None] ** 2 + (z[None] - d / 2) ** 2); dm = np.sqrt(r[:, None] ** 2 + (z[None] + d / 2) ** 2); y = lambda x: q * np.exp(-x) / np.maximum(x, R); S = y(ds) + y(dm)
    I = np.arange(nr * nz).reshape(nr, nz); hr, hz = np.diff(r), np.diff(z); T0r = re[1:-1, None] * dz[None] / hr[:, None]; T0z = ar[:, None] / hz[None]; dD = np.zeros((nr, nz)); dD[-1] += re[-1] * dz / (dr[-1] / 2); dD[:, -1] += ar / (dz[-1] / 2); lK = None; hist = []; mx = .6; ff = []
    def grads(S): gr = np.zeros((nr + 1, nz)); gz = np.zeros((nr, nz + 1)); gr[1:-1] = (S[1:] - S[:-1]) / hr[:, None]; gz[:, 1:-1] = (S[:, 1:] - S[:, :-1]) / hz[None]; gr[-1] = -S[-1] / (dr[-1] / 2); gz[:, -1] = -S[:, -1] / (dz[-1] / 2); return gr, gz
    kf = lambda u, s, hold: 1 / (1 + u) if th is None or hold is True else np.where(hold, 1 / (1 + u), flux(np.maximum(u, 1e-14), s, th) / np.maximum(u, 1e-14)); W = None
    for it in range(itmax):
        gr, gz = grads(S); cr, cz = (gr[1:] + gr[:-1]) / 2, (gz[:, 1:] + gz[:, :-1]) / 2; u = np.hypot(cr, cz); ur = np.hypot(gr[1:-1], (cz[1:] + cz[:-1]) / 2); uz = np.hypot(gz[:, 1:-1], (cr[:, 1:] + cr[:, :-1]) / 2); sr, sz = (S[1:] + S[:-1]) / 2, (S[:, 1:] + S[:, :-1]) / 2
        if linear: Kr, Kz, Wn = np.ones_like(sr), np.ones_like(sz), np.ones_like(S)
        else:
            Kr, Kz = kf(ur, sr, ins[1:] & ins[:-1]), kf(uz, sz, ins[:, 1:] & ins[:, :-1])
            if th is None: Wn = np.ones_like(S)
            else: a = u1of(S, th); X = a * a / (1 + a); Wn = np.where(ins, 0., np.clip((a - np.maximum(u, X)) / (a - X), 0, 1))
        if lK is not None and not linear: mx = mx if len(hist) < 3 or hist[-1] < hist[-2] else max(mx * .85, .08); m = mx; Kr, Kz, Wn = lK[0] ** (1 - m) * Kr ** m, lK[1] ** (1 - m) * Kz ** m, (1 - m) * lK[2] + m * Wn
        lK = Kr, Kz, Wn; Tr, Tz = T0r * Kr, T0z * Kz; D = dD + Wn * V; D[1:] += Tr; D[:-1] += Tr; D[:, 1:] += Tz; D[:, :-1] += Tz
        A = sp.csc_matrix((np.r_[D.ravel(), -Tr.ravel(), -Tr.ravel(), -Tz.ravel(), -Tz.ravel()], (np.r_[I.ravel(), I[1:].ravel(), I[:-1].ravel(), I[:, 1:].ravel(), I[:, :-1].ravel()], np.r_[I.ravel(), I[:-1].ravel(), I[1:].ravel(), I[:, :-1].ravel(), I[:, 1:].ravel()])), shape=(nr * nz,) * 2); Sn = splu(A).solve(src.ravel()).reshape(nr, nz); Sn = np.maximum(Sn, 1e-300); ch = float(np.max(np.abs(np.log(Sn / S))[(ds < d / 2 + 4)])); S = Sn; hist.append(ch)
        s0 = (S[:, 0] * z[1] ** 2 - S[:, 1] * z[0] ** 2) / (z[1] ** 2 - z[0] ** 2); v = np.abs(np.gradient(s0, r)); f1 = .5 * float(((v * v + s0 * s0) / 2 if linear else en(np.maximum(v, 1e-14), s0, th)) @ ar)
        ff.append(f1); steady = len(ff) > 25 and max(ff[-25:]) / min(ff[-25:]) - 1 < 5e-4 and ch < .03
        if ch < tol or steady: ch = min(ch, 9e-4); break
    gr, gz = grads(S); f2 = -.5 * float((src * ((gz[:, 1:] + gz[:, :-1]) / 2)).sum()); return f1, f2, it + 1, ch, nr * nz                  # both positive = pushed apart
class Amp:
    def __init__(s): s.z = np.load(SC + "/amp.npz")
    def a(s, q, t): return np.exp(np.interp(np.log(q), s.z[f"lq{t:g}"], s.z[f"la{t:g}"]))
    def xc(s, q, t): return np.exp(np.interp(np.log(q), s.z[f"lq{t:g}"], s.z[f"lx{t:g}"]))
yk = lambda q, d: q * q * (1 + d) * np.exp(-d) / d ** 2
QG = np.array([5e-4, 2e-3, 8e-3, .03, .1, .3, .6]); DG = np.array([.1, .2, .3, .45, .65, .9, 1.4, 2., 3., 5.])
if __name__ == "__main__":
    A = Amp(); bad = 0
    def ck(ok, s):
        global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
    if sys.argv[1] == "check":
        for q, d, R in ((1e-3, .5, .05), (1e-3, 3., .1)): f = solve(q, d, R, None, linear=True); fb = (3 * (R * np.cosh(R) - np.sinh(R)) / R ** 3) ** 2; ck(abs(f[0] / yk(q, d) / fb - 1) < .03 and abs(f[1] / f[0] - 1) < .05, f"(a) linear, Q {q:g} d {d:g}: mid-plane {f[0]/yk(q,d):.4f}, charge {f[1]/yk(q,d):.4f} of the Yukawa force; two balls give {fb:.4f}; {f[4]} cells")
        f = solve(1e-5, .5, .05, None); P(f"     one stiffness, nonlinear, Q 1e-5 d 0.5: {f[0]/yk(1e-5,.5):.4f}, {f[1]/yk(1e-5,.5):.4f}; {f[2]} steps"); ck(abs(f[0] / yk(1e-5, .5) - 1) < .03, "(a) key off, small charge")
        for t, q, d in ((.8, .03, .8), (.8, .1, 1.5), (.8, .03, 3.), (.95, 8e-3, .4), (.5, .1, .8)):
            R = min(np.sqrt(7 * q), float(A.xc(q, t)), .49 * d); t0 = time.time(); f, g = solve(q, d, R, t), solve(q, d, R, t, fine=1.6); lin = float(A.a(q, t)) ** 2 * yk(q, d); ck(abs(f[1] / f[0] - 1) < .05, f"(c) theta {t:g} Q {q:g} d {d:g} R {R:.2f}: C mid-plane {f[0]/lin:.3f}, charge {f[1]/lin:.3f}; force over the point-charge Yukawa {f[0]/yk(q,d):.2f}; {f[2]} steps, last change {f[3]:.0e}"); ck(abs(g[0] / f[0] - 1) < .03, f"(d) mesh 1.6 times finer: {g[0]/f[0]:.4f} ({time.time()-t0:.0f} s)")
        q, d, t = .03, .8, .8; P("     size of the ball, R 0.2, 0.3, 0.39: C " + ", ".join(f"{solve(q, d, R, t)[0]/yk(q,d)/float(A.a(q,t))**2:.3f}" for R in (.2, .3, .39)))
        nm = "check"
    else:
        t = float(sys.argv[2]); nm = f"{t:g}"; C = np.full((len(QG), len(DG), 2), np.nan); t0 = time.time()
        for i, q in enumerate(QG):
            for j, d in enumerate(DG):
                R = min(np.sqrt(7 * q), float(A.xc(q, t)), .49 * d)
                if q > .7 * R * R: continue                                                    # more charge than a ball of this size can hold (the flux reaches its ceiling)
                f = solve(q, d, R, t)
                if f[3] < 1e-3: C[i, j] = np.array(f[:2]) / float(A.a(q, t)) ** 2 / yk(q, d)
            P(f"theta {t:g} Q {q:7.4f}: A/M {float(A.a(q,t)):.3f}, soft to {float(A.xc(q,t)):.2f}; C at d " + " ".join(f"{d:g}" for d in DG) + ": " + " ".join(f"{c:.3f}" for c in C[i, :, 0]) + " | from the charge " + " ".join(f"{c:.3f}" for c in C[i, :, 1]) + f" | {time.time()-t0:.0f} s")
        w = np.nanmax(abs(C[..., 1] / C[..., 0] - 1)); P(f"largest difference between the two forces {w:.3f}; {np.isnan(C[...,0]).sum()} of {C[...,0].size} cells empty"); np.savez(f"{SC}/two_{t:g}.npz", C=C)
    P("ALL PASS" if not bad else f"{bad} FAIL"); open(HERE + f"/opr8_two_{nm}.out", "w").write("\n".join(L) + "\n")
