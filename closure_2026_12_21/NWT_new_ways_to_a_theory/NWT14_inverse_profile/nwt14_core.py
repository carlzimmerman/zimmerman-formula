#!/usr/bin/env python3
"""NWT14 library: the convex programme min |w - m|^2 over a class of cold profiles, its certificate, and the true (non-linear) reading A.
Used by nwt14.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import math
import numpy as np
from scipy.optimize import nnls
import warnings; warnings.filterwarnings("ignore", message=".*encountered in matmul")   # spurious flags of the Accelerate library; every result is checked finite
HERE = os.path.dirname(os.path.abspath(__file__)); FEET = ("canonical", "alt"); X = 5.41; LINE = 73.68; OUTMAX = 1e8
Z = np.load(os.path.join(HERE, "cache", "response.npz")); RG = Z["RG"]; LGA = Z["lga"]; MB = 10 ** LGA; IX = Z["IX"]; NA = len(LGA); NR = len(RG); RR = Z["RR"]
C48 = Z["COV"][np.ix_(IX, IX)]; Wh = np.linalg.inv(np.linalg.cholesky(C48)); GR = {k[2:]: Z[k] for k in Z.files if k.startswith("G_")}
law = lambda M, r, qu: 0.5 * M + np.sqrt(0.25 * M ** 2 + M * qu * r ** 2)
class Prob:
    """one footing: A[a] = whitened response (48 x 3000) to one M_b of mass at each radius, for baryon mass a; w = whitened data minus the law"""
    def __init__(s, q, data=None, nolaw=False):
        s.q = q; s.qu = float(Z["QU"][q]); s.rta = Z["rta"][q]; d = Z["d"] if data is None else data; R60 = np.zeros((NA, 60, NR)); ia = lambda v: int(np.argmin(abs(LGA - round(float(v), 4))))
        for k, lg in enumerate(Z["lgl"]): R60[ia(lg)] += (Z["WL"][k][:, None, None] * Z["L15"][None]).reshape(60, NR)
        for k, lg in enumerate(Z["lgn"]): R60[ia(lg)] += Z["NBA"][q, k].reshape(60, NR)
        for ib in range(4): R60[ia(Z["HM"][ib]), 15 * ib:15 * ib + 15] += Z["HOST"][ib]
        s.R60 = R60 * MB[:, None, None]; s.F0 = np.array([law(1.0, RG, s.qu / m) for m in MB])                  # law on baryons, in units of M_b
        s.pt = Z["PTA"][q].reshape(60); s.m0 = s.pt + s.lin(np.diff(s.F0, prepend=0.0, axis=1)); s.d = d; s.A = np.einsum("ij,ajk->aik", Wh, s.R60[:, IX]); s.w = Wh @ (d - s.m0)[IX]
    def lin(s, x): return np.einsum("aik,ak->i", s.R60, x)
    def chi2(s, x): r = s.w - np.einsum("aik,ak->i", s.A, x); return float(r @ r)
def capA(P, share=X):                                                               # reading A's ceiling on what the share can add, per M_b, cumulative in r
    return [np.maximum.accumulate(law(1 + share, RG, P.qu / m) - f) for m, f in zip(MB, P.F0)]
def solve(P, blocks, tol=1e-3, itmax=400, verbose=False):
    """blocks: list of dict(A = 48 x K columns, kind, U, put). kind 'cap': sum of the K steps <= U; 'cum': running sum at k <= U[k]; 'free': no limit
    (OUTMAX M_b in the certificate). Fully corrective column generation; returns chi2, a certified lower bound, the steps per block and x (mass a, radius)."""
    B = [b for b in blocks if b["A"].shape[1]]; w = P.w; sc = 30.0
    for b in B: b["hull"] = b["kind"] != "free"; b["dU"] = np.diff(b["U"], prepend=0.0) if b["kind"] == "cum" else None
    hid = {i: n for n, i in enumerate([i for i, b in enumerate(B) if b["hull"]])}; nh = len(hid); cols, own, atom = [], [], []; y = w.copy(); best = -np.inf; ybest = None; seen = set(); res = None; z = None; slow = 0; last = np.inf
    for it in range(itmax):
        h = 0.0; new = []
        for i, b in enumerate(B):
            c = y @ b["A"]
            e = b.get("eq", False)
            if b["kind"] != "cum": k = int(np.argmax(c)); v = (b["U"] if b["hull"] else OUTMAX) * (c[k] if e else max(c[k], 0.0)); at = (k, b["U"])
            else:
                sm = np.maximum.accumulate(c[::-1])[::-1]; pos = np.ones(len(c), bool) if e else sm > 0; v = float(b["dU"] @ np.where(pos, sm, 0.0)); j = np.where(pos)[0]
                tgt = np.searchsorted(-sm, -sm, side="right") - 1; xs = np.bincount(tgt[j], b["dU"][j], len(c)); at = (tuple(np.where(xs > 0)[0]), xs)   # each release waits for the best later radius
            h += v
            if v > 0 or e: new.append((i, at))
        lb = 2 * y @ w - y @ y - 2 * h
        if lb > best: best, ybest = lb, y.copy()
        f = float(y @ y)
        if it and (f - best < tol or f < 1e-6 or not new): break
        slow = slow + 1 if it and last - f < 1e-6 * max(f, 1e-3) else 0; last = f
        if slow >= 12: break                                                # the value has settled; the floor is whatever has been certified by then
        add = 0
        for i, at in new:
            b = B[i]; key = (i, at[0], None if b["kind"] != "cum" else round(float(at[1].sum()), 9))
            if key in seen: continue
            seen.add(key); add += 1; col = b["A"][:, at[0]] * at[1] if b["kind"] == "cap" else b["A"][:, at[0]] if b["kind"] == "free" else b["A"] @ at[1]
            s = 1.0 if b["hull"] else 1.0 / max(np.linalg.norm(col), 1e-300); cols.append((col * s, s)); own.append(i); atom.append(at)
        if it and add == 0: break
        n = len(cols); M = np.zeros((48 + nh + n, n + nh)); M[:48, :n] = np.array([c[0] for c in cols]).T
        for t, i in enumerate(own):
            if i in hid: M[48 + hid[i], t] = sc
        M[48 + np.arange(nh), n + np.arange(nh)] = [0.0 if B[i].get("eq") else sc for i in hid]; M[48 + nh + np.arange(n), np.arange(n)] = 1e-5       # the last rows only stop the solver from cycling
        try: sol, _ = nnls(M, np.r_[w, sc * np.ones(nh), np.zeros(n)], maxiter=200 * (n + nh))
        except RuntimeError: break
        z = sol[:n].copy()
        for i in hid:                                                      # exact feasibility: the hull weights never exceed one
            t = [k for k in range(n) if own[k] == i]; sm = z[t].sum() if t else 0
            if sm > 1 or (B[i].get("eq") and sm > 0): z[t] /= sm
        y = w - M[:48, :n] @ z; res = (z, list(cols), list(own), list(atom))
        if verbose and it % 10 == 0: print(it, n, float(y @ y), best, flush=True)
        if n > 700:
            kp = [k for k in range(n) if z[k] > 1e-12]; cols, own, atom = [cols[k] for k in kp], [own[k] for k in kp], [atom[k] for k in kp]; seen = set()
    th = [np.zeros(b["A"].shape[1]) for b in B]
    if res is not None:
        for v, (c, s), i, at in zip(*res):
            if v <= 0: continue
            b = B[i]
            if b["kind"] == "cum": th[i] += v * at[1]
            else: th[i][at[0]] += v * s * (at[1] if b["kind"] == "cap" else 1.0)
    x = np.zeros((NA, NR))
    for t, b in zip(th, B): b["put"](x, t)
    return dict(chi2=P.chi2(x), fit=float(y @ y), lb=float(best), x=x, y=ybest, it=it, th=th)
def blk(P, a, k0, k1, kind, U):
    def put(x, t): x[a, k0:k1] += t
    return dict(A=P.A[a][:, k0:k1], kind=kind, U=U, put=put, a=a)
def spread(edges_lo, edges_hi, r0=1.0):
    """steps on RG of one unit of mass spread evenly in ln r between two radii"""
    l = np.log(RG); c = lambda lo, hi: np.clip((l - math.log(lo)) / (math.log(hi) - math.log(lo)), 0, 1); return np.diff(c(edges_lo, edges_hi), prepend=0.0)
def smooth_blocks(P, mode, dex, dlm, tout=None, rta=None, rmin=None, xhi=30.0, share=X):
    """M_c/M_b = f(r / r_ta, lg M_b): even in ln r inside bins of width dex (one edge at r_ta), straight in lg M_b between nodes dlm apart (dlm None: the same for all)."""
    rta = P.rta if rta is None else rta; ed = [1.0]                          # mode P0E: exactly the whole share inside r_ta, nothing beyond
    while ed[0] > 0.02: ed.insert(0, ed[0] * 10 ** -dex)
    while ed[-1] < xhi: ed.append(ed[-1] * 10 ** dex)
    nodes = np.array([0.0]) if dlm is None else np.arange(9.0, 12.01 + dlm / 2, dlm); W = np.ones((NA, 1)) if dlm is None else np.array([np.interp(LGA, nodes, np.eye(len(nodes))[g]) for g in range(len(nodes))]).T
    ST = np.array([[spread(ed[j] * rta[a], ed[j + 1] * rta[a]) for j in range(len(ed) - 1)] for a in range(NA)]); AS = np.array([P.A[a] @ ST[a].T for a in range(NA)]); o = []; ni = ed.index(1.0)
    for g in range(len(nodes)):
        col = np.einsum("a,aij->ij", W[:, g], AS); j0 = 0 if rmin is None else int(np.searchsorted(ed, rmin - 1e-9))
        def put(sl, g=g):
            def f(x, t): x += np.einsum("a,j,ajk->ak", W[:, g], t, ST[:, sl])
            return f
        for sl, U, kind in ((slice(j0, ni), share, "cap"), (slice(ni, len(ed) - 1), None if tout is None else tout * (1 + X), "free" if tout is None else "cap")):
            if mode == "PF": kind, U = "free", None
            if sl.start >= ni and (mode in ("P0", "P0E") or tout == 0): continue
            o.append(dict(A=col[:, sl], kind=kind, U=U, put=put(sl), g=g, sl=sl, eq=mode == "P0E"))
    return o, ed, nodes
def blocksB(P, mode, kmin=0, rta=None, tout=None):
    """reading B: P0 cap inside, nothing beyond; P1 cap inside, free beyond; PF free; tout: beyond r_ta at most tout x 6.41 M_b"""
    rta = P.rta if rta is None else rta; o = []
    for a in range(NA):
        k = int(np.searchsorted(RG, rta[a], side="right"))
        if mode == "PF": o.append(blk(P, a, kmin, NR, "free", None)); continue
        o.append(blk(P, a, kmin, k, "cap", X))
        if mode == "P1" and tout is None: o.append(blk(P, a, k, NR, "free", None))
        elif tout: o.append(blk(P, a, k, NR, "cap", tout * (1 + X)))
    return o
def blocksA(P, mode, rta=None):
    """reading A, relaxed (every true profile is inside): the added mass D never falls and stays under the ceiling the share allows"""
    rta = P.rta if rta is None else rta; U = capA(P); o = []
    for a in range(NA):
        k = int(np.searchsorted(RG, rta[a], side="right"))
        if mode == "P0": o.append(blk(P, a, 0, NR, "cum", U[a]))
        else: o += [blk(P, a, 0, k, "cum", U[a][:k]), blk(P, a, k, NR, "free", None)]
    return o
def Dtrue(P, z):                                                          # z = cold mass steps per M_b -> what they add under the law (reading A), cumulative
    N = 1 + np.cumsum(z, 1); return np.array([law(N[a], RG, P.qu / MB[a]) for a in range(NA)]) - P.F0
def descendA_smooth(P, mode, dex, dlm, th0=None, itmax=200, tout=None, rmin=None, tol=1e-6, rta=None, share=X):
    """reading A for real, smooth class of smooth_blocks: Levenberg steps on the cold amounts th >= 0 per (mass node, radius bin); an upper value only"""
    bl, ed, nodes = smooth_blocks(P, mode, dex, dlm, tout=tout, rta=rta, rmin=rmin, share=share); ns = [b["A"].shape[1] for b in bl]; n = sum(ns); of = np.r_[0, np.cumsum(ns)]
    BX = np.zeros((n, NA, NR), np.float32)
    for b, o in zip(bl, of):
        for j in range(b["A"].shape[1]): e = np.zeros(b["A"].shape[1]); e[j] = 1; t = np.zeros((NA, NR)); b["put"](t, e); BX[o + j] = t
    val = P.A.copy(); val[:, :, :-1] -= P.A[:, :, 1:]; r2 = np.sqrt(P.qu / MB)[:, None] * RG[None]; Zof = lambda th: np.tensordot(th, BX, 1)
    fr = lambda z: P.w - np.einsum("aik,ak->i", P.A, np.diff(Dtrue(P, z), prepend=0.0, axis=1)); th = np.zeros(n) if th0 is None else th0.copy()
    if mode == "P0E" and th0 is None:                                      # start: the share spread evenly over the bins
        for b, o in zip(bl, of): th[o:o + b["A"].shape[1]] = share / b["A"].shape[1]
    for b, o in zip(bl, of):                                               # a start must obey the caps (and the equality of P0E) before its value may count
        sl = slice(o, o + b["A"].shape[1]); t = th[sl].sum()
        if b["kind"] == "cap" and (t > b["U"] or (mode == "P0E" and t > 0)): th[sl] *= b["U"] / t
    CB = BX.cumsum(2); r = fr(Zof(th)); f = float(r @ r); lam = 1e-2; stall = 0; cap = [(slice(of[i], of[i + 1]), b["U"]) for i, b in enumerate(bl) if b["kind"] == "cap"]
    for it in range(itmax):
        N = 1 + np.cumsum(Zof(th), 1); dF = 0.5 + (0.5 * N + r2 ** 2) / (2 * np.sqrt(0.25 * N ** 2 + N * r2 ** 2)); J = np.tensordot(CB, (val * dF[:, None, :]).transpose(1, 0, 2), ([1, 2], [1, 2])).T; s = 1 / (np.linalg.norm(J, axis=0) + 1e-300); ok = False
        for tr in range(9):
            nc = len(cap); M = np.zeros((48 + n + nc, n + nc)); M[:48, :n] = J * s; M[48:48 + n, :n] = np.sqrt(lam) * np.eye(n); b = np.r_[r + J @ th, np.sqrt(lam) * th / s, 30 * np.ones(nc)]
            for e, (sl, U) in enumerate(cap): M[48 + n + e, sl] = 30 * s[sl] / U; M[48 + n + e, n + e] = 0 if mode == "P0E" else 30
            try: v = nnls(M, b, maxiter=200 * (n + nc))[0][:n] * s
            except RuntimeError: lam *= 6; continue
            for sl, U in cap:
                if v[sl].sum() > U or mode == "P0E": v[sl] *= U / v[sl].sum()
            rn = fr(Zof(v)); fn = float(rn @ rn)
            if fn < f: ok = True; lam = max(lam / 4, 1e-9); break
            lam *= 6
        if not ok: break
        stall = stall + 1 if f - fn < tol * f else 0; th, r, f = v, rn, fn
        if stall >= 5: break
    return dict(chi2=f, z=Zof(th).astype(float), th=th, it=it, ed=ed, nodes=nodes, shape=[(b["g"], b["sl"].start, b["sl"].stop) for b in bl])
def blocksAE(P, share=X, beyond=False):
    """reading A when exactly the whole share sits inside r_ta: outside, D is fixed by the law; inside, D climbs to that value. Returns (shift of w, blocks).
    beyond: any further excess outside r_ta is allowed as well (it can only add a part that is >= 0 and never falls: Lean added_mass_rises)"""
    U = capA(P, share); o = []; fix = np.zeros((NA, NR))
    for a in range(NA):
        k = int(np.searchsorted(RG, P.rta[a], side="right")); fix[a, k:] = np.diff(U[a], prepend=0.0)[k:]; b = blk(P, a, 0, k, "cum", U[a][:k]); b["eq"] = True; o.append(b)
        if beyond: o.append(blk(P, a, k, NR, "free", None))
    return np.einsum("aik,ak->i", P.A, fix), o
def groups(P, x):
    """the harness's five group levels: (A - 1) / sigma"""
    m = P.m0 + P.lin(x); o = {}
    for g in ("G100", "G200", "G300", "G1M", "G3M"): ix = GR[g]; Ci = np.linalg.inv(Z["COV"][np.ix_(ix, ix)]); w = m[ix] @ Ci @ m[ix]; o[g] = float((m[ix] @ Ci @ P.d[ix] / w - 1) * w ** 0.5)
    return o
def stepsA(P, z): return np.diff(Dtrue(P, z), prepend=0.0, axis=1)
