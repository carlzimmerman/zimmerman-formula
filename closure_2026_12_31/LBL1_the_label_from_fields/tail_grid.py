#!/usr/bin/env python3
"""LBL1, on paper, after the burst was seen: the height at the place on a cubic grid, with nothing expanded around a middle. A second program for W, Y and P, by another method, for snapshots only.
python3 -B tail_grid.py GAL ORB FILE T [cell kpc, default 4] [smoothing kpc, default 8]      FILE as in tail_pull.py, or 'start' for the round galaxy at the start (known answer)
Laplace phi = 4 pi G rho of the kind's calm charge; D = -grad phi/a0; push flux a0 [E(T) T/|T| - E(L) L/|L|], T = D + L, L the cluster's loose charge; wall flux a0 b S'(D) D/|D|;
Laplace Y = div(push flux), Laplace W = div(wall flux), nil far away (isolated, doubled grid). H = Y - W. Density: bits shared among 8 cells, then a Gaussian."""
import os, sys
for _k in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np, scipy.fft as F
from scipy.ndimage import map_coordinates
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
gal, orb, f, t = sys.argv[1:5]; h = float(sys.argv[5]) if len(sys.argv) > 5 else 4.; sg = float(sys.argv[6]) if len(sys.argv) > 6 else 8.; n = 128; G, A0, D0 = L.G, L.A0, L.D0
s = L.Sim("P", gal, orb, 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="place_t"); ns = s.ns; c = slice(ns, None)
if f != "start":
    z = np.load(os.path.join(HERE, "..", "..", "_external_data", "lbl1", f"{f}_t{t}.npz")); s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]
s.spheres(); X = s.x[c]-s.cen; r = np.linalg.norm(X, axis=1); g = s.st[c] == 1; held = s.held[c] > 0; off = g & ~held
q0 = np.linspace(.001, 30, 300001); tE, tS = np.array([s.L.fE(a) for a in q0[::30]]), np.array([s.L.fbS1(a) for a in q0[::30]]); E = lambda a: np.interp(a, q0[::30], tE); q1 = np.linspace(0, .08, 8001); tS = np.array([s.L.fbS1(a) for a in q1]); S1 = lambda a: np.interp(a, q1, tS, right=0)
qe = np.r_[np.linspace(0, .2, 20001), np.geomspace(.2001, 60, 4000)]; tE = np.array([s.L.fE(a) for a in qe]); E = lambda a: np.interp(a, qe, tE)
N2 = 2*n; k = np.minimum(np.arange(N2), N2-np.arange(N2))*h; kx, ky, kz = np.meshgrid(k, k, k, indexing="ij", sparse=True); R = np.sqrt(kx**2+ky**2+kz**2); R[0, 0, 0] = h*.42; gk = F.rfftn(np.float32(-1/(4*np.pi*R))); del R   # Green's function of Laplace, isolated
fr = [2*np.pi*F.fftfreq(N2, h), 2*np.pi*F.fftfreq(N2, h), 2*np.pi*F.rfftfreq(N2, h)]; K2 = fr[0][:, None, None]**2+fr[1][None, :, None]**2+fr[2][None, None, :]**2; gs = np.float32(np.exp(-.5*K2*sg**2)); del K2
o = -(n-1)/2*h; ax = o+h*np.arange(n)
def dens(on, w=1.):
    u = (X[on]-o)/h; i = np.floor(u).astype(int); u -= i; ok = ((i >= 0) & (i < n-1)).all(1); i, u = i[ok], u[ok]; d = np.zeros((N2,)*3, np.float32)
    for a in range(8): b = np.array([a >> 2 & 1, a >> 1 & 1, a & 1]); np.add.at(d, tuple((i+b).T), np.prod(np.where(b, u, 1-u), axis=1)*w*s.m[-1]/h**3)
    return d
solve = lambda q: F.irfftn(F.rfftn(q)*gk, (N2,)*3)[:n, :n, :n]*h**3
def grad(a): return np.stack(np.gradient(a, h))
xx = np.stack(np.meshgrid(ax+s.cen[0], ax+s.cen[1], ax+s.cen[2], indexing="ij")); RR = np.sqrt((xx**2).sum(0))+1e-9
Lv = -np.interp(np.log(RR), s.L.lR, s.L.tb[1])*xx/RR if s.cl else 0*xx; del xx                                        # the cluster's loose charge: its pull over a0, inward
def heights(on, w=1.):
    d = F.rfftn(dens(on, w)); phi = F.irfftn(d*gs*gk, (N2,)*3)[:n, :n, :n]*h**3*4*np.pi*G; del d; D = -grad(phi)/A0; m = np.sqrt((D**2).sum(0))+1e-30; T = D+Lv; mt = np.sqrt((T**2).sum(0))+1e-30; ml = np.sqrt((Lv**2).sum(0))+1e-30; out = [-phi, m]
    for P in (A0*(E(mt)/mt*T-E(ml)/ml*Lv), A0*S1(m)/m*D):
        q = np.zeros((N2,)*3, np.float32); q[:n, :n, :n] = sum(np.gradient(P[a], h, axis=a) for a in range(3)); out.append(solve(q))
    return out                                                                                                          # P, D, Y, W on the grid
at = lambda a, on: map_coordinates(a, ((X[on]-o)/h).T, order=1, mode="nearest")
P, D, Y, W = heights(g); inside = (np.abs(X) < -o-2*h).all(1); print(f"{f} {gal} {orb} t {t}, cell {h:g}, smoothing {sg:g} kpc: calm bits of the galaxy {g.sum()}, not held by RULES.md (torn off) {off.sum()}, in the box {(off & inside).sum()}", flush=True)
q = {l: s.local(l) for l in (0, 2, 4, 6)}; w1 = q[6]["w1"]; bins = [(10, 30), (30, 60), (60, 100), (100, 200)]
def row(name, v, on=g, fm="{:8.0f}"): print(f"  {name:62s} | "+" | ".join(fm.format(np.median(v[on & inside & (r >= a) & (r < b)])) if (on & inside & (r >= a) & (r < b)).sum() > 5 else "       -" for a, b in bins))
full = lambda a: np.where(inside, at(a, slice(None)), np.nan); gP, gD, gY, gW = map(full, (P, D, Y, W)); print("  by distance from the galaxy's middle, kpc".ljust(66)+"|   10-30  |   30-60  |   60-100 |  100-200")
for n_, v in (("grid: wall W", gW), ("grid: push Y", gY), ("grid: climb P", gP)): row(n_+", all calm bits", v)
for l in (0, 2, 4, 6): row(f"shapes up to l = {l}: wall W", q[l]["W1"])
row("grid: wall W at the torn-off bits", gW, off); share = lambda b: np.where(g, b, np.nan).astype(float)
for n_, b in (("grid: share with D between D0/2 and D0", (gD >= D0/2) & (gD < D0)), ("held: RULES.md", held), ("held: rule 1, fields of the grid", .5*w1**2+gY-gW < gP), ("held: rule 1, l = 6", s.hold("LBL", q[6])[0]), ("held: rule 1, l = 2", s.hold("LBL", q[2])[0])):
    print(f"  {n_:62s} | "+" | ".join(f"{b[g & inside & (r >= a) & (r < c_)].mean():8.3f}" if (g & inside & (r >= a) & (r < c_)).sum() > 5 else "       -" for a, c_ in bins))
if off.sum() > 50:
    rng = np.random.default_rng(3); w = [np.median(at(heights(g & (rng.random(s.N) < 1/m), m)[3], off & inside)) for m in (2, 4)]; print(f"  grid: middle value of W at the torn-off bits: all bits {np.median(at(W, off & inside)):.0f}, from a half {w[0]:.0f}, from a quarter {w[1]:.0f}")
    b = heights(g & held); A = [-grad(Y-W), -grad(b[2]-b[3])]                                                          # push and wall as a pull on a calm bit: of the whole kind, of what is held alone
    for lo, hi in ((10, 30), (30, 60), (60, 100)):
        m = g & held & (r >= lo) & (r < hi)
        if m.sum() < 20: continue
        a = [np.stack([at(v[i], m) for i in range(3)], 1) for v in A]; d = a[0]-a[1]; e = X[m]/r[m, None]; R0 = np.linalg.norm(s.cen); pull = lambda x: -G*np.interp(np.log(np.linalg.norm(x, axis=1)), s.L.lR, s.L.tb[0])[:, None]*x/np.linalg.norm(x, axis=1)[:, None]**3; td = pull(X[m]+s.cen)-pull(s.cen[None])
        print(f"  held calm bits at {lo} to {hi} kpc: pull of the torn-off part's push and wall on them {np.median(np.linalg.norm(d, axis=1)):.0f}, outward {np.einsum('ij,ij->i', d, e).mean():+.0f}; their own halo's push and wall, outward {np.einsum('ij,ij->i', a[1], e).mean():+.0f}; the cluster's tide {np.median(np.linalg.norm(td, axis=1)):.0f}   (km/s)^2/kpc")
