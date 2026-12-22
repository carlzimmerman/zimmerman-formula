#!/usr/bin/env python3
"""TTG1 G0b, Z2: a box of the universe with ordinary matter and cold dark energy, moved by the action's own equations; no number per object anywhere.
    TTG1_SCRATCH=... python3 -B ttg1_box.py run <off|canonical|alt> <L Mpc> <particles per side> <mesh per side> <seed> [xi=<factor>] [ext=0]   -> box_*.npz in scratch
    TTG1_SCRATCH=... python3 -B ttg1_box.py point                                                                                      -> known answer: one lump at rest feels the law
Comoving Mpc, time in 1/H0.   lap Psi = 1.5 Om delta/a (all matter);   lap phi = 1.5 Ob delta_b/a + a^2 (T/4) u;   lap u = div[ W(|grad phi|/(a a0)) grad phi ];
ordinary matter falls in Psi + u, cold dark energy in Psi.  No gas pressure, no cooling. Waves longer than the box enter the law as a steady pull of their linear size, weakened by the range term as the action weakens it (ext=0 switches it off).
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time, ctypes, subprocess
sys.dont_write_bytecode = True
from ttg1_lib import *
import torch
DEV = torch.device("mps" if torch.backends.mps.is_available() else "cpu"); Om, hh, s8, ns_ = 0.315, 0.674, 0.81, 0.965; Ob = Om * FB; H0S = hh * 1e5 / MPC; UA = H0S ** 2 * MPC       # code pull -> m/s^2
E = lambda a: math.sqrt(Om / a ** 3 + 1 - Om)
CSRC = r'''
#include <stdint.h>
#define A(i,j,k) r[((int64_t)(i)*g+(j))*g+(k)]
void dep(const float*p,int64_t n,int g,float*r){for(int64_t q=0;q<n;q++){float x=p[3*q],y=p[3*q+1],z=p[3*q+2];int i=(int)x,j=(int)y,k=(int)z;float a=x-i,b=y-j,c=z-k;i%=g;j%=g;k%=g;int I=(i+1)%g,J=(j+1)%g,K=(k+1)%g;
A(i,j,k)+=(1-a)*(1-b)*(1-c);A(i,j,K)+=(1-a)*(1-b)*c;A(i,J,k)+=(1-a)*b*(1-c);A(i,J,K)+=(1-a)*b*c;A(I,j,k)+=a*(1-b)*(1-c);A(I,j,K)+=a*(1-b)*c;A(I,J,k)+=a*b*(1-c);A(I,J,K)+=a*b*c;}}
void gat(const float*p,int64_t n,int g,const float*r,float*o){for(int64_t q=0;q<n;q++){float x=p[3*q],y=p[3*q+1],z=p[3*q+2];int i=(int)x,j=(int)y,k=(int)z;float a=x-i,b=y-j,c=z-k;i%=g;j%=g;k%=g;int I=(i+1)%g,J=(j+1)%g,K=(k+1)%g;
o[q]=A(i,j,k)*(1-a)*(1-b)*(1-c)+A(i,j,K)*(1-a)*(1-b)*c+A(i,J,k)*(1-a)*b*(1-c)+A(i,J,K)*(1-a)*b*c+A(I,j,k)*a*(1-b)*(1-c)+A(I,j,K)*a*(1-b)*c+A(I,J,k)*a*b*(1-c)+A(I,J,K)*a*b*c;}}
'''
def lib():
    so = os.path.join(SCR, "ttg1_cic.so")
    if not os.path.exists(so): c = os.path.join(SCR, "ttg1_cic.c"); open(c, "w").write(CSRC); t = so + str(os.getpid()); subprocess.run(["clang", "-O3", "-march=native", "-shared", "-o", t, c], check=True); os.replace(t, so)
    L = ctypes.CDLL(so); f = np.ctypeslib.ndpointer(np.float32, flags="C"); L.dep.argtypes = [f, ctypes.c_int64, ctypes.c_int, f]; L.gat.argtypes = [f, ctypes.c_int64, ctypes.c_int, f, f]; return L
class Box:
    def __init__(s, L, M):
        s.L, s.M, s.c = L, M, lib(); k = 2 * math.pi / L * np.fft.fftfreq(M, 1 / M); kz = 2 * math.pi / L * np.fft.rfftfreq(M, 1 / M); t = lambda q, sh: torch.tensor(q.reshape(sh), dtype=torch.float32, device=DEV); s.k = [t(k, (-1, 1, 1)), t(k, (1, -1, 1)), t(kz, (1, 1, -1))]
        s.k2 = s.k[0] ** 2 + s.k[1] ** 2 + s.k[2] ** 2; s.ik2 = torch.where(s.k2 > 0, 1 / torch.clamp(s.k2, min=1e-30), torch.zeros_like(s.k2)); s.sm = torch.exp(-0.5 * s.k2 * (L / M) ** 2); s.u = None; s.nyq = [(abs(q) < 2 * math.pi / L * (M / 2 - 0.5)).float() for q in s.k]
    def dens(s, x):
        r = np.zeros(s.M ** 3, np.float32); s.c.dep(np.ascontiguousarray((x % s.L) * (s.M / s.L), dtype=np.float32), len(x), s.M, r); return torch.tensor(r.reshape((s.M,) * 3), device=DEV) * (s.M ** 3 / len(x)) - 1
    F = lambda s, f: torch.fft.rfftn(f)
    I = lambda s, f: torch.fft.irfftn(f, s=(s.M,) * 3)
    def grad(s, fk): return [s.I(1j * s.k[i] * s.nyq[i] * fk) for i in range(3)]
    def law(s, bk, a, a0, t4, ext, its):
        """u (transform) for the smoothed contrast bk of ordinary matter; a0 in code units"""
        S_ = 1.5 * Ob / a * bk; tau = a * a * t4
        if s.u is None: s.u = torch.zeros_like(bk)
        for it in range(its):
            gp = s.grad(-(S_ + tau * s.u) * s.ik2); gp[0] = gp[0] + ext * a * a0; g = torch.sqrt(gp[0] ** 2 + gp[1] ** 2 + gp[2] ** 2) / (a * a0) + 1e-6; w = torch.sqrt(0.25 + 1 / g) - 0.5
            if it == 0: Wb = float(torch.quantile(w.flatten()[::97], 0.98)) if tau > 0 else 0.0
            f = sum(1j * s.k[i] * s.nyq[i] * s.F((w - Wb) * gp[i]) for i in range(3)); new = -(Wb * S_ + f) / (s.k2 + Wb * tau + 1e-30); new[0, 0, 0] = 0; s.err = float((new - s.u).abs().pow(2).sum().sqrt() / new.abs().pow(2).sum().sqrt()); s.u = new
        return s.u
    def gather(s, f, x):
        o = np.empty(len(x), np.float32); s.c.gat(np.ascontiguousarray((x % s.L) * (s.M / s.L), dtype=np.float32), len(x), s.M, f.contiguous().cpu().numpy().ravel(), o); return o
    def power(s, fk, nb=24):
        e = np.geomspace(2 * math.pi / s.L * 0.99, math.pi * s.M / s.L, nb + 1); k = torch.sqrt(s.k2).cpu().numpy().ravel(); p = (fk.abs() ** 2).cpu().numpy().ravel() * s.L ** 3 / float(s.M) ** 6; w = np.where((s.k[2] > 0).expand(s.k2.shape).cpu().numpy().ravel(), 2.0, 1.0); i = np.digitize(k, e); n = np.bincount(i, w, nb + 2)[1:-1]; return np.bincount(i, w * k, nb + 2)[1:-1] / np.maximum(n, 1), np.bincount(i, w * p, nb + 2)[1:-1] / np.maximum(n, 1), n
_T = {}
def linear(zi):
    """CAMB's linear contrasts at the start: ordinary matter and cold, with slopes in ln a; power normalised to sigma8 = 0.81"""
    f = os.path.join(SCR, "box_lin.npz")
    if not os.path.exists(f):
        import camb
        q = camb.CAMBparams(); q.set_cosmology(H0=100 * hh, ombh2=Ob * hh ** 2, omch2=(Om - Ob) * hh ** 2, mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255); q.InitPower.set_params(As=2e-9, ns=ns_); q.set_matter_power(redshifts=[zi * 1.02, zi, zi / 1.02, 0.0], kmax=80.0); q.NonLinear = camb.model.NonLinear_none; r = camb.get_results(q); fac = (s8 / float(r.get_sigma8()[-1])) ** 2
        T = r.get_matter_transfer_data(); zz = np.array(r.transfer_redshifts); k = T.transfer_data[0, :, 0] * hh; ix = [int(np.argmin(abs(zz - v))) for v in (zi * 1.02, zi, zi / 1.02, 0.0)]; dl = math.log((1 + zi * 1.02) / (1 + zi / 1.02)); P0 = 2e-9 * fac * (k / 0.05) ** (ns_ - 1) * 2 * math.pi ** 2 / k ** 3; o = dict(k=k, P0=P0)
        for nm, j in (("b", 2), ("c", 1)): t = [T.transfer_data[j, :, i] * k ** 2 for i in ix]; o[nm] = t[1]; o["d" + nm] = (t[2] - t[0]) / dl; o[nm + "0"] = t[3]
        np.savez(f + str(os.getpid()) + ".npz", **o); os.replace(f + str(os.getpid()) + ".npz", f)
    return np.load(f)
def start(L, N, seed, ai):
    """two grids of particles, half a cell apart, displaced by the linear fields (same random numbers for every run)"""
    lin = linear(1 / ai - 1); rng = np.random.default_rng(seed); w = np.fft.rfftn(rng.standard_normal((N,) * 3)) * (N / L) ** 1.5; k = 2 * math.pi / L * np.fft.fftfreq(N, 1 / N); kz = 2 * math.pi / L * np.fft.rfftfreq(N, 1 / N); K = [k.reshape(-1, 1, 1), k.reshape(1, -1, 1), kz.reshape(1, 1, -1)]; k2 = K[0] ** 2 + K[1] ** 2 + K[2] ** 2; k2[0, 0, 0] = 1; lk = 0.5 * np.log(k2); ny = [abs(q) < math.pi * N / L * 0.999 for q in K]
    g = (np.arange(N) + 0.25) * L / N; out = []
    for nm, off in (("b", 0.0), ("c", 0.5)):
        fk = lambda key: w * np.exp(np.interp(lk, np.log(lin["k"]), 0.5 * np.log(lin["P0"]))) * np.interp(lk, np.log(lin["k"]), lin[key]) / k2
        x, v = [], []
        for i in range(3):
            ph = np.exp(1j * off * L / N * (K[0] + K[1] + K[2]) * (abs(K[0]) < math.pi * N / L * 0.999)); a_ = np.fft.irfftn(1j * K[i] * ny[i] * fk(nm) * ph, s=(N,) * 3); b_ = np.fft.irfftn(1j * K[i] * ny[i] * fk("d" + nm) * ph, s=(N,) * 3); G_ = np.meshgrid(g, g, g, indexing="ij")[i] + off * L / N; x.append((G_ + a_).ravel()); v.append((ai ** 2 * E(ai) * b_).ravel())
        out.append((np.stack(x, 1).astype(np.float32), np.stack(v, 1).astype(np.float32)))
    return out
def missing(L, a, foot, n=8, xi=1.0):
    """linear rms pull of ordinary matter from waves longer than the box, in a0 along one axis x sqrt 3, weakened by the range term as the action weakens it (the first version, before the review, added it as Newton's pull)"""
    lin = linear(49.0); k, T = lin["k"], FB * lin["b0"] + (1 - FB) * lin["c0"]; return float(web_pull((k, lin["P0"] * T ** 2), Om, hh, foot, n, a, 1.0, FB, xi, below=2 * math.pi / L)[0])
def run(foot, L, N, M, seed, xi=1.0, ext=1, n=8):
    tag = f"{foot}_L{L:g}_N{N}_M{M}_s{seed}" + ("" if xi == 1 else f"_xi{xi:g}") + ("" if ext else "_noext") + ("" if n == 8 else f"_n{n}"); f = os.path.join(SCR, "box_" + tag + ".npz")
    if os.path.exists(f): return f
    t0 = time.time(); B = Box(L, M); ai = 0.02; (xb, pb), (xc, pc) = start(L, N, seed, ai); a = ai; P_ = {}; steps = [ai]
    while steps[-1] < 1: steps.append(min(1.0, steps[-1] + min(0.05 * steps[-1], 0.0075)))
    out = [0.4, 0.5, 1 / 1.5, 0.8, 1.0]; steps = sorted(set([q for q in steps if min(abs(q - o) for o in out) > 0.002] + out)); I_ = lambda f_, a1, a2: sum(w_ * f_(a1 + (a2 - a1) * x_) for x_, w_ in ((0.5 - math.sqrt(0.15), 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(0.15), 5 / 18))) * (a2 - a1); dt = lambda q: 1 / (q * E(q)); dx = lambda q: 1 / (q ** 3 * E(q)); info = {}
    a0 = None if foot == "off" else A0[foot] / UA
    def acc(a, snap=False):
        db, dc = B.dens(xb), B.dens(xc); bk, ck = B.F(db) * B.sm, B.F(dc) * B.sm; tk = FB * bk + (1 - FB) * ck; psi = -1.5 * Om / a * tk * B.ik2; on = foot != "off" and a > 0.16; uk = B.law(bk, a, a0, T4(E(a), foot, n) * xi, missing(L, a, foot, n, xi) if ext else 0.0, 3 if a < 0.999 else 8) if on else None
        if snap:
            k_, p1, n_ = B.power(tk / B.sm); _, p2, _ = B.power(bk / B.sm); q = {"k": k_, "pm": p1, "pb": p2, "n": n_, "pc": B.power(ck / B.sm)[1]}
            if on: q["pphi"] = B.power((tk - uk * B.k2 * a / (1.5 * Om)) / B.sm)[1]; q["err"] = B.err       # what light feels, as an equivalent contrast
            P_[f"{a:.3f}"] = q
        g = B.grad(psi); Ac = np.stack([-B.gather(q, xc) for q in g], 1); 
        if on: g = [p + q for p, q in zip(g, B.grad(uk))]
        return np.stack([-B.gather(q, xb) for q in g], 1), Ac
    Ab, Ac = acc(a)
    for i in range(len(steps) - 1):
        a1, a2 = steps[i], steps[i + 1]; am = math.sqrt(a1 * a2); k1, k2_, d = I_(dt, a1, am), I_(dt, am, a2), I_(dx, a1, a2); pb += Ab * k1; pc += Ac * k1; xb += pb * d; xc += pc * d; Ab, Ac = acc(a2, any(abs(a2 - o) < 1e-9 for o in out)); pb += Ab * k2_; pc += Ac * k2_
        if i % 40 == 0: print(f"   {tag} step {i}/{len(steps) - 1} a {a2:.3f} {time.time() - t0:.0f} s" + (f" solver {B.err:.1e}" if B.u is not None else ""), flush=True)
    np.savez(f, xb=xb % L, xc=xc % L, P=json.dumps({k: {q: np.asarray(v).tolist() for q, v in d_.items()} for k, d_ in P_.items()}), L=L, N=N, M=M); print(f"{tag} done {time.time() - t0:.0f} s, {len(steps) - 1} steps", flush=True); return f
if __name__ == "__main__" and sys.argv[1:2] == ["run"]:
    kw = {k: float(v) for k, v in (q.split("=") for q in sys.argv[7:])}
    if "ext" in kw: kw["ext"] = int(kw["ext"])
    if "n" in kw: kw["n"] = int(kw["n"])
    run(sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), **kw); sys.exit(0)
if __name__ == "__main__" and sys.argv[1:2] == ["point"]:
    bad = []
    for foot in FOOT:
        L, M, a = 8.0, 128, 1.0; B = Box(L, M); x = (np.arange(M) + 0.0) * L / M; X = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1) - L / 2; r = np.sqrt((X ** 2).sum(-1)); s_ = 0.15; m = 1e13; rho = m * np.exp(-r ** 2 / (2 * s_ ** 2)) / (2 * math.pi * s_ ** 2) ** 1.5; mean = Ob * 3 * H0S ** 2 / (8 * math.pi * G) * MPC ** 3 / MS; d = torch.tensor((rho / mean).astype(np.float32), device=DEV); d = d - d.mean(); bk = B.F(d); a0 = A0[foot] / UA; u = B.law(bk, a, a0, 0.0, 0.0, 6); gu = B.grad(u); gN = B.grad(-1.5 * Ob / a * bk * B.ik2)
        i = M // 2
        for R in (0.5, 0.75, 1.0):
            j = i + int(round(R / L * M)); e, q = float(gu[0][j, i, i]), float(gN[0][j, i, i]); w = float(WL(abs(q) / a0)) * q; ok = abs(e / w - 1) < 0.05; bad += [] if ok else [R]; print(f"[{foot}] a lump of 1e13 Msun of ordinary matter at rest, at {R} Mpc: solver's extra pull over the law's {e / w:.4f}: {'PASS' if ok else 'FAIL'}")
    sys.exit(1 if bad else 0)
