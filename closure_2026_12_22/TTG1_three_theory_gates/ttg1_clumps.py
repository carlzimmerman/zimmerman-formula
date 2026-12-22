#!/usr/bin/env python3
"""TTG1 G8, H2b' (DEPARTURES.md D3): do real clouds, clusters and stars change how fast long waves of matter grow, because the filter length follows the field?
Three dimensions: a uniform pull X (in a0) with n point masses per volume seen through the filter; law's energy per volume U(X) = 2 W_Q(X) + n e(l^2(X), X),
e = Int dV { 2 W_Q(|X z + g|) - 2 W_Q(X) - 2 W_Q'(X) z.g }, g the filtered pull of one mass. Waves along the pull grow with 1 + U''/4, across it with 1 + U'/(4 X); 'frozen' keeps l fixed in the derivatives.
(The clouds ride on the wave; the term in delta n times delta X is odd in the wave number and drops out of the energy of a wave on a uniform field.)
    python3 -B ttg1_clumps.py -> ttg1_clumps.out ; exit 1 if a check fails.    Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED. Cloud numbers are from memory."""
import os, sys, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
import ttg1_static as TS
from ttg1_static import Lam, LO, HI, XC, FOOT, A0, G, MS, HERE
PC = 3.0856775814913673e16; OUT, BAD = [], []; EPS = 1e-20
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
def wq(y): r = np.sqrt(y * y + 4 * y); return 0.5 * (y + 2) * r - 2 * np.log((y + 2 + r) / 2) - y * y / 2      # complex allowed
def wq1(y): return np.sqrt(y * y + 4 * y) - y
def wq2(y): return (y + 2) / np.sqrt(y * y + 4 * y) - 1
def second(X, gz, g2):
    """W_Q(|X z + g|) - W_Q(X) - W_Q'(X) gz without loss of digits far from the mass (g2 = |g|^2)"""
    t = np.sqrt(X * X + 2 * X * gz + g2); d = (2 * X * gz + g2) / (t + X); r = np.sqrt(X * X + 4 * X); near = wq1(X) * (g2 - gz * d) / (t + X) + d * d * (wq2(X) / 2 + d * (-4 / r ** 3 / 6 + d * 12 * (X + 2) / r ** 5 / 24)); return np.where(abs(d) < 1e-3 * abs(X), near, wq(t) - wq(X) - wq1(X) * gz)
x_, w_ = np.polynomial.legendre.leggauss(80); u_ = np.linspace(math.log(1e-4), math.log(1e5), 901); R_ = np.exp(u_); WR = np.full(len(u_), u_[1] - u_[0]); WR[[0, -1]] *= 0.5
def e3(X, l, M, foot):
    """energy one mass adds, pc^3: point mass seen through the filter length l (pc); X, l may carry an imaginary step"""
    rM = math.sqrt(G * M * MS / A0[foot]) / PC; r = R_ * max(l.real, 1e-3 * rM); t = r / l; m = np.where(abs(t) < 0.02, math.sqrt(2 / math.pi) * (t ** 3 / 3 - t ** 5 / 10), erf(t / math.sqrt(2)) - math.sqrt(2 / math.pi) * t * np.exp(-t * t / 2)); g = (rM / r) ** 2 * m
    return 4 * math.pi * np.sum(WR[:, None] * r[:, None] ** 3 * second(X, -g[:, None] * x_[None], g[:, None] ** 2) * w_[None])
def ratios(X, pops, foot, lam=None, e=e3, h=4e-3):
    """growth rate squared, key live over key frozen: along and across the pull; pops = [(n per pc^3, mass)]. First derivative by an imaginary step, second by a difference of firsts"""
    lam = lam or Lam(LO[foot], HI, XC); L = lambda q: np.sqrt(lam(q)[0]); l0 = complex(L(X))
    def dU(q, live): z = q + 1j * EPS; l = L(z) if live else l0; return 2 * wq1(q) + sum(n * (e(z, l, M, foot)).imag / EPS for n, M in pops)
    o = []
    for live in (False, True): o += [dU(X, live), (dU(X * (1 + h), live) - dU(X * (1 - h), live)) / (2 * h * X)]
    f1, f2, a1, a2 = o; return dict(along=(1 + a2 / 4) / (1 + f2 / 4), across=(1 + a1 / (4 * X)) / (1 + f1 / (4 * X)), raw_along=a2 / f2, raw_across=a1 / f1)
if __name__ == "__main__":
    P("TTG1 H2b': real clouds and the filter that follows the field, three dimensions. Information only; footings never pooled; kappa = 1/2 FITTED; cloud numbers from memory")
    P("\n== 1. Known answers")
    q, z = 0.12, 0.12 + 1e-20j; a = [e3(complex(q), complex(18.0), 3e5, "canonical").real for q in (0.12 * (1 - 1e-4), 0.12 * (1 + 1e-4))]; far = e3(complex(0.12), complex(18.0), 1e-3, "canonical").real; rm2 = G * 1e-3 * MS / A0["canonical"] / PC ** 2; ana = (2 * wq1(0.12) / 0.12 * 2 / 3 + 2 * wq2(0.12) / 3) / 2 * rm2 ** 2 * 4 * math.pi / 18.0 * (1 / math.sqrt(math.pi)) * 1.0; check("tiny_mass", abs(far / ana - 1) < 2e-3, f"energy of a tiny mass {far:.5e}, exact second order {ana:.5e}"); b = e3(z, complex(18.0), 3e5, "canonical").imag / EPS; check("imaginary_step", abs((a[1] - a[0]) / (2e-4 * 0.12) / b - 1) < 1e-4, f"de/dX {b:.6e}, by a difference {(a[1] - a[0]) / (2e-4 * 0.12):.6e}")
    lamT = Lam(LO["canonical"], HI, XC); BOX = 6000.0; N = 1001; xg = np.arange(N) * BOX / N; k = 2 * math.pi / BOX; Ck = math.exp(-0.5 * (k * 1000.0) ** 2); worst = 0; qf = 2 * np.pi * np.fft.fftfreq(N, BOX / N)
    for X, s, g0, m in ((0.12, 25.0, 0.3, 12), (0.08, 25.0, 0.2, 12), (0.16, 30.0, 0.6, 10), (0.12, 30.0, 1.0, 10)):
        gN = X + sum(g0 * np.exp(-0.5 * (((xg - (j + 0.5) * BOX / m + BOX / 2) % BOX - BOX / 2) / s) ** 2) for j in range(m)); y = TS.Layer(gN, BOX, lamT, 1000.0, 144); H0, H, G_, w, V = y.forms(0.0, 1e-10); a = np.cos(k * xg); be = np.exp(w) * (V.T @ a); full, froz = float(be @ H @ be), float(be @ H0 @ be)
        Xm = float(y.Xm); ph = np.fft.fft(gN - Xm)
        def U(X_, la): g = X_ + np.real(np.fft.ifft(np.exp(-0.5 * qf ** 2 * la) * ph)); return float(np.mean(2 * wq(np.maximum(abs(g), 1e-12))))
        l0, l1, l2 = lamT(Xm); hX, hl = 1e-3 * Xm, 1e-3 * l0; Uxx = (U(Xm + hX, l0) - 2 * U(Xm, l0) + U(Xm - hX, l0)) / hX ** 2; Ull = (U(Xm, l0 + hl) - 2 * U(Xm, l0) + U(Xm, l0 - hl)) / hl ** 2; Ul = (U(Xm, l0 + hl) - U(Xm, l0 - hl)) / (2 * hl); Uxl = (U(Xm + hX, l0 + hl) - U(Xm + hX, l0 - hl) - U(Xm - hX, l0 + hl) + U(Xm - hX, l0 - hl)) / (4 * hX * hl)
        hom = (Uxx + 2 * Ck * Uxl * l1 + Ck ** 2 * (Ull * l1 ** 2 + Ul * l2)) / Uxx; P(f"   X {Xm:.3f}, {m} sheets of {s:g} pc and {g0} a0 in 6 kpc: second variation live over frozen, full layered calculation {full / froz:.4f}, homogenised {hom:.4f}"); worst = max(worst, abs(hom - full / froz) / max(abs(full / froz - 1), 0.02))
    check("homogenised_formula", worst < 0.10, f"the change made by the key agrees to {100 * worst:.1f} per cent of itself")
    P("\n== 2. Real clumps")
    A = 6.5e10; pull = lambda R, foot: (1.30e-10 if R <= 8 else G * A * MS * 1.1 / (R * 1e3 * PC) ** 2) / A0[foot]
    MW = ((8, 11, 250), (12, 6, 400), (16, 4, 600), (20, 2, 900), (28, 0.5, 1500)); GC = (150 / (4 / 3 * math.pi * 1e12), 3e5); WORST = {}
    for f in FOOT:
        big = []
        for R, S, h2 in MW: rho = S / h2; big.append((f"Milky Way {R} kpc", pull(R, f), rho, [(0.5 * rho / 3e5, 3e5), GC, (0.1 * math.exp(-(R - 8) / 2.6), 1.0)]))
        for nm, S in (("dwarf 1e9", 10), ("dwarf 1e8", 5)):
            for X in (0.03, 0.06, 0.09, 0.12, 0.15, 0.2, 0.3): rho = S / 600; big.append((nm, X, rho, [(0.5 * rho / 3e5, 3e5), GC, (0.01, 1.0)]))
        W = []
        for nm, X, rho, pops in big:
            q = ratios(X, pops, f); x = ratios(X, [(rho / 3e6, 3e6), GC], f); W.append((max(abs(q["along"] - 1), abs(q["across"] - 1)), nm, X, q, x))
            P(f"   [{f}] {nm}, X {X:.3f}: growth along {q['along']:.5f}, across {q['across']:.5f}; law's own part along {q['raw_along']:.5f}, across {q['raw_across']:.5f} | not graded, all gas in clouds of 3e6 Msun: {x['along']:.4f}, {x['across']:.4f}")
        WORST[f] = max(W, key=lambda t: t[0]); e = max(max(abs(t[4]["along"] - 1), abs(t[4]["across"] - 1)) for t in W); check(f"H2b_prime_{f}", WORST[f][0] <= 0.05, f"largest change of the growth rate squared by real clumps {100 * WORST[f][0]:.3f} per cent ({WORST[f][1]}, X {WORST[f][2]:.3f}); line 5; the extreme case (not graded) {100 * e:.2f}")
    P("\n== 3. How clumpy would it have to be? Clouds per pc^3 at which the growth rate moves by 5 per cent (first order in their number), and how many times all the gas of a 1e9 Msun dwarf (0.0167 Msun/pc^3) that is")
    for f in FOOT:
        for M in (1e4, 1e5, 3e5, 1e6, 3e6):
            o = []
            for X in (0.01, 0.03, 0.06, 0.12, 0.2, 0.3, 1.0, 3.0):
                q = ratios(X, [(1e-12, M)], f); s = max(abs(q["along"] - 1), abs(q["across"] - 1)) / 1e-12; o.append(f"X {X}: {0.05 / s:.1e} ({0.05 / s * M / 0.0167:.3g} x)" if s > 1e-3 else f"X {X}: never")
            P(f"   [{f}] {M:.0e} Msun: " + "; ".join(o))
    P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_clumps.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
