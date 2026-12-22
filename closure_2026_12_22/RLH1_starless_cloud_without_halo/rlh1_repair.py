"""RLH1: does the second program's repair hold in the first? The halo's mass stops at r200 and the gas is 1.16 times hotter than the table. Usage: python3 -I rlh1_repair.py"""
import sys, os, math
L = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); sys.argv = ["x"]; exec(src)
TB = TT.copy(); WANT = (4.00e5, 3.29e19, 1.48e19, 3.43e18, 27.3, .66, 1.5)
def cut(M200, c, hot, H0=67.77e-3):                                                                    # weightless gas; outside r200 the pull is that of a point mass M200
    T = TB * hot; F = np.concatenate([[0], np.cumsum((T[1:] * GAM[1:] + T[:-1] * GAM[:-1]) / 2 * np.diff(LN))]); F -= np.interp(math.log(NBAR), LN, F)
    r2 = (2 * G * M200 / (200 * H0 ** 2)) ** (1 / 3); r = np.geomspace(2e-3, 600, 1500); m = lambda y: np.log1p(y) - y / (1 + y); v = G * M200 / r2; inn = v * (np.log1p(c * r / r2) / (r / r2) - math.log1p(c)) / m(c) + v; return r, np.interp(np.where(r < r2, inn, v * r2 / r) / CS2, F, LN), r2
e = share("HM01", "A")[0]
for hot in (1., 1.1, 1.16, 1.2):
    TT = TB * hot; r, y, r2 = cut(7.49e9, 5.72, hot); c = Cloud(r, y, e); v = (c.mass(5), c.N0, c.seen(WV, 3.6), c.seen(WF, 3.6), c.W, c.at(1e19), c.at(1e18)); print(f"gas {hot} times hotter: K1 ratios " + " ".join(f"{a / b:.2f}" for a, b in zip(v, WANT)), end="")
    r, y, r2 = cut(5e9, 11.4, hot); c = Cloud(r, y, e); gas = float(np.sum((4 * math.pi * r ** 3 * RHO * np.exp(y))[1:] * np.diff(np.log(r)) * (r[1:] < r2))); print(f"  | K2: gas {gas:.2e} (3e7), N0 {c.N0:.2e} (1e20), 1e18 at {c.at(1e18):.2f} kpc (1.25)")
# ---- like for like in the repaired set-up (gas 1.16 times hotter for everybody, halo ends at r200)
HOT = 1.16; TT = TB * HOT; print(f"\nlike for like, gas {HOT} times hotter")
for ft, a0 in A0.items():
    n0 = np.geomspace(1e-3, .05, 40); r, Y, M = solve(n0, a0); cl = [Cloud(r, Y[:, k], e) for k in range(len(n0))]; z = best(table(cl), np.log(n0)); k = int(np.argmin(abs(np.log(n0) - z[1]))); hm = np.log([c.M for c in cl]); f = lambda m: float(np.interp(math.log(m), hm, [c.fw for c in cl])); print(f"law {ft:9s}: chi2 {z[0]:.2f} for 3 (p {chi2.sf(z[0], 3):.3f}), D {z[2]:.2f}, width {z[3][3]:.1f}, patch at J1351's hydrogen {f(4.89e5):.2f} kpc, at M51 S {f(3.98e6):.2f}")
def ms(m, c): r, y, _ = cut(10 ** m, c, HOT); return Cloud(r, y, e)
def edge(c, w, lo=8.8, hi=11.4):
    for _ in range(18): m = (lo + hi) / 2; lo, hi = (m, hi) if ms(m, c).M < w else (lo, m)
    return (lo + hi) / 2
for c in (2.4, 3., 3.8, 4.8, 5.72, 7.6, 9.5, 13., 19.):
    lm = np.linspace(edge(c, 4e4), edge(c, 6e6), 24); z = best(table([ms(m, c) for m in lm]), lm); pen = (math.log10(c / 13) / .16) ** 2; print(f"halo c {c:5}: {10 ** z[1]:.3g} Msun, D {z[2]:.2f}, chi2 {z[0]:.2f}; with the cosmic pull {z[0] + pen:.2f} | patch at J1351's hydrogen {ms(edge(c, 4.89e5), c).fw:.2f} kpc, at M51 S {ms(edge(c, 3.98e6), c).fw:.2f}")
