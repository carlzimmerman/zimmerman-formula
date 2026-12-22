"""SYN17 C: the two gates whose record carries an outside pull and that are quick to recompute without it: G12 (the Milky Way's curve) and G2/G15 (wide binaries). python3 -B syn17_card.py . Information only; no gate word moves; kappa = 1/2 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); sys.path.insert(0, REPO + "/doors_push_2026_10_22/D10_native_Lstar"); import numpy as np, d10_solver as S
G, Ms, kpc, pc, AU = 6.6743e-11, 1.98892e30, 3.0857e19, 3.0857e16, 1.495979e11; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; O = open(HERE + "/syn17_card.out", "w"); BAD = 0
def P(*x): print(*x, flush=True); print(*x, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
law = lambda gN, a0: 0.5 * gN + np.sqrt(0.25 * gN ** 2 + gN * a0)
def aqual_mean(gN, ge, a0, n=400):
    """sky-averaged inward pull of a mass in a uniform outside pull, mu(|g+ge|/a0)(g+ge) - mu(ge/a0) ge = gN along the line (the 1-D form, largest effect)"""
    c = np.polynomial.legendre.leggauss(32); mu = lambda x: x / (a0 + x); lo, hi = np.zeros((len(gN), 32)), np.repeat((law(gN, a0) * 3 + 1e-14)[:, None], 32, 1)
    for _ in range(80): m = (lo + hi) / 2; t = np.sqrt(m ** 2 + ge ** 2 + 2 * m * ge * c[0]); f = mu(t) * (m + ge * c[0]) - mu(ge) * ge * c[0]; up = f > gN[:, None]; hi = np.where(up, m, hi); lo = np.where(up, lo, m)
    return ((lo + hi) / 2 @ c[1]) / 2
P("G12, the Milky Way's curve: baryons 6e10 Msun as a point, outside pull 1.191e-12 m/s^2 (Carl's reading of 2026-11-12) against none; speed difference [km/s]")
R = np.array([8, 12, 16, 20, 25, 30, 50, 100.0]) * kpc; gN = G * 6e10 * Ms / R ** 2; big = 0
for f, a0 in A0.items(): a = law(gN, a0); ck(np.abs(aqual_mean(gN, 0.0, a0) / a - 1).max() < 1e-6, f"{f}: no outside pull gives the plain law"); b = aqual_mean(gN, 1.191e-12, a0); dv = (np.sqrt(b * R) - np.sqrt(a * R)) / 1e3; big = max(big, np.abs(dv[:6]).max()); P(f"   {f:9s} " + ", ".join(f"{r/kpc:.0f} kpc {v:+.2f}" for r, v in zip(R, dv)))
P(f"   largest inside 30 kpc {big:.2f} km/s; the curve's gate turns on 10 to 15 km/s")
P("\nG2 and G15, wide binaries of 1.5 Msun in all: speed over Newton's. No screen and no outside pull; and with the screen, no outside pull")
sep = np.array([5, 10, 20, 30.]) * 1e3 * AU
for f, a0 in A0.items():
    y = G * 1.5 * Ms / sep ** 2; b = np.sqrt(law(y, a0) / y); P(f"   {f:9s} no screen: " + ", ".join(f"{s/AU/1e3:.0f} kAU {v:.2f}" for s, v in zip(sep, b)))
    for L in (24.0, 28.41 if f == "canonical" else 29.24):                                   # solved, not scaled: D10's isolated solver, the pair's mass as a small core seen at one separation of 20 kAU
        a = sep[2] / 10; Y = G * 1.5 * Ms / (a * a * a0); rs, gs, st = S.iso_1d(Y, L * pc / a); g = float(np.exp(np.interp(math.log(10.0), np.log(rs), np.log(gs)))); n = float(np.exp(np.interp(math.log(10.0), np.log(rs), np.log(S.plummer_gN(rs, Y))))); P(f"      with the screen, L* {L} pc, no outside pull: speed over Newton's at 20 kAU minus 1 below {abs(math.sqrt(g / n) - 1):.1e} (the grid's own error, the same at both lengths; the record's finer number at 24 pc is 8.1e-6)")
P("   measured (Gaia DR4, registered label): 1.1375 +- 0.0629 / 1.1575 +- 0.0572; the band of G2 (1.1614 to 1.1814 / 1.1917 to 1.2267) is the law WITH the Milky Way's pull and no screen")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
