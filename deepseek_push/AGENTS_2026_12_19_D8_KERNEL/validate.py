"""Solver checks for aqual.py; reproduces the D8_memo.md sect. 4.1 table."""
import numpy as np
from scipy.special import i0, k0, i1, k1
import aqual as Aq


def hdr(s):
    print("\n" + "=" * 76 + "\n" + s + "\n" + "=" * 76, flush=True)


# ------------------------------------------------------------------ V1
hdr("V1  Newtonian thin exponential disk vs the exact I0K0-I1K1 Bessel formula")
g = Aq.Grid(NR=600, Rmax=40, NZ=400, Zmax=2.0, kmax=20)
M, Rd, h = 1e10, 2.5, 0.10
rho = Aq.disk_rho(g, M=M, Rd=Rd, h=h, taper=0.85)
PhiN = Aq.poisson_real(g, rho)
im = np.argmin(np.abs(g.z))
gR = -g.grad_R(PhiN)[:, im]
y = g.R / (2 * Rd)
S0 = M / (2 * np.pi * Rd**2)
vc2 = 4 * np.pi * Aq.G * S0 * Rd * y**2 * (i0(y) * k0(y) - i1(y) * k1(y))
ex = vc2 / np.maximum(g.R, 1e-9)
for Rq in (0.5, 1.0, 2.5, 5.0, 12.5):
    i = np.argmin(np.abs(g.R - Rq))
    print(f"   R={g.R[i]:6.2f}  rel err {gR[i]/ex[i]-1:+.3e}")
sel = (g.R > 0.4) & (g.R < 30)
print(f"   max |rel err| over 0.4-30 kpc: {np.max(np.abs(gR[sel]/ex[sel]-1)):.3e}")

# ------------------------------------------------------------------ V2 / V3
hdr("V2  AQUAL on a SPHERE must give a0_eff = a0 exactly")
gs = Aq.Grid(NR=500, Rmax=60, NZ=900, Zmax=30, kmax=10)
rhos = Aq.sph_rho(gs, M=1e10, a=4.0, taper=0.97)
exs = Aq.G * 1e10 * gs.R / (gs.R**2 + 16)**1.5
ims = np.argmin(np.abs(gs.z))
sels = (gs.R > 1) & (gs.R < 20)
PhiA, hist = Aq.aqual_solve(gs, rhos, niter=200)
ae = Aq.a0_eff_from_curve(-gs.grad_R(PhiA)[:, ims], exs)
print(f"   AQUAL  a0_eff/a0 = {np.mean(ae[sels]):.4f} +- {np.std(ae[sels]):.4f}"
      f"   (iters {len(hist)})")

hdr("V3  QUMOND on a SPHERE must give a0_eff = a0 exactly")
PhiQ, _ = Aq.qumond_solve(gs, rhos)
aq = Aq.a0_eff_from_curve(-gs.grad_R(PhiQ)[:, ims], exs)
print(f"   QUMOND a0_eff/a0 = {np.mean(aq[sels]):.4f} +- {np.std(aq[sels]):.4f}")

hdr("V4  QUMOND Newtonian limit (a0 -> 0) must recover g = g_N")
g4 = Aq.Grid(NR=600, Rmax=30, NZ=400, Zmax=2.0, kmax=20)
rho4 = Aq.disk_rho(g4, M=1e10, Rd=2.5, h=0.25, taper=0.8)
Phi4N = Aq.poisson_real(g4, rho4)
im4 = np.argmin(np.abs(g4.z))
g4N = -g4.grad_R(Phi4N)[:, im4]
for a0 in (Aq.A0_CANON, 1e-2, 1e-5):
    Ph, _ = Aq.qumond_solve(g4, rho4, a0=a0)
    rr = [float(-g4.grad_R(Ph)[np.argmin(np.abs(g4.R - x)), im4] /
                g4N[np.argmin(np.abs(g4.R - x))]) for x in (1, 3, 6, 12)]
    print(f"   a0 = {a0:9.3g} -> g/g_N at R=1,3,6,12: {np.round(rr,4)}")

# ------------------------------------------------------------------ V5
hdr("V5  box convergence (QUMOND disk, M=1e10, Rd=2.7, h=0.27)")
for fac in (8, 16, 32, 64):
    gg = Aq.Grid(NR=600, Rmax=fac * 2.7, NZ=400,
                 Zmax=2 * np.sqrt(Aq.G * 1e10 / Aq.A0_CANON), kmax=20)
    rr = Aq.disk_rho(gg, M=1e10, Rd=2.7, h=0.27, taper=0.8)
    P, PN = Aq.qumond_solve(gg, rr)
    iq = np.argmin(np.abs(gg.z))
    a = Aq.a0_eff_from_curve(-gg.grad_R(P)[:, iq], -gg.grad_R(PN)[:, iq])
    x = gg.R / 2.7
    s = (x > 0.5) & (x < 4) & (-gg.grad_R(PN)[:, iq] > 1e-3 * Aq.A0_CANON)
    print(f"   Rmax/Rd={fac:3d}  <log10 a0_eff> = {np.mean(np.log10(a[s])):+.4f}")

print("\nV6  AQUAL deep-MOND anchors (analytic, sect. 3 of the memo):")
print("    sphere -> a0_eff/a0 = 1 ; line mass -> 1 ; infinite thin sheet -> 2")
