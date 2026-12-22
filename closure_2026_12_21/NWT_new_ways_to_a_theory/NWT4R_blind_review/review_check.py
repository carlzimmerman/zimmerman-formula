"""NWT4R: own numbers, written before RESULT/DEPARTURES/scripts/outputs of NWT4 were opened. SI. One thread."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[k] = "1"
import glob
import json
import math
import numpy as np

G = 6.67430e-11; c = 299792458.0; MSUN = 1.98847e30; MPC = 3.0856775814913673e22; KPC = MPC / 1e3
H0 = 67.4e3 / MPC; OL = 0.6847; OM = 1 - OL; X = 5.41
rc0 = 3 * H0**2 / (8 * math.pi * G); eDE = OL * rc0 * c * c
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MU = {"canonical": 1.00 / MPC, "alt": 0.765 / MPC}   # CKC1's mu_in, the KiDS ceiling


def E(z):
    return math.sqrt(OM * (1 + z)**3 + OL)


def t_of(z):
    return 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5)


def glaw(gN, a0):
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))


def rho_law(r, Mb, a0):
    """density whose Newtonian pull is glaw - gN"""
    def f(x):
        gN = G * Mb / x**2
        return x * x * (glaw(gN, a0) - gN) / G
    h = 1e-4 * r
    return (f(r + h) - f(r - h)) / (2 * h) / (4 * math.pi * r * r)


def shells(Mb, a0, zs, bg, N=500, zi=10.0, eta=0.03, wall=0.1):
    """independent radial shells: Hubble flow at z 10, the law on M_b, dark energy, uniform background bg * rho_m.
    Reflecting wall at wall * r_M, own time step per shell. R_k = largest radius among shells reflected k times or more"""
    rM = math.sqrt(G * Mb / a0); vf = (G * Mb * a0)**0.25; rmin = wall * rM
    r = np.geomspace(1.05 * rmin, 60 * rM, N); v = H0 * E(zi) * r
    t = np.full(N, t_of(zi)); cnt = np.zeros(N, int); out = {}

    def acc(r, t):
        a = (OM / OL)**(1 / 3) * np.sinh(1.5 * math.sqrt(OL) * H0 * t)**(2 / 3)
        return -glaw(G * Mb / r**2, a0) + H0**2 * OL * r - bg * 0.5 * OM * H0**2 * a**-3 * r
    for T, z in sorted((t_of(z), z) for z in zs):
        while (t < T * (1 - 1e-10)).any():
            h = np.minimum(np.minimum(eta * r / np.sqrt(v * v + r * glaw(G * Mb / r**2, a0)), 0.01 * t), np.maximum(T - t, 0))
            k1v = acc(r, t); k1r = v
            r2 = np.maximum(r + 0.5 * h * k1r, 0.3 * rmin); k2v = acc(r2, t + 0.5 * h); k2r = v + 0.5 * h * k1v
            r3 = np.maximum(r + 0.5 * h * k2r, 0.3 * rmin); k3v = acc(r3, t + 0.5 * h); k3r = v + 0.5 * h * k2v
            r4 = np.maximum(r + h * k3r, 0.3 * rmin); k4v = acc(r4, t + h); k4r = v + h * k3v
            r = r + h / 6 * (k1r + 2 * k2r + 2 * k3r + k4r); v = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v); t += h
            hit = (r < rmin) & (v < 0)
            if hit.any():   # elastic bounce, speed corrected for the potential between the overshoot and its mirror image
                ri = np.maximum(r[hit], 0.3 * rmin); rn = 2 * rmin - ri
                v[hit] = np.sqrt(np.maximum(v[hit]**2 + 2 * acc(rmin, t[hit]) * (rn - ri), 0)); r[hit] = rn; cnt[hit] += 1
        out[z] = [r[cnt >= k].max() if (cnt >= k).any() else float("nan") for k in (1, 2, 3)]
    return out


RUNS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "closure_2026_11_14",
                    "XJ1R_blind_caustic_junction", "runs")


def r3_record(footing, lM, zs):
    """the record's own R_3 (XJ1R's stored shell runs; series columns t, z, R_fold, R_ta, x, R_1..R_5), log-interpolated in mass"""
    tab = []
    for p in glob.glob(os.path.join(RUNS, "hubble_%s_M*_zi10_N2400.json" % footing)):
        d = json.load(open(p)); a = np.array(d["series"], float); a = a[np.argsort(a[:, 1])]
        tab.append((d["logMb"], [np.interp(z, a[:, 1], a[:, 7]) for z in zs]))
    tab.sort(); m = [q[0] for q in tab]
    return [10**np.interp(lM, m, [math.log10(q[1][i]) for q in tab]) * KPC for i in range(len(zs))]


R = np.array([100, 200, 300, 500, 1000.0]) * KPC


def dsig(Mfun):
    """weak-lensing Delta Sigma of the mass a Newtonian reader infers"""
    rr = np.geomspace(0.5 * KPC, 30 * MPC, 6000); M = Mfun(rr); rm = np.sqrt(rr[1:] * rr[:-1]); dM = np.diff(M)

    def cyl(Rq):
        s = np.where(rm > Rq, 1 - np.sqrt(np.clip(1 - (Rq / rm)**2, 0, None)), 1.0)
        return M[0] + (dM * s).sum()
    e = 1.02
    return np.array([cyl(q) / (math.pi * q * q) - (cyl(q * e) - cyl(q / e)) / (math.pi * q * q * (e * e - e**-2))
                     for q in R])


def main():
    print("rho_crit0 %.4e kg/m^3; dark energy %.4e J/m^3" % (rc0, eDE))
    print("\n(d) redshift where the cosmic mean density reaches n rho_crit0")
    Oc = OM * X / (1 + X)
    for n in (3, 10, 30, 100, 665):
        print("  n %4d : cold share (%.4f) z %.2f ; all matter z %.2f" % (n, Oc, (n / Oc)**(1 / 3) - 1, (n / OM)**(1 / 3) - 1))
    print("\n(b) edge of rule 6: cost = 2 pi G rho_law(R_3)^2 / mu_in^2, as a part of dark energy")
    zs = (0.0, 0.3, 1.0, 2.0, 2.2, 3.0)
    for f, a0 in A0.items():
        for lM in (9.4, 10.75, 10.9):
            Mb = 10**lM * MSUN
            for z, r in zip(zs, r3_record(f, lM, zs)):
                rh = rho_law(r, Mb, a0); e = 2 * math.pi * G * rh * rh / MU[f]**2
                print("  %-9s logMb %5.2f z %.1f R_3 %5.1f kpc rho %.2e kg/m3 (%6.0f rho_crit0) cost %.2e J/m3 = %.4f of DE"
                      % (f, lM, z, r / KPC, rh, rh / rc0, e, e / eDE))
    print("  Other reading, own shells: free fall in the static law field of M_b alone, not the record's infall (not converged, +-30 per cent in R_3)")
    for f, a0 in A0.items():
        Mb = 10**10.75 * MSUN; o = shells(Mb, a0, (0.3, 1.0, 2.0), 0.0, N=250, eta=0.05)
        for z in o:
            r = o[z][2]; rh = rho_law(r, Mb, a0)
            print("  %-9s logMb 10.75 z %.1f R_1 %4.0f R_3 %4.0f kpc cost / DE %.1e" % (f, z, o[z][0] / KPC, r / KPC, 2 * math.pi * G * rh * rh / MU[f]**2 / eDE))
    print("\n(c) liquid of 5.41 M_b at n rho_crit0, the law reading everything, over the law on M_b alone: Delta Sigma ratio")
    for f, a0 in A0.items():
        for lM in (10.0, 10.75):
            Mb = 10**lM * MSUN

            def dyn(Mfun):
                return lambda rr: rr**2 * glaw(G * Mfun(rr) / rr**2, a0) / G
            base = dsig(dyn(lambda rr: Mb + 0 * rr))
            for n in (3, 30, 665):
                rb = (3 * X * Mb / (4 * math.pi * n * rc0))**(1 / 3)
                q = dsig(dyn(lambda rr: Mb * (1 + X * np.minimum(1, (rr / rb)**3)))) / base
                print("  %-9s logMb %5.2f n %4d ball radius %4.0f kpc : " % (f, lM, n, rb / KPC)
                      + "  ".join("%.0f kpc %.2f" % (x / KPC, y) for x, y in zip(R, q)))
    print("  far limit sqrt(1 + 5.41) = %.3f" % math.sqrt(1 + X))
    print("\n(a) liquid drop, surface energy s, drop dV: E(R) = 4 pi R^2 s - (4 pi/3) R^3 dV")
    for s, dV in ((1.0, 1.0), (3.0, 0.5)):
        def En(q):
            return 4 * math.pi * q * q * s - 4 * math.pi / 3 * q**3 * dV
        Rs = 2 * s / dV; d = 1e-4
        print("  R* = 2 s/dV: dE/dR %.1e, d2E/dR2 %.2f (below 0: unstable), barrier / (16 pi s^3 / 3 dV^2) = %.6f"
              % ((En(Rs + d) - En(Rs - d)) / (2 * d), (En(Rs + d) - 2 * En(Rs) + En(Rs - d)) / d**2,
                 En(Rs) / (16 * math.pi * s**3 / (3 * dV**2))))


if __name__ == "__main__":
    main()
