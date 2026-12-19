"""
D8 final numbers.  Writes d8_results.json and prints the memo tables.

(1) sphere: a0_eff = a0 (exact; solver check)
(2) fixed-M disk family at h = 0.1 Rd: the geometry channel and its slope vs Sigma
(3) within-galaxy slope of log a0_eff on local Sigma
(4) thickness channel at fixed (M, Rd)
(5) box sensitivity (Zmax = 1, 2 r_M)
"""
import json
import numpy as np
import aqual as Aq

A0 = Aq.A0_CANON
OUT = {}


def disk_case(M, Rd, h_over_Rd=0.1, zfac=2.0, fac=12.0, NR=600, kmax=20,
              a0=A0):
    h = h_over_Rd * Rd
    rM = np.sqrt(Aq.G * M / a0)
    Zmax = zfac * rM
    NZ = max(200, int(np.ceil(2 * Zmax / (h / 6.0))))
    NZ = min(NZ, 3000)
    g = Aq.Grid(NR=NR, Rmax=fac * Rd, NZ=NZ, Zmax=Zmax, kmax=kmax)
    rho = Aq.disk_rho(g, M=M, Rd=Rd, h=h, taper=0.8)
    Phi, PhiN = Aq.qumond_solve(g, rho, a0=a0)
    im = np.argmin(np.abs(g.z))
    gR = -g.grad_R(Phi)[:, im]
    gN = -g.grad_R(PhiN)[:, im]
    a0e = Aq.a0_eff_from_curve(gR, gN, a0=a0, form="B")
    x = g.R / Rd
    sel = (gN > 1e-3 * a0) & (gR > 0) & (x > 0.5) & (x < 4.0)
    return dict(M=M, Rd=Rd, h=h, h_over_Rd=h_over_Rd, zfac=zfac,
                Sigma_eff=M / (2 * np.pi * Rd**2),
                x=x[sel], y=gN[sel] / a0, a0e=a0e[sel], gr=gR[sel] / gN[sel],
                loga=np.log10(a0e[sel]), logS=np.log10(
                    (M / (2 * np.pi * Rd**2)) * np.exp(-g.R[sel] / Rd)),
                nz=int(g.z.size))


def ols(x, y):
    A = np.vstack([x, np.ones_like(x)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    e = np.sqrt(np.diag(np.linalg.inv(A.T @ A)) *
                np.sum((y - A @ c)**2) / max(len(x) - 2, 1))
    return float(c[0]), float(e[0])


# ---------------------------------------------------------------- (1) sphere
print("=" * 76)
print("(1) sphere -> a0_eff must equal a0 exactly (both kernel realisations)")
print("=" * 76)
g = Aq.Grid(NR=500, Rmax=60, NZ=900, Zmax=30, Nk=None, kmax=10)
rho = Aq.sph_rho(g, M=1e10, a=4.0, taper=0.97)
PhiQ, PhiN = Aq.qumond_solve(g, rho)
im = np.argmin(np.abs(g.z))
ex = Aq.G * 1e10 * g.R / (g.R**2 + 16)**1.5
aeQ = Aq.a0_eff_from_curve(-g.grad_R(PhiQ)[:, im], ex)
sel = (g.R > 1) & (g.R < 20)
print(f"  QUMOND : a0_eff/a0 = {np.mean(aeQ[sel]):.4f} +- {np.std(aeQ[sel]):.4f}")
OUT["sphere_qumond"] = [float(np.mean(aeQ[sel])), float(np.std(aeQ[sel]))]
PhiA, _ = Aq.aqual_solve(g, rho, niter=200)
aeA = Aq.a0_eff_from_curve(-g.grad_R(PhiA)[:, im], ex)
print(f"  AQUAL  : a0_eff/a0 = {np.mean(aeA[sel]):.4f} +- {np.std(aeA[sel]):.4f}")
OUT["sphere_aqual"] = [float(np.mean(aeA[sel])), float(np.std(aeA[sel]))]

# ---------------------------------------------------------------- (2)-(4)
print()
print("=" * 76)
print("(2) QUMOND on finite-thickness disks: fixed M, h = 0.1 Rd, Zmax = 2 r_M")
print("=" * 76)
for M in (1e9, 1e10, 1e11):
    rows = []
    for Rd in (0.8, 1.2, 1.8, 2.7, 4.0, 6.0):
        r = disk_case(M, Rd)
        rows.append(r)
        print(f"  Rd={Rd:4.1f}  Sigma={r['Sigma_eff']:9.2e}  a0e/a0={10**np.mean(r['loga']):6.4f}"
              f"  <log a0e>={np.mean(r['loga']):+.4f}  within={ols(r['logS'], r['loga'])[0]:+.3f}")
    s, se = ols(np.log10([x["Sigma_eff"] for x in rows]),
                [np.mean(x["loga"]) for x in rows])
    print(f"   -> dlog a0_eff/dlog Sigma at fixed M = {s:+.4f} +- {se:.4f}"
          f"   (observed +0.1312 +- 0.0345 raw, +0.2302 +- 0.0571 fixed-mass)")
    OUT[f"family_{M:.0e}"] = dict(slope=s, slope_err=se,
                                  rows=[{k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                         for k, v in x.items()} for x in rows])

print()
print("=" * 76)
print("(3) thickness channel at fixed M = 1e10, Rd = 2.7")
print("=" * 76)
rows = []
for hrd in (0.02, 0.05, 0.1, 0.2, 0.4, 0.8):
    r = disk_case(1e10, 2.7, h_over_Rd=hrd)
    rows.append(r)
    print(f"  h/Rd={hrd:4.2f}  a0e/a0={10**np.mean(r['loga']):6.4f}  "
          f"<log a0e>={np.mean(r['loga']):+.4f}  within={ols(r['logS'], r['loga'])[0]:+.3f}")
OUT["thickness"] = dict(rows=[{k: (v.tolist() if isinstance(v, np.ndarray) else v)
                               for k, v in x.items()} for x in rows])

print()
print("=" * 76)
print("(4) box sensitivity of the fixed-M slope (M=1e10)")
print("=" * 76)
for zf in (1.0, 2.0, 3.0):
    sl = []
    for Rd in (0.8, 1.2, 1.8, 2.7, 4.0, 6.0):
        sl.append(np.mean(disk_case(1e10, Rd, zfac=zf)["loga"]))
    s, se = ols(np.log10([1e10 / (2 * np.pi * rd**2) for rd in (0.8, 1.2, 1.8, 2.7, 4.0, 6.0)]), sl)
    print(f"  Zmax = {zf} r_M : slope {s:+.4f} +- {se:.4f}  "
          f"<log a0e>(Rd=0.8..6) = {np.round(sl,4)}")
    OUT[f"box_{zf}"] = dict(slope=s, slope_err=se, means=sl)

json.dump(OUT, open("d8_results.json", "w"), indent=1)
print("\nwrote d8_results.json")
