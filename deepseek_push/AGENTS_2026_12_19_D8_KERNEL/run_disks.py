"""
D8 science run: the record's kernel evaluated on finite-thickness disks.

Forward model: TRUTH = the record's kernel (QUMOND realisation of nu(y); a0 fixed).
INSTRUMENT  = the record's form-B inversion  a0_eff/a0 = y x (x-1),
              y = g_bar/a0, x = g_obs/g_bar, applied with the SAME baryonic mass
              model and the SAME a0.
The output a0_eff(R) is therefore a pure *estimator* artefact of forcing the
algebraic law on a geometry-dependent kernel -- exactly the D8 reading.

Writes d8_disks.json.
"""
import json
import numpy as np
import aqual as Aq

A0 = Aq.A0_CANON
OUT = {}


def run(M, Rd, h, NR=600, Rmax=None, NZ=400, Zmax=None, kmax=20, label=""):
    if Rmax is None:
        Rmax = max(40.0, 8 * Rd)
    if Zmax is None:
        Zmax = max(2.0, 6 * h)
    g = Aq.Grid(NR=NR, Rmax=Rmax, NZ=NZ, Zmax=Zmax, kmax=kmax)
    rho = Aq.disk_rho(g, M=M, Rd=Rd, h=h, taper=0.8)
    Phi, PhiN = Aq.qumond_solve(g, rho, a0=A0)
    im = np.argmin(np.abs(g.z))
    gR = -g.grad_R(Phi)[:, im]
    gN = -g.grad_R(PhiN)[:, im]
    ok = (gN > 0) & (gR > 0)
    y = gN / A0
    a0e = Aq.a0_eff_from_curve(gR, np.where(ok, gN, np.nan), a0=A0, form="B")
    a0l = Aq.a0_eff_from_curve(gR, np.where(ok, gN, np.nan), a0=A0, form="a0line")
    sel = ok & (g.R > 0.5 * Rd) & (g.R < 4.0 * Rd) & (gN > 1e-3 * A0)
    res = dict(label=label, M=M, Rd=Rd, h=h, h_over_Rd=h / Rd,
               Sigma_eff=M / (2 * np.pi * Rd**2),
               y=np.log10(y[sel]).tolist(), R=g.R[sel].tolist(),
               a0e=np.log10(np.maximum(a0e[sel], 1e-30)).tolist(),
               a0l=np.log10(np.maximum(a0l[sel], 1e-30)).tolist(),
               g_ratio=(gR[sel] / gN[sel]).tolist(),
               n=int(sel.sum()))
    # summary statistics over the SPARC-like radial range
    res["log_a0e_mean"] = float(np.mean(np.log10(a0e[sel])))
    res["log_a0e_sd"] = float(np.std(np.log10(a0e[sel])))
    res["log_a0l_mean"] = float(np.mean(np.log10(a0l[sel])))
    # within-galaxy slope of log a0_eff on the local baryon surface density
    Sig_loc = (M / (2 * np.pi * Rd**2)) * np.exp(-g.R[sel] / Rd)
    x = np.log10(Sig_loc)
    yv = np.log10(a0e[sel])
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, yv, rcond=None)
    perr = np.sqrt(np.diag(np.linalg.inv(A.T @ A)) *
                   (np.sum((yv - A @ coef)**2) / (len(x) - 2)))
    res["within_slope"] = float(coef[0])
    res["within_slope_err"] = float(perr[0])
    res["mean_a0e_over_a0"] = float(10**np.mean(np.log10(a0e[sel])))
    return res


def slope_of(runs, key="log_a0e_mean"):
    x = np.log10([r["Sigma_eff"] for r in runs])
    y = np.array([r[key] for r in runs])
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    perr = np.sqrt(np.diag(np.linalg.inv(A.T @ A)) *
                   (np.sum((y - A @ coef)**2) / (len(x) - 2)))
    return float(coef[0]), float(perr[0])


# ----------------------------------------------------- 1. fixed M, vary Rd
print("=" * 78)
print("QUMOND (the record's nu-form) on finite-thickness exponential disks")
print("=" * 78)
for M in (1e9, 1e10, 1e11):
    runs = []
    for Rd in (0.8, 1.2, 1.8, 2.7, 4.0, 6.0):
        h = 0.1 * Rd
        r = run(M=M, Rd=Rd, h=h, label=f"M{M:.0e}_Rd{Rd}")
        runs.append(r)
        print(f"  M={M:.0e} Rd={Rd:4.1f} h={h:4.2f} SBeff={r['Sigma_eff']:9.3e} "
              f"<log a0e>={r['log_a0e_mean']:+.4f} a0e/a0={r['mean_a0e_over_a0']:7.4f} "
              f"within_slope={r['within_slope']:+.3f}")
    s, e = slope_of(runs)
    print(f"  --> dlog10(a0_eff)/dlog10(Sigma) at fixed M: {s:+.4f} +- {e:.4f}")
    OUT[f"fixedM_{M:.0e}"] = dict(runs=runs, slope=s, slope_err=e)

# ----------------------------------------------------- 2. vary thickness
print()
print("=" * 78)
print("thickness channel at fixed M and Rd")
print("=" * 78)
M, Rd = 1e10, 2.7
runs = []
for hrd in (0.02, 0.05, 0.1, 0.2, 0.4, 0.8):
    h = hrd * Rd
    r = run(M=M, Rd=Rd, h=h, label=f"h{Rd}_{hrd}")
    runs.append(r)
    print(f"  h/Rd={hrd:4.2f} h={h:5.2f} <log a0e>={r['log_a0e_mean']:+.4f} "
          f"a0e/a0={r['mean_a0e_over_a0']:7.4f} within_slope={r['within_slope']:+.3f}")
OUT["thickness"] = dict(runs=runs)

# ----------------------------------------------------- 3. fixed mass, fixed Rd, vary M
print()
print("=" * 78)
print("mass channel at fixed Rd and h/Rd=0.1 (y-scale check)")
print("=" * 78)
runs = []
for Mv in (1e8, 1e9, 1e10, 1e11, 1e12):
    r = run(M=Mv, Rd=2.7, h=0.27, label=f"M{Mv:.0e}")
    runs.append(r)
    print(f"  M={Mv:.0e} <log a0e>={r['log_a0e_mean']:+.4f} a0e/a0={r['mean_a0e_over_a0']:7.4f} "
          f"within_slope={r['within_slope']:+.3f}")
OUT["mass"] = dict(runs=runs)

json.dump(OUT, open("d8_disks.json", "w"), indent=1)
print("\nwrote d8_disks.json")
