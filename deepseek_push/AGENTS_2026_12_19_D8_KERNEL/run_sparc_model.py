"""
D8: run the record's kernel (QUMOND realisation) FORWARD on SPARC-like disks and
apply the record's own two regressions to its output.

  within-galaxy  : log10 a0_eff on log10(local SB), galaxy fixed effects   (CL3: -0.0070 +- 0.0062)
  between-galaxy : galaxy-mean log10 a0_eff on log10 SBeff                 (CL3: +0.0845 +- 0.0505)
  pooled raw     : log10 a0_eff on log10 SBeff                             (SB4: +0.1312 +- 0.0345)

The model: exponential disks with Sigma(R) = Sigma_eff exp(-R/Rd), h = 0.1 Rd,
a0 = the record's canonical footing, truth = QUMOND( nu(y) ), instrument = the
record's form-B inversion.  The dimensionless profile depends only on Sigma_eff
at fixed h/Rd, so one solve per Sigma_eff tabulates the whole family.
"""
import glob
import json
import os
import numpy as np
import aqual as Aq

A0 = Aq.A0_CANON
import os as _os, subprocess as _sp
_ROOT = _sp.run(["git", "-C", _os.path.dirname(_os.path.abspath(__file__)), "rev-parse", "--show-toplevel"],
               capture_output=True, text=True).stdout.strip()
ROTMOD = _os.path.join(_ROOT, "closure_2026_11_06", "HC1_hot_fermion_all_gates", "cache_crg", "inputs", "sparc", "rotmod")
Y_D, Y_B = 0.5, 0.7          # the record's CL3 convention


def read_rotmod(path):
    rows = []
    for ln in open(path):
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.split()
        if len(f) < 8:
            continue
        rows.append([float(x) for x in f[:8]])
    return np.array(rows)


# ---------------------------------------------------------------- model table
def model_profile(Sigma_eff, h_over_Rd=0.1, Rd=2.7, kmax=20):
    """a0_eff(R/Rd) for an exponential disk with central Sigma = Sigma_eff."""
    M = 2 * np.pi * Rd**2 * Sigma_eff
    h = h_over_Rd * Rd
    g = Aq.Grid(NR=600, Rmax=8 * Rd, NZ=400, Zmax=max(1.5, 6 * h), kmax=kmax)
    rho = Aq.disk_rho(g, M=M, Rd=Rd, h=h, taper=0.8)
    Phi, PhiN = Aq.qumond_solve(g, rho, a0=A0)
    im = np.argmin(np.abs(g.z))
    gR = -g.grad_R(Phi)[:, im]
    gN = -g.grad_R(PhiN)[:, im]
    y = gN / A0
    a0e = Aq.a0_eff_from_curve(gR, gN, a0=A0, form="B")
    good = (gN > 0) & (gR > 0)
    return g.R / Rd, np.where(good, np.log10(np.maximum(a0e, 1e-30)), np.nan), np.log10(y)


print("building the model table ...")
SG = np.logspace(5.0, 10.0, 16)          # Msun/kpc^2, central surface density
TABLE = {}
for s in SG:
    x, a, y = model_profile(s)
    TABLE[s] = (x, a, y)
    print(f"  Sigma={s:9.2e}  <log a0e> over 0.5-4 Rd = "
          f"{np.nanmean(a[(x>=0.5)&(x<=4.0)]):+.4f}  y(1Rd)={10**y[np.argmin(abs(x-1))]:.4g}")


def lookup(Sigma, xq):
    """interpolate log10 a0_eff at R/Rd = xq for surface density Sigma."""
    ls = np.log10(SG)
    idx = np.clip(np.searchsorted(SG, Sigma) - 1, 0, len(SG) - 2)
    # linear interpolation in log Sigma between the two bracketing profiles
    s0, s1 = SG[idx], SG[idx + 1]
    w = (np.log10(max(Sigma, 1e-30)) - np.log10(s0)) / (np.log10(s1) - np.log10(s0))
    w = np.clip(w, 0.0, 1.0)
    out = []
    for s, ww in ((s0, 1 - w), (s1, w)):
        x, a, _ = TABLE[s]
        ok = ~np.isnan(a)
        out.append(ww * np.interp(xq, x[ok], a[ok], left=np.nan, right=np.nan))
    return out[0] + out[1]


# ---------------------------------------------------------------- galaxies
files = sorted(glob.glob(os.path.join(ROTMOD, "*_rotmod.dat")))
gal = []
for f in files:
    d = read_rotmod(f)
    if len(d) < 5:
        continue
    R, Vobs, eV, Vgas, Vd, Vb, SBd, SBb = d.T
    R = R / 1000.0 if R.max() > 200 else R          # some files are in pc
    good = (R > 0) & (SBd + SBb > 0)
    if good.sum() < 4:
        continue
    SB = Y_D * SBd + Y_B * SBb                       # Msun/pc^2
    SBeff = float(np.mean(SB[good]))
    # disk scale length from the outer exponential of SBdisk
    m = good & (SBd > 0) & (R > 0.6 * R.max())
    if m.sum() < 3:
        m = good & (SBd > 0)
    if m.sum() < 3:
        continue
    Rd = float(-1.0 / np.polyfit(R[m], np.log(np.maximum(SBd[m], 1e-6)), 1)[0])
    if not (0.2 < Rd < 15):
        continue
    gal.append(dict(name=os.path.basename(f).replace("_rotmod.dat", ""),
                    R=R[good], SB=SB[good] * 1e6,     # -> Msun/kpc^2
                    SBeff=SBeff * 1e6, Rd=Rd,
                    Vbar=np.sqrt(np.maximum(Vgas[good]**2 + Y_D * Vd[good]**2 +
                                            Y_B * Vb[good]**2, 1e-6))))
print(f"\n{len(gal)} galaxies with usable SB profiles\n")

# ---------------------------------------------------------------- model prediction
for gg in gal:
    xq = gg["R"] / gg["Rd"]
    gg["log_a0e"] = lookup(gg["SBeff"], xq)
    gg["log_sb"] = np.log10(gg["SB"])

recs = [g for g in gal if np.isfinite(g["log_a0e"]).sum() >= 4]
print(f"{len(recs)} galaxies enter the model-side regressions")

# pooled raw slope
X, Yv, G = [], [], []
for i, g in enumerate(recs):
    ok = np.isfinite(g["log_a0e"]) & np.isfinite(g["log_sb"])
    X.append(g["log_sb"][ok]); Yv.append(g["log_a0e"][ok]); G.append(np.full(ok.sum(), i))
X = np.concatenate(X); Yv = np.concatenate(Yv); G = np.concatenate(G)


def ols(x, y):
    A = np.vstack([x, np.ones_like(x)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    e = np.sqrt(np.diag(np.linalg.inv(A.T @ A)) * np.sum((y - A @ c)**2) / (len(x) - 2))
    return c[0], e[0]


def fe(x, y, g):
    """within-galaxy slope with galaxy fixed effects (demean by galaxy)."""
    xd = np.empty_like(x); yd = np.empty_like(y)
    for gi in np.unique(g):
        m = g == gi
        xd[m] = x[m] - x[m].mean(); yd[m] = y[m] - y[m].mean()
    return ols(xd, yd)


print("\n" + "=" * 78)
print("MODEL-SIDE (QUMOND, the record's nu-form) vs MEASURED")
print("=" * 78)
sw, sw_e = fe(X, Yv, G)
print(f"  within-galaxy FE slope on local SB : {sw:+.4f} +- {sw_e:.4f}    measured -0.0070 +- 0.0062")
means = np.array([np.nanmean(g["log_a0e"][np.isfinite(g["log_a0e"])]) for g in recs])
sbe = np.array([np.log10(g["SBeff"]) for g in recs])
sb, sb_e = ols(sbe, means)
print(f"  between-galaxy slope of means      : {sb:+.4f} +- {sb_e:.4f}    measured +0.0845 +- 0.0505")
sp, sp_e = ols(X, Yv)
print(f"  pooled raw slope                   : {sp:+.4f} +- {sp_e:.4f}    measured +0.1312 +- 0.0345")
print(f"  model a0_eff/a0 mean               : {10**np.nanmean(Yv):.4f}  (systematic offset, absorbed by the fitted a0)")
print(f"  model <log a0_eff> spread across galaxies: {np.std(means):.4f} dex"
      f"   (observed between-scatter 0.413 / CL3 0.4025)")

json.dump(dict(n=len(recs), within=[sw, sw_e], between=[sb, sb_e], pooled=[sp, sp_e],
               mean_a0e=float(10**np.nanmean(Yv)),
               spread=float(np.std(means)),
               gal=[dict(name=g["name"], Rd=g["Rd"], SBeff=g["SBeff"],
                         log_a0e=float(np.nanmean(g["log_a0e"]))) for g in recs]),
          open("d8_sparc_model.json", "w"), indent=1)
print("\nwrote d8_sparc_model.json")
