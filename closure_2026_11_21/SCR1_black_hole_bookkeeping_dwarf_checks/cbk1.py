"""CBK1 scratch: dark energy -> halo conversion, cosmic bookkeeping vs DESI DR2 w0-wa chains. Criteria sha256 aea4668a..."""
import sys, os, json, math
import numpy as np
from scipy.stats import chi2, norm
from scipy.integrate import quad

CH = sys.argv[1]  # chain directory
OMM, OMEFF = 0.31, 0.69
H0 = 70.0
SEC_PER_GYR = 3.15576e16

def hubble(z):  # 1/Gyr, LCDM background for the time integral of the SFRD (shape only)
    return H0 / 977.8 * math.sqrt(OMM * (1 + z) ** 3 + OMEFF)

def sfrd(z):
    return 0.015 * (1 + z) ** 2.7 / (1 + ((1 + z) / 2.9) ** 5.6)

def mstar_shape():
    zs = np.linspace(0, 12, 1201)
    rho = np.array([quad(lambda zz: sfrd(zz) / ((1 + zz) * hubble(zz)), z, 20, limit=200)[0] for z in zs])
    return zs, rho / rho[0]

ZS, MS = mstar_shape()
def S_madau(a):
    return np.interp(1 / a - 1, ZS, MS)
def S_step(a):
    return np.where(1 / a - 1 <= 1.0, 1.0, 0.0)

A = np.linspace(0.02, 1.0, 9801)

def rho_eff(amp, S):
    C = amp * S(A)
    dC = np.diff(C, prepend=0.0)
    lost = np.cumsum(A ** -3 * dC)          # energy taken from dark energy, physical density at conversion
    new = C * A ** -3
    rde_early = OMEFF + lost[-1] - new[-1]
    return rde_early - lost + new

def cpl_fit(r):
    m = (A >= 0.4)
    y = np.log(r[m] / r[-1]); a = A[m]
    # ln rho/rho0 = -3(1+w0+wa) ln a - 3 wa (1-a)
    M = np.vstack([-3 * np.log(a), -3 * (np.log(a) + (1 - a))]).T
    (p, q), *_ = np.linalg.lstsq(M, y - (-3 * np.log(a)) * 0, rcond=None)
    # p = 1 + w0 (coefficient structure: -3(1+w0) ln a - 3 wa (ln a + 1 - a))
    w0, wa = p - 1, q
    res = np.max(np.abs(M @ np.array([p, q]) - y)) / math.log(10)
    return float(w0), float(wa), float(res)

def chain(fn):
    d = np.loadtxt(fn)
    w = d[:, 0]; X = d[:, 1:3]
    mu = np.average(X, axis=0, weights=w)
    cov = np.cov(X.T, aweights=w)
    return mu, np.linalg.inv(cov), float(np.average(d[:, 3], weights=w))

def sigma(pt, mu, icov):
    d = np.array(pt) - mu
    m2 = float(d @ icov @ d)
    p = chi2.sf(m2, 2)
    return float(norm.isf(p / 2)) if p > 1e-300 else float("inf")

sets = {k: chain(os.path.join(CH, k + ".txt")) for k in ("pantheonplus", "union3", "desy5sn")}
out = dict(criteria_sha256="aea4668a9f6bef59d3bea6f3d8dbb491e0c43d86a385f2e3df77f49e53b32729",
           LCDM={k: sigma((-1, 0), *v[:2]) for k, v in sets.items()},
           chain_means={k: dict(w0=float(v[0][0]), wa=float(v[0][1]), Om=v[2]) for k, v in sets.items()}, cases=[])
# known answer: zero conversion reproduces LCDM
w0z, waz, rz = cpl_fit(rho_eff(0.0, S_madau))
out["K0_zero_conversion"] = dict(w0=w0z, wa=waz, res=rz, ok=bool(abs(w0z + 1) < 1e-6 and abs(waz) < 1e-6))
# known answer: the fit recovers a pure CPL input
aa = A; rin = aa ** (-3 * (1 - 0.75 - 0.8)) * np.exp(-3 * -0.8 * (1 - aa))
m = A >= 0.4
Mx = np.vstack([-3 * np.log(A[m]), -3 * (np.log(A[m]) + (1 - A[m]))]).T
pp = np.linalg.lstsq(Mx, np.log(rin[m] / rin[-1]), rcond=None)[0]
out["K1_cpl_recovery"] = dict(w0=float(pp[0] - 1), wa=float(pp[1]), ok=bool(abs(pp[0] - 1 + 0.75) < 1e-6 and abs(pp[1] + 0.8) < 1e-6))

for X in (59.5, 41.4, 97.8):
    for Xd in (5.41, 1.06):
        for ob in (0.003, 0.0045, 0.006):
            for sname, S in (("madau", S_madau), ("step_z1", S_step)):
                amp = (X - Xd) * ob
                r = rho_eff(amp, S)
                w0, wa, res = cpl_fit(r)
                out["cases"].append(dict(X=X, X_del=Xd, Om_bgal=ob, shape=sname, Omega_conv=amp,
                                         Om_today=OMM + amp, rhoDE_early_over_today=float(r[0] / r[-1]),
                                         w0=w0, wa=wa, proj_res_dex=res, poor=bool(res > 0.01),
                                         sigma={k: sigma((w0, wa), *v[:2]) for k, v in sets.items()}))
prim = [c for c in out["cases"] if c["X"] == 59.5 and c["X_del"] == 5.41 and c["Om_bgal"] == 0.003 and c["shape"] == "madau"][0]
s = prim["sigma"]; L = out["LCDM"]
if all(v > 5 for v in s.values()): word = "EXCLUDED BY DESI"
elif all(s[k] <= L[k] for k in s): word = "FITS DESI AS WELL AS OR BETTER THAN LCDM"
elif all(s[k] > L[k] for k in s): word = "WORSE THAN LCDM"
else: word = "MIXED"
out["primary"] = prim; out["word"] = word
json.dump(out, open(sys.argv[2], "w"), indent=1)
print("K0", out["K0_zero_conversion"]); print("K1", out["K1_cpl_recovery"])
print("LCDM sigma", {k: round(v, 2) for k, v in L.items()}); print("chain means", out["chain_means"])
print("WORD:", word)
print("%5s %5s %6s %8s %6s %6s %7s %7s %6s %6s %6s %5s" % ("X", "Xdel", "Obgal", "shape", "Oconv", "Om0", "w0", "wa", "PP", "U3", "DY5", "res"))
for c in out["cases"]:
    g = c["sigma"]
    print("%5.1f %5.2f %6.4f %8s %6.3f %6.3f %7.3f %7.3f %6.1f %6.1f %6.1f %5.3f" % (c["X"], c["X_del"], c["Om_bgal"], c["shape"], c["Omega_conv"], c["Om_today"], c["w0"], c["wa"], g["pantheonplus"], g["union3"], g["desy5sn"], c["proj_res_dex"]))
