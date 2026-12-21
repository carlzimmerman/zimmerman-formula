"""LCR1: do clusters only look like clusters? Criteria: FROZEN_CRITERIA.md. MUTATE=1 multiplies T_SZ by sqrt(2)."""
import os, json, sys
import numpy as np
from astropy.io import fits
from scipy.integrate import quad
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
XD = os.path.join(ROOT, "real_research/data/xcop"); TD = os.path.join(ROOT, "_external_data/xcop_thermo_2026_11_02")
MUT = os.environ.get("MUTATE") == "1"
G = 6.67430e-11; MSUN = 1.98892e30; KPC = 3.0856776e19; GYR = 3.15576e16
A0 = dict(canonical=9.360324825e-11, alt=1.131203541e-10)
NAMES = ["A85", "A644", "A1644", "A1795", "A2029", "A2142", "A2255", "A2319", "A3158", "A3266", "RXC1825", "ZW1215"]
info = json.load(open(os.path.join(XD, "xcop_r500_ettori2019.json")))

def law(gN, a0): return 0.5 * (gN + np.sqrt(gN**2 + 4 * a0 * gN))

def load(n):
    r5 = info[n]["R500"] * 1e3
    h = fits.open(f"{XD}/{n}/{n}_hydro_mass.fits")[1].data; f = fits.open(f"{XD}/{n}/{n}_fgas_profile.fits")[1].data
    d = dict(r5=r5, rm=np.array(h["RADIUS"], float), M=np.array(h["M_FORW"], float), eM=np.array(h["EM_FORW"], float),
             rg=np.array(f["RADIUS"], float) * r5, Mg=np.array(f["MGAS"], float), rs=None)
    p = f"{XD}/{n}/{n}_mstar.fits"
    if os.path.exists(p):
        s = fits.open(p)[2].data; d["rs"] = np.array(s["RADIUS"], float); d["Ms"] = np.array(s["MSTAR"], float)
    return d
D = {n: load(n) for n in NAMES}
def li(x, X, Y): return float(np.exp(np.interp(np.log(x), np.log(X), np.log(Y))))
have = [n for n in NAMES if D[n]["rs"] is not None]
FST = {x: float(np.median([li(x * D[n]["r5"], D[n]["rs"], D[n]["Ms"]) / li(x * D[n]["r5"], D[n]["rg"], D[n]["Mg"]) for n in have]))
       for x in (0.1, 0.5, 1.0)}          # imputed star/gas ratio for the 5 clusters without stars
def stars(n, r):
    d = D[n]
    if d["rs"] is not None: return li(r, d["rs"], d["Ms"])
    x = np.clip(r / d["r5"], .1, 1); return float(np.interp(x, list(FST), list(FST.values()))) * li(r, d["rg"], d["Mg"])

def dens(n, which):
    """spherical density [Msun/kpc^3] from the enclosed mass, power law inside the first point"""
    d = D[n]; r = np.geomspace(max(d["rg"][0], 25.), 1.2 * d["r5"], 60)
    M = np.array([li(x, d["rg"], d["Mg"]) if which == "gas" else stars(n, x) for x in r])
    c = np.polyfit(np.log(r), np.log(M), 5); lM = np.polyval(c, np.log(r)); s = np.maximum(np.polyval(np.polyder(c), np.log(r)), 1e-3)
    rho = np.exp(lM) * s / (4 * np.pi * r**3); inner = np.clip(3 - s[0], 0, 2.9)
    return lambda x: np.where(x < r[0], rho[0] * (np.maximum(x, 1e-6) / r[0]) ** (-inner), np.exp(np.interp(np.log(np.maximum(x, r[0])), np.log(r), np.log(rho))))

def gR(rho, R, e):
    """sky-plane pull / G of density rho(m), m^2 = R^2 + z^2/e^2; t = u^-2 - 1 so m = R u"""
    f = lambda u: float(rho(R * u)) * 2 * u / np.sqrt(e * e + 1 / u**2 - 1)
    return 2 * np.pi * e * R * quad(f, 0, 1, limit=400, epsrel=1e-8)[0]

out = {}; lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)
P("MUTATE" if MUT else "MAIN")
# K1 K2
one = lambda x: 1.0
k1 = max(abs(gR(dens(n, "gas"), D[n]["r5"], 1.0) / gR(dens(n, "gas"), D[n]["r5"], 1.0 + 1e-9) - 1) for n in NAMES[:3])
sph = lambda n, R: quad(lambda x: 4 * np.pi * x * x * float(dens(n, "gas")(x)), 0, R, limit=400)[0] / R**2
k1b = max(abs(gR(dens(n, "gas"), D[n]["r5"], 1.0) / sph(n, D[n]["r5"]) - 1) for n in NAMES[:3])
P(f"K1 g(e=1) vs shell theorem: {k1b:.1e} {'PASS' if k1b < 1e-6 else 'CHECK'}")
P(f"K2 uniform cloud e=1e4: {gR(one, 1., 1e4) / gR(one, 1., 1.):.5f} (1.5)")
es = np.geomspace(0.1, 10, 41); res = {}
P("\ncluster  M_obs/M_law can alt | need can alt | max B at e | e meas (stat) | a_net>0 sigma can alt | t10% Gyr can alt")
for n in NAMES:
    d = D[n]; R = d["r5"]; M = li(R, d["rm"], d["M"]); eM = li(R, d["rm"], d["eM"]); Mg = li(R, d["rg"], d["Mg"]); Ms = stars(n, R)
    gobs = G * M * MSUN / (R * KPC) ** 2; egobs = gobs * eM / M; gb = G * (Mg + Ms) * MSUN / (R * KPC) ** 2
    rgas, rst = dens(n, "gas"), dens(n, "star"); wg, ws = Mg / (Mg + Ms), Ms / (Mg + Ms)
    g1, s1 = gR(rgas, R, 1.), gR(rst, R, 1.)
    B = np.array([wg * gR(rgas, R, e) / g1 / np.sqrt(e) + ws * gR(rst, R, e) / s1 / e for e in es])
    t = fits.open(f"{TD}/{n}/{n}_temperature.fits"); X, S = t["XRAY"].data, t["XSZ"].data
    rx, tx, ex = [np.array(X[c], float) for c in ("RW_X", "T_X", "eT_X")]; rs, ts, et = [np.array(S[c], float) for c in ("RW_SZ", "T_SZ", "eT_SZ")]
    if MUT: ts, et = ts * np.sqrt(2), et * np.sqrt(2)
    ok = (rs <= rx.max()) & (rs >= rx.min()) & (ts > 0)
    lr = np.log(ts[ok]) - np.interp(np.log(rs[ok]), np.log(rx), np.log(tx)); el = np.hypot(et[ok] / ts[ok], np.interp(rs[ok], rx, ex / tx))
    w = 1 / el**2; m = float((lr * w).sum() / w.sum()); sm = float(w.sum() ** -.5)
    r = dict(B_max=float(B.max()), e_at_max=float(es[B.argmax()]), B=B.tolist(), lnratio=m, s_lnratio=sm, npts=int(ok.sum()), e=float(np.exp(2 * m)), stars_measured=d["rs"] is not None)
    for k, a0 in A0.items():
        gl = law(gb, a0); an = gobs - gl
        r[k] = dict(R=gobs / gl, need=gobs**2 / (a0 + gobs) / gb, sig=an / egobs, t10=float(np.sqrt(0.2 * R * KPC / an) / GYR) if an > 0 else None)
    res[n] = r; c, a = r["canonical"], r["alt"]
    P(f"{n:8s} {c['R']:.2f} {a['R']:.2f} | {c['need']:.2f} {a['need']:.2f} | {r['B_max']:.3f} @ {r['e_at_max']:.2f} | {r['e']:.2f} ({2*r['e']*sm:.2f}, n={r['npts']}) | {c['sig']:.1f} {a['sig']:.1f} | {c['t10']} {a['t10']}")
med = lambda f: float(np.median([f(res[n]) for n in NAMES]))
P(f"\nK3 median M_obs/M_law {med(lambda r: r['canonical']['R']):.3f} / {med(lambda r: r['alt']['R']):.3f}  (MMR1 1.64 / 1.52)")
for k in A0:
    q1 = all(res[n]["B_max"] < res[n][k]["need"] for n in NAMES); npos = sum(res[n][k]["sig"] > 1 for n in NAMES)
    t10 = float(np.median([res[n][k]["t10"] or 99 for n in NAMES]))
    P(f"{k}: need median {med(lambda r: r[k]['need']):.2f} (min {min(res[n][k]['need'] for n in NAMES):.2f}); largest B {max(res[n]['B_max'] for n in NAMES):.3f} -> Q1 {'STRETCH CLOSED' if q1 else 'NOT CLOSED'}; "
      f"net push outward >1 sigma in {npos}/12, median t10 {t10:.2f} Gyr -> Q2 {'UNSETTLED CLOSED' if npos >= 11 and t10 < 1 else 'NOT CLOSED'}")
m = np.array([res[n]["lnratio"] for n in NAMES]); s = np.array([res[n]["s_lnratio"] for n in NAMES])
mean = m.mean(); err = m.std(ddof=1) / np.sqrt(12); half = 0.5 * np.log(2)
P(f"T_SZ/T_X sample mean {np.exp(mean):.3f} +- {np.exp(mean)*err:.3f} (scatter {m.std(ddof=1):.3f}) -> e = k = {np.exp(2*mean):.3f} +- {2*np.exp(2*mean)*err:.3f} stat; native h 0.674 divides e by 1.038")
zs = (half - np.log(1.1) - mean) / err; ns = int(sum((half - m) / s > 2))
P(f"k = 2 excluded at {zs:.1f} sigma after a 10 % calibration shift; singly at 2 sigma in {ns}/12 -> Q3 {'LINE-UP CLOSED' if zs > 3 and ns >= 9 else 'NOT CLOSED'}")
suf = "_MUTATE" if MUT else ""
here = os.path.dirname(os.path.abspath(__file__))
json.dump(dict(es=es.tolist(), res=res, mean_ln=mean, err_ln=err), open(f"{here}/lcr1{suf}.json", "w"), indent=1)
open(f"{here}/lcr1{suf}.out", "w").write("\n".join(lines) + "\n")
