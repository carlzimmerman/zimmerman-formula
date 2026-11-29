"""DEX1 numbers (criteria sha256 5f73ad81...): known answers, K-STATIC for forms (ii-a) / (ii-b), K-HEALTH flux
condition for (ii-b), K-DESI cosmic draw scored with a copy of CBK1's machinery.
Usage: python3 -I -B dex1_numbers.py ACT2_JSON CHAIN_DIR OUT.json
"""
import sys, os, json, math
import numpy as np
from scipy.stats import chi2, norm
from scipy.integrate import quad
from scipy.optimize import brentq

ACT2, CH, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
G = 6.674e-11; c = 2.99792458e8; Msun = 1.989e30; kpc = 3.0857e19; Gyr = 3.15576e16
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
out = {"criteria_sha256": "5f73ad81a72b998bec91744d63d2f2fa65838534ebe6a5b808155be6123dab88"}

# ---------------- KA1: ACT2 ranges ----------------
cells = json.load(open(ACT2))["cells"]
ka1 = {}
for f in FOOT:
    cc = [x for x in cells if x["footing"] == f]
    W = [x[L]["W_sw"] for x in cc for L in ("L1", "L2")]
    net = [x["net_bill_dust_at_rest_to_held_min"] for x in cc]
    ka1[f] = dict(W_min=min(W), W_max=max(W), net_min=min(net), net_max=max(net))
exp = {"canonical": (3.30, 9.63, 3.72, 7.79), "alt": (3.68, 10.22, 3.12, 6.83)}
ka1["ok"] = all(abs(round(ka1[f]["W_min"], 2) - exp[f][0]) <= 0.01 and abs(round(ka1[f]["W_max"], 2) - exp[f][1]) <= 0.01
                and abs(round(ka1[f]["net_min"], 2) - exp[f][2]) <= 0.01 and abs(round(ka1[f]["net_max"], 2) - exp[f][3]) <= 0.01
                for f in FOOT)
out["KA1"] = ka1

# ---------------- KA3: row 3.1 ----------------
H0 = 67.4e3 / 3.0857e22
rho_crit = 3 * H0**2 / (8 * math.pi * G)
rho_DE = 0.6847 * rho_crit                     # kg/m^3
a0_31 = 0.5 * c * math.sqrt(G * rho_DE)
kap = {f: a / (c * math.sqrt(G * rho_DE)) for f, a in FOOT.items()}
out["KA3"] = dict(rho_DE=rho_DE, a0_row31=a0_31, rel_to_canonical=a0_31 / FOOT["canonical"] - 1, kappa_eff=kap,
                  ok=abs(a0_31 / FOOT["canonical"] - 1) < 0.005)

# ---------------- law profile (units a0 = 1, r_M = 1): g^2 = gN (g + 1), gN = 1/x^2 ----------------
def g_law(x):
    gN = 1 / x**2
    return 0.5 * (gN + math.sqrt(gN**2 + 4 * gN))
def s_law(x):
    return g_law(x) - 1 / x**2               # s = G Q(<r) / (r^2 a0)
def fW(s):
    return -s - math.log(1 - s)              # held energy density e = (a0^2/K) fW(s)
xs = np.geomspace(1e-3, 60, 6001)
S = np.array([s_law(x) for x in xs])
dS = np.gradient(S, xs)
ka4 = dict(s_at_x_1em3=float(S[0]), s_x_at_50=float(S[np.searchsorted(xs, 50)] * 50))
ka4["ok"] = bool(S[0] > 0.998 and abs(ka4["s_x_at_50"] - 1) < 0.05)
out["KA4"] = ka4

# (ii-a): pinned vacuum hole V = V0 - e(x); force on the held field |de/dr| vs its weight N g
# e' = (a0^2/K) s s'/(1-s); N g = (a0 g / K)(s' + 2 s / x)  [K = 4 pi G; N = Q'/(4 pi r^2), Q = s r^2 a0 / G]
ratio = np.abs(S * dS / (1 - S)) / (np.array([g_law(x) for x in xs]) * (dS + 2 * S / xs))
def ratio_range(xk):
    m = (xs >= 1) & (xs <= xk)
    return float(ratio[m].min()), float(ratio[m].max())
deep = float(ratio[np.searchsorted(xs, 50)])
kstat_a = {}
for f in FOOT:
    xk = [x["x_k"] for x in cells if x["footing"] == f]
    lo = min(ratio_range(v)[0] for v in xk); hi = max(ratio_range(v)[1] for v in xk)
    kstat_a[f] = dict(force_over_weight_min=lo, force_over_weight_max=hi, PASS=bool(hi <= 1e-3))
kstat_a["deep_x50"] = deep
out["K_STATIC_iia"] = kstat_a

# ---------------- (ii-b): sourced rolling scalar near a galaxy ----------------
# energy drawn over a switch duration t_sw; steady flux F(r) = Edot(<r) / (4 pi r^2); linearity |grad dphi| <= 0.01 phid/c
# with phid^2 = (1+w) rho_DE c^2 and F = phid c |grad dphi|  =>  1 + w_min = 100 F / (rho_DE c^3)
# force on the held field: q F / ((1+w) rho_DE c^3) vs N g ; local DE change |V' dphi| <= 3 H0 Edot / (4 pi r c^2) / (rho_DE c^2)
def enclosed_energy_fraction(x, xk):
    num = quad(lambda y: y**2 * fW(s_law(y)), 1e-6, min(x, xk), limit=200)[0]
    den = quad(lambda y: y**2 * fW(s_law(y)), 1e-6, xk, limit=200)[0]
    return num / den
kb = {}
for f, a0 in FOOT.items():
    rows = []
    for x in [x for x in cells if x["footing"] == f]:
        vf = x["vf_kms"] * 1e3
        Mb = vf**4 / (G * a0)
        rM = vf**2 / a0
        xk = x["x_k"]
        Ew = max(x["L1"]["W_sw"], x["L2"]["W_sw"]) * Mb * vf**2
        for tsw in (0.1, 1.0):
            Ed = Ew / (tsw * Gyr)
            Rk = xk * rM
            F_Rk = Ed / (4 * math.pi * Rk**2)
            xg = np.geomspace(0.05, xk, 60)
            Fmax = max(Ed * enclosed_energy_fraction(v, xk) / (4 * math.pi * (v * rM)**2) for v in xg)
            w_min_Rk = 100 * F_Rk / (rho_DE * c**3)
            w_min_max = 100 * Fmax / (rho_DE * c**3)
            dDE = 3 * H0 * Ed / (4 * math.pi * Rk * c**2) / (rho_DE * c**2)
            # force ratio at R_k (deep regime): q = e / t_sw with e = (a0^2/K) fW(s(R_k)); N g = a0^2 ratio-form
            sR = s_law(xk); Kc = 4 * math.pi * G
            e_R = a0**2 / Kc * fW(sR)
            q = e_R / (tsw * Gyr)
            Ng = a0 * g_law(xk) * a0 / Kc * (np.interp(xk, xs, dS) + 2 * sR / xk) / rM
            rows.append(dict(logMb=x["logMb"], k=x["k"], z=x["z"], t_sw_Gyr=tsw, one_plus_w_min_at_Rk=w_min_Rk,
                             one_plus_w_min_max_r=w_min_max, dDE_over_DE_at_Rk=dDE,
                             force_over_weight_at_Rk_per_1pw=q * F_Rk / (rho_DE * c**4) / Ng,
                             force_over_weight_at_w_min=(q * F_Rk / (rho_DE * c**4) / Ng) / w_min_Rk))
    kb[f] = dict(one_plus_w_min_max=max(r["one_plus_w_min_max_r"] for r in rows),
                 one_plus_w_min_at_Rk_max=max(r["one_plus_w_min_at_Rk"] for r in rows),
                 dDE_over_DE_max=max(r["dDE_over_DE_at_Rk"] for r in rows),
                 force_over_weight_per_1pw_max=max(r["force_over_weight_at_Rk_per_1pw"] for r in rows),
                 K_STATIC_force_over_weight_at_w_min_max=max(r["force_over_weight_at_w_min"] for r in rows), rows=rows)
    kb[f]["K_STATIC_PASS"] = bool(kb[f]["K_STATIC_force_over_weight_at_w_min_max"] <= 1e-3)
    kb[f]["K_HEALTH_PASS"] = bool(kb[f]["one_plus_w_min_at_Rk_max"] <= 1e-3)
out["iib_local"] = kb

# ---------------- K-DESI: copy of CBK1's machinery ----------------
OMM, OMEFF = 0.31, 0.69
def hubble(z):
    return 70.0 / 977.8 * math.sqrt(OMM * (1 + z)**3 + OMEFF)
def sfrd(z):
    return 0.015 * (1 + z)**2.7 / (1 + ((1 + z) / 2.9)**5.6)
zs = np.linspace(0, 12, 1201)
rho = np.array([quad(lambda zz: sfrd(zz) / ((1 + zz) * hubble(zz)), z, 20, limit=200)[0] for z in zs])
MS = rho / rho[0]
def S_madau(a): return np.interp(1 / a - 1, zs, MS)
def S_step(a): return np.where(1 / a - 1 <= 1.0, 1.0, 0.0)
A = np.linspace(0.02, 1.0, 9801)
def rho_eff(amp, Sf, de_only=False):
    C = amp * Sf(A)
    dC = np.diff(C, prepend=0.0)
    lost = np.cumsum(A**-3 * dC)
    new = C * A**-3
    rde_early = OMEFF + lost[-1] - new[-1]
    return (rde_early - lost) if de_only else (rde_early - lost + new)
def cpl_fit(r):
    m = A >= 0.4
    y = np.log(r[m] / r[-1]); a = A[m]
    M = np.vstack([-3 * np.log(a), -3 * (np.log(a) + (1 - a))]).T
    (p, qq), *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(p - 1), float(qq), float(np.max(np.abs(M @ np.array([p, qq]) - y)) / math.log(10))
def chain(fn):
    d = np.loadtxt(fn)
    w = d[:, 0]; X = d[:, 1:3]
    mu = np.average(X, axis=0, weights=w)
    return mu, np.linalg.inv(np.cov(X.T, aweights=w))
def m2(pt, mu, icov):
    d = np.array(pt) - mu
    return float(d @ icov @ d)
def sig(m):
    p = chi2.sf(m, 2)
    return float(norm.isf(p / 2))
sets = {k: chain(os.path.join(CH, k + ".txt")) for k in ("pantheonplus", "union3", "desy5sn")}
L = {k: sig(m2((-1, 0), *v)) for k, v in sets.items()}
w0, wa, _ = cpl_fit(rho_eff((59.5 - 5.41) * 0.003, S_madau))
prim = {k: sig(m2((w0, wa), *v)) for k, v in sets.items()}
z0 = cpl_fit(rho_eff(0.0, S_madau))
out["KA2"] = dict(LCDM=L, CBK1_primary=prim, zero=z0,
                  ok=bool(all(abs(L[k] - e) <= 0.01 for k, e in zip(L, (2.56, 3.39, 3.91)))
                          and all(abs(prim[k] - e) <= 0.01 for k, e in zip(prim, (15.22, 12.57, 14.60)))
                          and abs(z0[0] + 1) < 1e-6 and abs(z0[1]) < 1e-6))

# derivative in m2 (sigma change for tiny draws is below float resolution of the sigma map; use m2 -> sigma linearly)
def dsigma(amp, Sf):
    w0, wa, res = cpl_fit(rho_eff(amp, Sf))
    o = {}
    for k, (mu, ic) in sets.items():
        m0 = m2((-1, 0), mu, ic)
        g = 2 * ic @ (np.array([-1, 0]) - mu)                 # grad of m2 at LCDM
        dm = float(g @ np.array([w0 + 1, wa]))
        s0 = sig(m0); h = 1e-4
        dsdm = (sig(m0 + h) - sig(m0 - h)) / (2 * h)
        o[k] = dsdm * dm
    return w0, wa, res, o
draw = {}
for f in FOOT:
    Wlo, Whi = min(ka1[f]["net_min"], ka1[f]["W_min"]), ka1[f]["W_max"]
    lo = Wlo * (50e3 / c)**2 * 0.003
    hi = Whi * (300e3 / c)**2 * 0.006
    rows = []
    for name, amp in (("low", lo), ("high", hi)):
        for sn, Sf in (("madau", S_madau), ("step_z1", S_step)):
            w0, wa, res, ds = dsigma(amp, Sf)
            w0d, wad, _ = cpl_fit(rho_eff(amp, Sf, de_only=True))
            xi_eq = amp / 0.26 / math.log(1091)
            rows.append(dict(corner=name, shape=sn, Omega_drawn=amp, w0=w0, wa=wa, dsigma=ds,
                             w0_DE_only=w0d, wa_DE_only=wad, xi_equivalent=xi_eq, proj_res_dex=res))
    hi_rows = [r for r in rows if r["corner"] == "high"]
    passed = all(abs(v) <= 0.01 for r in hi_rows for v in r["dsigma"].values())
    draw[f] = dict(Omega_drawn_range=[lo, hi], rows=rows, K_DESI_PASS=bool(passed),
                   xi_inside_band=bool(all(-0.0035 <= r["xi_equivalent"] <= 0.0011 for r in rows)))
# direction: a large test amplitude (same shape) to read the sign cleanly, reported only
w0t, wat, _, dst = dsigma(1e-3, S_madau)
w0td, watd, _ = cpl_fit(rho_eff(1e-3, S_madau, de_only=True))
out["direction_test_amp_1e-3"] = dict(w0=w0t, wa=wat, dsigma_linear=dst, w0_DE_only=w0td, wa_DE_only=watd,
                                      chain_means={k: list(map(float, v[0])) for k, v in sets.items()})
out["K_DESI"] = draw
# DESI CPL means: where w(z) crosses -1 (canonical scalar impossible beyond)
cross = {}
for k, (mu, _) in sets.items():
    w0m, wam = mu
    one_minus_a = (-1 - w0m) / wam            # w0 + wa (1 - a) = -1  (AMENDMENTS A1: formula fixed post hoc)
    cross[k] = float(1 / (1 - one_minus_a) - 1) if 0 < one_minus_a < 1 else None
out["DESI_mean_phantom_from_z"] = cross

# ---------------- words ----------------
words = {}
for f in FOOT:
    wd = {}
    wd["i"] = "NOT CONSTRUCTIBLE (the explicit count step survives; a constant rho_DE does no work)"
    wd["iii"] = "NOT CONSTRUCTIBLE (AC2q has no mu_K; on one shift-symmetric field the step survives and V(phi) is R541B's charge source)"
    wd["iia"] = ("EXCHANGE TERM EXISTS (healthy, DESI-safe)" if kstat_a[f]["PASS"] else "EXISTS BUT BREAKS THE STATIC LAW")
    words[f] = wd
out["words_partial"] = words
json.dump(out, open(OUT, "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k not in ("iib_local", "K_DESI")}, indent=1, default=float))
for f in FOOT:
    print(f, "iib:", {k: v for k, v in kb[f].items() if k != "rows"})
    print(f, "DESI:", {k: v for k, v in draw[f].items() if k != "rows"})
    for r in draw[f]["rows"]:
        print("  ", r)
