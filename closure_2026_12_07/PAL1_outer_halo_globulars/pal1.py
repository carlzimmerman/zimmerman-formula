#!/usr/bin/env python3
"""PAL1 -- Pal 4 and Pal 14 under form B with orbits, tides and motion; NGC 2419 as a control.
Criteria: PAL1_CRITERIA.md + PAL1_INPUTS.md / pal1_inputs.json (committed alone before this script ran).
Form B static reading (R-S): D10's solver (imported unmodified) at L* = 25 pc. Moving reading (R-M): MVS1's bound.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 pal1.py [--mutate]
--mutate: the form B static column uses L* = 0 (screen off); K1 must fail and a primary word must flip; exit 1.
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing."""
import os, sys, json, math, time, resource
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
D10DIR = os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar")
sys.path.insert(0, D10DIR)
import d10_solver as S  # noqa: E402  (D10's solver, unmodified)

MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
CHK = {}
def check(cid, ok, val, thr, label):
    CHK[cid] = dict(ok=bool(ok), value=str(val), threshold=thr, label=label)
    P(f"{cid} {'PASS' if ok else 'FAIL'} {val} {thr} :: {label}")

G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
MYR = 3.15576e13
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
EN = {"canonical": 0.000160, "alt": 0.000110}           # OWNER 2026-11-12 actual-field reading
LSTAR = 25.0
LS_FORM = 0.0 if MUT else LSTAR                          # MUTATE: screen off in the form B column
MVS1_EXCESS = 4.4e-4
A_H = 3.0 * kpc
GE2_8KPC = 2.0592e-10
INP = json.load(open(os.path.join(HERE, "pal1_inputs.json")))
CL = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars_results.json")))
UMF = CL["route2"]["ups_mf"]
GCDIR = os.path.join(REPO, "real_research", "data", "globular_clusters")
def rows(fn):
    out = {}
    for line in open(fn, encoding="utf-8"):
        if line.startswith("#") or line.startswith("ClusterName"): continue
        f = line.rstrip("\n").split("\t"); out.setdefault(f[0], []).append(f)
    return out
par, prof = rows(os.path.join(GCDIR, "baumgardt_gc_parameters.tsv")), rows(os.path.join(GCDIR, "baumgardt_gc_veldisp_profiles.tsv"))
NAMES = ["Pal 4", "Pal 14", "NGC 2419"]; PRIMARY = ["Pal 4", "Pal 14"]
GC = {g["name"]: dict(g) for g in CL["clusters"] if g["name"] in NAMES}
for n, g in GC.items():
    D = float(par[n][0][3].split("+-")[0]); g["D"] = D
    pr = [p for p in prof[n] if p[6] == "RV"]
    g["Rbin_pc"] = float(pr[0][1]) / 206265.0 * D * 1e3 if len(pr) == 1 else g["rhl"]
ORB = {}
for line in open(os.path.join(HERE, "data", "baumgardt_orbits_table.txt")):
    if line.startswith("#"): continue
    f = line.split()
    nm = f[0].replace("_", " ")
    if nm in NAMES:
        ORB[nm] = dict(ra=float(f[1]), dec=float(f[2]), D=float(f[5]), eD=float(f[6]), RGC=float(f[7]), rv=float(f[8]), erv=float(f[9]),
                       pma=float(f[10]), epma=float(f[11]), pmd=float(f[12]), epmd=float(f[13]), corr=float(f[14]),
                       Rper_cat=float(f[27]), Rapo_cat=float(f[29]))
T0 = time.time()
P("=" * 110); P("PAL1  Pal 4 / Pal 14 under form B (NGC 2419 control)" + ("   *** MUTATE: L* = 0 in the form B column ***" if MUT else "")); P("=" * 110)

# ------------------------------------------------------------------ the law (K0 against the record's grader)
def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)
MU = np.linspace(-1.0, 1.0, 2001)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
def g_law(gN, a0, eN):
    x = float(gN) / a0
    if eN == 0.0: return float(nu(x)) * x * a0
    gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
    return float(TRAPZ(nu(gm) * (x + eN * MU), MU) / 2.0) * a0
ys = np.geomspace(1e-4, 1e3, 20)
import importlib.util
spec = importlib.util.spec_from_file_location("udp1nu", os.path.join(REPO, "closure_2026_11_19", "UDP1_udg_population_host_field", "udp1.py"))
src = open(os.path.join(REPO, "closure_2026_11_19", "UDP1_udg_population_host_field", "udp1.py")).read()
i0 = src.index("def nu(y):"); i1 = src.index("MU = np.linspace", i0)
ns = {"np": np, "MUT": False}; exec(src[i0:i1], ns)
k0 = float(np.max(abs(ns["nu"](ys) - nu(ys))))
check("K0", k0 < 1e-12, f"{k0:.1e}", "< 1e-12", "nu(y) = 1/2 + sqrt(1/4 + 1/y) equals the record grader (UDP1 nu)")

# ------------------------------------------------------------------ Milky Way field
def gN_mw(R_m, Mb): return G * Mb * Msun / (R_m + A_H) ** 2
def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0); return gN * (8 * kpc + A_H) ** 2 / G / Msun
EBR = {f: {"E_lo": 4.0e10, "E_mid": 6.0e10, "E_hi": Mb_hi(a0)} for f, a0 in A0.items()}
RTAB = np.geomspace(0.05, 2000.0, 1500) * kpc
GTAB = {}
for f, a0 in A0.items():
    for ek, Mb in EBR[f].items():
        GTAB[(f, ek)] = np.array([g_law(gN_mw(R, Mb), a0, EN[f]) for R in RTAB])
def g_of(f, ek, R): return np.exp(np.interp(np.log(R), np.log(RTAB), np.log(GTAB[(f, ek)])))
def dg_of(f, ek, R):
    lg = np.log(GTAB[(f, ek)]); s = np.gradient(lg, np.log(RTAB))
    return np.interp(np.log(R), np.log(RTAB), s) * g_of(f, ek, R) / R
def g_mw_d10(R_kpc, Mb, a0):                               # D10's own x_e (no environment field), for K1 only
    gN = G * Mb * Msun / (R_kpc * kpc + A_H) ** 2; return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))
for n, g in GC.items():
    P(f"  {n:9s} sigma_obs {g['so']:.3f}+-{g['eso']:.3f} N {g['N']}  L_V {g['LV']:.4e}  r_h,l {g['rhl']:.2f} pc  R_GC {g['RGC']:.2f} kpc  R_bin {g['Rbin_pc']:.2f} pc")
    for f, a0 in A0.items():
        P(f"     [{f}] x_e = " + " / ".join(f"{ek} {g_of(f, ek, g['RGC'] * kpc) / a0:.4f}" for ek in EBR[f])
          + f"  | internal g_N(R_bin)/a0 at Ups 1.6: {G * 1.6 * g['LV'] * Msun * (g['Rbin_pc'] / g['rhl']) / ((g['rhl'] * PC) ** 2 * (1 + (g['Rbin_pc'] / g['rhl']) ** 2) ** 1.5) / a0:.4f}")

# ------------------------------------------------------------------ Jeans with a separate tracer scale (units: mass Plummer scale)
def jeans_t(rf, gr, Rlist, bt=1.0):
    lr = np.log(rf); r = np.geomspace(rf[0], rf[-1], 6000)
    g = np.interp(np.log(r), lr, gr)
    rho = (3 / (4 * np.pi * bt ** 3)) * (1 + (r / bt) ** 2) ** -2.5
    f = rho * g; seg = 0.5 * (f[1:] + f[:-1]) * np.diff(r)
    Pc = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    out = []; t = np.concatenate([[0.0], np.geomspace(1e-5, r[-1], 4000)])
    for R in Rlist:
        rr = np.sqrt(R * R + t * t); Pv = np.interp(rr, r, Pc, right=0.0)
        I = TRAPZ(Pv, t) * 2.0; Sig = (1 / (np.pi * bt ** 2)) * (1 + (R / bt) ** 2) ** -2
        out.append(I / Sig)
    vir = TRAPZ(rho * r * g * 4 * np.pi * r * r, r) / 3.0
    return np.array(out), float(vir)
GR = S.Grid2D(nper=24, Nt=16)
rfN = GR.re[1:-1]
a1, _, _ = S.jeans(rfN, S.plummer_gN(rfN, 1.0), [0.5, 1.0, 2.0]); a2, _ = jeans_t(rfN, S.plummer_gN(rfN, 1.0), [0.5, 1.0, 2.0], 1.0)
k3a = float(np.max(abs(a2 / a1 - 1)))
bt = 1 / 1.3; Rg = np.geomspace(1e-3, 300, 500); s2, vir = jeans_t(rfN, S.plummer_gN(rfN, 1.0), Rg, bt)
Sg = (1 / (np.pi * bt ** 2)) * (1 + (Rg / bt) ** 2) ** -2
lw = TRAPZ(s2 * Sg * 2 * np.pi * Rg ** 2, np.log(Rg)) / TRAPZ(Sg * 2 * np.pi * Rg ** 2, np.log(Rg))
k3b = abs(lw / vir - 1)
check("K3", k3a < 1e-6 and k3b < 2e-3, f"{k3a:.1e}/{k3b:.1e}", "< 1e-6 / < 2e-3", "tracer Jeans at s=1 equals D10 jeans; s=1.3 lw sigma^2 = tracer virial")

# ------------------------------------------------------------------ K2 Newton limit
sv = S.Solver2D(GR, 0.2, 0.1, 1e4); sv.solve(); rf, gr = sv.field_monopole()
k2 = abs(math.sqrt(jeans_t(rf, gr, [1.0])[0][0] / jeans_t(rf, S.plummer_gN(rf, 0.2), [1.0])[0][0]) - 1)
check("K2", k2 < 2e-3, f"{k2:.2e}", "< 2e-3", "Lambda = 1e4 gives the Newtonian Jeans sigma_p")

# ------------------------------------------------------------------ K1 reproduce D10's printed sigma at 24 pc
UPSG_D10 = np.geomspace(0.1, 8.0, 15); LG_D10 = np.geomspace(2.0, 500.0, 24)
iu = int(np.argmin(abs(np.log(UPSG_D10 / 1.6))))
K1REF = {"canonical": {"Pal 4": 1.280, "Pal 14": 0.900, "NGC 2419": 5.543}, "alt": {"Pal 4": 1.286, "Pal 14": 0.912, "NGC 2419": 5.638}}
il = int(np.searchsorted(LG_D10, 24.0))
k1 = []
for f, a0 in A0.items():
    for n, g in GC.items():
        a = g["rhl"] * PC; xe = g_mw_d10(g["RGC"], 6e10, a0) / a0; unit = math.sqrt(a0 * a) / 1e3
        y = G * UPSG_D10[iu] * g["LV"] * Msun / (a * a * a0)
        sv = S.Solver2D(GR, y, xe, 0.0); U, _, _ = sv.solve()
        vals = []
        for Lst in (LG_D10[il - 1], LG_D10[il]):
            sv = S.Solver2D(GR, y, xe, Lst * (LS_FORM / LSTAR) * PC / a); sv.solve(U0=U); rf, gr = sv.field_monopole()
            vals.append(math.sqrt(S.jeans(rf, gr, [g["Rbin_pc"] / g["rhl"]])[0][0]) * unit)
        s24 = float(np.interp(math.log(24.0), np.log([LG_D10[il - 1], LG_D10[il]]), vals))
        d = abs(s24 - K1REF[f][n]); k1.append(d)
        P(f"   K1 [{f}] {n:9s} sigma_p(Ups {UPSG_D10[iu]:.2f}, 24 pc) {s24:.4f} vs D10 {K1REF[f][n]:.3f}")
check("K1", max(k1) < 3e-3, f"{max(k1):.4f}", "< 0.003 km/s", "D10's printed sigma_p at 24 pc reproduced (form B column)")

# ------------------------------------------------------------------ orbits in the law field (K4 first)
from astropy.coordinates import SkyCoord, Galactocentric
import astropy.units as u
def kepler_test():
    GM = G * 1e11 * Msun; rp = 20 * kpc; e = 0.6; aa = rp / (1 - e); ra = aa * (1 + e)
    va = math.sqrt(GM * (1 - e) / ra)
    x = np.array([[ra, 0.0, 0.0]]); v = np.array([[0.0, va, 0.0]]); dt = 0.05 * MYR
    E0 = 0.5 * va ** 2 - GM / ra; rmin = ra
    acc = lambda x: -GM * x / np.linalg.norm(x, axis=1)[:, None] ** 3
    a_ = acc(x)
    for _ in range(int(3000 * MYR / dt)):
        v = v + 0.5 * dt * a_; x = x + dt * v; a_ = acc(x); v = v + 0.5 * dt * a_
        rmin = min(rmin, float(np.linalg.norm(x)))
    E1 = 0.5 * float(np.sum(v ** 2)) - GM / float(np.linalg.norm(x))
    return abs(rmin / rp - 1), abs(E1 / E0 - 1)
kr, ke = kepler_test()
def phase_space(o, nd, seed):
    rng = np.random.default_rng(seed)
    cov = np.array([[o["epma"] ** 2, o["corr"] * o["epma"] * o["epmd"]], [o["corr"] * o["epma"] * o["epmd"], o["epmd"] ** 2]])
    pm = rng.multivariate_normal([o["pma"], o["pmd"]], cov, nd); pm[0] = [o["pma"], o["pmd"]]
    D = rng.normal(o["D"], o["eD"], nd); D[0] = o["D"]; rv = rng.normal(o["rv"], o["erv"], nd); rv[0] = o["rv"]
    c = SkyCoord(ra=np.full(nd, o["ra"]) * u.deg, dec=np.full(nd, o["dec"]) * u.deg, distance=D * u.kpc,
                 pm_ra_cosdec=pm[:, 0] * u.mas / u.yr, pm_dec=pm[:, 1] * u.mas / u.yr, radial_velocity=rv * u.km / u.s)
    gc = c.transform_to(Galactocentric())
    x = np.vstack([gc.x.to(u.m).value, gc.y.to(u.m).value, gc.z.to(u.m).value]).T
    v = np.vstack([gc.v_x.to(u.m / u.s).value, gc.v_y.to(u.m / u.s).value, gc.v_z.to(u.m / u.s).value]).T
    return x, v
kg = []
for n, o in ORB.items():
    x, v = phase_space(o, 1, 0); kg.append(abs(np.linalg.norm(x[0]) / kpc / o["RGC"] - 1))
check("K4", max(kg) < 0.03 and kr < 1e-3 and ke < 1e-6, f"R_GC {max(kg):.3f}; Kepler peri {kr:.1e} energy {ke:.1e}", "< 3% / 1e-3 / 1e-6",
      "astropy R_GC vs catalogue; leapfrog Kepler pericentre and energy")
def orbits(f, ek, o, nd=400, seed=7, T=3000.0, dtm=0.2):
    x, v = phase_space(o, nd, seed); dt = -dtm * MYR
    acc = lambda x: -(g_of(f, ek, np.linalg.norm(x, axis=1)) / np.linalg.norm(x, axis=1))[:, None] * x
    r_prev2 = None; r_prev = np.linalg.norm(x, axis=1); a_ = acc(x)
    Rp = np.full(nd, np.nan); Vp = np.full(nd, np.nan); tp = np.full(nd, np.nan); Ra = np.full(nd, np.nan)
    vprev = np.linalg.norm(v, axis=1)
    for k in range(1, int(T / dtm) + 1):
        v = v + 0.5 * dt * a_; x = x + dt * v; a_ = acc(x); v = v + 0.5 * dt * a_
        r = np.linalg.norm(x, axis=1)
        if r_prev2 is not None:
            mn = (r_prev < r_prev2) & (r_prev < r) & np.isnan(Rp)
            Rp[mn] = r_prev[mn]; Vp[mn] = vprev[mn]; tp[mn] = (k - 1) * dtm
            mx = (r_prev > r_prev2) & (r_prev > r) & np.isnan(Ra)
            Ra[mx] = r_prev[mx]
        r_prev2, r_prev, vprev = r_prev, r, np.linalg.norm(v, axis=1)
    return Rp / kpc, Vp / 1e3, tp, Ra / kpc

# ------------------------------------------------------------------ equilibrium lines
EQ = {}
P("\n--- orbits in the law field (E_mid) and equilibrium lines E1-E3 ---")
for f, a0 in A0.items():
    for n, g in GC.items():
        o = ORB[n]; Rp, Vp, tp, Ra = orbits(f, "E_mid", o)
        M = 1.6 * g["LV"] * Msun; Rb = g["Rbin_pc"] * PC; sig = g["so"] * 1e3
        def rJ(Rk):
            R = Rk * kpc; Om2 = g_of(f, "E_mid", R) / R; return (G * M / (Om2 - dg_of(f, "E_mid", R))) ** (1 / 3)
        tcross = Rb / sig / MYR
        has = ~np.isnan(Rp)
        rJp = np.where(has, np.array([rJ(r) if not np.isnan(r) else np.inf for r in Rp]), np.inf)
        e1 = rJp >= 2 * Rb; e2 = np.where(has, tp >= 5 * tcross, True); rJnow = rJ(g["RGC"]); e3 = rJnow >= 3 * Rb
        med = int(np.argsort(np.where(has, Rp, 1e9))[len(Rp) // 2])
        lines = dict(E1=bool(e1[0]), E2=bool(e2[0]), E3=bool(e3))
        # 'median draw' = the catalogue central values (draw 0); fractions over all draws reported
        EQ[(f, n)] = dict(lines, all=all(lines.values()), Rp_central=float(Rp[0]) if has[0] else None, Vp_central=float(Vp[0]) if has[0] else None,
                          tp_central=float(tp[0]) if has[0] else None, Rp_pct=[float(np.nanpercentile(Rp, q)) for q in (16, 50, 84)] if has.any() else None,
                          Ra_pct=[float(np.nanpercentile(Ra, q)) for q in (16, 50, 84)] if (~np.isnan(Ra)).any() else None,
                          frac_peri=float(has.mean()), rJ_peri_central_pc=float(rJp[0] / PC), rJ_now_pc=float(rJnow / PC), Rbin_pc=g["Rbin_pc"],
                          tcross_Myr=tcross, frac_fail_E1=float(1 - e1.mean()), frac_fail_E2=float(1 - e2.mean()), Rp_catalogue=o["Rper_cat"])
        q = EQ[(f, n)]
        P(f"  [{f:9s}] {n:9s} central: R_p {q['Rp_central'] if q['Rp_central'] is None else round(q['Rp_central'], 2)} kpc, V_p {q['Vp_central'] if q['Vp_central'] is None else round(q['Vp_central'], 1)} km/s, "
          f"t_p {q['tp_central'] if q['tp_central'] is None else round(q['tp_central'], 1)} Myr | R_p 16/50/84 % {q['Rp_pct'] and [round(v, 2) for v in q['Rp_pct']]} | apo {q['Ra_pct'] and [round(v, 1) for v in q['Ra_pct']]} "
          f"| catalogue R_p {o['Rper_cat']}")
        P(f"              r_J(peri) {q['rJ_peri_central_pc']:.1f} pc vs 2 R_bin {2 * g['Rbin_pc']:.1f} -> E1 {lines['E1']} (fail frac {q['frac_fail_E1']:.2f}); "
          f"t_p vs 5 t_cross {5 * tcross:.0f} Myr -> E2 {lines['E2']} (fail frac {q['frac_fail_E2']:.2f}); r_J(now) {q['rJ_now_pc']:.1f} pc vs 3 R_bin {3 * g['Rbin_pc']:.1f} -> E3 {lines['E3']}")

# ------------------------------------------------------------------ dispersion tables
UPSG = np.geomspace(0.1, 8.0, 15)
LINFO = [0.0, 20.0, 30.0]
SIG = {}
P("\n--- dispersion tables (2D solve per footing x MW bracket x cluster x s x Ups) ---")
nsolve = 0; worst = 0.0
for f, a0 in A0.items():
    for ek in EBR[f]:
        for n, g in GC.items():
            xe = g_of(f, ek, g["RGC"] * kpc) / a0
            for s in ((1.0, 1.3) if ek == "E_mid" else (1.0,)):
                am = s * g["rhl"] * PC; unit = math.sqrt(a0 * am) / 1e3; Rb = g["Rbin_pc"] / (s * g["rhl"]); bt = 1.0 / s
                Ls = [LS_FORM] + (LINFO if (ek == "E_mid" and s == 1.0) else [])
                tab = np.zeros((len(UPSG), len(Ls) + 1))
                for iu_, ups in enumerate(UPSG):
                    y = G * ups * g["LV"] * Msun / (am * am * a0)
                    sv = S.Solver2D(GR, y, xe, 0.0); U, res, _ = sv.solve(); worst = max(worst, res); nsolve += 1
                    for j, Lst in enumerate(Ls):
                        if Lst == 0.0: sv0 = sv
                        else:
                            sv0 = S.Solver2D(GR, y, xe, Lst * PC / am); _, res, _ = sv0.solve(U0=U); worst = max(worst, res); nsolve += 1
                        rf, gr = sv0.field_monopole(); tab[iu_, j] = jeans_t(rf, gr, [Rb], bt)[0][0]
                    tab[iu_, -1] = jeans_t(rf, S.plummer_gN(rf, y), [Rb], bt)[0][0]
                tab = np.sqrt(tab) * unit
                SIG[(f, ek, n, s, "RS")] = tab[:, 0]; SIG[(f, ek, n, s, "N")] = tab[:, -1]
                SIG[(f, ek, n, s, "RM")] = tab[:, -1] * (1 + MVS1_EXCESS)
                for j, Lst in enumerate(LINFO if (ek == "E_mid" and s == 1.0) else []):
                    SIG[(f, ek, n, s, f"I{Lst:g}")] = tab[:, j + 1]
        P(f"   [{f} {ek}] done ({nsolve} solves, worst scaled residual {worst:.1e}, {time.time() - T0:.0f} s)")

# ------------------------------------------------------------------ binaries and likelihoods (CFG334 generator as in D10)
M1, RSUN, DAY = 0.8, 6.957e8, 86400.0
def ml_sigma(vv, e):
    s2 = np.maximum(vv.var(axis=1) - (e ** 2).mean(axis=1), 1e-4)
    for _ in range(200):
        w = 1.0 / (s2[:, None] + e ** 2); mu = (w * vv).sum(1) / w.sum(1)
        s2 = np.maximum(((w ** 2) * ((vv - mu[:, None]) ** 2 - e ** 2)).sum(1) / (w ** 2).sum(1), 1e-4)
    return np.sqrt(s2)
def kepler_E(Mn, ecc):
    E = Mn.copy()
    for _ in range(40): E = E - (E - ecc * np.sin(E) - Mn) / (1 - ecc * np.cos(E))
    return E
def binary_vlos(nn, rng):
    out = np.empty(nn); filled = 0
    while filled < nn:
        mm = min(4 * (nn - filled) + 100, 200000)              # D2: chunked (peak RSS)
        Pd = 10 ** rng.normal(4.8, 2.3, mm); q = rng.uniform(0.1, 1.0, mm); ecc = np.sqrt(rng.uniform(0, 1, mm))
        Mt = M1 * (1 + q) * Msun; a = (G * Mt * (Pd * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
        ok = (a * (1 - ecc) >= 3 * 10 * RSUN) & (a < 0.1 * PC)
        Pd, q, ecc, a = Pd[ok], q[ok], ecc[ok], a[ok]; k = len(Pd)
        inc = np.arccos(rng.uniform(-1, 1, k)); om = rng.uniform(0, 2 * math.pi, k); Mn = rng.uniform(0, 2 * math.pi, k)
        E = kepler_E(Mn, ecc); nuu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
        K = (2 * math.pi * a / (Pd * DAY)) * (q / (1 + q)) * np.sin(inc) / np.sqrt(1 - ecc ** 2)
        vv = K * (np.cos(nuu + om) + ecc * np.cos(om)) / 1e3
        t = min(k, nn - filled); out[filled:filled + t] = vv[:t]; filled += t
    return out
class Draws:
    def __init__(s, N, nd, seed):
        rng = np.random.default_rng(seed)
        s.Z = rng.standard_normal((nd, N)); s.U = rng.uniform(0, 1, (nd, N)); s.Eps = rng.standard_normal((nd, N))
        s.B = binary_vlos(nd * N, rng).reshape(nd, N); s.N = N
    def sim(s, sint, e, f):
        sint = np.asarray(sint, float); sint = sint[:, None] if sint.ndim == 1 else sint
        vv = sint * s.Z + np.where(s.U < f, s.B, 0.0)
        if e > 0: vv = vv + e * s.Eps; return ml_sigma(vv, np.full(vv.shape, e))
        return vv.std(axis=1, ddof=1)
dr = Draws(22, 20000, 334)
sk = dr.sim(0.75, 1.0, 0.3); pk = float((sk >= 1.70).mean()); mk = float(np.median(sk))
check("K5", abs(pk - 0.26) < 0.03 and abs(mk - 1.16) < 0.05, f"P {pk:.4f} median {mk:.3f}", "|P-0.26|<0.03, |med-1.16|<0.05", "CFG334 primary reproduced")
from scipy.optimize import brentq
SIGI = np.geomspace(0.03, 30.0, 90)
DATA = {}                                                   # (cluster, dataset) -> (so, eso, N)
for n, g in GC.items():
    DATA[(n, "D-B")] = (g["so"], g["eso"], g["N"])
    dp = INP["D_P"][n]; DATA[(n, "D-P")] = (dp["sigma"], dp["err"], dp["N"])
LIKC = {}; ECAL = {}
def lik_table(n, ds, h, fb, seed):
    key = (n, ds, h, fb)
    if key in LIKC: return LIKC[key]
    so, eso, N = DATA[(n, ds)]; so = so * math.sqrt(1 - h); eso = eso * math.sqrt(1 - h)
    drc = DR.setdefault((N, seed), Draws(N, 8000, seed))
    ek = (n, ds, h)
    if ek not in ECAL:
        target = eso / so; spread = lambda e: float(np.std(np.log(drc.sim(np.full(8000, so), e, 0.0))))
        ECAL[ek] = 0.0 if spread(0.0) >= target else brentq(lambda e: spread(e) - target, 0.0, 5 * so, xtol=1e-4)
    ec = ECAL[ek]; lp = np.zeros(len(SIGI)); x0 = math.log(so)
    for i, si in enumerate(SIGI):
        ls = np.log(drc.sim(np.full(8000, si), ec, fb)); sd = ls.std(); iqr = np.subtract(*np.percentile(ls, [75, 25]))
        hh = 0.9 * min(sd, iqr / 1.34) * len(ls) ** -0.2
        lp[i] = math.log(max(np.mean(np.exp(-0.5 * ((x0 - ls) / hh) ** 2)) / (hh * math.sqrt(2 * math.pi)), 1e-300))
    LIKC[key] = lp; return lp
DR = {}
def prior_of(pk_, n):
    if pk_ == "P1": return 1.6, 0.15
    if pk_ == "P0":
        c = INP["P0"].get(n)
        if c is None: return None
        return c["M"] / GC[n]["LV"], max(0.05, c["eM"] / c["M"] / math.log(10))
    br = "K" if pk_ == "P2" else "S"; return UMF[br][n][0], UMF[br][n][1]
LU = np.linspace(math.log(UPSG[0]), math.log(UPSG[-1]), 600)
def prior_w(pk_, n):
    c, w = prior_of(pk_, n); z = (LU / math.log(10) - math.log10(c)) / w; pr = np.exp(-0.5 * z * z); return pr / TRAPZ(pr, LU)
def chi2(sig_tab, n, ds, pk_, fb, h, seed):
    lsig = np.interp(LU, np.log(UPSG), np.log(sig_tab))
    lp = np.interp(lsig, np.log(SIGI), lik_table(n, ds, h, fb, seed), left=-690.0, right=-690.0)
    pr = prior_w(pk_, n); mx = lp.max()
    return -2 * (mx + math.log(max(TRAPZ(pr * np.exp(lp - mx), LU), 1e-300)))
def pvalue(sig_tab, n, ds, pk_, fb, h, seed, nd=20000, obs=None):
    so, eso, N = DATA[(n, ds)]; so = so * math.sqrt(1 - h)
    ec = ECAL[(n, ds, h)]; rng = np.random.default_rng(seed + 99)
    c, w = prior_of(pk_, n); ups = 10 ** (math.log10(c) + w * rng.standard_normal(nd))
    sint = np.exp(np.interp(np.log(ups), np.log(UPSG), np.log(sig_tab)))
    d = DR.setdefault((N, seed + 5), Draws(N, nd, seed + 5)); sh = d.sim(sint, ec, fb)
    x = so if obs is None else obs
    q = float((sh <= x).mean()); return 2 * min(q, 1 - q), sh

# ------------------------------------------------------------------ words
def word_int(eq_ok, d100, p1000):
    if not eq_ok: return "NOT EVALUABLE (TIDES)"
    if d100 >= 384: return "NEWTON PREFERRED"
    if d100 <= -384: return "FORM B PREFERRED"
    if p1000 >= 50: return "FORM B CONSISTENT"
    return "NOT EVALUABLE (NEITHER DESCRIBES THE DATA)"
CENTRAL = dict(ds="D-B", pk="P1", fb=0.3, ek="E_mid", s=1.0, h=0.0)
CONTROLS = [("P0", dict(pk="P0")), ("P2", dict(pk="P2")), ("P3", dict(pk="P3")), ("f_b 0", dict(fb=0.0)), ("f_b 0.5", dict(fb=0.5)),
            ("E_lo", dict(ek="E_lo")), ("E_hi", dict(ek="E_hi")), ("s 1.3", dict(s=1.3)), ("h 0.2", dict(h=0.2))]
SEED = {"Pal 4": 1101, "Pal 14": 1102, "NGC 2419": 1103}
def cell(f, n, rd, **kw):
    c = dict(CENTRAL); c.update(kw)
    if c["pk"] == "P0" and prior_of("P0", n) is None: return None
    sr = SIG[(f, c["ek"], n, c["s"], rd)]; sn = SIG[(f, c["ek"], n, c["s"], "N")]
    cr = chi2(sr, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n]); cn = chi2(sn, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n])
    p, _ = pvalue(sr, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n]); pn, _ = pvalue(sn, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n])
    d100 = int(round((cr - cn) * 100)); p1000 = int(round(p * 1000))
    eqok = EQ[(f, n)]["all"]
    cc, _ = prior_of(c["pk"], n)
    sR = float(np.exp(np.interp(math.log(cc), np.log(UPSG), np.log(sr)))); sN = float(np.exp(np.interp(math.log(cc), np.log(UPSG), np.log(sn))))
    return dict(chi2_R=cr, chi2_N=cn, Delta=cr - cn, d100=d100, p_R=p, p1000=p1000, p_N=pn, eq=eqok, word=word_int(eqok, d100, p1000),
                sig_R_at_prior_centre=sR, sig_N_at_prior_centre=sN, Ups_centre=cc, obs=DATA[(n, c["ds"])][0], err=DATA[(n, c["ds"])][1])

P("\n--- K6 p-value calibration and K7 planted answers ---")
f0, n0 = "canonical", "Pal 4"
sr0 = SIG[(f0, "E_mid", n0, 1.0, "N")]
_ = chi2(sr0, n0, "D-B", "P1", 0.3, 0.0, SEED[n0])
_, pool = pvalue(sr0, n0, "D-B", "P1", 0.3, 0.0, SEED[n0])
_, plants = pvalue(sr0, n0, "D-B", "P1", 0.3, 0.0, SEED[n0] + 1000, nd=500)
qs = np.array([(pool <= x).mean() for x in plants]); ps = 2 * np.minimum(qs, 1 - qs)
from scipy.stats import kstest
ksp = float(kstest(ps, "uniform").pvalue)
check("K6", ksp > 0.01, f"KS p {ksp:.3f}", "> 0.01", "p-value uniform for plants drawn from the predictive (Pal 4, Newton, central)")
k7 = []
for rd_plant, sign in (("N", +1), ("RS", -1)):
    si_ = float(np.exp(np.interp(math.log(1.6), np.log(UPSG), np.log(SIG[(f0, "E_mid", n0, 1.0, rd_plant)]))))
    so, eso, N = DATA[(n0, "D-B")]
    dpl = DR.setdefault((N, 4242), Draws(N, 8000, 4242))       # D1: plant = median simulated sigma-hat of the reading
    sp_ = float(np.median(dpl.sim(np.full(8000, si_), ECAL[(n0, "D-B", 0.0)], 0.3)))
    DATA[(n0, "PLANT")] = (sp_, eso * sp_ / so, N)
    cr = chi2(SIG[(f0, "E_mid", n0, 1.0, "RS")], n0, "PLANT", "P1", 0.3, 0.0, SEED[n0]); cn = chi2(SIG[(f0, "E_mid", n0, 1.0, "N")], n0, "PLANT", "P1", 0.3, 0.0, SEED[n0])
    k7.append(sign * (cr - cn) > 0); P(f"   K7 plant at {rd_plant} sigma {sp_:.3f}: Delta = {cr - cn:+.2f}")
    for k in [k for k in LIKC if k[1] == "PLANT"]: del LIKC[k]
    for k in [k for k in ECAL if k[1] == "PLANT"]: del ECAL[k]
check("K7", all(k7), f"{k7}", "Newton plant Delta>0; R-S plant Delta<0", "planted answers read the right side")

P("\n--- words (central cell D-B, P1, f_b 0.3, E_mid, s 1, h 0) ---")
RES = {}
for f in A0:
    for n in NAMES:
        for rd in ("RS", "RM"):
            c0 = cell(f, n, rd)
            ctl = {}
            for lab, kw in CONTROLS:
                cc = cell(f, n, rd, **kw)
                if cc is not None: ctl[lab] = cc
            dp = cell(f, n, rd, ds="D-P")
            nopower = abs(c0["sig_R_at_prior_centre"] - c0["sig_N_at_prior_centre"]) < c0["err"]
            frag = [lab for lab, cc in ctl.items() if cc["word"] != c0["word"]]
            dep = dp["word"] != c0["word"]
            RES[(f, n, rd)] = dict(central=c0, controls=ctl, D_P=dp, no_power=nopower, fragile=frag, depends_on_dispersion=dep)
            tag = "CONTROL " if n == "NGC 2419" else ""
            q = [("NO POWER" if nopower else None), (f"FRAGILE ({', '.join(frag)})" if frag else None), ("DEPENDS ON THE DISPERSION ADOPTED" if dep else None)]
            P(f"  [{f:9s}] {tag}{n:9s} {('R-S' if rd == 'RS' else 'R-M')}: {c0['word']}" + "".join(f"; {x}" for x in q if x))
            P(f"       chi2 R {c0['chi2_R']:.2f} N {c0['chi2_N']:.2f} Delta {c0['Delta']:+.2f} | p_R {c0['p_R']:.3f} p_N {c0['p_N']:.3f} | sigma at Ups {c0['Ups_centre']:.2f}: R {c0['sig_R_at_prior_centre']:.3f} N {c0['sig_N_at_prior_centre']:.3f} obs {c0['obs']:.3f}+-{c0['err']:.3f}")
            P("       controls: " + "; ".join(f"{lab} {cc['Delta']:+.2f}/{cc['p_R']:.2f} {cc['word'].split(' (')[0]}" for lab, cc in ctl.items()))
            P(f"       D-P ({DATA[(n, 'D-P')][0]:.2f}+-{DATA[(n, 'D-P')][1]:.2f}): Delta {dp['Delta']:+.2f} p_R {dp['p_R']:.3f} -> {dp['word']}")

P("\n--- information only: other screen lengths (central cell; no word) ---")
INFO = {}
for f in A0:
    for n in NAMES:
        for Lst in LINFO:
            rd = f"I{Lst:g}"; cc = cell(f, n, rd); INFO[(f, n, Lst)] = cc
            P(f"  [{f:9s}] {n:9s} L* {Lst:4.0f} pc{' (AQUAL)' if Lst == 0 else ''}: Delta vs Newton {cc['Delta']:+.2f}, p {cc['p_R']:.3f}, sigma(Ups 1.6) {cc['sig_R_at_prior_centre']:.3f}")

# ------------------------------------------------------------------ MUTATE comparison, Lean, outputs
WORDS = {f"{f}|{n}|{rd}": RES[(f, n, rd)]["central"]["word"] for (f, n, rd) in RES}
if MUT:
    ref = json.load(open(os.path.join(HERE, "pal1.json")))["words"] if os.path.exists(os.path.join(HERE, "pal1.json")) else {}
    flips = [k for k in WORDS if k.split("|")[1] in PRIMARY and ref.get(k) and ref[k] != WORDS[k]]
    P(f"\nMUTATE: primary words flipped vs the main run: {flips if flips else 'NONE'}")
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
check("K8", rss < 1.0, f"{rss:.3f} GB", "< 1 GB", "peak RSS")

def lean_text(mut):
    L = ["-- PAL1: every printed word re-derived by decide from integer Delta x 100, p x 1000 and the equilibrium flag.",
         "inductive W | tides | newton | formb | consistent | neither deriving DecidableEq, Repr",
         "def word (eq : Bool) (d : Int) (p : Int) : W :=",
         "  if !eq then W.tides else if d >= 384 then W.newton else if d <= -384 then W.formb else if p >= 50 then W.consistent else W.neither"]
    WMAP = {"NOT EVALUABLE (TIDES)": "tides", "NEWTON PREFERRED": "newton", "FORM B PREFERRED": "formb", "FORM B CONSISTENT": "consistent",
            "NOT EVALUABLE (NEITHER DESCRIBES THE DATA)": "neither"}
    first = True
    for (f, n, rd), r in RES.items():
        for lab, c in [("central", r["central"]), ("DP", r["D_P"])] + list(r["controls"].items()):
            w = WMAP[c["word"]]
            if mut and first and n == "Pal 4" and rd == "RS" and lab == "central":
                w = "formb" if w != "formb" else "newton"; first = False
            nm = f"{f}_{n.replace(' ', '')}_{rd}_{lab.replace(' ', '').replace('.', 'p')}"
            L.append(f"theorem {nm} : word {'true' if c['eq'] else 'false'} ({c['d100']}) ({c['p1000']}) = W.{w} := by decide")
    return "\n".join(L) + "\n"
for mut, fn in ((False, f"PAL1{TAG}_words.lean" if MUT else "PAL1.lean"), (True, None if MUT else "PAL1_MUTATE.lean")):
    if fn: open(os.path.join(HERE, fn), "w").write(lean_text(mut))

npass = sum(CHK[k]["ok"] for k in CHK); ntot = len(CHK)
R = dict(lane="PAL1", mutate=MUT, Lstar_form=LS_FORM, words=WORDS, checks=CHK, MW_Mb=EBR, e_N=EN,
         equilibrium={f"{f}|{n}": v for (f, n), v in EQ.items()},
         results={f"{f}|{n}|{rd}": v for (f, n, rd), v in RES.items()}, info={f"{f}|{n}|{L}": v for (f, n, L), v in INFO.items()},
         sigma_tables={"|".join(map(str, k)): v.tolist() for k, v in SIG.items()}, Ups_grid=UPSG.tolist(), e_c={"|".join(map(str, k)): v for k, v in ECAL.items()},
         solves=nsolve, worst_residual=worst, runtime_s=time.time() - T0)
P(f"\nPAL1 COMPLETE: {npass}/{ntot} checks PASS. {time.time() - T0:.0f} s")
json.dump(R, open(os.path.join(HERE, f"pal1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"pal1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if npass == ntot else 1)
