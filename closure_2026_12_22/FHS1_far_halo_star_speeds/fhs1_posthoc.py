#!/usr/bin/env python3
"""FHS1, AFTER THE RESULT (post hoc, no word changes): does the answer lean on one common drift for the whole sky, or on Magellanic debris?
Found while checking the fitted drift: the mean sideways motion of the north and of the south differ. Here: each hemisphere fitted with
its own mean motion, each alone, the drift held at a published value, and the stars within 35 deg of the Clouds left out. A check of the velocity conversion
against astropy, and the drift of nearer DR4 stars. Sections 5 and 6 came out of the blind repeat: five Keck stars that no RR Lyrae catalogue has, and stars that
move too fast sideways to be at their listed distance.   python3 -I -B fhs1_posthoc.py
Information only. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import fhs1 as F
import json, math, numpy as np
from scipy.optimize import minimize
np.seterr(all="ignore"); say = F.Out(); ch = F.prior(); RAW = F.load_all(); G = json.load(open(os.path.join(HERE, "fhs1_stars.json")))["models"]; R = {}
sub = lambda S, k: {q: (a[k] if isinstance(a, np.ndarray) else a) for q, a in S.items()}
gb = lambda S: np.degrees(np.arcsin((F._ICRS2GAL @ S["ni"].T)[2])); clouds = lambda S: np.minimum(F.sep_deg(S["ni"], 80.89, -69.76), F.sep_deg(S["ni"], 13.19, -72.83))
# 1. conversion against astropy
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential
rng = np.random.default_rng(5); n = 400; ra = rng.uniform(0, 360, n); dec = np.degrees(np.arcsin(rng.uniform(-1, 1, n))); d = rng.uniform(20, 120, n); pm = rng.normal(0, 0.5, (n, 2)); rv = rng.normal(0, 150, n)
c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=d * u.kpc, pm_ra_cosdec=pm[:, 0] * u.mas / u.yr, pm_dec=pm[:, 1] * u.mas / u.yr, radial_velocity=rv * u.km / u.s, frame="icrs").transform_to(Galactocentric(galcen_distance=F.R0 * u.kpc, z_sun=F.ZSUN * u.pc, galcen_v_sun=CartesianDifferential(F.VSUN * u.km / u.s)))
g = F.geometry(ra, dec, d); S = F.derive(F.pack(dict(ra=ra, dec=dec, pm=np.c_[pm, np.full((n, 2), 0.1), np.zeros(n)], d=d), np.ones(n, bool), g)); mine = (rv + S["n"] @ F.VSUN)[:, None] * S["n"] + S["vt"][:, :1] * S["e"] + S["vt"][:, 1:] * S["m"]
dv = float(np.abs(mine - np.c_[c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)]).max()); R["astropy_dv"] = dv; say(f"1. velocities of 400 made-up stars, this lane against astropy: largest difference {dv:.1e} km/s -> {'PASS' if dv < 1e-3 else 'FAIL'}")
# 2. mean sideways motion by distance and hemisphere (weighted linear fit, PS1 stars, assumed own spread as listed)
ap = F.lb_unit(74.4, -51.0); say("2. drift of the inner Galaxy along RFX1's direction from DR4 sideways motions of PS1 RR Lyrae, km/s (published: about 20 at 40 to 50 kpc, 32 to 47 beyond 50)")
def drift(S, spread):
    E = np.stack([S["e"], S["m"]], 1); W = np.linalg.inv(1.045 ** 2 * S["Cv"] + S["Dd"] + spread ** 2 * np.eye(2)); X = np.concatenate([E, np.einsum("nki,ni->nk", E, S["phs"])[:, :, None]], 2); V = np.linalg.inv(np.einsum("nki,nkl,nlj->ij", X, W, X)); p = V @ np.einsum("nki,nkl,nl->i", X, W, S["vt"]); return p, V
for win, sp in (((20., 30.), 95.), ((30., 40.), 80.), ((40., 50.), 70.), ((50., 60.), 60.), ((60., 80.), 55.), ((80., 120.), 50.)):
    P = F.pm_sample(RAW, win=win, ps1only=True); b = gb(P); row = []
    for nme, k in (("north", b > 0), ("south", b < 0)):
        p, V = drift(sub(P, k), sp); row.append((nme, int(k.sum()), float(-p[:3] @ ap), float(math.sqrt(ap @ V[:3, :3] @ ap)), p.tolist()))
    R[f"drift_{win[0]:.0f}_{win[1]:.0f}"] = row; say(f"   {win[0]:3.0f} to {win[1]:3.0f} kpc: " + "; ".join(f"{a} {t:+.0f} +- {e:.0f} ({m} stars)" for a, m, t, e, _ in row))
# 3. the test again, with other mean motions
class Two:
    """north and south share f, beta, chi and the contamination; each has its own U, radial flow and rotation"""
    def __init__(s, A, B, T): s.A, s.B = F.Fit(*A, T, *ch), F.Fit(*B, T, *ch); s.lo = np.r_[F.Fit.LO, F.Fit.LO[2:7]]; s.hi = np.r_[F.Fit.HI, F.Fit.HI[2:7]]
    def nll(s, x): y = x[:10].copy(); y[2:7] = x[10:]; return s.A.nll(x[:10]) + s.B.nll(y) - 0.5 * ((x[7] - s.A.chi0) / s.A.schi) ** 2
    def opt(s, x0, fix=None):
        lo, hi = s.lo.copy(), s.hi.copy(); x0 = np.clip(x0, lo + 1e-6, hi - 1e-6)
        if fix is not None: lo[0] = hi[0] = x0[0] = fix
        r = minimize(s.nll, x0, method="L-BFGS-B", bounds=list(zip(lo, hi)), options=dict(maxiter=600, maxfun=60000, ftol=1e-10, gtol=1e-5, eps=1e-5)); return r.x, r.fun
    def best(s):
        b = None
        for f, be in ((0.9, 0.5), (1.0, 0.0), (0.75, 0.3)):
            z = np.zeros(15); z[[0, 1, 7, 8, 9]] = f, be, ch[0], 0.01, 0.01; t = s.opt(z)
            if b is None or t[1] < b[1]: b = t
        return s.opt(b[0])
    def width(s, x, v):
        out = []
        for sg in (-1, 1):
            a, da, y = 0.0, 0.0, x
            for k in range(1, 40):
                t = 0.02 * k; y, w = s.opt(y, x[0] + sg * t); dw = w - v
                if dw >= 0.5: a += (t - a) * (math.sqrt(0.5) - math.sqrt(max(da, 0))) / (math.sqrt(dw) - math.sqrt(max(da, 0))); break
                a, da = t, dw
            out.append(a)
        return 0.5 * sum(out)
RV, PM = F.rv_sample(RAW), F.pm_sample(RAW); hr, hp = gb(RV) > 0, gb(PM) > 0
say(f"3. the test again with other mean motions (f after the same bias factor; the frozen word used one common mean motion). North {hr.sum()} + {hp.sum()} stars, south {(~hr).sum()} + {(~hp).sum()}; {int((clouds(PM) < 35).sum())} + {int((clouds(RV) < 35).sum())} stars lie within 35 deg of the Clouds")
for ft in F.FOOT:
    m = "B_" + ft; T = F.table(m); b, sf, sa, f0 = G[m]["bias"], G[m]["s_f"], G[m]["s_alpha"], G[m]["f"]; Q = {}
    tw = Two((sub(RV, hr), sub(PM, hp)), (sub(RV, ~hr), sub(PM, ~hp)), T); x, v = tw.best(); w = tw.width(x, v); x1, v1 = F.Fit(RV, PM, T, *ch).best(); Q["own mean motion in each hemisphere"] = dict(f=x[0] / b, beta=x[1], s_stat=w, dlnL=v1 - v, UN=(x[2:5] * 50).tolist(), US=(x[10:13] * 50).tolist(), chi=x[7])
    for nme, a, c in (("north alone", sub(RV, hr), sub(PM, hp)), ("south alone", sub(RV, ~hr), sub(PM, ~hp)), ("without stars within 35 deg of the Clouds", sub(RV, clouds(RV) >= 35), sub(PM, clouds(PM) >= 35))): r = F.one_fit(a, c, T, ch, prof=True); Q[nme] = dict(f=r["f"] / b, beta=r["beta"], s_stat=r["f_stat"])
    U = -44.0 * ap / 50; r = F.one_fit(RV, PM, T, ch, fix=dict(Ux=U[0], Uy=U[1], Uz=U[2]), prof=True); Q["drift held at the published 44 km/s"] = dict(f=r["f"] / b, beta=r["beta"], s_stat=r["f_stat"], dlnL=x1 is not None and v1 - r["nll"])
    for nme, k, al in (("north alone, its own count slope 3.93", 1, 3.93), ("south alone, its own count slope 4.90", -1, 4.90)): r = F.one_fit(sub(RV, hr if k > 0 else ~hr), sub(PM, hp if k > 0 else ~hp), F.table(m, al), ch, prof=True); Q[nme] = dict(f=r["f"] / b, beta=r["beta"], s_stat=r["f_stat"], slope_fixed=True)
    R[ft] = Q; say(f"   [{ft}] frozen fit f {f0:.3f} +- {sf:.3f}")
    for k, q in Q.items(): s = math.hypot(q["s_stat"], 0.0 if "slope_fixed" in q else sa); say(f"     {k:44s} f {q['f']:.3f} +- {s:.3f} (z {(q['f'] - 1) / s:+.1f}), beta {q['beta']:+.2f}" + (f", ln L {q['dlnL']:+.1f} against the frozen fit" if "dlnL" in q else ""))
# 4. does one star carry the answer?
T = F.table("B_canonical"); f0 = F.one_fit(RV, PM, T, ch)["f"]; b = G["B_canonical"]["bias"]; D = []
for i in np.argsort(-np.abs(RV["v"]))[:6]:
    k = np.ones(len(RV["v"]), bool); k[i] = False; D.append((float(RV["v"][i]), str(RV["name"][i]), (F.one_fit(sub(RV, k), PM, T, ch)["f"] - f0) / b))
R["leave_one_out"] = D; say("4. the six fastest radial speeds left out one at a time, change of f (canonical): " + ", ".join(f"{v:+.0f} km/s {n} {d:+.3f}" for v, n, d in D))
for nme, k in (("north", hr), ("south", ~hr)): mu, s_, e = F.disp1(RV["v"][k], RV["ev"][k] ** 2); R["spread_" + nme] = (mu, s_, e, int(k.sum())); say(f"   plain spread of radial speeds, {nme}: {s_:.0f} +- {e:.0f} km/s ({k.sum()} stars)")
# 5. are the Keck stars confirmed RR Lyrae? (found by the blind repeat; the frozen text asks two classifiers to agree for the proper-motion stars, not for these)
import csv
from scipy.spatial import cKDTree
def confirmed():
    L = RAW["RL"]; X = F.icrs_basis(L["ra"], L["dec"])[0]; lim = 2 * math.sin(math.radians(2 / 3600) / 2); p = F.read_tsv(F.F_PS1, ["RAJ2000", "DEJ2000"]); q = []
    for x in csv.DictReader(open(F.F_RRL)):
        try: q.append((float(x["ra"]), float(x["dec"])))
        except ValueError: pass
    q = np.array(q); return [np.isfinite(cKDTree(F.icrs_basis(a, d)[0]).query(X, distance_upper_bound=lim)[0]) for a, d in ((F.fl(p["RAJ2000"]), F.fl(p["DEJ2000"])), (q[:, 0], q[:, 1]))]
inP, inG = confirmed(); neither = ~inP & ~inG; L = RAW["RL"]; k0 = F.rv_sample(RAW, lists=("RL",)); say(f"5. the {len(L['v'])} Keck RR Lyrae against PS1's full table and Gaia DR4's RRab list: {inP.sum()} in PS1, {inG.sum()} in Gaia, {neither.sum()} in neither ({(~inP).sum() * (~inG).sum() / len(L['v']):.1f} expected if the misses were independent)")
for nme, k in (("in at least one", ~neither), ("in neither", neither)): mu, s_, e = F.disp1(L["v"][k], L["ev"][k] ** 2); R["keck_spread_" + nme] = (mu, s_, e, int(k.sum())); say(f"   spread of radial speeds, {nme}: {s_:.0f} +- {e:.0f} km/s ({k.sum()} stars)")
def keep(m): return dict(RAW, RL={q: (a[m] if isinstance(a, np.ndarray) else a) for q, a in L.items()})
CUT = {"without Keck stars in neither list": F.rv_sample(keep(~neither)), "only Keck stars in both lists": F.rv_sample(keep(inP & inG))}
for m in ("B_canonical", "B_alt", "H"):
    b = G[m]["bias"]; say(f"   [{m}] frozen fit f {G[m]['f']:.3f} +- {G[m]['s_f']:.3f}")
    for nme, S in CUT.items():
        sets = [("all sky", S, PM)] + ([("north", sub(S, gb(S) > 0), sub(PM, hp)), ("south", sub(S, gb(S) <= 0), sub(PM, ~hp))] if nme.startswith("without") and m != "H" else [])
        for wh, A, B in sets:
            r = F.one_fit(A, B, F.table(m), ch, prof=True); sa = 0.5 * abs(F.one_fit(A, B, F.table(m, 4.9), ch)["f"] - F.one_fit(A, B, F.table(m, 3.9), ch)["f"]) / b; sf = math.hypot(max(r["f_stat"], G[m]["mock_scatter"] if wh == "all sky" else 0.0), sa); f = r["f"] / b
            R[f"keck|{m}|{nme}|{wh}"] = dict(f=f, s_f=sf, z=(f - 1) / sf, beta=r["beta"], n_rv=len(A["v"]), sigma_r_90=r["f"] * math.sqrt(float(F.sr2(F.table(m), r["beta"], math.log(90.0)))), V_90=f * F.vc(m, 90.0), V_90_err=sf * F.vc(m, 90.0)); q = R[f"keck|{m}|{nme}|{wh}"]
            say(f"     {nme:36s} {wh:8s} {q['n_rv']} + {len(B['r'])} stars: f {f:.3f} +- {sf:.3f} (z {q['z']:+.2f}, the rule would say {F.word(f, sf)}), sigma_r {q['sigma_r_90']:.0f}, speed at 90 kpc {q['V_90']:.0f} +- {q['V_90_err']:.0f} km/s")
# 6. every radial-speed star against Gaia DR4 at its own position (fhs1_gaia_query.sh): can it be where its list puts it?
num = lambda x: float(x) if x not in ("", None) else np.nan
P174 = list(csv.DictReader(open(os.path.join(HERE, "data", "gaia_dr4_pm174.csv")))); pq = np.array([num(r["classprob_dsc_combmod_quasar"]) for r in P174]); R["quasar_label_on_confirmed"] = [int((pq > 0.5).sum()), len(pq)]
say(f"6. Gaia DR4's quasar probability is above one half for {int((pq > 0.5).sum())} of the {len(pq)} confirmed RR Lyrae, so that label is not used for anything here")
Gr = list(csv.DictReader(open(os.path.join(HERE, "data", "gaia_dr4_rv73.csv")))); gx = F.icrs_basis(np.array([num(r["ra"]) for r in Gr]), np.array([num(r["dec"]) for r in Gr]))[0]; ix = [int(np.argmax(gx @ x)) for x in RV["ni"]]
pmx = np.array([[num(Gr[i][k]) for k in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr")] for i in ix]); Tt = F.derive(dict(RV, pm=pmx)); sp = np.sqrt((Tt["vt"] ** 2).sum(1)); es = np.sqrt((Tt["vt"] ** 2 * np.c_[Tt["Cv"][:, 0, 0], Tt["Cv"][:, 1, 1]]).sum(1)) / sp
def vesc(m, r0): g = np.array(F.field()["g"][m]); r = np.array(F.field()["r_kpc"]); s = 0.5 * (g[1:] + g[:-1]) * np.diff(r) * F.KPC; return float(np.sqrt(2 * np.interp(r0, r, np.concatenate([np.cumsum(s[::-1])[::-1], [0]])))) / 1e3
VE = max(vesc(m, 85.0) for m in ("B_canonical", "B_alt", "H")); fast = np.isfinite(sp) & (sp - VE > 3 * es); R["escape_85"] = VE; R["too_fast"] = [(str(RV["name"][i]), float(RV["ra"][i]), float(RV["dec"][i]), float(RV["v"][i]), float(sp[i]), float(es[i])) for i in np.where(fast)[0]]
say(f"   sideways speed at the listed distance more than 3 errors above the largest model escape speed at 85 kpc ({VE:.0f} km/s): " + "; ".join(f"{n} at RA {a:.2f} Dec {d:+.2f}, radial {v:+.0f}, sideways {t:.0f} +- {e:.0f} km/s" for n, a, d, v, t, e in R["too_fast"]))
Lx = F.icrs_basis(L["ra"][neither], L["dec"][neither])[0]; unc = (RV["name"] == "RL") & ((RV["ni"] @ Lx.T).max(1) > math.cos(math.radians(2 / 3600))); kg = RV["name"] == "KG"; RVk = F.derive(dict(RV, pm=np.where(kg[:, None], pmx, RV["pm"]))); k = kg & ~fast; R["kg_sigma_t"] = float(math.sqrt(max(0.0, np.mean(Tt["vt"][k] ** 2 - np.c_[Tt["Cv"][k, 0, 0], Tt["Cv"][k, 1, 1]])))); say(f"   the other {k.sum()} K giants move sideways at {R['kg_sigma_t']:.0f} km/s per direction (DR4, errors removed)")
for m in ("B_canonical", "B_alt", "H"):
    b, ms = G[m]["bias"], G[m]["mock_scatter"]; say(f"   [{m}]")
    for nme, S0, k, brk in (("A without the too-fast stars", RV, ~fast, None), ("B without the unconfirmed Keck stars", RV, ~unc, None), ("C without both", RV, ~(fast | unc), None), ("D as C, K giants with their DR4 motions", RVk, ~(fast | unc), None), ("D with counts r^-7.5 beyond 103 kpc", RVk, ~(fast | unc), (103.0, 7.5))):
        A = sub(S0, k); r = F.one_fit(A, PM, F.table(m, F.ALPHA, brk), ch, prof=True); sa = 0.5 * abs(F.one_fit(A, PM, F.table(m, 4.9), ch)["f"] - F.one_fit(A, PM, F.table(m, 3.9), ch)["f"]) / b; sf = math.hypot(max(r["f_stat"], ms), sa); f = r["f"] / b; sr = r["f"] * math.sqrt(float(F.sr2(F.table(m, F.ALPHA, brk), r["beta"], math.log(90.0))))
        R[f"clean|{m}|{nme}"] = dict(f=f, s_f=sf, z=(f - 1) / sf, n_rv=int(k.sum()), beta=r["beta"], sigma_r_90=sr, sigma_t_90=sr * math.sqrt(1 - r["beta"]), V_90=f * F.vc(m, 90.0), V_90_err=sf * F.vc(m, 90.0)); say(f"     {nme:40s} {k.sum()} stars: f {f:.3f} +- {sf:.3f} (z {(f - 1) / sf:+.2f}, the rule would say {F.word(f, sf)}), sigma_r {sr:.0f}, sigma_t {sr * math.sqrt(1 - r['beta']):.0f}, speed at 90 kpc {f * F.vc(m, 90.0):.0f} +- {sf * F.vc(m, 90.0):.0f} km/s")
json.dump(R, open(os.path.join(HERE, "fhs1_posthoc.json"), "w"), indent=1); say.save("fhs1_posthoc.out")
