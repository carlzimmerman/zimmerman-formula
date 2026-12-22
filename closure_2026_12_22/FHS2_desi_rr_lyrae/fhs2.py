#!/usr/bin/env python3
"""FHS2: the far halo stars (80 to 120 kpc) against form B again, with DESI's RR Lyrae and a cleaned list. Rules: FROZEN_CRITERIA.md (committed alone first).
The engine (balance equation, likelihood, mocks, words) is FHS1's fhs1.py, imported and not changed; this file builds the new lists.
  python3 -B fhs2.py positions                 positions of DESI's stars for fhs2_gaia_query.sh (prints ra dec, no speed)
  python3 -B fhs2.py known                     KA1 to KA3 -> fhs2_known.json / .out
  python3 -B fhs2.py mocks F N SEED            -> runs/mocks_F_SEED.json
  python3 -B fhs2.py grade MODEL               B_canonical, B_alt, H, N -> runs/stars_MODEL.json
  python3 -B fhs2.py stars | mutate            -> fhs2_stars.* | fhs2_MUTATE.*
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ONE = os.path.join(os.path.dirname(HERE), "FHS1_far_halo_star_speeds"); sys.path.insert(0, ONE); sys.dont_write_bytecode = True
import fhs1 as F
import csv, json, math, time, glob
import numpy as np
from scipy.spatial import cKDTree
import astropy.units as u
from astropy.coordinates import SkyCoord
ZEN = os.path.join(F.EXT, "desi_y1_rrl_zenodo_21231356", "unzipped"); MG, VESC, KECK = 0.485, 533.0, 44.0   # KECK: AMENDMENT_A1, shift of the Keck list onto DESI's speed scale, km/s
KNOWN = dict(draco_1=-291.0, Pal_5=-58.6, NGC_5904_M_5=53.5, NGC_5466=106.8, NGC_5024_M_53=-63.4, NGC_5053=42.5, NGC_6341_M_92=-120.6, NGC_5634=-16.2)   # standard heliocentric speeds, km/s
num = lambda x: float(x) if x not in ("", None) else np.nan
sec = lambda s: 2 * math.sin(math.radians(s / 3600) / 2)
sub = lambda S, k: {q: (a[k] if isinstance(a, np.ndarray) else a) for q, a in S.items()}
def near(ra1, dec1, ra2, dec2, s):
    q, i = cKDTree(F.icrs_basis(ra2, dec2)[0]).query(F.icrs_basis(ra1, dec1)[0], distance_upper_bound=sec(s)); m = np.isfinite(q); return m, np.minimum(i, len(ra2) - 1)
_PS = None
def ps1():
    global _PS
    if _PS is None: _PS = {k: F.fl(v) for k, v in F.read_tsv(F.F_PS1, ["RAJ2000", "DEJ2000", "S3ab", "S3c", "DM"]).items()}
    return _PS
def load_dr(everything=False):
    """DESI's RR Lyrae: rule 1 of the criteria. everything=True keeps members of named systems (for the Draco check)."""
    g = {x["source_id"]: (num(x["l"]), num(x["b"])) for x in csv.DictReader(open(os.path.join(ZEN, "fig2.csv")))}; R = list(csv.DictReader(open(os.path.join(ZEN, "DESI_DR1_RRLs.csv"))))
    l, b = np.array([g[x["source_id"]] for x in R]).T; c = SkyCoord(l=l * u.deg, b=b * u.deg, frame="galactic").icrs; ra, dec = c.ra.deg, c.dec.deg; A = {k: np.array([num(x[k]) for x in R]) for k in ("v0_16", "v0_50", "v0_84", "v0_std", "dh", "FEH")}
    P = ps1(); m, i = near(ra, dec, P["RAJ2000"], P["DEJ2000"], 1.0); good = m & (P["S3ab"][i] > 0.9) & np.isfinite(P["DM"][i]); dm = np.where(good, P["DM"][i], 5 * np.log10(100 * A["dh"]) + 0.33 * A["FEH"] + 1.05 - MG)
    d = 10 ** (dm / 5 - 2); sy = np.array([x["system_name"] for x in R]); k = np.isfinite(d) & np.isfinite(A["v0_50"]) & (A["v0_84"] > A["v0_16"])
    if not everything: k &= sy == ""
    return dict(ra=ra[k], dec=dec[k], d=d[k], v=A["v0_50"][k], ev=0.5 * (A["v0_84"] - A["v0_16"])[k], pm=np.full((k.sum(), 5), np.nan), helio=True, dpaper=A["dh"][k], std=A["v0_std"][k], ps=(m & (np.maximum(P["S3ab"][i], P["S3c"][i]) > 0.9))[k], system=sy[k])
def gaia_table():
    """DR4 rows at the listed positions: FHS1's file for its 73 stars, this lane's for DESI's"""
    R = []
    for f in (os.path.join(ONE, "data", "gaia_dr4_rv73.csv"), os.path.join(HERE, "data", "gaia_dr4_dr.csv")): R += list(csv.DictReader(open(f)))
    return {k: np.array([num(x[k]) for x in R]) for k in ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe")}
def lists():
    RAW = F.load_all(); L = RAW["RL"]; P = ps1(); q = []
    for x in csv.DictReader(open(F.F_RRL)):
        try: q.append((float(x["ra"]), float(x["dec"])))
        except ValueError: pass
    q = np.array(q); ok = near(L["ra"], L["dec"], P["RAJ2000"], P["DEJ2000"], 2.0)[0] | near(L["ra"], L["dec"], q[:, 0], q[:, 1], 2.0)[0]
    RAW["RL"] = {k: (a[ok] if isinstance(a, np.ndarray) else a) for k, a in L.items()}; RAW["DR"] = load_dr(); RAW["n_unconfirmed"] = int((~ok).sum()); RAW["gaia"] = gaia_table(); return RAW
def rv2(RAW, order=("BHB", "KG", "DR", "RL"), motions=True, dr=None, paper_d=False, clean=True, keck=KECK, nfast=3.0, **kw):
    W = {k: v for k, v in RAW.items() if k in ("BHB", "KG", "RL")}; W["RL"] = dict(W["RL"], v=W["RL"]["v"] + keck); D = RAW["DR"]; k = np.ones(len(D["v"]), bool) if dr is None else dr(D); D = {q: (a[k] if isinstance(a, np.ndarray) else a) for q, a in D.items()}
    if paper_d: D["d"] = D["dpaper"]
    W["DR"] = D; S = F.rv_sample(W, lists=order, **kw); G = RAW["gaia"]; m, i = near(S["ra"], S["dec"], G["ra"], G["dec"], 1.8); m &= G["ruwe"][i] < 1.4
    pm = np.c_[G["pmra"], G["pmdec"], G["pmra_error"], G["pmdec_error"], G["pmra_pmdec_corr"]][i]; pm[~m] = np.nan; pm[~np.all(np.isfinite(pm), 1)] = np.nan; S["missing"] = int((~np.all(np.isfinite(pm), 1)).sum())
    T = F.derive(dict(S, pm=pm)); sp = np.sqrt((T["vt"] ** 2).sum(1)); es = np.sqrt((T["vt"] ** 2 * np.c_[T["Cv"][:, 0, 0], T["Cv"][:, 1, 1]]).sum(1) + 2 * T["vt"][:, 0] * T["vt"][:, 1] * T["Cv"][:, 0, 1]) / sp; fast = np.isfinite(sp) & (sp - VESC > nfast * es)   # the cross term was missing in the first run (DEPARTURES.md)
    out = T if motions else F.derive(dict(S, pm=np.where((S["name"] == "BHB")[:, None], pm, np.nan))); out["fast"] = [(str(S["name"][j]), float(S["ra"][j]), float(S["dec"][j]), float(sp[j]), float(es[j])) for j in np.where(fast)[0]]
    f = out["fast"]; out = sub(out, ~fast) if clean else out; out["fast"] = f; return out
def pm2(RAW, S, **kw):
    P = F.pm_sample(RAW, **kw); k = ~near(P["ra"], P["dec"], S["ra"], S["dec"], 2.0)[0]; Q = sub(P, k); Q["shared"] = int((~k).sum()); return Q
gb = lambda S: np.degrees(np.arcsin((F._ICRS2GAL @ S["ni"].T)[2]))
def samples(RAW, **kw): S = rv2(RAW, **kw); w = {k: v for k, v in kw.items() if k in ("win", "sgr")}; return S, pm2(RAW, S, **w)

def positions():
    D = load_dr(); keep = np.zeros(len(D["v"]), bool)
    for d in (D["d"], D["dpaper"]): g = F.geometry(D["ra"], D["dec"], d); keep |= (g["r"] >= 76) & (g["r"] < 126) & (np.abs(g["bsgr"]) >= 14.9) & ~F.near_sats(g["ni"])
    for a, d in zip(D["ra"][keep], D["dec"][keep]): print(f"{a:.6f} {d:.6f}")
def known():
    say = F.Out(); R = dict(lane="FHS2", part="known answers"); ch = F.prior(); RAW = F.load_all(); RV, PM = F.rv_sample(RAW), F.pm_sample(RAW); G = json.load(open(os.path.join(ONE, "fhs1_stars.json")))["models"]; ok = True; d = []
    for m in ("B_canonical", "B_alt"): d.append(F.one_fit(RV, PM, F.table(m), ch)["f"] - G[m]["fit"]["f"])
    k = max(map(abs, d)) < 2e-3; ok &= k; R["KA1"] = d; say(f"KA1 FHS1's lists through this program: raw f differs by {d[0]:+.4f} / {d[1]:+.4f} -> {'PASS' if k else 'FAIL'}")
    A = load_dr(True); k = np.array(["draco_1" in s for s in A["system"]]); w = 1 / (A["ev"][k] ** 2 + 81.0); v = float(np.sum(w * A["v"][k]) / w.sum()); dm = float(np.median(A["d"][k])); z = abs(v + 291) <= 3 and 74 <= dm <= 82; ok &= z
    R["KA2"] = dict(n=int(k.sum()), v=v, err=float(w.sum() ** -0.5), d=dm, d_paper=float(np.median(A["dpaper"][k]))); say(f"KA2 Draco in DESI's list: {k.sum()} stars, mean speed {v:.1f} +- {w.sum() ** -0.5:.1f} km/s (known -291), median distance {dm:.1f} kpc by rule 1 (the paper's column {R['KA2']['d_paper']:.1f}) -> {'PASS' if z else 'FAIL'}")
    d = []
    for q, v0 in KNOWN.items():
        k = np.array([f"'{q}'" in t for t in A["system"]]); w = 1 / (A["ev"][k] ** 2 + 64.0); d.append((q, int(k.sum()), float(np.sum(w * A["v"][k]) / w.sum() - v0), float(w.sum() ** -0.5)))
    x = np.array([t[2:] for t in d]); w = x[:, 1] ** -2; mu, er = float(np.sum(w * x[:, 0]) / w.sum()), float(w.sum() ** -0.5); k = abs(mu) <= 3 * er; ok &= k; R["KA3_scale"] = dict(systems=d, mean=mu, err=er); say(f"KA3 (A1) DESI's speed scale against {len(d)} systems of known speed ({sum(t[1] for t in d)} stars): {mu:+.1f} +- {er:.1f} km/s -> {'PASS' if k else 'FAIL'}")
    from scipy.stats import chi2
    for nme, shift in (("RL", KECK), ("BHB", 0.0)):
        L = RAW[nme]; m, i = near(A["ra"], A["dec"], L["ra"], L["dec"], 2.0); n = F.icrs_basis(A["ra"][m], A["dec"][m])[0] @ F.RM.T; x = L["v"][i[m]] + (n @ F.VSUN if L["helio"] else 0.0) - (A["v"][m] + n @ F.VSUN); e = np.hypot(A["ev"][m], L["ev"][i[m]]); w = e ** -2; mu, er = float(np.sum(w * x) / w.sum()), float(w.sum() ** -0.5); c2 = float(np.sum(w * (x - mu) ** 2)); pr = float(chi2.sf(c2, m.sum() - 1)); z = pr > 0.01 and abs(mu + shift) <= 3 * er
        if nme == "RL": ok &= z
        R["KA3_" + nme] = dict(n=int(m.sum()), mean=mu, err=er, chi2=c2, p=pr); say(f"KA3 {nme} minus DESI RR Lyrae, {m.sum()} stars in both, any distance: {mu:+.1f} +- {er:.1f} km/s, chi2 {c2:.1f} for {m.sum() - 1} (probability {pr:.2f})" + (f"; as frozen this fails (more than 3 errors from zero); with A1's shift of {shift:+.0f} -> {'PASS' if z else 'FAIL'}" if nme == "RL" else " (not graded)"))
    R["ok"] = bool(ok); say(f"known answers: {'PASS' if ok else 'FAIL'}"); save(R, say, "fhs2_known")
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
def mocks(ftrue, n, seed):
    t0 = time.time(); RAW = lists(); RV, PM = samples(RAW); _, sc = F.prior(); T = F.table("B_canonical"); rng = np.random.default_rng(seed); rows = []; tr = dict(F.TRUTH, f=ftrue)
    for i in range(n):
        A = F.Fit(F.mock(RV, T, tr, rng), F.mock(PM, T, tr, rng), T, tr["chi"] + sc * rng.standard_normal(), sc); x, v = A.best(starts=((ftrue, 0.3), (0.9, -0.5))); p = F.par(A, x); _, vt, _g = A.prof("f", ftrue, x); rows.append([p["f"], p["beta"], p["Ux"], p["Uy"], p["Uz"], v, vt - v])
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True); json.dump(dict(f_true=ftrue, seed=seed, n_rv=len(RV["r"]), n_pm=len(PM["r"]), cols=["f", "beta", "Ux", "Uy", "Uz", "nll", "dnll_at_truth"], rows=rows), open(os.path.join(HERE, "runs", f"mocks_{ftrue:.2f}_{seed}.json"), "w"))
    a = np.array(rows); print(f"mocks f {ftrue} seed {seed}: {n} fits, mean f {a[:, 0].mean():.4f}, scatter {a[:, 0].std(ddof=1):.4f}, truth inside {np.mean(a[:, 6] <= 0.5):.2f}; {time.time() - t0:.0f} s")
def read_mocks():
    D = {}
    for fn in sorted(glob.glob(os.path.join(HERE, "runs", "mocks_*.json"))): d = json.load(open(fn)); D.setdefault(round(d["f_true"], 2), []).extend(d["rows"])
    return {k: np.array(v) for k, v in D.items()}
def grade(model):
    t0 = time.time(); RAW = lists(); ch = F.prior(); RV, PM = samples(RAW); T = F.table(model); ft = "canonical" if model in ("H", "N") else model[2:]; a = read_mocks()[1.0]; bias, sm = float(a[:, 0].mean()), float(a[:, 0].std(ddof=1)); ok = abs(bias - 1) <= 0.05; wd = lambda f, s: F.word(f, s) if ok else "NO VERDICT"
    def full(A, B, floor):
        r = F.one_fit(A, B, T, ch, prof=True); lo, hi = (F.one_fit(A, B, F.table(model, q), ch)["f"] for q in (3.9, 4.9)); st = max(r["f_stat"], floor); sa = 0.5 * abs(hi - lo) / bias; f, sf = r["f"] / bias, math.hypot(st, sa); sr = r["f"] * math.sqrt(float(F.sr2(T, r["beta"], math.log(90.0)))); V = F.vc(model, 90.0)
        return dict(fit=r, f39=lo, f49=hi, f=f, s_stat=st, s_alpha=sa, s_f=sf, z=(f - 1) / sf, word=wd(f, sf), n_rv=len(A["r"]), n_pm=len(B["r"]), sigma_r_90=sr, sigma_t_90=sr * math.sqrt(1 - r["beta"]), V_model_90=V, V_90=f * V, V_90_err=sf * V, M_90=(f * V) ** 2 * 90 / F.G_AST, M_90_err=2 * sf / f * (f * V) ** 2 * 90 / F.G_AST, M_model_90=V * V * 90 / F.G_AST)
    R = dict(full(RV, PM, sm), model=model, bias=bias, mock_scatter=sm); n0, w0, sf = R["fit"], R["word"], R["s_f"]; hr, hp = gb(RV) > 0, gb(PM) > 0; R["north"], R["south"] = full(sub(RV, hr), sub(PM, hp), 0.0), full(sub(RV, ~hr), sub(PM, ~hp), 0.0)
    d = R["south"]["f"] - R["north"]["f"]; e = math.hypot(R["north"]["s_stat"], R["south"]["s_stat"]); R["split"] = dict(d=d, err=e, z=d / e, split=bool(abs(d) > 2 * e))
    if model in ("B_canonical", "B_alt"):
        V = {}; put = lambda k, r, **q: V.__setitem__(k, dict(f=r["f"] / bias, beta=r["beta"], word=wd(r["f"] / bias, sf), **q)); one = lambda T_=T, fix=None, **kw: F.one_fit(*samples(RAW, **kw), T_, ch, fix=fix)
        put("v1 error scale 1", one(fix=dict(chi=1.0))); put("v2 no contamination parts", one(fix=dict(eq=0.0, eb=0.0))); r, k = F.clipped(RV, PM, T, ch); put("v3 radial speeds clipped at 3 sigma", r, dropped=k); put("v4 Sagittarius band 20 deg", one(sgr=20.0)); put("v5 no Rule 6", one(F.table("law_" + ft))); put("v6 counts steepen to r^-7.5 beyond 103 kpc", one(F.table(model, F.ALPHA, (103.0, 7.5))))
        put("v7 without the BHB", one(order=("KG", "DR", "RL"))); put("v8 without the K giants", one(order=("BHB", "DR", "RL"))); put("v9 without any RR Lyrae radial speed", one(order=("BHB", "KG"))); put("v10 window 80 to 100 kpc", one(win=(80.0, 100.0))); put("v11 PS1 stars only", F.one_fit(RV, pm2(RAW, RV, ps1only=True), T, ch)); put("v12a distances of PM x 1.05", F.one_fit(RV, pm2(RAW, RV, dscale=1.05), T, ch)); put("v12b distances of PM x 0.95", F.one_fit(RV, pm2(RAW, RV, dscale=0.95), T, ch))
        put("v13 Keck frame +20 km/s", one(rl_shift=20.0)); put("v13 Keck frame -20 km/s", one(rl_shift=-20.0)); put("v14 without DESI's RR Lyrae", one(order=("BHB", "KG", "RL"))); put("v15 DESI's with a PS1 score > 0.9 only", one(dr=lambda D: D["ps"])); put("v16 DESI's with v0_std > 25 km/s out", one(dr=lambda D: D["std"] <= 25)); put("v17 Keck before DESI", one(order=("BHB", "KG", "RL", "DR"))); put("v18 the paper's own distances", one(paper_d=True)); put("v19 no DR4 motion for radial-speed stars but BHB", one(motions=False)); put("v20 Keck shift +24 km/s", one(keck=24.0)); put("v20 Keck shift +64 km/s", one(keck=64.0)); put("v21 without the Keck list", one(order=("BHB", "KG", "DR"))); put("v22 no Keck shift", one(keck=0.0)); put("v23 (added after the blind repeat) without the K giant 2.9 errors above the escape speed", one(nfast=2.5))
        R["variants"] = V; R["fragile"] = sorted(k for k, q in V.items() if q["word"] != w0); C = {}
        for nme, s, e, rr in F.PUB: r = F.one_fit(RV, PM, T, ch, con=(s, e, rr)); C[nme] = dict(f=r["f"] / bias, beta=r["beta"], word=wd(r["f"] / bias, sf))
        R["published"] = C; R["contested"] = sorted(k for k, q in C.items() if q["word"] != w0)
    R["seconds"] = time.time() - t0; json.dump(R, open(os.path.join(HERE, "runs", f"stars_{model}.json"), "w"), indent=1, default=float); print(f"{model}: written, {R['seconds']:.0f} s")
def stars():
    say = F.Out(); G = {m: json.load(open(os.path.join(HERE, "runs", f"stars_{m}.json"))) for m in F.MODELS}; MK = read_mocks(); RAW = lists(); RV, PM = samples(RAW); a = MK[1.0]; cov = float(np.mean(a[:, 6] <= 0.5)); k4 = abs(a[:, 0].mean() - 1) <= 0.05 and 0.55 <= cov <= 0.80; b = float(a[:, 0].mean()); X = {}
    say(f"FHS2. Radial speeds of {len(RV['r'])} stars (" + ", ".join(f"{q} {np.sum(RV['name'] == q)}" for q in ("BHB", "KG", "DR", "RL")) + f"; {int(np.all(np.isfinite(RV['pm']), 1).sum())} with DR4 motions; {RV['ndup']} repeats), median r {np.median(RV['r']):.1f} kpc, {np.sum(gb(RV) > 0)} north. Keck stars in no catalogue left out: {RAW['n_unconfirmed']} of the whole list"); say("  too fast to be at their listed distance, left out: " + ("; ".join(f"{n} at {r:.2f} {d:+.2f}, {s:.0f} +- {e:.0f} km/s" for n, r, d, s, e in RV["fast"]) or "none"))
    say(f"Proper motions of {len(PM['r'])} further RR Lyrae ({PM['shared']} taken out because they have a radial speed), median r {np.median(PM['r']):.1f} kpc"); say(f"KA4 mocks: {len(a)} at f = 1, mean f {b:.4f}, scatter {a[:, 0].std(ddof=1):.4f}, truth inside the 68 per cent interval {cov:.2f} -> {'PASS' if k4 else 'FAIL'}")
    for q in ("BHB", "KG", "DR", "RL"): k = RV["name"] == q; mu, s, e = F.disp1(RV["v"][k], RV["ev"][k] ** 2); X[q] = (mu, s, e, int(k.sum())); say(f"  plain spread of radial speeds, {q}: {s:.1f} +- {e:.1f} km/s about {mu:+.1f} ({k.sum()} stars)")
    for ft in F.FOOT:
        R = G["B_" + ft]; n = R["fit"]; w = R["word"] if k4 else "NO VERDICT"; R["final"] = w + (" FRAGILE" if R["fragile"] else "") + (" CONTESTED" if R["contested"] else "") + (" SPLIT" if R["split"]["split"] else ""); pw = {f"{q:.2f}": [float(np.mean([F.word(x / b, R["s_f"]) != "PASSES" for x in MK[q][:, 0]])), float(np.mean([F.word(x / b, R["s_f"]).startswith("FAILS") for x in MK[q][:, 0]]))] for q in sorted(MK) if q != 1.0}; R["power"] = pw
        say(f"\n[{ft}] {R['final']}: f = {R['f']:.3f} +- {R['s_f']:.3f} (stars {R['s_stat']:.3f}, counts {R['s_alpha']:.3f}), z = {R['z']:+.2f}; circular speed at 90 kpc {R['V_90']:.0f} +- {R['V_90_err']:.0f} km/s against form B's {R['V_model_90']:.1f}; mass inside 90 kpc {R['M_90'] / 1e11:.2f} +- {R['M_90_err'] / 1e11:.2f}e11 against {R['M_model_90'] / 1e11:.2f}e11")
        say(f"  beta {n['beta']:.2f}, sigma_r {R['sigma_r_90']:.1f}, sigma_t {R['sigma_t_90']:.1f} km/s at 90 kpc; drift ({n['Ux']:+.0f}, {n['Uy']:+.0f}, {n['Uz']:+.0f}), radial {n['vr0']:+.0f}, rotation {n['vphi']:+.0f}; error scale {n['chi']:.3f}; still {n['eq']:.3f}, broad {n['eb']:.3f}; raw f {n['f']:.3f} -{n['f_lo']:.3f} +{n['f_hi']:.3f}; at slopes 3.9 / 4.9 {R['f39']:.3f} / {R['f49']:.3f}")
        for h in ("north", "south"): q = R[h]; say(f"  {h} alone ({q['n_rv']} + {q['n_pm']} stars): {q['word']}, f {q['f']:.3f} +- {q['s_f']:.3f} (z {q['z']:+.2f}; stars {q['s_stat']:.3f}), beta {q['fit']['beta']:+.2f}, speed at 90 kpc {q['V_90']:.0f} +- {q['V_90_err']:.0f} km/s")
        q = R["split"]; say(f"  south minus north {q['d']:+.3f} +- {q['err']:.3f} (z {q['z']:+.1f}) -> {'SPLIT' if q['split'] else 'no split'}")
        for k, q in R["variants"].items(): say(f"  {k:50s} f {q['f']:.3f} beta {q['beta']:+.2f} {q['word']}" + (f" ({q['dropped']} dropped)" if "dropped" in q else ""))
        for k, q in R["published"].items(): say(f"  radial speeds from {k:30s} f {q['f']:.3f} beta {q['beta']:+.2f} {q['word']}")
        say(f"  FRAGILE through: {', '.join(R['fragile']) or 'nothing'}; CONTESTED by: {', '.join(R['contested']) or 'nothing'}"); say("  power, share of mocks that leave PASSES (that reach FAILS): " + "; ".join(f"true f {q}: {v[0]:.2f} ({v[1]:.2f})" for q, v in pw.items()))
    for m in ("H", "N"): R = G[m]; say(f"\n[{m}, not graded] f = {R['f']:.3f} +- {R['s_f']:.3f}, z = {R['z']:+.2f} (the rule would say {R['word']}); north {R['north']['f']:.3f} +- {R['north']['s_f']:.3f}, south {R['south']['f']:.3f} +- {R['south']['s_f']:.3f}; needs {R['V_model_90']:.1f} km/s at 90 kpc")
    save(dict(lane="FHS2", KA4=bool(k4), coverage=cov, spreads=X, models=G), say, "fhs2_stars")
def mutate():
    say = F.Out(); RAW = lists(); ch = F.prior(); RV, PM = samples(RAW); T = F.table("B_canonical"); G = json.load(open(os.path.join(HERE, "fhs2_stars.json")))["models"]["B_canonical"]; b, sf, f0, v0 = G["bias"], G["s_f"], G["f"], G["fit"]["nll"]; R = {}
    def swap(S): S = dict(S); S["pm"] = S["pm"][:, [1, 0, 3, 2, 4]]; return F.derive(S)
    fl = RV["name"] == "DR"; vs = RV["n"] @ F.VSUN; m4 = dict(RV, v=np.where(fl, -(RV["v"] - vs) + vs, RV["v"]))
    for k, r in (("M1 the Sun's motion with its sign flipped", F.one_fit(F.derive(dict(RV), -1.0), F.derive(dict(PM), -1.0), T, ch)), ("M2 the two proper-motion components swapped", F.one_fit(swap(RV), swap(PM), T, ch)), ("M4 DESI's RR Lyrae speeds with their sign flipped", F.one_fit(m4, PM, T, ch)), ("M3 no sideways motion at all, radial speeds only (printed only)", F.one_fit(RV, None, T, ch, fix=dict(beta=1.0, chi=ch[0], eq=0.0, eb=0.0)))):
        f = r["f"] / b; dl = v0 - r["nll"]; bite = abs(f - f0) > sf or (k.startswith("M4") and dl < -5); R[k] = dict(f=f, shift=(f - f0) / sf, dlnL=dl, bites=bool(bite)); say(f"{k}: f {f:.3f} against {f0:.3f}, moved by {(f - f0) / sf:+.1f} errors, ln L {dl:+.1f} -> {'BITES' if bite else 'does not bite'}")
    save(R, say, "fhs2_MUTATE")
if __name__ == "__main__":
    np.seterr(all="ignore"); m = sys.argv[1]
    if m == "positions": positions()
    elif m == "known": known()
    elif m == "mocks": mocks(float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif m == "grade": grade(sys.argv[2])
    elif m == "stars": stars()
    elif m == "mutate": mutate()
