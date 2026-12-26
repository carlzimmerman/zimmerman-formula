"""SMD1 store: small discs no gas-share lane has read, one line per disc at its last measured ring: masses, sizes, tilt, distances, and what the law asks for there. Speeds go to a file of their own.
nice python3 -W ignore -B smd1_store.py -> smd1_discs.csv (no speeds), _external_data/smd1/speeds.csv      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, csv, math, json; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); X = os.path.join(REPO, "_external_data", "smd1"); up = lambda *a: os.path.join(REPO, *a); sys.argv = sys.argv[:1]
for d in (up("closure_2026_12_24", "DGT1_disc_geometry_under_the_full_equation"), up("closure_2026_12_22", "GSH1_gas_share_of_equal_discs")): sys.path.insert(0, d)
import numpy as np, dgt1 as DG, gsh1; P = gsh1.P; L10 = np.log10
J = json.load(open(up("closure_2026_12_22", "APF1_apertif_fresh_outer_speeds", "apf1_light.json"))); num = lambda s: np.array([float(x) for x in s.strip("[] ").split(",") if x.strip()])
def wallaby():
    E = os.path.join(REPO, "..", "_external_data", "wallaby_dr2"); K = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_kinematic_catalogue.csv")))}; S = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_source_catalogue.csv")))}; o = []
    for g in csv.DictReader(open(os.path.join(H, "smd1_light.csv"))):
        n = g["name"]; k, s = K[n], S[n]
        if g["out"] or not g["fr"]: continue
        D = float(s["dist_h"]); kpc = D * 1e3 / 206264.8; lm = float(s["log_m_hi_corr"] or "nan"); lm = lm if lm == lm else float(s["log_m_hi"]); ms = math.log10(.5 * 10 ** (J["fr"]["c0"] + J["fr"]["c1"] * (float(g["gr"]) - .6)) * float(g["fr"]) * D * D); r = num(k["Rad"]) * kpc; V = num(k["Vrot_model"]); eV = np.hypot(num(k["e_Vrot_model"]), num(k["e_Vrot_model_inc"])); hr, hs = num(k["Rad_SD"]) * kpc, num(k["SD_FO_model"]); q = np.isfinite(hs) & np.isfinite(hr)
        o.append(dict(set="W", name=n, D=D, eD=.16, inc=float(k["Inc_model"]), ei=max(float(k["e_Inc_model"]), 4.), log_ms=ms, e_ms=.15, log_mg=lm + math.log10(1.33), Rd=J["size"]["k"] * float(g["a50"]) * kpc, r=r[-1], V=V[-1], eV=max(eV[-1], .05 * V[-1], 3.3), rings=len(r), beam=30 * kpc, prof=(hr[q], np.maximum(hs[q], 0) * 1.33e6), ba=float(g["ba"]), in_=(r[:-1], V[:-1]), note=s["team_release"]))
    return o
def old():
    o = []
    for r in csv.DictReader(open(os.path.join(X, "old_discs.csv"))): q = {k: float(r[k]) for k in ("D", "eD", "inc", "ei", "log_ms", "e_ms", "log_mg", "Rd", "r", "V", "eV")}; o.append(dict(q, set=r["set"], name=r["name"], rings=0, beam=0., prof=None, ba=float("nan"), note=r["note"]))
    return o
def dress(g, F, ds=0., dg=0.):
    """squared speeds the stars and the gas ask for at the last ring, and the full equation's step from the simple form"""
    Ms, Mg = 10 ** (g["log_ms"] + ds), 10 ** (g["log_mg"] + dg); r = g["r"]; hR, p, sg = DG.hydrogen(max(Mg, 1e6) / 1.33); rr = np.arange(.02, 1.0001, .02) * max(r, 6 * g["Rd"], 4 * hR)
    st = float(P.exp_v2(np.array([r]), Ms, g["Rd"])[0]); hr, hs = g["prof"] if g["prof"] is not None else (rr, 1.33 * sg(rr)); gs, m = P.disc_v2(np.array([r]), hr, hs, .1); gs = float(gs[0]) * (10 ** dg if g["prof"] is not None else 1.); sh = []
    for f in ("canonical", "alt"):
        if F is None: sh.append(0.); continue
        u = DG.G / DG.A0[f]; ss, sG = (DG.cell_mean(F, lambda t, q=q: q(t * r)) * u for q in (lambda x: Ms / (2 * math.pi * g["Rd"] ** 2) * np.exp(-x / g["Rd"]), lambda x: 1.33 * sg(x))); y = np.maximum(F.newton(DG.layer(F, ss + sG, .05 / r))[4][:, 0], 1e-12); rho = DG.layer(F, ss, g["Rd"] / 8 / r) + DG.layer(F, sG, .2 / r); q = np.maximum(F.qumond(rho, DG.EPS)[4][:, 0], 1e-12); sh.append(float(np.interp(1., F.r, .5 * L10(q / (y * DG.nu(y, 0.))))))
    return st, gs, sh
if __name__ == "__main__":
    F = DG.Field(out=50., dr=.03, dz=.006, qr=1.1, qz=1.12, nr=50, nz=5); G = wallaby() + old(); W = csv.writer(open(os.path.join(H, "smd1_discs.csv"), "w")); U = csv.writer(open(os.path.join(X, "speeds.csv"), "w")); W.writerow("set name log_m log_ms e_ms log_mg log_gas_over_stars D eD inc ei Rd r_last rings beam v2_stars v2_gas shape_canonical shape_alt image_ba note".split()); U.writerow(["name", "V", "eV"])
    for g in G:
        st, gs, sh = dress(g, F); m = math.log10(10 ** g["log_ms"] + 10 ** g["log_mg"]); W.writerow([g["set"], g["name"]] + ["%.4g" % v if abs(v) < 1e5 else "%.5g" % v for v in (m, g["log_ms"], g["e_ms"], g["log_mg"], g["log_mg"] - g["log_ms"], g["D"], g["eD"], g["inc"], g["ei"], g["Rd"], g["r"], g["rings"], g["beam"], st, gs, *sh, g["ba"])] + [g["note"]]); U.writerow([g["name"], g["V"], g["eV"]])
    print(len(G), "discs; per set", {s: sum(g["set"] == s for g in G) for s in "WSLKTA"})
