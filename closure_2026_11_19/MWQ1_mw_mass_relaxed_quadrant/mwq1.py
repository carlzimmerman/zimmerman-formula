#!/usr/bin/env python3
"""
MWQ1: the framework's Milky Way + LMC line against the relaxed-quadrant M_vr mass inside 60 kpc
(Beraldo e Silva et al., arXiv:2611.21732, Table 1, DESI-MWS DR1 BHBs, octants 7 & 8 = l > 0, b > 0).
Criteria: FROZEN_CRITERIA.md (sha256 cded8d1e..., frozen before any number of this lane).
Framework line and baryon model: closure_2026_11_12/RAW1_halo_stars_direct/raw1_model.py, loaded read-only,
with MWM1's recipe (closure_2026_11_14/MWM1_desi_dr2_mw_mass/mwm1.py, function M_line) copied exactly.
Usage: python3 -I -B mwq1.py <raw1_model.py> <mwq1_published_numbers.csv> <paper.html> <MWS_BHB.fits or NONE> <outdir> [MUTATE]
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
"""
import sys, os, csv, json, math, hashlib, importlib.util
import numpy as np

MODEL, PUB, HTML, FITS, OUTD = sys.argv[1:6]
MUT = len(sys.argv) > 6 and sys.argv[6] == "MUTATE"
OUT = open(os.path.join(OUTD, "mwq1_MUTATE.out" if MUT else "mwq1.out"), "w")
def say(s=""):
    print(s); OUT.write(s + "\n")
def sec(t): say("=" * 100); say(t); say("=" * 100)

A0STD = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt")
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
R_LMC = 50.0
MBL = 3.2e9            # LMC baryons (LMC1 / RFX1), Msun
MEFF = (1.6e10, 2.5e10, 4.0e10)
HTML_SHA = "0c420af141e18c7a5118951a5a826f28c074387e08b83b2429ad10826cac4795"
RNG_SEED = 20261119

spec = importlib.util.spec_from_file_location("raw1_model", MODEL); RM = importlib.util.module_from_spec(spec)
spec.loader.exec_module(RM)
AMULT = {f: A0STD[f] / RM.A0[f] for f in FOOT}

# ------------------------------------------------------------------ enclosed fractions (Monte Carlo, fixed seed)
_FR = {}
def frac(kind, scale, r, n=400000):
    key = (kind, scale, float(r))
    if key not in _FR:
        rng = np.random.default_rng(RNG_SEED)
        u = rng.uniform(1e-12, 1 - 1e-12, n)
        if kind == "plummer": s = scale / np.sqrt(u ** (-2.0 / 3.0) - 1.0)
        else: q = np.sqrt(u); s = scale * q / (1.0 - q)          # Hernquist
        mu = rng.uniform(-1, 1, n)
        d2 = R_LMC ** 2 + s ** 2 + 2 * R_LMC * s * mu
        _FR[key] = float(np.mean(d2 < r * r))
    return _FR[key]

# ------------------------------------------------------------------ model lines (1e11 Msun)
def Mb_MW(r, case="FW_census", foot="canonical"):
    """MW enclosed baryons in kg (MWM1 recipe)."""
    st, gs = RM._tab()
    Ms = np.interp(np.log(r), np.log(RM.RTAB), st); Mg = np.interp(np.log(r), np.log(RM.RTAB), gs)
    if case == "FW_rc": Ms = Ms * RM.MSTAR_RC[foot] / RM.MSTAR_CENSUS
    return Ms + Mg

def M_FW(r, foot, case="FW_census", bscale=1.0, lmc_b=MBL, lmc_scale=1.0, hot=False, meff=None, a0m=None, mult=1.0):
    """framework dynamical mass inside r. lmc_b: LMC baryons added before nu (L-B). meff: linear add (L-E) instead."""
    r = float(r)
    Mb = bscale * Mb_MW(r, case, foot)
    if meff is None: Mb = Mb + bscale * lmc_scale * lmc_b * frac("plummer", 2.0, r) * MSUN
    if hot: Mb = Mb + 4.3e10 * (r / 250.0) ** 1.5 * MSUN
    gb = G * Mb / (r * KPC) ** 2
    a0 = RM.A0[foot] * (AMULT[foot] if a0m is None else a0m)
    M = float(RM.nu_fw(gb / a0)) * Mb / MSUN / 1e11
    if meff is not None: M += meff * frac("plummer", 5.0, r) / 1e11
    return mult * M

def M_N(r, lmc_b=MBL):
    return (Mb_MW(r) / MSUN + lmc_b * frac("plummer", 2.0, r)) / 1e11

RHO0, RS = 0.00854e9, 19.6   # McMillan 2017 NFW, Msun/kpc^3, kpc
def M_nfw(r): x = r / RS; return 4 * math.pi * RHO0 * RS ** 3 * (math.log(1 + x) - x / (1 + x))
LCDM_LMC = {1.0e11: 10.4, 1.5e11: 15.0, 2.0e11: 20.0}
def M_LCDM(r, mlmc=1.5e11):
    return (Mb_MW(r) / MSUN + M_nfw(r) + mlmc * frac("hernquist", LCDM_LMC[mlmc], r)) / 1e11

def alpha_of(f, r1=50.0, r2=60.0):
    return 1.0 - (math.log(f(r2)) - math.log(f(r1))) / math.log(r2 / r1)

# ------------------------------------------------------------------ published numbers
PN = list(csv.DictReader(open(PUB)))
def row(oct_, sgr, alpha):
    for x in PN:
        if x["quantity"] == "Mvr_lt60" and x["octants"] == oct_ and x["sgr"] == sgr and float(x["alpha"]) == alpha: return x
    return None
P05 = row("7&8", "excl", 0.5); P10 = row("7&8", "excl", 1.0)
GAM, BET = float(P05["gamma"]), float(P05["beta"])

# ------------------------------------------------------------------ K factor
def K_b(am, ap, gam=GAM):
    rr = np.linspace(50, 60, 20001); p = rr ** (2.0 - gam)
    return float(np.trapz(p * (rr / 60) ** am, rr) / np.trapz(p * (rr / 60) ** ap, rr))
STARS = None
def K_a(am, ap):
    vr2, r = STARS
    return float(np.sum(vr2 * (r / 60) ** am) / np.sum(vr2 * (r / 60) ** ap))
def rescale(M, am, ap, route="b"):
    K = K_a(am, ap) if (route == "a" and STARS is not None) else K_b(am, ap)
    return M * (am + GAM - 2 * BET) / (ap + GAM - 2 * BET) * K

# ------------------------------------------------------------------ known answers
sec("Known answers (stop before any word if one fails)")
ok_all = True
def ka(name, ok, detail):
    global ok_all; ok_all &= bool(ok); say(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
hsha = hashlib.sha256(open(HTML, "rb").read()).hexdigest()
ka("KA0 paper html sha256", hsha == HTML_SHA, hsha[:16] + "...")
for foot, want in (("canonical", 4.353), ("alt", 4.751)):
    got = M_FW(60, foot, lmc_b=0.0)
    ka(f"KA1 MWM1 census line 60 kpc {foot}", abs(got - want) <= 2e-3, f"{got:.4f} vs {want}")
ka("KA1 MWM1 Newton 60 kpc", abs(M_N(60, 0.0) - 0.666) <= 2e-3, f"{M_N(60, 0.0):.4f} vs 0.666")
g60 = float(RM.g_model(60, "FW_census", "canonical")); Msi = g60 * (60 * KPC) ** 2 / G / MSUN
ka("KA2 SI M = g r^2 / G at 60 kpc", abs(Msi / float(RM.M_of_g(g60, 60)) - 1) < 1e-9, f"{Msi:.6e} vs {float(RM.M_of_g(g60, 60)):.6e}")
vc = math.sqrt(G * 7.49e11 * MSUN / (60 * KPC)) / 1e3
say(f"  [info] published 7.49e11 Msun inside 60 kpc -> v_c = {vc:.1f} km/s")
rr = np.linspace(1e-6, 60, 600001); num = float(np.trapz(4 * math.pi * rr ** 2 * RHO0 / ((rr / RS) * (1 + rr / RS) ** 2), rr))
ka("KA3 NFW M(<60) analytic vs numeric", abs(num / M_nfw(60) - 1) < 1e-4, f"{M_nfw(60):.5e} vs {num:.5e}")
f200, f20, fpt = frac("plummer", 2.0, 200), frac("plummer", 2.0, 20), frac("plummer", 0.1, 50)
ka("KA4 MC fractions", abs(f200 - 1) < 1e-3 and f20 < 1e-3 and abs(fpt - 0.5) < 0.05, f"f(200) {f200:.5f}, f(20) {f20:.5f}, point f(50) {fpt:.4f}")
# KA5 synthetic estimator test
rng = np.random.default_rng(5); n = 200000; gS, bS, aS = 3.5, 0.1, 0.5
rs_ = np.linspace(50, 60, 100001); cdf = np.cumsum(rs_ ** (2 - gS)); cdf /= cdf[-1]
rS = np.interp(rng.uniform(0, 1, n), cdf, rs_)
M60true = 5.0e11; Mr = M60true * (rS / 60) ** (1 - aS)
sig2 = G * Mr * MSUN / (rS * KPC) / (aS + gS - 2 * bS)                 # m^2/s^2
vrS = rng.normal(0, np.sqrt(sig2))
Mest = (aS + gS - 2 * bS) * (60 * KPC) ** (1 - aS) * np.mean(vrS ** 2 * (rS * KPC) ** aS) / G / MSUN
ka("KA5 M_vr synthetic power-law recovery", abs(Mest / M60true - 1) < 0.03, f"{Mest:.4e} vs {M60true:.1e} ({Mest / M60true - 1:+.4f})")
if not ok_all:
    say("A KNOWN ANSWER FAILED: stopping before any word."); sys.exit(2)

# ------------------------------------------------------------------ optional re-run on the VAC (sec. 9)
sec("Optional re-run on the public DESI DR1 MWS BHB VAC (sec. 9; never graded on its own)")
RERUN = {}
if FITS != "NONE" and os.path.exists(FITS):
    from astropy.io import fits
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential
    h = fits.open(FITS, memmap=False); rv, fm, ga = h["RVTAB"].data, h["FIBERMAP"].data, h["GAIA"].data
    surv = np.char.strip(np.asarray(rv["SURVEY"]).astype(str)); prog = np.char.strip(np.asarray(rv["PROGRAM"]).astype(str))
    sel = (surv == "main") & (prog == "bright") & (np.asarray(rv["RVS_WARN"]) == 0) & np.isfinite(np.asarray(ga["PMRA"], float)) \
          & np.isfinite(np.asarray(ga["PMDEC"], float)) & (np.asarray(fm["DIST"], float) > 0) & np.isfinite(np.asarray(rv["VRAD"], float))
    say(f"  stars with SURVEY main, PROGRAM bright, RVS_WARN 0, Gaia PM, distance: {int(sel.sum())} (paper: 4,161)")
    i = np.where(sel)[0]
    gc = Galactocentric(galcen_distance=8.122 * u.kpc, z_sun=20.8 * u.pc, galcen_v_sun=CartesianDifferential([12.9, 245.6, 7.78] * u.km / u.s))
    c = SkyCoord(ra=np.asarray(rv["TARGET_RA"], float)[i] * u.deg, dec=np.asarray(rv["TARGET_DEC"], float)[i] * u.deg,
                 distance=np.asarray(fm["DIST"], float)[i] * u.kpc, pm_ra_cosdec=np.asarray(ga["PMRA"], float)[i] * u.mas / u.yr,
                 pm_dec=np.asarray(ga["PMDEC"], float)[i] * u.mas / u.yr, radial_velocity=np.asarray(rv["VRAD"], float)[i] * u.km / u.s, frame="icrs")
    g = c.transform_to(gc); gal = c.galactic
    x = np.vstack([g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)]).T
    v = np.vstack([g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s)]).T
    r = np.linalg.norm(x, axis=1); vr = np.sum(x * v, axis=1) / r
    l = gal.l.wrap_at(180 * u.deg).deg; b = gal.b.deg
    shell = (r >= 50) & (r <= 60); q78 = shell & (l > 0) & (b > 0)
    say(f"  50 <= r <= 60 kpc: {int(shell.sum())} (paper all-octants, Sgr incl.: 245); l > 0, b > 0: {int(q78.sum())} (paper 7&8 Sgr incl.: 53)")
    STARS = (vr[q78] ** 2, r[q78])
    P78i = row("7&8", "incl", 0.5); P78i1 = row("7&8", "incl", 1.0)
    for (lab, mask, prow) in (("7&8 Sgr incl. (no Sgr cut; Hernitschek tracks not on disk)", q78, (P78i, P78i1)), ("all octants Sgr incl.", shell, (row("All", "incl", 0.5), row("All", "incl", 1.0)))):
        gam, bet = float(prow[0]["gamma"]), float(prow[0]["beta"])
        for pr in prow:
            al = float(pr["alpha"])
            M = (al + gam - 2 * bet) * (60 * KPC) ** (1 - al) * np.mean((vr[mask] * 1e3) ** 2 * (r[mask] * KPC) ** al) / G / MSUN / 1e11
            lo, hi = float(pr["M_1e11"]) - float(pr["M_err_minus"]), float(pr["M_1e11"]) + float(pr["M_err_plus"])
            wd = "REPRODUCED" if lo <= M <= hi else "NOT REPRODUCED"
            say(f"  {lab}, alpha {al}: N {int(mask.sum())}, rms v_r {math.sqrt(np.mean(vr[mask] ** 2)):.1f} km/s, M_vr = {M:.3f} (published gamma {gam}, beta {bet}) vs paper {pr['M_1e11']} [{lo:.2f}, {hi:.2f}] -> {wd}")
            RERUN[f"{lab}|{al}"] = dict(N=int(mask.sum()), M=M, paper=float(pr["M_1e11"]), word=wd)
    say(f"  K route (a) uses the {int(q78.sum())} l>0, b>0 stars (Sgr-included proxy for the 44-star Sgr-excluded set).")
else:
    say("  not run")

# ------------------------------------------------------------------ grading
def word_of(z): return "PASS" if abs(z) <= 2 else ("HIGH" if z > 2 else "LOW")
def grade(Mm, sM, Dval, dn, up):
    zraw = math.log10(Mm) - math.log10(Dval)
    sD = math.log10(1 + up / Dval) if zraw > 0 else -math.log10(1 - dn / Dval)
    s = math.sqrt(sD ** 2 + sM ** 2); z = zraw / s
    return dict(M=Mm, D=Dval, dex=zraw, sD=sD, sM=sM, sigma=s, z=z, word=word_of(z))
def half_log(fhi, flo): return 0.5 * abs(math.log10(fhi) - math.log10(flo))

def model_set(foot, case="FW_census", **kw):
    """returns callable M(r), its s_M at 60, alpha_m (55 or 60)."""
    f = lambda r: M_FW(r, foot, case=case, **kw)
    kwb = {k: v for k, v in kw.items() if k != "bscale"}
    sb = half_log(M_FW(60, foot, case=case, bscale=1.1, **kwb), M_FW(60, foot, case=case, bscale=0.9, **kwb))
    if kw.get("meff") is None:
        kwl = {k: v for k, v in kw.items() if k != "lmc_scale"}
        sl = half_log(M_FW(60, foot, case=case, lmc_scale=1.25, **kwl), M_FW(60, foot, case=case, lmc_scale=0.75, **kwl))
    else: sl = 0.0
    return f, math.sqrt(sb ** 2 + sl ** 2)

def grade_model(f, sM, ap_row=P05, route="a", alpha_at=55, native=True):
    am = alpha_of(f) if alpha_at == 55 else alpha_of(f, 57.5, 62.5)
    ap = float(ap_row["alpha"])
    D = float(ap_row["M_1e11"]); dn, up = float(ap_row["M_err_minus"]), float(ap_row["M_err_plus"])
    if native:
        Dn = rescale(D, am, ap, route); sc = Dn / D
        g = grade(f(60), sM, Dn, dn * sc, up * sc)
    else: g = grade(f(60), sM, D, dn, up)
    g["alpha_m"] = am; return g

ROUTE = "a" if STARS is not None else "b"
ALT_ROUTE = "b" if ROUTE == "a" else "a"
res = {"route_K": ROUTE, "rerun": RERUN}

sec("Context: model masses inside 60 kpc (1e11 Msun) and the LMC's share")
for foot in FOOT:
    m0, m1 = M_FW(60, foot, lmc_b=0.0), M_FW(60, foot)
    say(f"  FW census {foot}: MW only {m0:.4f}, + LMC baryons before nu {m1:.4f} (LMC adds {m1 - m0:.4f}; f_b(60) {frac('plummer', 2.0, 60):.4f}, f_b(50) {frac('plummer', 2.0, 50):.4f})")
    for me in MEFF: say(f"      L-E M_eff {me:.1e}: {M_FW(60, foot, meff=me):.4f} (f_e(60) {frac('plummer', 5.0, 60):.4f})")
say(f"  Newton baryons + LMC baryons: {M_N(60):.4f} (alpha {alpha_of(M_N):.3f})")
for ml in LCDM_LMC: say(f"  LCDM McMillan17 NFW + baryons + LMC {ml:.1e} (Hernquist a {LCDM_LMC[ml]}): {M_LCDM(60, ml):.4f}, LMC inside 60: {ml * frac('hernquist', LCDM_LMC[ml], 60) / 1e11:.4f}, alpha {alpha_of(lambda r: M_LCDM(r, ml)):.3f}")
say(f"  check of the alpha rescale against the paper's own two alphas (7&8 excl.): published 7.49/7.58 = {7.49 / 7.58:.4f}; "
    f"route b predicts {rescale(7.58, 0.5, 1.0, 'b') / 7.58:.4f}" + (f", route a {rescale(7.58, 0.5, 1.0, 'a') / 7.58:.4f}" if STARS is not None else ""))

MULT = 0.5 if MUT else 1.0
sec(f"Grades (data: Table 1, octants 7 & 8, Sgr excluded, M_vr(<60); K route {ROUTE}){'  [MUTATION MU1: framework x 0.5]' if MUT else ''}")
for case in ("FW_census", "FW_rc"):
    for foot in FOOT:
        f, sM = model_set(foot, case=case, mult=MULT)
        prim = grade_model(f, sM, P05, ROUTE)
        t1 = grade_model(f, sM, P05, native=False); t3 = grade_model(f, sM, P10, native=False)
        t3n = grade_model(f, sM, P10, ROUTE)
        brs = {}
        for me in MEFF:
            fe, sMe = model_set(foot, case=case, meff=me, mult=MULT); brs[f"B L-E {me:.1e}"] = grade_model(fe, sMe, P05, ROUTE)
        for ls in (0.75, 1.25):
            fl, _ = model_set(foot, case=case, lmc_scale=ls, mult=MULT); brs[f"B4 LMC baryons x{ls}"] = grade_model(fl, sM, P05, ROUTE)
        fh, sMh = model_set(foot, case=case, hot=True, mult=MULT); brs["B5 hot gas"] = grade_model(fh, sMh, P05, ROUTE)
        brs["B6 alpha at 60 kpc"] = grade_model(f, sM, P05, ROUTE, alpha_at=60)
        if STARS is not None: brs[f"B7 K route {ALT_ROUTE}"] = grade_model(f, sM, P05, ALT_ROUTE)
        pf = lambda g: g["word"] == "PASS"
        nv = [k for k, g in (("T1 as published (alpha 0.5)", t1), ("T3 alpha 1 as published", t3), ("T3n alpha 1 row rescaled", t3n)) if pf(g) != pf(prim)]
        fr = [k for k, g in brs.items() if pf(g) != pf(prim)]
        base = "PASSES" if pf(prim) else f"STILL FAILS [60 {prim['word']}]"
        W = ("NO VERDICT" if nv else base) + (", FRAGILE" if fr else "")
        say(f"\n  {case} {foot}: WORD = {W}")
        say(f"    primary: model {prim['M']:.4f}, alpha_m {prim['alpha_m']:.4f}, data at alpha_m {prim['D']:.4f} (from 7.49 at alpha 0.5), dex {prim['dex']:+.4f}, "
            f"s_D {prim['sD']:.4f}, s_M {prim['sM']:.4f}, z {prim['z']:+.3f} {prim['word']}")
        for k, g in (("T1 as published, alpha 0.5", t1), ("T3 as published, alpha 1", t3), ("T3n alpha-1 row rescaled", t3n)):
            say(f"    {k}: data {g['D']:.4f}, z {g['z']:+.3f} {g['word']}")
        for k, g in brs.items(): say(f"    {k}: model {g['M']:.4f}, alpha_m {g['alpha_m']:.4f}, data {g['D']:.4f}, z {g['z']:+.3f} {g['word']}")
        if nv: say(f"    NO VERDICT triggers: {nv}")
        if fr: say(f"    FRAGILE triggers: {fr}")
        # power: factor the line could be off before LOW / HIGH (at fixed alpha)
        say(f"    power: LOW needs the line below {10 ** (math.log10(prim['D']) - 2 * math.sqrt((-math.log10(1 - float(P05['M_err_minus']) / 7.49)) ** 2 + sM ** 2)):.3f}, "
            f"HIGH above {10 ** (math.log10(prim['D']) + 2 * math.sqrt(math.log10(1 + float(P05['M_err_plus']) / 7.49) ** 2 + sM ** 2)):.3f} (1e11 Msun, at this alpha)")
        res[f"{case}|{foot}"] = dict(word=W, primary=prim, T1=t1, T3=t3, T3n=t3n, brackets=brs, nv=nv, fragile=fr)

# Newton and LCDM
sec("Newton twin (baryons only, + LMC baryons) and LCDM / NFW reference (same rule)")
sN = half_log(M_N(60) * 1.1, M_N(60) * 0.9)
for lab, f, sM in [("Newton", M_N, sN)] + [(f"LCDM LMC {ml:.1e}", (lambda ml: (lambda r: M_LCDM(r, ml)))(ml), 0.0) for ml in LCDM_LMC]:
    prim = grade_model(f, sM, P05, ROUTE); t1 = grade_model(f, sM, P05, native=False); t3 = grade_model(f, sM, P10, native=False)
    say(f"  {lab}: model {prim['M']:.4f}, alpha_m {prim['alpha_m']:.3f}, data at alpha_m {prim['D']:.4f}, z {prim['z']:+.3f} {prim['word']} | "
        f"as published a0.5 z {t1['z']:+.3f} {t1['word']} | a1 z {t3['z']:+.3f} {t3['word']}")
    res[lab] = dict(primary=prim, T1=t1, T3=t3)

# MWM1 relief (sec. 6)
sec("MWM1 relief question (sec. 6)")
DM1, SM1 = 5.328, 0.060
for foot in FOOT:
    f, sM = model_set(foot)
    prim = res[f"FW_census|{foot}"]["primary"]
    for lab, lmc in (("framework LMC (L-B)", M_FW(60, foot) - M_FW(60, foot, lmc_b=0.0)), ("LCDM LMC 1.5e11 (reported)", 1.5e11 * frac("hernquist", 15.0, 60) / 1e11)):
        Mmw = prim["D"] - lmc
        dn = float(P05["M_err_minus"]) * prim["D"] / 7.49
        sD = -math.log10(1 - dn / prim["D"]) if math.log10(Mmw / DM1) < 0 else math.log10(1 + float(P05["M_err_plus"]) / 7.49)
        dl = math.log10(Mmw / DM1); sd = math.sqrt(sD ** 2 + SM1 ** 2)
        if dl < 0 and abs(dl) / sd >= 1 and prim["z"] >= -1: w = "RELIEVES"
        elif dl > 0 and dl / sd >= 1: w = "WORSENS"
        else: w = "NO POWER"
        say(f"  {foot}, {lab}: MW-only implied {Mmw:.3f} vs DESI DR2 NIMBLE D(60) {DM1}: Delta {dl:+.4f} dex, sigma {sd:.4f}, ratio {dl / sd:+.2f}; z here {prim['z']:+.2f} -> {w}")
        res[f"relief|{foot}|{lab}"] = dict(Mmw=Mmw, Delta=dl, sigma=sd, word=w)

# twins / mutations
sec("Twins and mutations")
for foot in FOOT:
    f, sM = model_set(foot); am = alpha_of(f)
    tw0 = grade(f(60), sM, f(60), float(P05["M_err_minus"]) * f(60) / 7.49, float(P05["M_err_plus"]) * f(60) / 7.49)
    say(f"  TW0 {foot}: z {tw0['z']:+.3f} {tw0['word']} (must PASS)")
    mu1 = grade_model(lambda r: 0.5 * f(r), sM, P05, ROUTE)
    say(f"  MU1 {foot} framework x 0.5: z {mu1['z']:+.3f} {mu1['word']} (must be LOW)")
    D3 = dict(P05); D3["M_1e11"] = str(3 * 7.49); D3["M_err_minus"] = str(3 * float(P05["M_err_minus"])); D3["M_err_plus"] = str(3 * float(P05["M_err_plus"]))
    mu2 = grade_model(f, sM, D3, ROUTE)
    say(f"  MU2 {foot} data x 3: z {mu2['z']:+.3f} {mu2['word']} (must be LOW)")
    res[f"twins|{foot}"] = dict(TW0=tw0["word"], MU1=mu1["word"], MU2=mu2["word"])
say(f"  Newton row word: {res['Newton']['primary']['word']} (must be LOW for the gate to have power)")

if not MUT:
    json.dump(res, open(os.path.join(OUTD, "mwq1_results.json"), "w"), indent=1, default=float)
say("\nkappa = 1/2 FITTED; not theory closed. Adopts nothing.")
