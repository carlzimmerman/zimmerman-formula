#!/usr/bin/env python3
"""WRB1: resolved HI kinematics with KINEMATIC inclinations -- are UDG-like galaxies slower than normal dwarfs matched in
M_b and R / r_M?  Criteria FROZEN in FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt) before this script ran.

    python3 wrb1.py            -> wrb1.out, wrb1.json, wrb1_tableA.csv, wrb1_tableB.csv
    python3 wrb1.py --mutate   -> wrb1_MUTATE.out / .json (kernel nu = 1)

Law code COPIED from UDP1 (closure_2026_11_19/UDP1_udg_population_host_field/udp1.py: gl, A0, constants; SPARC row
treatment as CDT1).  Inputs (public, untracked): _external_data/wrb1/ (WALLABY PDR2 kinematic models + source catalogue
from CASDA TAP; SGA-2020.fits).  Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings never pooled.
Cold dark energy is a gravitating field component, never a particle."""
import os, sys, json, math, csv
import numpy as np
from scipy import stats
from scipy.special import ellipk, ellipe, i0, i1, k0, k1

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
EXT = os.path.join(REPO, "_external_data", "wrb1"); DATA = os.path.join(REPO, "real_research", "data")
MUT = "--mutate" in sys.argv
TAG = "wrb1_MUTATE" if MUT else "wrb1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ UDP1 (copied): constants and kernel
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
PC = KPC / 1e3
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0_MOND = 1.2e-10
FOOTS = ("canonical", "alt")
def gl(gN):
    gN = np.asarray(gN, float)
    if MUT: return gN
    return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
def g_law(gN, a0): return gl(np.asarray(gN) / a0) * a0
C_KMS = 299792.458
ARCS_KPC = math.pi / 180 / 3600 * 1e3   # kpc per arcsec per Mpc

# ------------------------------------------------------------------ thin-disc solver (ring decomposition, exact ring field)
def ring_field(R, a, m):
    """inward radial field (SI) at in-plane radius R of rings radius a (arrays), mass m (kg)."""
    k2 = 4 * a * R / (R + a) ** 2
    return G * m / (math.pi * R) * (ellipk(k2) / (R + a) + ellipe(k2) / (R - a))
def thin_disc_g(Rk, sigma_fun, rmax_k, nper=400):
    """g_N (SI) at radii Rk (kpc) for surface density sigma_fun(r_kpc) in Msun / pc^2, zero beyond rmax_k."""
    out = []
    for R in np.atleast_1d(Rk):
        h = R / nper; n = int(math.ceil(rmax_k / h)) + 1
        r = (np.arange(n) + 0.5) * h
        S = sigma_fun(r) * MSUN / PC ** 2
        m = S * 2 * math.pi * (r * KPC) * (h * KPC)
        out.append(float(np.sum(ring_field(R * KPC, r * KPC, m))))
    return np.array(out)
def freeman_g(Rk, Mstar, Rd):
    y = Rk / (2 * Rd); S0 = Mstar * MSUN / (2 * math.pi * (Rd * KPC) ** 2)
    V2 = 4 * math.pi * G * S0 * Rd * KPC * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y))
    return V2 / (Rk * KPC)
def expdisc_sigma(Mstar, Rd):
    S0 = Mstar / (2 * math.pi * (Rd * 1e3) ** 2)
    return lambda r: S0 * np.exp(-r / Rd)

# KA1
_Rt = np.array([0.2, 0.5, 1, 2, 3, 4, 6.0]) * 2.0
_ka1 = float(np.max(np.abs(thin_disc_g(_Rt, expdisc_sigma(1e9, 2.0), 40.0) / freeman_g(_Rt, 1e9, 2.0) - 1)))

# ------------------------------------------------------------------ Set A inputs
def lst(s): return np.array([float(x) for x in s.split(",")]) if s else np.array([])
KIN = list(csv.DictReader(open(os.path.join(EXT, "AS102.wallaby_pdr2_kinematic_models_v01.csv"))))
KIN = list({k["name"]: k for k in KIN}.values())   # A2.1: one model per name, the last row
SRC = {}
for r in csv.DictReader(open(os.path.join(EXT, "AS102.wallaby_pdr2_sourcecatalogue_v01.csv"))): SRC.setdefault(r["name"], []).append(r)
def src_row(k):
    rows = SRC[k["name"]]; tr = k["team_release"].replace(" ", "")
    for r in rows:
        if r["team_release"].replace(" ", "") == tr: return r
    return rows[0]
from astropy.io import fits
_h = fits.open(os.path.join(EXT, "sga", "SGA-2020.fits"), memmap=True)
EL = _h["ELLIPSE"].data; TR = _h["TRACTOR"].data
sra = np.asarray(EL["RA"], float); sdec = np.asarray(EL["DEC"], float)
def sga_match(ra, dec):
    m = np.abs(sdec - dec) < 0.02
    ix = np.where(m)[0]
    if len(ix) == 0: return None
    d = np.degrees(np.arccos(np.clip(np.sin(np.radians(dec)) * np.sin(np.radians(sdec[ix])) + np.cos(np.radians(dec)) *
                                     np.cos(np.radians(sdec[ix])) * np.cos(np.radians(sra[ix] - ra)), -1, 1))) * 3600
    j = int(np.argmin(d))
    return int(ix[j]) if d[j] <= 30.0 else None
def phot_sga(j, tractor):
    ebv = float(TR["EBV"][j])
    e = dict(gm=float(EL["G_COG_PARAMS_MTOT"][j]), rm=float(EL["R_COG_PARAMS_MTOT"][j]), re=float(EL["R_SMA50"][j]), ba=float(EL["BA"][j]))
    if tractor or not (e["gm"] > 0 and e["rm"] > 0 and e["re"] > 0 and e["ba"] > 0):
        fg, fr = float(TR["FLUX_G"][j]), float(TR["FLUX_R"][j]); tg, tr_ = float(TR["MW_TRANSMISSION_G"][j]), float(TR["MW_TRANSMISSION_R"][j])
        if not (fg > 0 and fr > 0 and float(TR["SHAPE_R"][j]) > 0): return None
        e1, e2 = float(TR["SHAPE_E1"][j]), float(TR["SHAPE_E2"][j]); ee = math.hypot(e1, e2)
        return dict(g0=22.5 - 2.5 * math.log10(fg / tg), r0=22.5 - 2.5 * math.log10(fr / tr_), re=float(TR["SHAPE_R"][j]),
                    ba=(1 - ee) / (1 + ee), src="tractor")
    return dict(g0=e["gm"] - 3.214 * ebv, r0=e["rm"] - 2.165 * ebv, re=e["re"], ba=e["ba"], src="ellipse")

# A1.1: Legacy Surveys DR10 south Tractor counterparts (fetch_ls10.py) where SGA has none
LS = {}
_lsf = os.path.join(EXT, "ls10", "ls10_counterparts.csv")
if os.path.exists(_lsf):
    for t in csv.DictReader(open(_lsf)):
        try: sp = float(t["sep_arcsec"])
        except ValueError: continue
        if sp > 15 or t["TYPE"].strip() not in ("EXP", "SER", "DEV", "REX"): continue
        fg, fr = float(t["FLUX_G"]), float(t["FLUX_R"])
        if not (fg > 0 and fr > 0 and float(t["SHAPE_R"]) > 0): continue
        if t["wname"] not in LS or fr > LS[t["wname"]]["fr"]:
            e1, e2 = float(t["SHAPE_E1"]), float(t["SHAPE_E2"]); ee = math.hypot(e1, e2)
            LS[t["wname"]] = dict(fr=fr, g0=22.5 - 2.5 * math.log10(fg / float(t["MW_TRANSMISSION_G"])),
                                  r0=22.5 - 2.5 * math.log10(fr / float(t["MW_TRANSMISSION_R"])), re=float(t["SHAPE_R"]),
                                  ba=(1 - ee) / (1 + ee), src="ls10")
def phot(b, tractor):
    if b["sga"] is not None: return phot_sga(b["sga"], tractor)
    return LS.get(b["name"])

BASE = []
for k in KIN:
    s = src_row(k); D = float(s["dist_h"])
    if not (D > 0): continue
    j = sga_match(float(k["ra_model"]), float(k["dec_model"]))
    BASE.append(dict(name=k["name"], D=D, logMHI=float(s["log_m_hi"]), vsys=float(k["vsys_model"]), inc=float(k["inc_model"]),
                     einc=float(k["e_inc_model"]), q=int(float(k["qflag_model"])), rad=lst(k["rad"]), v=lst(k["vrot_model"]),
                     ev=lst(k["e_vrot_model"]), rsd=lst(k["rad_sd"]), sd=lst(k["sd_fo_model"]), sga=j))

def build_A(foot_a0s, ml=0.0, tractor=False, inc_shift=None, outer="last3", qmax=0, czmin=0.0, sgaonly=False):
    rows = []
    for b in BASE:
        if (sgaonly and b["sga"] is None) or b["q"] > qmax or b["vsys"] < czmin: continue
        ph = phot(b, tractor)
        if ph is None: continue
        D = b["D"]; Rec = ph["re"] * math.sqrt(ph["ba"]) * D * ARCS_KPC
        gr = min(max(ph["g0"] - ph["r0"], -0.1), 1.0)
        Mr = ph["r0"] - 5 * math.log10(D * 1e5)
        Ms = 10 ** (1.097 * gr - 0.306 - 0.093 + ml) * 10 ** (-0.4 * (Mr - 4.65))
        Mb = Ms + 1.33 * 10 ** b["logMHI"]
        rec_as = ph["re"] * math.sqrt(ph["ba"])
        mu0 = ph["g0"] + 2.5 * math.log10(2 * math.pi * rec_as ** 2) + 10 * math.log10(1 + b["vsys"] / C_KMS) - 1.124
        rows.append(dict(name=b["name"], D=D, Rec=Rec, Ms=Ms, Mb=Mb, logMb=math.log10(Mb), mu0=mu0, inc=b["inc"], einc=b["einc"],
                         q=b["q"], phot=ph["src"], gr=gr, _b=b))
    return rows

def classify_A(rows, sizemass=None):
    for r in rows:
        if sizemass is not None:
            r["cls"] = "U" if (r["Rec"] >= 1.5 and math.log10(r["Rec"]) - (sizemass[0] + sizemass[1] * math.log10(r["Ms"])) >= 0.25) else \
                       ("C" if (r["mu0"] < 23.5 and r["logMb"] <= 10.3) else "-")
        else:
            r["cls"] = "U" if (r["Rec"] >= 1.5 and r["mu0"] >= 24.0) else ("C" if (r["mu0"] < 23.5 and r["logMb"] <= 10.3) else "-")
    return rows

def kin_A(rows, a0s, inc_shift=None, outer="last3"):
    """adds D[model] and x per footing; inclination cut 30-85 applied to the (possibly shifted) inclination."""
    out = []
    for r in rows:
        if r["cls"] == "-": continue
        b = r["_b"]; inc = r["inc"] if inc_shift is None else inc_shift(r)
        if not (30.0 <= r["inc"] <= 85.0): continue
        inc = min(max(inc, 5.0), 89.0)
        rk = b["rad"] * r["D"] * ARCS_KPC; v = b["v"] * math.sin(math.radians(r["inc"])) / math.sin(math.radians(inc))
        ok = (rk > 0) & (v > 0)
        rk, v = rk[ok], v[ok]
        if len(rk) < 3: continue
        sel = np.arange(len(rk))[-3:] if outer == "last3" else np.where(rk >= 0.5 * rk.max())[0]
        Ro = rk[sel]; Vo = v[sel]
        rsd = b["rsd"] * r["D"] * ARCS_KPC
        sdfac = 1.33 * math.cos(math.radians(inc)) / math.cos(math.radians(r["inc"]))
        sd = b["sd"] * sdfac
        def sig_gas(x, rsd=rsd, sd=sd):
            return np.where(x <= rsd.max(), np.interp(x, rsd, sd), 0.0)
        Rd = r["Rec"] / 1.678
        gs = thin_disc_g(Ro, expdisc_sigma(r["Ms"], Rd), 15 * Rd + 2 * Ro.max())
        gg = thin_disc_g(Ro, sig_gas, rsd.max())
        gN = gs + gg
        if np.any(gN <= 0): continue
        gobs = (Vo * 1e3) ** 2 / (Ro * KPC)
        Mgas_prof = float(np.sum(sig_gas((np.arange(4000) + 0.5) * rsd.max() / 4000) * 2 * math.pi * ((np.arange(4000) + 0.5) * rsd.max() / 4000 * 1e3) * (rsd.max() / 4000 * 1e3)))
        rec = dict(name=r["name"], cls=r["cls"], logMb=r["logMb"], logMs=math.log10(r["Ms"]), Rec=r["Rec"], mu0=r["mu0"], inc=inc,
                   inc0=r["inc"], einc=r["einc"], D=r["D"], phot=r["phot"], n=len(rk), Rout=float(Ro.mean()),
                   gas_prof_over_MHI133=Mgas_prof / (1.33 * 10 ** b["logMHI"]))
        for f, a0 in a0s.items():
            rM = math.sqrt(G * r["Mb"] * MSUN / a0) / KPC
            rec[f"x_{f}"] = rec["Rout"] / rM
            rec[f"D_{f}"] = float(np.mean(np.log10(gobs / g_law(gN, a0))))
        rec["D_N"] = float(np.mean(np.log10(gobs / gN)))
        rec["D_M"] = float(np.mean(np.log10(gobs / (gl(gN / A0_MOND) * A0_MOND))))
        rM12 = math.sqrt(G * r["Mb"] * MSUN / A0_MOND) / KPC; rec["x_M"] = rec["Rout"] / rM12
        out.append(rec)
    return out

# ------------------------------------------------------------------ Set B: SPARC
SPM = {}
for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) < 19: continue
    try:
        SPM[p[0]] = dict(D=float(p[2]), inc=float(p[5]), einc=float(p[6]), L36=float(p[7]), Reff=float(p[9]), Rdisk=float(p[11]),
                         SBdisk=float(p[12]), MHI=float(p[13]), Q=int(p[17]))
    except ValueError:
        continue
def build_B(ml=0.0, outer="last3", uthr=20.0, cthr=40.0):
    out = []
    for nm, s in sorted(SPM.items()):
        if s["Q"] >= 3 or s["inc"] < 30: continue
        fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(fn): continue
        a = np.loadtxt(fn, comments="#")
        if a.ndim < 2 or len(a) < 3: continue
        Ms = 0.5 * s["L36"] * 1e9 * 10 ** ml; Mb = Ms + 1.33 * s["MHI"] * 1e9
        S0 = 0.5 * s["SBdisk"] * 10 ** ml
        cls = "U" if (s["Reff"] >= 1.5 and S0 <= uthr) else ("C" if (S0 >= cthr and math.log10(Mb) <= 10.3) else "-")   # A1.2
        if cls == "-": continue
        sel = a[-3:] if outer == "last3" else a[a[:, 0] >= 0.5 * a[:, 0].max()]
        R = sel[:, 0] * KPC; Vo = sel[:, 1] * 1e3
        gN = np.maximum(((sel[:, 3] * 1e3) * np.abs(sel[:, 3] * 1e3) + 0.5 * 10 ** ml * (sel[:, 4] * 1e3) ** 2 + 0.7 * 10 ** ml * (sel[:, 5] * 1e3) ** 2) / R, 1e-16)
        gobs = Vo ** 2 / R
        rec = dict(name=nm, cls=cls, logMb=math.log10(Mb), Reff=s["Reff"], S0=S0, inc=s["inc"], einc=s["einc"], Rout=float(np.mean(R)) / KPC)
        for f, a0 in A0.items():
            rec[f"x_{f}"] = rec["Rout"] / (math.sqrt(G * Mb * MSUN / a0) / KPC)
            rec[f"D_{f}"] = float(np.mean(np.log10(gobs / g_law(gN, a0))))
        rec["D_N"] = float(np.mean(np.log10(gobs / gN)))
        rec["D_M"] = float(np.mean(np.log10(gobs / (gl(gN / A0_MOND) * A0_MOND)))); rec["x_M"] = rec["Rout"] / (math.sqrt(G * Mb * MSUN / A0_MOND) / KPC)
        out.append(rec)
    return out

# ------------------------------------------------------------------ matching statistic
def match_delta(U, C, dkey, xkey):
    ds = []
    for u in U:
        m = [c[dkey] for c in C if abs(c["logMb"] - u["logMb"]) <= 0.3 and abs(math.log10(c[xkey] / u[xkey])) <= 0.15]
        if m: ds.append(u[dkey] - float(np.median(m)))
    return (float(np.median(ds)) if ds else float("nan")), len(ds)
def grade(rows, dkey, xkey, nb=4000, seed=11):
    U = [r for r in rows if r["cls"] == "U"]; C = [r for r in rows if r["cls"] == "C"]
    d, nm = match_delta(U, C, dkey, xkey)
    rng = np.random.default_rng(seed); bs = []
    if nm:
        for _ in range(nb):
            Ub = [U[i] for i in rng.integers(0, len(U), len(U))]; Cb = [C[i] for i in rng.integers(0, len(C), len(C))]
            v, n = match_delta(Ub, Cb, dkey, xkey)
            if n: bs.append(v)
    ci = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))] if bs else [float("nan")] * 2
    if nm < 8: w = "NO VERDICT (POWER)"
    elif d <= -0.20 and ci[1] < -0.10: w = "UDG-LIKE LOW REPLICATES"
    elif ci[0] > -0.30 and ci[1] >= -0.10: w = "NO DIFFERENCE AT FIXED M_b, R/r_M"
    else: w = "NO VERDICT"
    return dict(delta=d, ci95=ci, n_matched=nm, nU=len(U), nC=len(C), word=w,
                medU=float(np.median([u[dkey] for u in U])) if U else float("nan"), medC=float(np.median([c[dkey] for c in C])) if C else float("nan"))
def footword(rows):
    g = {f: grade(rows, f"D_{f}", f"x_{f}") for f in FOOTS}
    a, b = g["canonical"]["word"], g["alt"]["word"]
    return (a if a == b else f"NO VERDICT (FOOTING): {a} / {b}"), g

def spearman_perm(x, y, nperm=10000, seed=7):
    x = np.asarray(x); y = np.asarray(y)
    if len(x) < 5: return dict(rho=float("nan"), p=float("nan"), n=int(len(x)))
    rho = stats.spearmanr(x, y).correlation; rng = np.random.default_rng(seed)
    cnt = sum(abs(stats.spearmanr(rng.permutation(x), y).correlation) >= abs(rho) - 1e-12 for _ in range(nperm))
    return dict(rho=float(rho), p=float((cnt + 1) / (nperm + 1)), n=int(len(x)), theil=float(stats.theilslopes(y, x)[0]))

# ------------------------------------------------------------------ run Set A
P(f"WRB1: resolved HI kinematics, kinematic inclinations; UDG-like vs normal dwarfs matched in M_b and R/r_M. TEST lane. "
  f"Criteria FROZEN (FROZEN_CRITERIA.md) + AMENDMENT_A1.md + AMENDMENT_A2.md (post hoc). Adopts nothing. kappa = 1/2 FITTED; not theory closed.{'  MUTATION: nu = 1' if MUT else ''}")
P(f"KA1 thin-disc solver vs Freeman exponential disc, max |ratio - 1| over 0.2-6 R_d: {_ka1:.2e} -> {'PASS' if _ka1 < 0.01 else 'FAIL'}")
nk = len(KIN); nsga = sum(b["sga"] is not None for b in BASE)
P(f"Set A: {nk} WALLABY PDR2 kinematic models; {len(BASE)} with dist_h; {nsga} with an SGA counterpart within 30 arcsec; "
  f"{sum(b['sga'] is None and b['name'] in LS for b in BASE)} more with a DR10 Tractor counterpart (A1.1)")

def runA(**kw):
    sm = kw.pop("sizemass", False); inc_mode = kw.pop("inc_mode", None)
    ml = kw.get("ml", 0.0); tractor = kw.get("tractor", False); qmax = kw.get("qmax", 0); czmin = kw.get("czmin", 0.0); outer = kw.get("outer", "last3")
    so = kw.get("sgaonly", False)
    rows = build_A(A0, ml=ml, tractor=tractor, qmax=qmax, czmin=czmin, sgaonly=so)
    if sm:
        base = classify_A(build_A(A0, ml=ml, tractor=tractor, qmax=qmax, czmin=czmin, sgaonly=so))
        cs = [r for r in base if r["cls"] == "C"]
        t = stats.theilslopes([math.log10(r["Rec"]) for r in cs], [math.log10(r["Ms"]) for r in cs])
        classify_A(rows, sizemass=(t[1], t[0]))
    else:
        classify_A(rows)
    sh = None
    if inc_mode == "plus": sh = lambda r: r["inc"] + r["einc"]
    elif inc_mode == "minus": sh = lambda r: r["inc"] - r["einc"]
    elif inc_mode == "Uplus": sh = lambda r: r["inc"] + r["einc"] if r["cls"] == "U" else r["inc"] - r["einc"]
    elif inc_mode == "Uminus": sh = lambda r: r["inc"] - r["einc"] if r["cls"] == "U" else r["inc"] + r["einc"]
    return kin_A(rows, A0, inc_shift=sh, outer=outer)

A = runA()
wA, gA = footword(A)
P("\n===== Set A (WALLABY PDR2 + SGA), primary =====")
for f in FOOTS:
    g = gA[f]
    P(f"  [{f}] UDG-like {g['nU']} (matched {g['n_matched']}), controls {g['nC']}; medians D: UDG-like {g['medU']:+.3f}, controls {g['medC']:+.3f}; "
      f"Delta {g['delta']:+.3f} dex in g [{g['ci95'][0]:+.3f}, {g['ci95'][1]:+.3f}] (= {g['delta'] / 2:+.3f} dex in V) -> {g['word']}")
tw = {}
for lab, dk, xk in (("Newton", "D_N", "x_canonical"), ("MOND 1.2e-10", "D_M", "x_M")):
    t = grade(A, dk, xk); tw[lab] = t
    P(f"  twin {lab}: medians UDG-like {t['medU']:+.3f}, controls {t['medC']:+.3f}; Delta {t['delta']:+.3f} [{t['ci95'][0]:+.3f}, {t['ci95'][1]:+.3f}] (n {t['n_matched']})")
P(f"  Set A word: {wA}")
U = [r for r in A if r["cls"] == "U"]; C = [r for r in A if r["cls"] == "C"]
P(f"  UDG-like: log M_b median {np.median([u['logMb'] for u in U]):.2f}, R_e,c median {np.median([u['Rec'] for u in U]):.2f} kpc, "
  f"x median {np.median([u['x_canonical'] for u in U]):.2f}; controls: log M_b {np.median([c['logMb'] for c in C]):.2f}, x {np.median([c['x_canonical'] for c in C]):.2f}")
P(f"  gas profile mass / (1.33 M_HI): median {np.median([r['gas_prof_over_MHI133'] for r in A]):.2f}")
incA = {}
for lab, S in (("UDG-like", U), ("controls", C)):
    incA[lab] = spearman_perm([r["inc"] for r in S], [r["D_canonical"] for r in S])
    q = incA[lab]
    P(f"  residual vs kinematic inclination, {lab}: Spearman rho {q['rho']:+.3f} (p {q['p']:.3f}, n {q['n']}), Theil slope {q.get('theil', float('nan')):+.4f} dex / deg")

BR = {}
P("\n  FRAGILE brackets (Set A):")
for lab, kw in (("i + e", dict(inc_mode="plus")), ("i - e", dict(inc_mode="minus")), ("UDG i + e, ctrl i - e", dict(inc_mode="Uplus")),
                ("UDG i - e, ctrl i + e", dict(inc_mode="Uminus")), ("M/L + 0.2", dict(ml=0.2)), ("M/L - 0.2", dict(ml=-0.2)),
                ("qflag <= 1", dict(qmax=1)), ("Tractor photometry", dict(tractor=True)), ("cz > 2000", dict(czmin=2000.0)),
                ("size at mass", dict(sizemass=True)), ("outer R >= 0.5 R_last", dict(outer="half")), ("SGA-matched only (frozen photometry)", dict(sgaonly=True))):
    rr = runA(**kw); w, g = footword(rr); BR[lab] = dict(word=w, can=g["canonical"], alt=g["alt"])
    P(f"    {lab:24s} can Delta {g['canonical']['delta']:+.3f} [{g['canonical']['ci95'][0]:+.3f}, {g['canonical']['ci95'][1]:+.3f}] n {g['canonical']['n_matched']:3d}/{g['canonical']['nU']:3d}; "
      f"alt {g['alt']['delta']:+.3f} -> {w}")
# A2.2: size-at-mass bracket's UDG-like set, reported
SM = runA(sizemass=True); USM = [r for r in SM if r["cls"] == "U"]
P(f"  A2.2 size-at-mass UDG-like set (n {len(USM)}):")
for u in sorted(USM, key=lambda r: r["D_canonical"]):
    P(f"    {u['name']} {u['phot']:7s} log M_b {u['logMb']:.2f} R_e,c {u['Rec']:.2f} kpc mu0 {u['mu0']:.2f} i {u['inc']:.1f}+-{u['einc']:.1f} "
      f"x {u['x_canonical']:.2f} D_can {u['D_canonical']:+.3f} D_N {u['D_N']:+.3f}")
incSM = spearman_perm([r["inc"] for r in USM], [r["D_canonical"] for r in USM])
P(f"    residual vs kinematic inclination: rho {incSM['rho']:+.3f} (p {incSM['p']:.3f}, n {incSM['n']}), Theil {incSM.get('theil', float('nan')):+.4f} dex/deg")
for lab, dk, xk in (("Newton", "D_N", "x_canonical"), ("MOND 1.2e-10", "D_M", "x_M")):
    t = grade(SM, dk, xk); P(f"    twin {lab}: Delta {t['delta']:+.3f} [{t['ci95'][0]:+.3f}, {t['ci95'][1]:+.3f}] (n {t['n_matched']})")
fragA = [k for k, v in BR.items() if v["word"] != wA]
wordA = wA + (" (FRAGILE: " + ", ".join(fragA) + ")" if fragA else "")
P(f"  Set A word with FRAGILE rule: {wordA}")

# ------------------------------------------------------------------ Set B
B = build_B()
wB, gB_ = footword(B)
P("\n===== Set B (SPARC, own inclinations and mass models), replication =====")
for f in FOOTS:
    g = gB_[f]
    P(f"  [{f}] UDG-like {g['nU']} (matched {g['n_matched']}), controls {g['nC']}; medians UDG-like {g['medU']:+.3f}, controls {g['medC']:+.3f}; "
      f"Delta {g['delta']:+.3f} [{g['ci95'][0]:+.3f}, {g['ci95'][1]:+.3f}] -> {g['word']}")
twB = {}
for lab, dk, xk in (("Newton", "D_N", "x_canonical"), ("MOND 1.2e-10", "D_M", "x_M")):
    t = grade(B, dk, xk); twB[lab] = t
    P(f"  twin {lab}: Delta {t['delta']:+.3f} [{t['ci95'][0]:+.3f}, {t['ci95'][1]:+.3f}] (n {t['n_matched']})")
UB = [r for r in B if r["cls"] == "U"]
P("  SPARC UDG-like: " + ", ".join(f"{u['name']} ({u['D_canonical']:+.2f}, i {u['inc']:.0f})" for u in UB))
incB = spearman_perm([r["inc"] for r in UB], [r["D_canonical"] for r in UB])
P(f"  residual vs inclination, SPARC UDG-like: rho {incB['rho']:+.3f} (p {incB['p']:.3f}, n {incB['n']})")
BRB = {}
for lab, kw in (("M/L + 0.2", dict(ml=0.2)), ("M/L - 0.2", dict(ml=-0.2)), ("outer R >= 0.5 R_last", dict(outer="half")), ("UDG-like <= 30, control >= 60", dict(uthr=30.0, cthr=60.0))):
    w, g = footword(build_B(**kw)); BRB[lab] = dict(word=w, can=g["canonical"])
    P(f"    {lab:24s} can Delta {g['canonical']['delta']:+.3f} [{g['canonical']['ci95'][0]:+.3f}, {g['canonical']['ci95'][1]:+.3f}] n {g['canonical']['n_matched']} -> {w}")
fragB = [k for k, v in BRB.items() if v["word"] != wB]
wordB = wB + (" (FRAGILE: " + ", ".join(fragB) + ")" if fragB else "")
P(f"  Set B word with FRAGILE rule: {wordB}")

# KA3: SPARC rows vs UDP1 table
KA = {"KA1 thin disc vs Freeman": (_ka1, 0.01)}
if not MUT:
    UT = {t["name"]: t for t in csv.DictReader(open(os.path.join(CL, "UDP1_udg_population_host_field", "udp1_table.csv")))}
    ka3 = max(max(abs(r["D_canonical"] - float(UT[r["name"]]["D_B_can"])), abs(r["D_alt"] - float(UT[r["name"]]["D_B_alt"]))) for r in B if r["name"] in UT)
    KA["KA3 Set B form-B D vs UDP1 table (dex)"] = (ka3, 1e-3)
else:
    ka2 = max(abs(r[f"D_{f}"] - r["D_N"]) for r in A + B for f in FOOTS)
    KA["KA2 MUTATE: form-B D equals Newton D (dex)"] = (ka2, 1e-9)

powA = gA["canonical"]["n_matched"] >= 8 and gA["alt"]["n_matched"] >= 8
powB = gB_["canonical"]["n_matched"] >= 8 and gB_["alt"]["n_matched"] >= 8
if powA and powB and wA != wB: LANE = f"NO VERDICT (SETS DISAGREE): A {wordA} / B {wordB}"
elif powA: LANE = wordA
elif powB: LANE = wordB + " (SPARC only)"
else: LANE = "NO VERDICT (POWER)"
P("\nKnown answers:")
for k, (v, t) in KA.items(): P(f"  [{'PASS' if v <= t else 'FAIL'}] {k}: {v:.2e} (line {t})")
P(f"\nLANE WORD: {LANE}")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
if not MUT:
    for fn, rows in (("wrb1_tableA.csv", A), ("wrb1_tableB.csv", B)):
        ks = [k for k in rows[0] if not k.startswith("_")]
        with open(os.path.join(HERE, fn), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=ks, extrasaction="ignore"); w.writeheader()
            for r in rows: w.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k in ks})
json.dump(dict(lane="WRB1", date="2026-11-19", setA=gA, setA_word=wordA, setA_brackets=BR, setA_twins=tw, setA_inc=incA, sizemass_inc=incSM, sizemass_members=[{k: v for k, v in u.items() if not k.startswith("_")} for u in USM],
               setB=gB_, setB_word=wordB, setB_brackets=BRB, setB_twins=twB, setB_inc=incB, lane_word=LANE,
               KA={k: dict(value=v, line=t) for k, (v, t) in KA.items()},
               note="Adopts nothing. kappa = 1/2 FITTED; not theory closed."), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
