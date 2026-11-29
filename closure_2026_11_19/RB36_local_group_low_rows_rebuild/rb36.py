#!/usr/bin/env python3
"""RB36 (criteria FROZEN_CRITERIA.md, written before this script): frozen re-grade of NGC 147 and IC 1613 (scorecard row 36)
with one set of input rules (SFH Upsilon_V, rotation through the total LOS second moment, gas) applied to every Local Group row.

    OMP_NUM_THREADS=1 python3 -I rb36.py            -> rb36.out, rb36.json
    OMP_NUM_THREADS=1 python3 -I rb36.py --mutate   -> rb36_MUTATE.out, rb36_MUTATE.json

Code COPIED (not imported) from RB2 (closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py: X1's LVD loader and MC build, the law,
the tidal cut, boot_median, s_i) and CFG827 (campaign_fresh_gravity/CFG827_dwarf_age_sfh_ml/cfg827.py: SSP table, Weisz SFH
reader, ups_sfh). Only additions: per-row Upsilon_V, sigma and gas in the build. TEST lane; relabels nothing.
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import os, sys, json, math, csv, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "rb36_MUTATE" if MUT else "rb36"
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
LN10 = math.log(10.0)

# =============================================================================== RB2 / X1 (copied verbatim)
G, MSUN, PC = 6.67430e-11, 1.989e30, 3.0856775814913673e16
KPC = 1e3 * PC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
NMC = 2000
R12 = 4.0 / 3.0
UPS_PRIOR = 0.15
DATA = os.path.join(REPO, "real_research", "data")
CFG = os.path.join(REPO, "campaign_fresh_gravity")
RB2D = os.path.join(CL, "..", "closure_2026_11_09", "RB2_form_b_hosted_rows")
def fl(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except Exception:
        return None
def load_lvd():
    rows = []
    for fn, host in (("lvd_dwarf_mw.csv", "MW"), ("lvd_dwarf_m31.csv", "M31"), ("lvd_dwarf_local_field.csv", "field")):
        for r in csv.DictReader(open(os.path.join(DATA, "dsph", fn))):
            s = fl(r.get("vlos_sigma"))
            rh = fl(r.get("rhalf_sph_physical")) or fl(r.get("rhalf_physical"))
            ms = fl(r.get("mass_stellar")); mv = fl(r.get("M_V"))
            if not s or s <= 0 or not rh or rh <= 0:
                continue
            if ms is None and mv is not None:
                ms = 0.4 * (4.83 - mv) + 0.301
            if ms is None:
                continue
            rhe = fl(r.get("rhalf_sph_physical_em")) if fl(r.get("rhalf_sph_physical")) else fl(r.get("rhalf_physical_em"))
            rhp = fl(r.get("rhalf_sph_physical_ep")) if fl(r.get("rhalf_sph_physical")) else fl(r.get("rhalf_physical_ep"))
            rows.append(dict(name=r["name"], host=host, sigma=s, sem=fl(r.get("vlos_sigma_em")) or 0.1 * s,
                             sep=fl(r.get("vlos_sigma_ep")) or 0.1 * s, ul=bool(r.get("vlos_sigma_ul")),
                             rh=rh, rhem=rhe or 0.1 * rh, rhep=rhp or 0.1 * rh, logms=ms,
                             dmem=fl(r.get("distance_modulus_em")) or 0.1, dmep=fl(r.get("distance_modulus_ep")) or 0.1,
                             dhost=fl(r.get("distance_host")), dist=fl(r.get("distance")),
                             mv=mv, dm31=fl(r.get("distance_m31")), _raw=r))
    return rows
ALL = load_lvd()
ARR = list(csv.DictReader(open(os.path.join(CFG, "CFG257_ufd_kinematics_scoping", "arroyo_polonio2026_tableA1.csv"))))
arr_free = {r["lvd_name"]: float(r["sig_free"]) / float(r["sig_f0"]) for r in ARR}
arr_f07 = {r["lvd_name"]: float(r["sig_f07"]) / float(r["sig_f0"]) for r in ARR}
med_free = float(np.median(list(arr_free.values()))); med_f07 = float(np.median(list(arr_f07.values())))
GEH = {}
for r in csv.DictReader(open(os.path.join(CFG, "CFG257_ufd_kinematics_scoping", "geha_vs_lvd_match.csv"))):
    if r.get("geha_sigma_resolved") == "1" and fl(r.get("geha_sigma")):
        GEH[r["lvd_name"]] = (float(r["geha_sigma"]), fl(r.get("geha_e_sigma_ll")) or 0.1, fl(r.get("geha_e_sigma_ul")) or 0.1)
def split_normal(rng, c, em, ep, n):
    z = rng.standard_normal(n); return c + np.where(z < 0, z * em, z * ep)
def build(rows, a0, rng, ups=2.0, binmode="free", sig_src="lvd", drop_ul=False, mvrule=False, OV=None):
    """X1's build (copied). RB36 addition: OV[name] may set ups, (s, sem, sep), rh/logms/dist override and gas (Msun inside
    r_1/2 at the LVD distance). The random stream is unchanged by any override."""
    keep = [r for r in rows if not (drop_ul and r["ul"])]
    N = len(keep)
    lb = np.empty((N, NMC)); ly = np.empty((N, NMC)); la = np.empty((N, NMC)); lg = np.zeros((N, NMC))
    for i, r in enumerate(keep):
        o = (OV or {}).get(r["name"], {})
        s, sem, sep = o.get("sig", (r["sigma"], r["sem"], r["sep"]))
        if sig_src == "lower" and r["name"] in GEH:
            gs, gl_, gu = GEH[r["name"]]
            if gs < s: s, sem, sep = gs, gl_, gu
        b = 1.0
        ufd = (r["mv"] is not None and r["mv"] > -7.7)
        if binmode == "free": b = arr_free.get(r["name"], med_free if (ufd or not mvrule) else 1.0)
        elif binmode == "f07": b = arr_f07.get(r["name"], med_f07 if (ufd or not mvrule) else 1.0)
        fD = 10 ** (split_normal(rng, 0.0, r["dmem"], r["dmep"], NMC) / 5.0)
        sig = np.abs(split_normal(rng, s, sem, sep, NMC)) * b
        rh0 = o.get("rh", r["rh"])
        rh = np.abs(split_normal(rng, rh0, r["rhem"] * rh0 / r["rh"], r["rhep"] * rh0 / r["rh"], NMC)) * fD
        u = o.get("ups", ups)
        ms = u / 2.0 * 10 ** o.get("logms", r["logms"]) * fD ** 2
        r12 = R12 * rh * PC
        gobs = 3.0 * (sig * 1e3) ** 2 / r12; gbar = G * (ms / 2) * MSUN / r12 ** 2
        lb[i] = np.log10(gobs / gbar)
        ly[i] = np.log10(G * ms * MSUN / ((rh * PC) ** 2 * a0)); la[i] = np.log10(rh)
        mg = o.get("gas", 0.0) * fD ** 2
        lg[i] = G * mg * MSUN / ((rh * PC) ** 2 * a0)          # gas term in the same units as y (a = R_h)
    return dict(lb=lb, ly=ly, la=la, yg=lg, rows=keep)
def Rh_X1(r):
    if r["host"] == "field":
        return r["dist"] * KPC
    if r["dhost"]:
        return r["dhost"] * KPC
    if r["host"] == "M31" and r["dm31"]:
        return r["dm31"] * KPC
    return r["dist"] * KPC
CLASSICAL = {"Carina", "Draco", "Fornax", "Leo I", "Leo II", "Sculptor", "Sextans", "Ursa Minor"}
INDIV = ["Crater II", "Antlia II", "Canes Venatici I", "Sagittarius"]
EXCL = {"LMC", "SMC", "M 32"}
DES = {"NGC 147", "NGC 185", "NGC 205"}
def klass(r):
    n = r["name"]
    if n in EXCL: return None
    if r["host"] == "MW":
        if n in CLASSICAL: return "MW classical"
        if n in INDIV: return "indiv:" + n
        if r["mv"] is not None and r["mv"] > -7.7: return "MW ultra-faint"
        return "MW other"
    if r["host"] == "M31":
        if n in DES: return "M31 dE"
        return "bright M31" if r["logms"] >= 5.0 else "M31 others"
    return "LG field"
SMP = [r for r in ALL if klass(r) is not None]
CLS = {r["name"]: klass(r) for r in SMP}
ROW = {r["name"]: r for r in SMP}
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals); sds = np.asarray(sds); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(q[1]), ci95=[float(q[0]), float(q[2])], contains0=bool(q[0] <= 0 <= q[2]), n=int(n))
def gl(gN):
    gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
def gNp(r, y):
    return y * r / (1.0 + r * r) ** 1.5
def solve_rJ(hfun, K, lo=-12.0, hi=12.0, it=90):
    K = np.asarray(K, float); lo = np.full(K.shape, lo); hi = np.full(K.shape, hi)
    for _ in range(it):
        mid = 0.5 * (lo + hi); above = hfun(10 ** mid) > K
        lo = np.where(above, mid, lo); hi = np.where(above, hi, mid)
    return np.where(K > 0, 10 ** (0.5 * (lo + hi)), np.inf)
def rJ_iso(y, K):
    y = np.asarray(y, float); K = np.broadcast_to(np.asarray(K, float), y.shape)
    return solve_rJ(lambda r: gl(gNp(r, y)) / r, K)
def gB(r, y, rJ):
    y = np.asarray(y, float); rJ = np.broadcast_to(np.asarray(rJ, float), y.shape)
    gi = gl(gNp(r, y))
    fin = np.isfinite(rJ); rJs = np.where(fin, rJ, 1.0)
    gt = gNp(r, y) + (gl(gNp(rJs, y)) - gNp(rJs, y)) * rJs ** 2 / r ** 2
    return np.where(fin & (rJs < r), gt, gi)
VC = {"MW": 200.0, "M31": 230.0}
def K_dsph(k, d_m, a_m, Vc_kms, a0):
    return k * (Vc_kms * 1e3) ** 2 / d_m ** 2 * a_m / a0

# =============================================================================== RB36: B's prediction with gas (primary cut)
def delta_prim(X, i, r, f):
    """per-draw Delta under B's primary reading (RB2's 'prim'), with the gas term added to g_N.
    Without gas this is RB2's dsph_reading(..., 'prim') exactly. With gas and r_J < r_1/2 (no such row here) the stars' cut
    ratio is applied to the gas-inclusive law (disclosed)."""
    a0 = A0[f]; y = 10 ** X["ly"][i]; yg = X["yg"][i]; a_m = 10 ** X["la"][i] * PC
    rJ = np.full(y.shape, np.inf)
    if r["host"] in VC:
        rJ = rJ_iso(y, K_dsph(3.0, Rh_X1(r), a_m, VC[r["host"]], a0))
    gbar = y / (2 * R12 ** 2)
    if not np.any(yg > 0):
        pred = np.log10(gB(R12, y, rJ) / gbar)
    else:
        gN = gNp(R12, y) + yg / R12 ** 2
        cutratio = gB(R12, y, rJ) / gl(gNp(R12, y))
        pred = np.log10(gl(gN) * cutratio / gbar)
    return X["lb"][i] - pred, rJ / R12
def ki_central(y0, yg0):
    h = 1e-4
    def lg(s): return math.log10(float(gl(gNp(R12, y0 * s) + yg0 * s / R12 ** 2)))
    return (lg(10 ** h) - lg(10 ** -h)) / (2 * h)

# =============================================================================== CFG827 (copied): SFH Upsilon_V
DSD = os.path.join(DATA, "dsph"); WZ = os.path.join(DSD, "weisz2014_dl")
def fnum(x):
    try: return float(x)
    except: return None
SSP = {}
for l in open(os.path.join(DSD, "emiles_ml_dl", "UBBVRIJHK_ku_iPp0.00.MAG")).readlines()[1:]:
    v = l.split(); Z, age, Mn, mlV = float(v[2]), float(v[3]), float(v[4]), float(v[17])
    SSP.setdefault(Z, []).append((age, Mn, mlV))
for Z in SSP: SSP[Z] = np.array(sorted(SSP[Z]))
def ssp(Z, t):
    a = SSP[Z]; t = min(max(t, a[0, 0]), a[-1, 0]); lt = math.log10(t); la = np.log10(a[:, 0])
    Mn = float(np.interp(lt, la, a[:, 1])); ml = float(np.interp(lt, la, a[:, 2])); return Mn, Mn / ml
def read_tsv(fn):
    L = [l.rstrip("\n") for l in open(fn) if not l.startswith("#") and l.strip()]
    hdr = L[0].split("\t"); return [dict(zip(hdr, [x.strip() for x in l.split("\t")])) for l in L[3:] if len(l.split("\t")) == len(hdr)]
def fgrid(r):
    fk = {float(k[1:]): fnum(v) for k, v in r.items() if k.startswith("f") and k[1:].replace(".", "").isdigit() and fnum(v) is not None}
    g = sorted(fk, reverse=True); return np.array(g), np.array([fk[x] for x in g])
def bins(r):
    g, f = fgrid(r); out = [(13.3, f[0])]
    for i in range(1, len(g)):
        dm = f[i] - f[i - 1]
        if dm > 0: out.append((10 ** (0.5 * (g[i - 1] + g[i])) / 1e9, dm))
    return out
def ups_sfh(B, Z):
    m = sum(dm * ssp(Z, t)[0] for t, dm in B); l = sum(dm * ssp(Z, t)[1] for t, dm in B); return m / l
NAMEMAP = {"Canes Venetici I": "Canes Venatici I", "Canes Venetici II": "Canes Venatici II", "DDO 210": "Aquarius",
           "Pegasus": "Pegasus dIrr", "Sag DIG": "Sagittarius dIrr", "M32": "M 32"}
T6 = {r["ID"]: r for r in read_tsv(os.path.join(WZ, "table6.tsv"))}
SFH = {}
for r in read_tsv(os.path.join(WZ, "table5.tsv")):
    if NAMEMAP.get(r["ID"], r["ID"]) in SFH: continue
    SFH[NAMEMAP.get(r["ID"], r["ID"])] = bins(T6.get(r["ID"], r))
C827 = json.load(open(os.path.join(CFG, "CFG827_dwarf_age_sfh_ml", "cfg827_results.json")))["rows"]

# =============================================================================== inputs
WH = {}
for r in csv.DictReader(l for l in open(os.path.join(HERE, "inputs", "wheeler2017_table1.csv")) if not l.startswith("#")):
    WH[r["lvd_name"]] = {k: float(v) for k, v in r.items() if k != "lvd_name"}
GAS = {}
for r in SMP:
    R = r["_raw"]; S = fl(R.get("flux_HI")); D = fl(R.get("distance"))
    if S and not R.get("flux_HI_ul") and D:
        GAS[r["name"]] = 1.33 * 2.356e5 * (D / 1e3) ** 2 * S
GEHA_VRMS = (19.1, 1.1, 1.1)
GEHA_PHOT = dict(MV=-15.5, D=675.0, reff_arcmin=2.03, ell=0.44)     # Geha 2010 Table 1 (RC3 / de Rijcke 2006 2MASS)

def ups_table(Z, fallback):
    """rule U: SFH Upsilon_V at [M/H] Z where a Weisz SFH exists, else the class median (or a fixed fallback)."""
    u = {n: ups_sfh(SFH[n], Z) for n in ROW if n in SFH}
    out = {}
    allmed = float(np.median(list(u.values())))
    for n in ROW:
        if n in u: out[n] = (u[n], "SFH")
        elif fallback == "class":
            cm = [u[m] for m in u if CLS[m] == CLS[n]]
            out[n] = (float(np.median(cm)) if cm else allmed, "class median" if cm else "all-covered median")
        else: out[n] = (float(fallback), f"fixed {fallback}")
    return out

def sig_rule(n, K=0.5, gate=True, src="wheeler"):
    """rule K: (s, sem, sep) for row n."""
    r = ROW[n]
    if src == "lvd" or K == 0 or n not in WH:
        return (r["sigma"], r["sem"], r["sep"]), "LVD"
    w = WH[n]
    if gate and w["lnBrot"] <= 0:
        return (r["sigma"], r["sem"], r["sep"]), "LVD (gate: ln B_rot <= 0)"
    st = math.sqrt(w["sigma"] ** 2 + K * w["v"] ** 2)
    ep = math.hypot(w["sigma"] * w["s_ep"], K * w["v"] * w["v_ep"]) / st
    em = math.hypot(w["sigma"] * w["s_em"], K * w["v"] * w["v_em"]) / st
    return (st, em, ep), f"Wheeler sigma {w['sigma']:.2f}, v {w['v']:.2f}, K {K}"

def config(Z=-1.31, fallback="class", K=0.5, gate=True, ksrc="wheeler", fgas=0.30, gas_on=True, rb2=False, geha_vrms=False,
           geha_phot=False, shuffle_v=None):
    if rb2:
        return {}
    UT = ups_table(Z, fallback); OV = {}
    for n in ROW:
        o = {"ups": UT[n][0]}
        (s, em, ep), _ = sig_rule(n, K=K, gate=gate, src=ksrc)
        if shuffle_v is not None and n in shuffle_v:
            w = WH[n]; v = shuffle_v[n]; s = math.sqrt(w["sigma"] ** 2 + K * v ** 2); em = ep = math.hypot(w["sigma"] * w["s_ep"], 0) / s
        o["sig"] = (s, em, ep)
        if gas_on and n in GAS: o["gas"] = fgas * GAS[n]
        if n == "NGC 147" and geha_vrms: o["sig"] = GEHA_VRMS
        if n == "NGC 147" and geha_phot:
            r = ROW[n]; D = r["dist"]
            reff = GEHA_PHOT["reff_arcmin"] * math.sqrt(1 - GEHA_PHOT["ell"]) / 60 * math.pi / 180 * D * 1e3   # pc, circularised
            o["rh"] = reff
            # M_V moved to the LVD distance: M_V(D) = M_V(675) - 5 log10(D / 675)
            o["logms"] = 0.4 * (4.83 - (GEHA_PHOT["MV"] - 5 * math.log10(D / GEHA_PHOT["D"]))) + math.log10(2.0)
        OV[n] = o
    return OV

def run(OV):
    """X1's build with the same seed and call order (the W builds consume the stream and are discarded)."""
    rng = np.random.default_rng(20261031); DS = {}
    for f in FOOTS:
        DS[f] = build(SMP, A0[f], rng, mvrule=True, OV=OV)
        build(SMP, A0[f], rng, ups=4.0, binmode="f07", sig_src="lower", drop_ul=True, mvrule=True)
    res = {}
    for f in FOOTS:
        X = DS[f]; per = {}
        for i, r in enumerate(X["rows"]):
            d, rj = delta_prim(X, i, r, f)
            o = OV.get(r["name"], {})
            u = o.get("ups", 2.0); lms = o.get("logms", r["logms"]); rh0 = o.get("rh", r["rh"])
            y0 = G * (u / 2 * 10 ** lms) * MSUN / ((rh0 * PC) ** 2 * A0[f]); yg0 = G * o.get("gas", 0.0) * MSUN / ((rh0 * PC) ** 2 * A0[f])
            ki = ki_central(y0, yg0)
            sd = float(np.std(d)); s_i = math.hypot(sd, UPS_PRIOR * ki)
            per[r["name"]] = dict(Delta=float(np.median(d)), sd=sd, k_i=ki, s_i=s_i, LOW=bool(np.median(d) + 2 * s_i < 0),
                                  rJ_over_r12=float(np.median(rj)), y0=y0, yg0=yg0)
        res[f] = per
    return res

def class_stat(per, cls):
    names = [r["name"] for r in SMP if CLS[r["name"]] == cls]
    return boot_median([per[n]["Delta"] for n in names], [per[n]["sd"] for n in names])
def label(st):
    lo, hi = st["ci95"]
    if lo <= 0 <= hi: return "B CONSISTENT"
    return "B FAILS HIGH" if lo > 0 else "B FAILS LOW"

# ------------------------------------------------------------------ 1D EFE (reported, read only)
def nu1(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)
def solve_e_N(e):
    lo, hi = -14.0, 4.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if float(gl(10 ** m)) < e: lo = m
        else: hi = m
    return 10 ** (0.5 * (lo + hi))
def efe_shift(y0, yg0, e):
    gN = float(gNp(R12, y0)) + yg0 / R12 ** 2; eN = solve_e_N(e)
    g_e = nu1(gN + eN) * (gN + eN) - nu1(eN) * eN
    return math.log10(float(gl(gN)) / g_e)            # Delta_EFE = Delta_iso + this

RB2J = json.load(open(os.path.join(RB2D, "rb2.json")))
TARGETS = ("NGC 147", "IC 1613")
REPORT_CLASSES = ("MW classical", "bright M31", "M31 dE", "LG field", "M31 others", "MW ultra-faint")
RES = dict(lane="RB36", criteria="FROZEN_CRITERIA.md", note="TEST lane; relabels nothing; kappa = 1/2 FITTED; not theory closed")

P(f"RB36 {'MUTATE' if MUT else 'MAIN'}: frozen re-grade of NGC 147 and IC 1613 with one set of input rules for every LG row.")
P("kappa = 1/2 FITTED; not theory closed. Footings never pooled. Form B: no external field (EFE reported read only).")

if MUT:
    base = run(config(rb2=True))
    OV2 = {n: {"ups": 2.0} for n in ROW}; m2 = run(OV2)
    d2 = max(abs(m2[f][n]["Delta"] - base[f][n]["Delta"]) + abs(m2[f][n]["sd"] - base[f][n]["sd"]) for f in FOOTS for n in ROW)
    P(f"M2 (Upsilon 2, K 0, gas off through the RB36 path): max |d| vs the RB2 path {d2:.1e} -> {'BITES' if d2 <= 1e-9 else 'DOES NOT BITE'}")
    prim = run(config())
    gp = [n for n in WH if WH[n]["lnBrot"] > 0 and n in ROW]
    rng = np.random.default_rng(36); perm = rng.permutation([WH[n]["v"] for n in gp]); sv = dict(zip(gp, perm))
    m1 = run(config(shuffle_v=sv))
    d1 = {f: m1[f]["NGC 147"]["Delta"] - prim[f]["NGC 147"]["Delta"] for f in FOOTS}
    P(f"M1 (v_rot shuffled within the gate-passing set {gp}): NGC 147 v -> {sv['NGC 147']:.2f}; Delta change "
      + ", ".join(f"{f} {d1[f]:+.3f}" for f in FOOTS) + f" -> {'BITES' if min(abs(v) for v in d1.values()) > 0.01 else 'DOES NOT BITE'}")
    RES["MUTATE"] = dict(M2_max_abs=d2, M2_bites=d2 <= 1e-9, M1_delta=d1, M1_bites=min(abs(v) for v in d1.values()) > 0.01)
else:
    # ================================================================ KNOWN ANSWERS
    P("\n=== KNOWN ANSWERS ===")
    base = run(config(rb2=True))
    dmax = 0.0; nrow = 0
    for f in FOOTS:
        ref = {p["name"]: p for p in RB2J["footings"][f]["per_system"]}
        for n, v in base[f].items():
            dmax = max(dmax, abs(v["Delta"] - ref[n]["Delta"]["prim"]), abs(v["sd"] - ref[n]["sd"]["prim"])); nrow += 1
    dcls = 0.0
    for f in FOOTS:
        for c in ("MW classical", "bright M31", "M31 others", "MW ultra-faint", "LG field"):
            dcls = max(dcls, abs(class_stat(base[f], c)["median"] - RB2J["footings"][f]["classes"][c]["stats"]["prim"]["median"]))
    ka1 = dmax <= 1e-9 and dcls <= 1e-9
    P(f"KA1 {'PASS' if ka1 else 'FAIL'}  RB2's per-system primary Delta and sd over {nrow} rows: max |d| {dmax:.1e}; class medians max |d| {dcls:.1e} (line 1e-9)")
    d827 = max(abs(ups_sfh(SFH[n], -1.31) - C827[n]["ups"]) for n in TARGETS)
    ka2 = d827 <= 1e-9
    P(f"KA2 {'PASS' if ka2 else 'FAIL'}  CFG827 SFH Upsilon_V (NGC 147 {ups_sfh(SFH['NGC 147'], -1.31):.4f}, IC 1613 {ups_sfh(SFH['IC 1613'], -1.31):.4f}): max |d| {d827:.1e}")
    (st, em, ep), _ = sig_rule("IC 1613")
    ka3 = abs(st - 10.8) <= math.hypot(1.0 if st > 10.8 else 0.9, ep if st < 10.8 else em)
    P(f"KA3 {'PASS' if ka3 else 'MISS (reported)'}  IC 1613 sigma_tot from Wheeler (K 1/2) {st:.2f} (+{ep:.2f} -{em:.2f}) vs Kirby 2014 10.8 (+1.0 -0.9)")
    (s7, _, _), _ = sig_rule("NGC 147")
    P(f"     NGC 147 sigma_tot from Wheeler (K 1/2) {s7:.2f} vs Geha 2010 V_rms (inside 4') 19.1 +- 1.1 and <sigma> 16 +- 1")
    RES["KA"] = dict(KA1=dict(ok=ka1, max_abs=dmax, cls_max_abs=dcls), KA2=dict(ok=ka2, max_abs=d827), KA3=dict(ok=bool(ka3), sigma_tot=st))
    if not (ka1 and ka2):
        P("A KNOWN ANSWER FAILED: grading stops (FROZEN section 4).")
    else:
        # ================================================================ inputs table
        UT = ups_table(-1.31, "class")
        P("\n=== INPUTS under the primary rules (targets) ===")
        for n in TARGETS:
            r = ROW[n]; (s, em, ep), why = sig_rule(n)
            P(f"  {n}: Upsilon_V {UT[n][0]:.3f} ({UT[n][1]}; RB2 2.0) -> M* {UT[n][0] / 2 * 10 ** r['logms']:.3e} (RB2 {10 ** r['logms']:.3e}); "
              f"sigma {s:.2f} +{ep:.2f} -{em:.2f} [{why}] (RB2 {r['sigma']}); gas total {GAS.get(n, 0):.3e}, inside r_1/2 {0.3 * GAS.get(n, 0):.3e}; "
              f"R_h {r['rh']:.0f} pc, r_1/2 {R12 * r['rh']:.0f} pc")
        RES["inputs"] = {n: dict(ups=UT[n][0], ups_src=UT[n][1], sigma=sig_rule(n)[0], sigma_src=sig_rule(n)[1], gas_total=GAS.get(n, 0.0)) for n in ROW}
        # ================================================================ primary and brackets
        VAR = {
            "primary": config(),
            "U: [M/H] -1.71": config(Z=-1.71), "U: [M/H] -0.71": config(Z=-0.71),
            "U: fallback 2.0": config(fallback=2.0), "U: fallback 2.20": config(fallback=2.20),
            "K: K = 0 (LVD sigma)": config(K=0), "K: K = 1": config(K=1.0), "K: gate off": config(gate=False),
            "K: NGC 147 Geha V_rms": config(geha_vrms=True),
            "M: f_gas 0.15": config(fgas=0.15), "M: f_gas 0.50": config(fgas=0.50),
            "S: NGC 147 Geha photometry": config(geha_phot=True),
        }
        CORNER = {"corner toward the law": config(Z=-1.71, K=1.0, gate=False, fgas=0.15),
                  "corner away from the law": config(Z=-0.71, K=0, fgas=0.50)}
        # prior readings (reported, not graded): Upsilon overrides for the targets
        def prior_cfg(n, ups):
            ov = config(); ov[n] = dict(ov[n]); ov[n]["ups"] = ups; return ov
        LV147 = 10 ** ROW["NGC 147"]["logms"] / 2; LV1613 = 10 ** ROW["IC 1613"]["logms"] / 2
        D1613 = ROW["IC 1613"]["dist"] / 1e3
        PRIOR = {
            "prior: NGC 147 Upsilon_V 2.26 (Geha Chabrier ceiling)": prior_cfg("NGC 147", 2.26),
            "prior: NGC 147 Upsilon_V B&dJ (B-V)0 0.76": prior_cfg("NGC 147", 10 ** (-0.734 + 1.404 * 0.76 - 0.15)),
            "prior: IC 1613 SED M* (Zhang 2012 via Oh 2015)": prior_cfg("IC 1613", 2.88e7 * (D1613 / 0.7) ** 2 / LV1613),
            "prior: IC 1613 kinematic M* (Oh 2015)": prior_cfg("IC 1613", 1.94e7 * (D1613 / 0.7) ** 2 / LV1613),
            "prior: IC 1613 SED Upsilon_V at Oh's M_V -14.6": prior_cfg("IC 1613", 2.88e7 / 10 ** (0.4 * (4.83 + 14.6))),
        }
        OUTR = {}
        for k, ov in list(VAR.items()) + list(CORNER.items()) + list(PRIOR.items()):
            OUTR[k] = run(ov)
        RES["readings"] = {k: {f: {n: OUTR[k][f][n] for n in TARGETS} for f in FOOTS} for k in OUTR}
        P("\n=== TARGETS: Delta (dex in g), s_i, Delta + 2 s_i, LOW ===")
        WORDS = {}
        for f in FOOTS:
            P(f"\n[{f}]")
            for n in TARGETS:
                rb = base[f][n]
                P(f"  {n}: RB2 {rb['Delta']:+.3f} (s {rb['s_i']:.3f}, R+2s {rb['Delta'] + 2 * rb['s_i']:+.3f}) LOW {rb['LOW']}")
                for k in OUTR:
                    v = OUTR[k][f][n]
                    if (k.startswith("S:") or k.startswith("K: NGC 147")) and n != "NGC 147": continue
                    if k.startswith("prior:") and n not in k: continue
                    P(f"     {k:52s} {v['Delta']:+.3f}  s {v['s_i']:.3f}  R+2s {v['Delta'] + 2 * v['s_i']:+.3f}  LOW {v['LOW']}"
                      f"  (shift vs RB2 {v['Delta'] - rb['Delta']:+.3f})")
                pl = OUTR["primary"][f][n]["LOW"]
                br = [k for k in VAR if k != "primary" and not ((k.startswith("S:") or k.startswith("K: NGC 147")) and n != "NGC 147")]
                flips = [k for k in br if OUTR[k][f][n]["LOW"] != pl]
                if pl: w = "LOW, FRAGILE" if flips else "LOW STANDS"
                else: w = "NO LONGER LOW, FRAGILE" if flips else "NO LONGER LOW"
                WORDS.setdefault(n, {})[f] = dict(word=w, flips=flips)
                P(f"  => {n} [{f}]: {w}" + (f" (brackets that flip: {flips})" if flips else ""))
        RES["words"] = WORDS
        # ---------------- reported checks: IC 1613 HI circular speed; EFE
        P("\n=== REPORTED (not graded) ===")
        CHK = {}
        for f in FOOTS:
            a0 = A0[f]; v = OUTR["primary"][f]["IC 1613"]; r12 = R12 * ROW["IC 1613"]["rh"] * PC
            gl_pred = 10 ** (math.log10(3 * (sig_rule("IC 1613")[0][0] * 1e3) ** 2 / r12) - v["Delta"])
            hi = {}
            for lab, V in (("HI solid body, i 48", 16.9 * (r12 / KPC) / 2.71), ("HI flat, i 48", 16.9),
                           ("HI solid body, i 39", 16.9 * (r12 / KPC) / 2.71 * math.sin(math.radians(48)) / math.sin(math.radians(39))),
                           ("HI flat, i 39", 16.9 * math.sin(math.radians(48)) / math.sin(math.radians(39)))):
                hi[lab] = dict(V=V, Delta=math.log10((V * 1e3) ** 2 / r12 / gl_pred))
            CHK.setdefault("IC 1613 HI", {})[f] = hi
            P(f"  [{f}] IC 1613 HI circular speed at r_1/2 = {r12 / KPC:.2f} kpc vs B's primary prediction: "
              + "; ".join(f"{k} V {d['V']:.1f} -> Delta {d['Delta']:+.3f}" for k, d in hi.items())
              + f" (stellar primary {v['Delta']:+.3f}; Delta + 2 s for the HI readings uses the stellar s {v['s_i']:.3f})")
            efe = {}
            for n, e in (("NGC 147", (230e3) ** 2 / (ROW["NGC 147"]["dhost"] * KPC) / a0),
                         ("IC 1613", 0.02 + (230e3) ** 2 / (510.67 * KPC) / a0)):
                for k in ("RB2 inputs", "primary"):
                    src = base if k == "RB2 inputs" else OUTR["primary"]
                    vv = src[f][n]; sh = efe_shift(vv["y0"], vv["yg0"], e)
                    efe[f"{n} | {k}"] = dict(e_over_a0=e, Delta=vv["Delta"] + sh, R2s=vv["Delta"] + sh + 2 * vv["s_i"])
            CHK.setdefault("EFE 1D", {})[f] = efe
            P(f"  [{f}] EFE 1D (actual-field reading), read only: " + "; ".join(f"{k} e {d['e_over_a0']:.3f} a0: Delta {d['Delta']:+.3f}, R+2s {d['R2s']:+.3f}" for k, d in efe.items()))
        RES["reported"] = CHK
        # ---------------- classes under the same rules
        P("\n=== CLASSES (XF1's C2 statistic, B primary cut): RB2 inputs -> RB36 primary rules ===")
        CLR = {}
        for f in FOOTS:
            for c in REPORT_CLASSES:
                a = class_stat(base[f], c); b = class_stat(OUTR["primary"][f], c)
                cu = class_stat(OUTR["corner toward the law"][f], c); ca = class_stat(OUTR["corner away from the law"][f], c)
                CLR.setdefault(c, {})[f] = dict(rb2=a, rb36=b, corner_toward=cu, corner_away=ca, word_rb2=label(a), word_rb36=label(b))
                P(f"  [{f}] {c:15s} N {b['n']:2d}: RB2 {a['median']:+.3f} [{a['ci95'][0]:+.3f}, {a['ci95'][1]:+.3f}] {label(a):13s} -> RB36 "
                  f"{b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] {label(b):13s} (shift {b['median'] - a['median']:+.3f}; corners "
                  f"{ca['median']:+.3f} / {cu['median']:+.3f})")
        RES["classes"] = CLR
        # per-system shifts for the reported classes; LOW rows anywhere
        P("\n=== PER-SYSTEM (canonical / alt): RB2 -> RB36 primary; Upsilon source; sigma source ===")
        PS = {}
        for c in ("MW classical", "bright M31", "M31 dE", "LG field"):
            P(f"  -- {c}")
            for r in SMP:
                n = r["name"]
                if CLS[n] != c: continue
                a = [base[f][n] for f in FOOTS]; b = [OUTR["primary"][f][n] for f in FOOTS]
                PS[n] = dict(cls=c, rb2=[x["Delta"] for x in a], rb36=[x["Delta"] for x in b], s=[x["s_i"] for x in b],
                             LOW_rb2=[x["LOW"] for x in a], LOW_rb36=[x["LOW"] for x in b], ups=UT[n], sig_src=sig_rule(n)[1], gas=GAS.get(n, 0.0))
                P(f"     {n:18s} {a[0]['Delta']:+.3f} / {a[1]['Delta']:+.3f} -> {b[0]['Delta']:+.3f} / {b[1]['Delta']:+.3f} (s {b[0]['s_i']:.3f}) "
                  f"LOW {a[0]['LOW']}/{a[1]['LOW']} -> {b[0]['LOW']}/{b[1]['LOW']}; Ups {UT[n][0]:.2f} ({UT[n][1]}); {sig_rule(n)[1]}"
                  + (f"; gas {GAS[n]:.2e}" if n in GAS else ""))
        RES["per_system"] = PS
        lows = {f: [n for n in OUTR["primary"][f] if OUTR["primary"][f][n]["LOW"]] for f in FOOTS}
        lows_rb2 = {f: [n for n in base[f] if base[f][n]["LOW"]] for f in FOOTS}
        P(f"\n  LOW rows (all dSph rows): RB2 canonical {lows_rb2['canonical']} alt {lows_rb2['alt']}")
        P(f"                          RB36 canonical {lows['canonical']} alt {lows['alt']}")
        RES["low_rows"] = dict(rb2=lows_rb2, rb36=lows)
        # ---------------- row 36
        ws = [WORDS[n][f]["word"] for n in TARGETS for f in FOOTS]
        if all(w == "NO LONGER LOW" for w in ws): r36 = "ROW 36 SHRINKS TO DF2 / DF4"
        elif all(w.startswith("NO LONGER LOW") for w in ws): r36 = "ROW 36 SHRINKS TO DF2 / DF4 UNDER THE PRIMARY RULES, FRAGILE"
        else: r36 = "ROW 36 KEEPS A LOCAL GROUP ROW"
        RES["row36"] = r36
        P(f"\n=== ROW 36 (frozen rule): {r36} ===")
        for n in TARGETS:
            P(f"  {n}: " + " / ".join(f"{f} {WORDS[n][f]['word']}" for f in FOOTS))

P(f"\nrun time {time.time() - T0:.0f} s")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    if isinstance(o, float) and not math.isfinite(o): return None
    return o
json.dump(clean(RES), open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(OUT) + "\n")
