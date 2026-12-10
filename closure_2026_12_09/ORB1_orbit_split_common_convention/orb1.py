"""ORB1: does CLU1's rotation-versus-dispersion split survive one common mass convention?
Criteria: FROZEN_CRITERIA.md (committed alone first, origin cfe7231369).  Rows are CLU1's, built by executing clu1.py's
row builders read-only; QX18's offsets() executed read-only for the ellipticals.  Each convention changes a row only
through its stellar mass or the dispersion-side estimator; residual = record residual + delta (K0 exact).
Adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.  No network.
usage: python3 orb1.py [--mutate]   (writes orb1.json / orb1.out, or orb1_MUTATE.*)"""
import os, sys, io, csv, json, math, contextlib, itertools
import numpy as np
if not hasattr(np, "trapz"): np.trapz = np.trapezoid
from scipy import special, stats

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "orb1_MUTATE" if MUT else "orb1"
DATA = os.path.join(REPO, "real_research", "data")
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ------------------------------------------------------------------ CLU1's builders (executed read-only, up to its main)
CLU = os.path.join(REPO, "closure_2026_12_09", "CLU1_clue_ledger", "clu1.py")
_src = open(CLU).read(); _cut = _src.index("# ====================================================================== main")
NS = {"__file__": CLU, "__name__": "clu1_exec"}
_a = sys.argv; sys.argv = [CLU]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src[:_cut], CLU, "exec"), NS)
sys.argv = _a
G, MSUN, KPC = NS["G"], NS["MSUN"], NS["KPC"]
A0 = NS["A0"]; FOOTS = ("canonical", "alt")
partial_spearman, holm = NS["partial_spearman"], NS["holm"]
CLU1J = json.load(open(os.path.join(REPO, "closure_2026_12_09", "CLU1_clue_ledger", "clu1.json")))
MASTER = list(csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "CLU1_clue_ledger", "clu1_master.csv"))))

# QX18 executed read-only up to its RES block (GAL, offsets)
QX = os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")
_s = open(QX).read(); _c = _s.index("RES = dict(")
QNS = {"__file__": QX, "__name__": "qx18_exec"}
sys.argv = [QX]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_s[:_c], QX, "exec"), QNS)
sys.argv = _a
GAL = QNS["GAL"]

def nuB(y): return 0.5 + math.sqrt(0.25 + 1.0 / max(y, 1e-300))
def lgpred(gbar, a0): return math.log10(nuB(gbar / a0) * gbar)

SEED = 20261209; NB = 2000
R_FAMS = ("HUD", "FRIDA", "MCQ", "TDG")          # R side families with many rows (AGC 114905 is one object)
D_FAMS = ("COMA", "G10d")

# ------------------------------------------------------------------ inputs per family
HUM = {}
for ln in open(os.path.join(DATA, "humphrey2006_ellipticals.tsv")):
    if ln.startswith("#") or ln.startswith("name") or not ln.strip(): continue
    p = ln.rstrip("\n").split("\t"); HUM[p[0]] = dict(uk=float(p[9]), us=float(p[10]))
F_S = float(np.median([v["us"] / v["uk"] for v in HUM.values()]))
F_CH = 0.924
BELL = (-0.306, 1.097, -0.093)                    # record constants (DTF1, WRB1, ARM2)
MSUN_R, GR_DEF, MLR = 4.65, 0.35, 0.77            # keydata constants (record HUD / FRIDA stellar masses)

COMA = {}
for ln in open(os.path.join(DATA, "freundlich2022_coma_udgs.tsv")):
    if ln.startswith("#") or ln.startswith("name") or not ln.strip(): continue
    p = ln.rstrip("\n").split("\t")
    COMA[p[0]] = dict(L=float(p[3]) * 1e8, Re=float(p[4]), n=float(p[5]), ML=float(p[6]), sig=float(p[7]), esig=float(p[8]),
                      lgbar=float(p[9]), lgobs=float(p[11]))

MEAS = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_meas.json")))
RAW10 = {x["name"]: x for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv")))}
HUDT = NS["HUDT"]
def colour_Ms(m, Dmpc):
    """M3: Bell g-r with the record's offset, L_r from the DR10 cog r flux (nanomaggies); None if no usable colour."""
    im = m.get("img") or {}
    if not im.get("ok") or im.get("fg", 0) <= 0 or im.get("fr", 0) <= 0: return None
    E = m["ebv"]; gr = -2.5 * math.log10(im["fg"] / im["fr"]) - (3.214 - 2.165) * E
    mr = 22.5 - 2.5 * math.log10(im["fr"]) - 2.165 * E
    Mr = mr - (5 * math.log10(Dmpc) + 25)
    Lr = 10 ** (-0.4 * (Mr - MSUN_R))
    return 10 ** (BELL[0] + BELL[1] * gr + BELL[2]) * Lr, gr
COLM = {}
for k, m in MEAS.items():
    nm = m["name"].replace("_", " ")
    if m["kind"] == "hud" and nm in RAW10:
        r = colour_Ms(m, float(RAW10[nm]["D"]))
        if r: COLM[nm] = r
    elif m["kind"] == "agc114905":
        r = colour_Ms(m, float(HUDT["AGC 114905"]["dist"]))
        if r: COLM["AGC 114905"] = r

MCQ36 = {}
for ln in NS["L2"].HC._mrt(os.path.join(DATA, "faint_rotators_mcquinn2022", "apjac9285t1_mrt.txt"), "AGC"):
    nm = ln[0:9].strip(); Dm = float(ln[10:15]); F = float(ln[23:29])
    m36 = -2.5 * math.log10(F * 1e-3 / 280.9); M36 = m36 - (5 * math.log10(Dm) + 25)
    MCQ36[nm] = 0.5 * 10 ** (-0.4 * (M36 - 3.24))
MCQK = {}
for ln in NS["L2"].HC._mrt(os.path.join(DATA, "faint_rotators_mcquinn2022", "apjac9285t2_mrt.txt"), "AGC"):
    MCQK[ln[0:9].strip()] = dict(Vrot=float(ln[47:49]), Vcor=float(ln[52:54]))

TDGT = {r["object"]: r for r in csv.DictReader(open(os.path.join(DATA, "tidal_dwarfs", "lelli2015_tdg.csv")))}

# SPARC-R5 rotmod points (LCU1's recipe)
LC = NS["L2"].LC
def sparc_r5_res(nm, f, a0):
    a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")[-3:]
    R = a[:, 0]; Vo = a[:, 1] * 1e3; Vg, Vd, Vb = a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5] * 1e3
    gN = np.maximum((Vg * np.abs(Vg) + 0.5 * f * Vd ** 2 + 0.7 * f * Vb ** 2) / (R * KPC), 1e-16)
    gb = float(10 ** np.mean(np.log10(gN))); go = float(10 ** np.mean(np.log10(Vo ** 2 / (R * KPC))))
    return math.log10(go) - lgpred(gb, a0), math.log10(gb / a0)

# ------------------------------------------------------------------ Sersic (Prugniel-Simien) and the Jeans solver
def ps_p(n): return 1.0 - 0.6097 / n + 0.05463 / n ** 2
def ps_b(n): return 2 * n - 1.0 / 3 + 0.009876 / n
def ps_fenc(x, n):
    p = ps_p(n); return float(special.gammainc(n * (3 - p), ps_b(n) * x ** (1.0 / n)))

def jeans_sigma_ap(rho, gfun, beta, Rap, rmin, rmax, nr=1500, nR=120, nu=300):
    """luminosity-weighted sigma_los^2 inside projected radius Rap.  rho(r) density shape, gfun(r) acceleration (SI),
    radii in m.  constant beta.  returns sigma_ap (m/s)."""
    r = np.geomspace(rmin, rmax, nr); lr = np.log(r)
    integrand = r ** (2 * beta) * rho(r) * gfun(r) * r        # d s = s dln s
    I = np.zeros(nr)
    I[:-1] = np.cumsum((0.5 * (integrand[1:] + integrand[:-1]) * np.diff(lr))[::-1])[::-1]
    rs2 = r ** (-2 * beta) * I                                # rho sigma_r^2
    Rg = np.geomspace(rmin * 2, Rap, nR)
    num = np.zeros(nR); den = np.zeros(nR)
    u = np.concatenate([[0.0], np.geomspace(rmin * 0.5, rmax, nu)])
    for i, Rv in enumerate(Rg):
        rr = np.sqrt(Rv * Rv + u * u); m = rr < rmax
        f_s = np.interp(np.log(rr[m]), lr, rs2) * (1 - beta * Rv * Rv / rr[m] ** 2)
        f_r = rho(rr[m])
        num[i] = 2 * np.trapz(f_s, u[m]); den[i] = 2 * np.trapz(f_r, u[m])
    w = 2 * math.pi * Rg
    return math.sqrt(np.trapz(num * w, Rg) / np.trapz(den * w, Rg))

def coma_jeans_res(c, Ms, beta, a0):
    Re = c["Re"] * KPC; n = c["n"]; p, b = ps_p(n), ps_b(n)
    rho = lambda r: (r / Re) ** (-p) * np.exp(-b * (r / Re) ** (1.0 / n))
    def gfun(r):
        x = r / Re; Fe = special.gammainc(n * (3 - p), b * x ** (1.0 / n))
        gN = G * Ms * MSUN * Fe / r ** 2
        return gN * (0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300)))
    s = jeans_sigma_ap(rho, gfun, beta, Re, 1e-3 * Re, 60 * Re)
    return 2 * math.log10(c["sig"] * 1e3 / s)

def coma_res(c, f, E, a0):
    """COMA residual under M/L factor f and estimator E (absolute, my evaluation); also log y at the radius."""
    Ms = c["L"] * c["ML"] * f; s2 = (c["sig"] * 1e3) ** 2; Re = c["Re"] * KPC
    if E == "Wolf":
        r = 4.0 / 3.0 * Re; go = 3 * s2 / r; gb = G * 0.5 * Ms * MSUN / r ** 2
    elif E == "Walker":
        r = Re; go = 2.5 * s2 / r; gb = G * Ms * MSUN * ps_fenc(1.0, c["n"]) / r ** 2
    elif E == "Errani":
        r = 1.8 * Re; go = 3.5 * s2 / r; gb = G * Ms * MSUN * ps_fenc(1.8, c["n"]) / r ** 2
    else:
        beta = float(E.split("J")[1])
        r = 4.0 / 3.0 * Re; gb = G * 0.5 * Ms * MSUN / r ** 2
        return coma_jeans_res(c, Ms, beta, a0), math.log10(gb / a0)
    return math.log10(go) - lgpred(gb, a0), math.log10(gb / a0)

def g10d_res(f, b, a0):
    for g in GAL: g["uf"] = f * g["uk"]
    per, _ = QNS["offsets"](a0, ups="uf")
    return {g["name"]: v + math.log10(1.0 / (1.0 - b)) for g, v in zip(GAL, per)}

# ------------------------------------------------------------------ conventions
M_CONV = ("M0", "M1", "M2", "M3", "M3S", "M4")
E_CONV = ("Wolf", "Walker", "Errani", "J-0.5", "J0", "J+0.5")
B_CONV = (0.0, 0.1, 0.2)
def mfactor(Mc, fam):
    if Mc == "M0": return 1.0
    if Mc == "M1": return F_S
    if Mc == "M2": return F_CH
    if Mc == "M4": return F_S if fam in D_FAMS else 1.0
    return None                                    # M3 / M3S: per object

def build(foot):
    rows = NS["galaxy_rows"](foot)
    if MUT:
        for r in rows:
            if r["family"] == "COMA": r["res"] = -r["res"]
    return rows

def conv_rows(rows, foot, Mc, E, b, cache):
    """rows under (Mc, E, b): list of dict(family, name, res, logy)."""
    a0 = A0[foot]; out = []
    key = (foot, Mc, b)
    if key not in cache:
        f = F_S if Mc in ("M1", "M3S", "M4") else (F_CH if Mc == "M2" else 1.0)
        cache[key] = (g10d_res(f, b, a0), g10d_res(1.0, 0.0, a0))
    gd, gd0 = cache[key]
    for r in rows:
        fam = r["family"]; res0 = r["res"]; ly0 = r["F1_logy"]
        if fam == "G10d":
            f = mfactor(Mc, fam) if Mc not in ("M3", "M3S") else (F_S if Mc == "M3S" else 1.0)
            out.append(dict(family=fam, name=r["name"], res=res0 + gd[r["name"]] - gd0[r["name"]], logy=ly0 + math.log10(f)))
            continue
        if fam == "COMA":
            c = COMA[r["name"]]
            f = mfactor(Mc, fam) if Mc not in ("M3", "M3S") else (F_S if Mc == "M3S" else 1.0)
            ck = (foot, r["name"], f, E)
            if ck not in cache: cache[ck] = coma_res(c, f, E, a0)
            base = (foot, r["name"], 1.0, "Wolf")
            if base not in cache: cache[base] = coma_res(c, 1.0, "Wolf", a0)
            rr, ly = cache[ck]
            out.append(dict(family=fam, name=r["name"], res=res0 + rr - cache[base][0], logy=ly))
            continue
        if fam == "SPARC-R5":
            f = mfactor(Mc, fam) if Mc not in ("M3", "M3S") else (F_S if Mc == "M3S" else 1.0)
            ck = (foot, r["name"], f)
            if ck not in cache: cache[ck] = sparc_r5_res(r["name"], f, a0)
            b0 = (foot, r["name"], 1.0)
            if b0 not in cache: cache[b0] = sparc_r5_res(r["name"], 1.0, a0)
            out.append(dict(family=fam, name=r["name"], res=res0 + cache[ck][0] - cache[b0][0], logy=cache[ck][1]))
            continue
        # point-mass rows: HUD, AGC114905, FRIDA, MCQ, TDG
        Mb = 10 ** r["F4_logMb"]; Ms = 10 ** r["F5_logMs"] if np.isfinite(r["F5_logMs"]) else 0.0
        if Mc in ("M3", "M3S"):
            if fam in ("HUD", "AGC114905") and (r["name"] in COLM):
                Ms_new = COLM[r["name"]][0]
            elif fam == "FRIDA":
                Ms_new = Ms * 10 ** (BELL[0] + BELL[1] * GR_DEF + BELL[2]) / MLR
            elif fam == "MCQ":
                Ms_new = MCQ36[r["name"]]
            else:
                Ms_new = Ms
            if Mc == "M3S": Ms_new *= F_S
        else:
            Ms_new = Ms * mfactor(Mc, fam)
        Mb2 = Mb - Ms + Ms_new
        gb = 10 ** ly0 * a0; gb2 = gb * Mb2 / Mb
        out.append(dict(family=fam, name=r["name"], res=res0 + lgpred(gb, a0) - lgpred(gb2, a0), logy=math.log10(gb2 / a0)))
    return out

# ------------------------------------------------------------------ split statistics
def fam_arrays(cr):
    F = {}
    for x in cr: F.setdefault(x["family"], []).append((x["res"], x["logy"]))
    return {k: np.array(v) for k, v in F.items()}

def stats_from(F):
    out = {}
    c = F["COMA"]; lo, hi = c[:, 1].min() - 0.25, c[:, 1].max() + 0.25
    meds = []
    for fam in R_FAMS + ("AGC114905",):
        if fam not in F: continue
        a = F[fam]; m = (a[:, 1] >= lo) & (a[:, 1] <= hi)
        if m.sum() >= 3: meds.append(float(np.median(a[m, 0])))
    out["S1"] = float(np.median(c[:, 0]) - np.mean(meds)) if meds else float("nan"); out["S1_nfam"] = len(meds)
    s = F["SPARC-R5"]; ms = (s[:, 1] >= lo) & (s[:, 1] <= hi)
    out["S3"] = float(np.median(c[:, 0]) - np.median(s[ms, 0])) if ms.sum() >= 3 else float("nan"); out["S3_n"] = int(ms.sum())
    e = F["G10d"]; lo2, hi2 = e[:, 1].min() - 0.25, e[:, 1].max() + 0.25; m2 = (s[:, 1] >= lo2) & (s[:, 1] <= hi2)
    out["S2"] = float(np.median(e[:, 0]) - np.median(s[m2, 0])) if m2.sum() >= 3 else float("nan"); out["S2_n"] = int(m2.sum())
    out["Sfam"] = float(np.mean([np.median(F[k][:, 0]) for k in D_FAMS]) - np.mean([np.median(F[k][:, 0]) for k in R_FAMS]))
    return out

def boot_stats(F, rng, nb=NB):
    pt = stats_from(F); draws = {k: [] for k in ("S1", "S2", "S3", "Sfam")}
    for _ in range(nb):
        Fb = {k: v[rng.integers(0, len(v), len(v))] for k, v in F.items()}
        s = stats_from(Fb)
        for k in draws: draws[k].append(s[k])
    res = {}
    for k in draws:
        d = np.array(draws[k]); d = d[np.isfinite(d)]
        sd = float(np.std(d)) if len(d) > 10 else float("nan")
        res[k] = dict(S=pt[k], sd=sd, z=pt[k] / sd if sd and sd == sd and sd > 0 else float("nan"),
                      ci=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))] if len(d) > 10 else [float("nan")] * 2)
    res["S1_nfam"] = pt["S1_nfam"]; res["S2_n"] = pt["S2_n"]; res["S3_n"] = pt["S3_n"]
    return res

def word(cells, key, closing_ok):
    zs = [c[key]["z"] for c in cells]
    if any(z != z for z in zs): return "UNDECIDED"
    if all(z > 2 for z in zs): return "SURVIVES"
    if any((c[key]["z"] < 2 and c[key]["S"] <= 0.25) for c in cells if closing_ok(c)): return "CONVENTION-DRIVEN"
    return "UNDECIDED"

# ================================================================== main
P(f"ORB1{' MUTATE' if MUT else ''}: rotation-vs-dispersion split under one common mass convention. kappa = 1/2 and 5.41 FITTED; "
  "footings never pooled; adopts nothing; no network")
P(f"f_S (median Humphrey ups_salp/ups_krou) = {F_S:.4f}; f_Ch = {F_CH}; Bell g-r {BELL}; DR10 colours: "
  f"HUD {sum(1 for k in COLM if k != 'AGC 114905')}, AGC 114905 {'yes' if 'AGC 114905' in COLM else 'no'}; MCQ 3.6um {len(MCQ36)}")
OUT = dict(lane="ORB1", mutate=MUT, criteria_origin="cfe7231369", f_S=F_S, f_Ch=F_CH, foot={}, controls={})
FAIL = []
cache = {}

# ---- K3 Jeans check (Newtonian Plummer, isotropic)
aP = 1.0 * KPC; MP = 1e8
rhoP = lambda r: (1 + (r / aP) ** 2) ** -2.5
gP = lambda r: G * MP * MSUN * r / (r * r + aP * aP) ** 1.5
# analytic projected dispersion of the isotropic Plummer sphere: sigma_los^2(R) = (3 pi / 64) G M / sqrt(R^2 + a^2)
# (DEPARTURES D1: the first run used the 3-D sigma_r formula G M / (6 sqrt(r^2 + a^2)) here, a coding error in the control)
Rap = 1.0 * aP
Rg = np.linspace(1e-4 * aP, Rap, 4000); Sig = (1 + (Rg / aP) ** 2) ** -2; s2 = 3 * math.pi / 64 * G * MP * MSUN / np.sqrt(Rg ** 2 + aP ** 2)
s_an = math.sqrt(np.trapz(Sig * s2 * Rg, Rg) / np.trapz(Sig * Rg, Rg))
s_num = jeans_sigma_ap(rhoP, gP, 0.0, Rap, 1e-3 * aP, 300 * aP)
# Wolf on the global (all R) los dispersion: M(r_1/2) = 3 <sigma^2> r_1/2 / G, r_1/2 = 1.305 a for Plummer
s_glob = jeans_sigma_ap(rhoP, gP, 0.0, 200 * aP, 1e-3 * aP, 300 * aP)
r12 = aP / math.sqrt(2 ** (2.0 / 3) - 1); Mtrue = MP * r12 ** 3 / (r12 ** 2 + aP ** 2) ** 1.5
Mwolf = 3 * s_glob ** 2 * r12 / G / MSUN
k3 = dict(sigma_analytic=s_an, sigma_numeric=s_num, rel=abs(s_num / s_an - 1), wolf_ratio=Mwolf / Mtrue)
k3["pass"] = bool(k3["rel"] <= 0.01 and abs(k3["wolf_ratio"] - 1) <= 0.10)
P(f"K3 Jeans (as frozen): Plummer aperture sigma numeric/analytic - 1 = {k3['rel']:.2e}; Wolf M(r_1/2)/true on self-gravitating "
  f"Plummer = {k3['wolf_ratio']:.3f} -> {'pass' if k3['pass'] else 'FAIL'}")
# DEPARTURES D2 (beside, not replacing the frozen line): checks of the solver that do not assume Wolf's flat-sigma regime
vir = {}
for beta in (0.0, 0.5, -0.5):
    sg = jeans_sigma_ap(rhoP, gP, beta, 200 * aP, 1e-3 * aP, 300 * aP)
    r = np.geomspace(1e-3 * aP, 300 * aP, 20000)
    want = np.trapz(rhoP(r) * gP(r) * r * r ** 3, np.log(r)) / np.trapz(rhoP(r) * r ** 3, np.log(r)) / 3
    vir[beta] = abs(sg ** 2 / want - 1)
Vf = 50e3; gflat = lambda r: Vf * Vf / r
s_fl = jeans_sigma_ap(rhoP, gflat, 0.0, 200 * aP, 1e-3 * aP, 300 * aP)
wolf_flat = (3 * s_fl ** 2 * r12) / (Vf * Vf * r12)
k3["D2_virial_rel"] = {str(k): v for k, v in vir.items()}; k3["D2_wolf_flat_ratio"] = wolf_flat
k3["D2_pass"] = bool(max(vir.values()) <= 0.01 and abs(wolf_flat - 1) <= 0.10)
P(f"  beside (D2): global <sigma_los^2> = (1/3) <r g> virial identity rel dev beta 0 / +0.5 / -0.5: "
  + " / ".join(f"{vir[b]:.1e}" for b in (0.0, 0.5, -0.5)) + f"; Wolf in a flat-curve field (tracer Plummer, V 50 km/s): "
  f"M(r_1/2)/true = {wolf_flat:.3f} -> {'pass' if k3['D2_pass'] else 'FAIL'}")
OUT["controls"]["K3"] = k3
if not k3["pass"]: FAIL.append("K3")

ROWS = {}
for foot in FOOTS:
    rows = build(foot); ROWS[foot] = rows
    a0 = A0[foot]
    P(f"\n======== footing {foot} (a0 {a0:.4e})")
    # ---- K0
    fp = {p["family"]: p["res"] for p in CLU1J["foot"][foot]["family_points"]}
    k0 = {}; ok = True
    cr0 = conv_rows(rows, foot, "M0", "Wolf", 0.0, cache)
    for fam in R_FAMS + D_FAMS + ("SPARC-R5", "AGC114905"):
        mine = float(np.median([x["res"] for x in cr0 if x["family"] == fam]))
        dev = abs(mine - fp[fam]); k0[fam] = dict(mine=mine, clu1=fp[fam], dev=dev); ok &= dev <= 1e-9
    for fam in ("HUD", "COMA", "G10d"):
        ms = {m["name"]: float(m["res"]) for m in MASTER if m["foot"] == foot and m["family"] == fam}
        d = max(abs(round(x["res"], 4) - ms[x["name"]]) for x in cr0 if x["family"] == fam)
        k0[fam + "_csv_maxdev"] = d; ok &= d <= 5.1e-5
    # Wolf identity: my E0 lgobs/lgbar vs the table
    dw = max(max(abs(math.log10(3 * (c["sig"] * 1e3) ** 2 / (4 / 3 * c["Re"] * KPC)) - c["lgobs"]),
                 abs(math.log10(G * 0.5 * c["L"] * c["ML"] * MSUN / (4 / 3 * c["Re"] * KPC) ** 2) - c["lgbar"])) for c in COMA.values())
    worst = max(COMA, key=lambda k: abs(math.log10(3 * (COMA[k]["sig"] * 1e3) ** 2 / (4 / 3 * COMA[k]["Re"] * KPC)) - COMA[k]["lgobs"]))
    k0["wolf_identity_maxdev_dex"] = dw; k0["wolf_identity_worst"] = worst; ok &= dw <= 0.01
    k0["pass_excluding_wolf_identity"] = bool(all(v["dev"] <= 1e-9 for v in k0.values() if isinstance(v, dict) and "dev" in v))
    # SPARC-R5 recomputation equals the record at f = 1
    dsp = max(abs(cache[(foot, x["name"], 1.0)][0] - x["res"]) for x in cr0 if x["family"] == "SPARC-R5")
    k0["sparc_r5_recompute_maxdev"] = dsp; ok &= dsp <= 1e-9
    # QX18 recomputation equals CLU1's per-galaxy values at f = 1, b = 0
    gq = g10d_res(1.0, 0.0, a0)
    dq = max(abs(gq[x["name"]] - r["res"]) for x, r in zip(cr0, rows) if x["family"] == "G10d")
    k0["g10d_recompute_maxdev"] = dq; ok &= dq <= 1e-6
    k0["pass"] = bool(ok)
    P("K0 " + ("pass" if ok else "FAIL") + ": " + "; ".join(f"{k} {v['mine']:+.4f}/{v['clu1']:+.4f}" for k, v in k0.items() if isinstance(v, dict))
      + f"; csv dev HUD {k0['HUD_csv_maxdev']:.1e} COMA {k0['COMA_csv_maxdev']:.1e} G10d {k0['G10d_csv_maxdev']:.1e}; Wolf identity "
      f"{dw:.4f} dex; SPARC-R5 recompute {dsp:.1e}; QX18 recompute {dq:.1e}")
    if not ok: FAIL.append(f"K0 {foot}")

    # ---- grid
    rng = np.random.default_rng(SEED)
    cells = []
    P(f"grid: {len(M_CONV)} M x {len(E_CONV)} E x {len(B_CONV)} b = {len(M_CONV) * len(E_CONV) * len(B_CONV)} cells")
    P(f"{'M':4s} {'E':7s} {'b':4s} | {'S1 (COMA - low-density rotators, matched y)':44s} | {'S3 (COMA - SPARC)':22s} | "
      f"{'S2 (G10d - SPARC)':22s} | {'S_fam':22s} | COMA med  HUD med")
    for Mc in M_CONV:
        for E in E_CONV:
            for b in B_CONV:
                cr = conv_rows(rows, foot, Mc, E, b, cache); F = fam_arrays(cr)
                bs = boot_stats(F, rng)
                medc = float(np.median(F["COMA"][:, 0])); medh = float(np.median(F["HUD"][:, 0]))
                medg = float(np.median(F["G10d"][:, 0]))
                cell = dict(M=Mc, E=E, b=b, COMA_med=medc, HUD_med=medh, G10d_med=medg,
                            fam_meds={k: float(np.median(v[:, 0])) for k, v in F.items()}, **bs)
                cells.append(cell)
                fmt = lambda k: f"{bs[k]['S']:+.3f} +- {bs[k]['sd']:.3f} ({bs[k]['z']:+.1f}s)"
                if b == 0.0 or True:
                    P(f"{Mc:4s} {E:7s} {b:.1f}  | {fmt('S1')} [{bs['S1']['ci'][0]:+.2f},{bs['S1']['ci'][1]:+.2f}] nfam {bs['S1_nfam']}"
                      f"{'':5s} | {fmt('S3')} | {fmt('S2')} | {fmt('Sfam')} | {medc:+.3f}  {medh:+.3f}")
    ident = lambda c: c["M"] != "M4"
    W = {k: word(cells, k, ident) for k in ("S1", "S2", "S3", "Sfam")}
    npass = {k: sum(1 for c in cells if c[k]["z"] > 2) for k in ("S1", "S2", "S3", "Sfam")}
    minc = {k: min(cells, key=lambda c: c[k]["z"]) for k in ("S1", "S2", "S3", "Sfam")}
    P(f"WORDS {foot}: S1 {W['S1']} ({npass['S1']}/{len(cells)} cells > 2 sigma); S3 {W['S3']} ({npass['S3']}); "
      f"S2 {W['S2']} ({npass['S2']}); S_fam {W['Sfam']} ({npass['Sfam']})")
    for k, c in minc.items():
        P(f"  weakest cell {k}: {c['M']} {c['E']} b {c['b']}: {c[k]['S']:+.3f} +- {c[k]['sd']:.3f} ({c[k]['z']:+.2f} sigma)")
    # ORI1 stress beside (HUD family shifts from ORI1's family-level readings; not part of the word)
    c0 = [c for c in cells if c["M"] == "M0" and c["E"] == "Wolf" and c["b"] == 0.0][0]
    ori = {}
    for lab, hudlevel in (("ORI1 ~50% aligned (-0.41)", -0.41), ("ORI1 all HI-aligned (-0.20)", -0.20)):
        cr = conv_rows(rows, foot, "M0", "Wolf", 0.0, cache)
        sh = hudlevel - c0["HUD_med"]
        cr = [dict(x, res=x["res"] + sh) if x["family"] in ("HUD",) else x for x in cr]
        bs = boot_stats(fam_arrays(cr), np.random.default_rng(SEED), nb=1000)
        ori[lab] = dict(S1=bs["S1"]["S"], sd=bs["S1"]["sd"], z=bs["S1"]["z"], Sfam=bs["Sfam"]["S"], Sfam_z=bs["Sfam"]["z"])
        P(f"  beside, {lab}: S1 {bs['S1']['S']:+.3f} +- {bs['S1']['sd']:.3f} ({bs['S1']['z']:+.1f} s); S_fam {bs['Sfam']['S']:+.3f} ({bs['Sfam']['z']:+.1f} s)")
    # closing requirement (information): COMA M/L factor that brings S1 (M0, Wolf) to 0
    lo, hi = 1.0, 1e3
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        cr = conv_rows(rows, foot, "M0", "Wolf", 0.0, cache)
        cr = [dict(x, res=x["res"] + coma_res(COMA[x["name"]], mid, "Wolf", a0)[0] - coma_res(COMA[x["name"]], 1.0, "Wolf", a0)[0],
                   logy=coma_res(COMA[x["name"]], mid, "Wolf", a0)[1]) if x["family"] == "COMA" else x for x in cr]
        s = stats_from(fam_arrays(cr))["S1"]
        if s > 0: lo = mid
        else: hi = mid
    P(f"  closing requirement (information): COMA stellar mass x {lo:.2f} (M/L_R median {lo * np.median([c['ML'] for c in COMA.values()]):.2f}) "
      "brings S1 to 0 at M0/Wolf")
    OUT["foot"][foot] = dict(K0=k0, cells=cells, words=W, npass=npass, ncells=len(cells),
                             weakest={k: dict(M=c["M"], E=c["E"], b=c["b"], **c[k]) for k, c in minc.items()},
                             ori1_beside=ori, closing_factor_coma=lo)

# ---- K1 planted split and K2 family-label null (canonical and alt)
for foot in FOOTS:
    rows = ROWS[foot]
    cr = conv_rows(rows, foot, "M0", "Wolf", 0.0, cache); F = fam_arrays(cr)
    Fd = {k: np.column_stack([v[:, 0] - np.median(v[:, 0]), v[:, 1]]) for k, v in F.items()}
    k1 = {}
    for plant in (0.40, 0.0):
        Fp = {k: (np.column_stack([v[:, 0] + plant, v[:, 1]]) if k in D_FAMS else v) for k, v in Fd.items()}
        bs = boot_stats(Fp, np.random.default_rng(SEED + 1), nb=1000)
        k1[f"{plant:.2f}"] = dict(S1=bs["S1"]["S"], sd=bs["S1"]["sd"], z=bs["S1"]["z"])
    k1["pass"] = bool(abs(k1["0.40"]["S1"] - 0.40) <= 0.10 and k1["0.40"]["z"] > 2 and k1["0.00"]["z"] < 2)
    P(f"K1 planted {foot}: +0.40 -> S1 {k1['0.40']['S1']:+.3f} ({k1['0.40']['z']:+.1f} s); 0 -> {k1['0.00']['S1']:+.3f} "
      f"({k1['0.00']['z']:+.1f} s) -> {'pass' if k1['pass'] else 'FAIL'}")
    if not k1["pass"]: FAIL.append(f"K1 {foot}")
    meds = {k: float(np.median(v[:, 0])) for k, v in F.items()}
    fams = ["HUD", "AGC114905", "FRIDA", "MCQ", "TDG", "SPARC-R5", "COMA", "G10d"]
    def stat(pair): return np.mean([meds[f] for f in pair]) - np.mean([meds[f] for f in fams if f not in pair])
    allp = [stat(p) for p in itertools.combinations(fams, 2)]; obs = stat(("COMA", "G10d"))
    pK2 = sum(1 for s in allp if s >= obs - 1e-12) / len(allp)
    P(f"K2 one-point-per-family label null {foot}: observed {obs:+.3f}; exact p = {pK2:.4f} over {len(allp)} pairs")
    OUT["controls"][f"K1_{foot}"] = k1; OUT["controls"][f"K2_{foot}"] = dict(obs=obs, p=pK2, n=len(allp), meds=meds)

# ---- section 6: within-family tests
QG = NS["QGALS"]
def fbul(q):
    Vd, Vb = q["Vdisk"], q["Vbul"]; i = len(Vd) - 1
    den = 0.7 * Vb[i] ** 2 + 0.5 * Vd[i] ** 2
    return float(0.7 * Vb[i] ** 2 / den) if den > 0 else float("nan")
FBUL = {q["name"]: fbul(q) for q in QG}
def wtests(foot, g10a, hud_m0, hud_m3, rng, boot=True, perm=None):
    T = []
    rg = np.array([g["res_grader"] for g in g10a]); rf = np.array([g["res_fixed"] for g in g10a])
    hr0 = np.array([x["res"] for x in hud_m0]); hr3 = np.array([x["res"] for x in hud_m3])
    if perm is not None:
        p1 = perm.permutation(len(rg)); rg, rf = rg[p1], rf[p1]
        p2 = perm.permutation(len(hr0)); hr0, hr3 = hr0[p2], hr3[p2]
    yg = [[g["F1_logy_grader"]] for g in g10a]; yf = [[g["F1_logy_fixed"]] for g in g10a]
    mb = [g["F4_logMb"] for g in g10a]; fb = [FBUL[g["name"]] for g in g10a]
    T.append(dict(test="W1a SPARC grader Ups: res vs log M_b | log y", **partial_spearman(mb, rg, yg, rng, boot)))
    T.append(dict(test="W1b SPARC fixed Ups 0.5/0.7: res vs log M_b | log y", **partial_spearman(mb, rf, yf, rng, boot)))
    T.append(dict(test="W2a SPARC grader Ups: res vs bulge share | log y", **partial_spearman(fb, rg, yg, rng, boot)))
    T.append(dict(test="W2b SPARC fixed Ups: res vs bulge share | log y", **partial_spearman(fb, rf, yf, rng, boot)))
    T.append(dict(test="W3a HUD record: res vs inclination | log y", **partial_spearman([x["inc"] for x in hud_m0], hr0,
                                                                                         [[x["logy"]] for x in hud_m0], rng, boot)))
    T.append(dict(test="W3b HUD M3 colour M*: res vs inclination | log y", **partial_spearman([x["inc"] for x in hud_m3], hr3,
                                                                                               [[x["logy"]] for x in hud_m3], rng, boot)))
    hs = holm([t["p"] for t in T])
    for t, h in zip(T, hs):
        t["holm"] = bool(h); t["word"] = "SIGNIFICANT" if h else ("SUGGESTIVE" if t["p"] < 0.05 else "NOISE")
    return T

WT = {}
for foot in FOOTS:
    g10a, _ = NS["g10a_per"](foot)
    rows = ROWS[foot]; inc = {r["name"]: r["F9_inc"] for r in rows if r["family"] == "HUD"}
    h0 = [dict(x, inc=inc[x["name"]]) for x in conv_rows(rows, foot, "M0", "Wolf", 0.0, cache) if x["family"] == "HUD"]
    h3 = [dict(x, inc=inc[x["name"]]) for x in conv_rows(rows, foot, "M3", "Wolf", 0.0, cache) if x["family"] == "HUD"]
    T = wtests(foot, g10a, h0, h3, np.random.default_rng(SEED + 2))
    WT[foot] = T
    P(f"\nsection 6 within-family tests, {foot} (Holm over 6):")
    for t in T:
        P(f"  {t['test']:55s} rho {t['rho']:+.3f} [{t['ci'][0]:+.2f},{t['ci'][1]:+.2f}] p {t['p']:.2e} n {t['n']} -> {t['word']}")
    # within-family shuffled null
    prng = np.random.default_rng(SEED + 3); nsurv = 0
    for _ in range(200):
        Tn = wtests(foot, g10a, h0, h3, None, boot=False, perm=prng)
        nsurv += any(t["holm"] for t in Tn)
    k2b = dict(shuffles=200, with_survivor=nsurv, pass_=bool(nsurv <= 10))
    P(f"K2b within-family shuffled null {foot}: {nsurv}/200 shuffles with a Holm survivor -> {'pass' if k2b['pass_'] else 'FAIL'}")
    if not k2b["pass_"]: FAIL.append(f"K2b {foot}")
    n1000 = 0
    for _ in range(1000):
        Tn = wtests(foot, g10a, h0, h3, None, boot=False, perm=prng)
        n1000 += any(t["holm"] for t in Tn)
    k2b["beside_1000_more"] = n1000
    P(f"  beside: 1000 further shuffles: {n1000}/1000 with a Holm survivor (nominal 50)")
    OUT["controls"][f"K2b_{foot}"] = k2b
    OUT["foot"][foot]["within"] = T
    OUT["foot"][foot]["hud_colour_n"] = sum(1 for x in h0 if x["name"] in COLM)

# readings (frozen rules)
def wd(foot, i): return WT[foot][i]["word"]
READ = {}
for foot in FOOTS:
    T = WT[foot]
    sparc_ml = (wd(foot, 0) != "NOISE") and (wd(foot, 1) == "NOISE" or np.sign(T[1]["rho"]) != np.sign(T[0]["rho"]))
    orbit = (T[2]["rho"] > 0 and T[3]["rho"] > 0 and wd(foot, 2) != "NOISE" and wd(foot, 3) != "NOISE")
    hud_same = wd(foot, 4) == wd(foot, 5)
    READ[foot] = dict(sparc_mass_trend="M/L-FIT CONVENTION" if sparc_ml else "NOT the M/L fit (survives a fixed SPS Upsilon)",
                      sparc_orbit_structure="SHARES the split's cause" if orbit else "does NOT share it (no bulge-share trend)",
                      hud_inclination=("unaffected by M/L (same word under M3); NOT SEPARABLE from orbit structure" if hud_same
                                       else "changes with M/L"))
    P(f"readings {foot}: SPARC mass trend -> {READ[foot]['sparc_mass_trend']}; bulge share -> {READ[foot]['sparc_orbit_structure']}; "
      f"HUD inclination -> {READ[foot]['hud_inclination']}")
OUT["readings"] = READ

# ---- section 5 (only if S1 SURVIVES on a footing)
for foot in FOOTS:
    if OUT["foot"][foot]["words"]["S1"] != "SURVIVES":
        P(f"section 5 {foot}: not run (S1 is {OUT['foot'][foot]['words']['S1']})"); continue
    rows = ROWS[foot]
    cell = [c for c in OUT["foot"][foot]["cells"] if c["M"] == "M3" and c["E"] == "Wolf" and c["b"] == 0.0][0]
    meds = cell["fam_meds"]
    cat = NS["SCAT"]
    sp_v = [cat[r["name"]]["Vflat"] for r in rows if r["family"] == "SPARC-R5" and r["name"] in cat and cat[r["name"]].get("Vflat", 0) > 0]
    Fr = lambda V, s: V * V / (V * V + 3 * s * s)
    hv = []
    for r in rows:
        if r["family"] == "HUD":
            x = RAW10[r["name"]]; hv.append(float(x["W50"]) / 2 / math.sin(math.radians(r["F9_inc"])))
    H = NS["L2"].HC.H
    L = NS["L2"].HC._leisman()
    fv = [float(L[nm]["W50"]) / 2 / math.sin(math.radians(float(H.T2[nm][4]))) for nm in H.FRN]
    agc = json.load(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/raw_cube_measure_agc114905_CD.json")))["row"]["central"]["v"]
    tdg = [Fr(float(t["V_rot_kms"]), float(t["sigma_HI_kms"])) for t in TDGT.values()]
    mcq = [Fr(v["Vrot"], math.sqrt(max(v["Vcor"] ** 2 - v["Vrot"] ** 2, 0) / 2)) for k, v in MCQK.items()
           if k not in NS["L2"].HC.MCQ_IN_SPARC]
    FROT = {"SPARC-R5": float(np.median([Fr(v, 10.0) for v in sp_v])), "HUD": float(np.median([Fr(v, 8.0) for v in hv])),
            "FRIDA": float(np.median([Fr(v, 8.0) for v in fv])), "AGC114905": Fr(agc, 8.0), "TDG": float(np.median(tdg)),
            "MCQ": float(np.median(mcq)), "COMA": 0.0, "G10d": 0.1}
    fams = list(FROT); x = np.array([FROT[f] for f in fams]); yv = np.array([meds[f] for f in fams])
    A = np.column_stack([np.ones(len(x)), x]); (a, bb), *_ = np.linalg.lstsq(A, yv, rcond=None)
    rms = float(np.sqrt(np.mean((yv - A @ [a, bb]) ** 2)))
    P(f"section 5 {foot} (M3/Wolf/b=0, one point per family): residual = {a:+.3f} {bb:+.3f} F_rot; rms {rms:.3f} dex -> "
      f"{'single F_rot term describes the families' if rms <= 0.1 else 'a single F_rot term does NOT describe them (rms > 0.1)'}")
    for f in fams: P(f"    {f:10s} F_rot {FROT[f]:.2f}  median {meds[f]:+.3f}  fit {a + bb * FROT[f]:+.3f}")
    pred = dict(dSph_GC=a, S0_lo=a + bb * 0.5, S0_hi=a + bb * 0.8)
    P(f"  frozen prediction: dSphs and globulars (F_rot ~ 0) {a:+.2f}; S0 discs (F_rot 0.5-0.8) {pred['S0_lo']:+.2f} to {pred['S0_hi']:+.2f}")
    P("  known (not blind) beside: Pal 4 -0.29, NGC 2419 -0.11, Pal 14 -0.17 (CLU1); classical dSphs, form B own clocks +0.28 / +0.24 (KSD1)")
    OUT["foot"][foot]["phenomenology"] = dict(F_rot=FROT, a=float(a), b_rot=float(bb), rms=rms, prediction=pred)

# ---- MUTATE: K0 must fail
OUT["fail"] = FAIL
if MUT:
    bite = all(OUT["foot"][f]["K0"]["COMA"]["dev"] > 1e-9 for f in FOOTS)
    P(f"\nMUTATE: K0 COMA family median must fail on both footings -> {'bites' if bite else 'DOES NOT BITE'}")
    OUT["mutate_bites"] = bite
P(f"\ncontrols failing: {FAIL if FAIL else 'none'}")
OUT["log"] = LOG
json.dump(OUT, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n")
sys.exit(1 if FAIL else 0)
