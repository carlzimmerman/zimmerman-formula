#!/usr/bin/env python3
"""HIW1: red team of the conversion HI line width -> circular speed behind UDP1's gas-rich UDG low.
Criteria: FROZEN_CRITERIA.md (hash in CRITERIA_SHA256.txt, frozen before any corrected residual).

    python3 hiw1.py            -> hiw1.out, hiw1.json, hiw1_table.csv
    python3 hiw1.py --mutate   -> hiw1_MUTATE.out (nu = 1: form B must equal Newton)

Prediction side copied from UDP1 (closure_2026_11_19/UDP1_udg_population_host_field/udp1.py: gl, the HUD point mass
at 3 r_h, the FRIDA FRD1-scaled local law, boot_median).  Only the data-side V_c and the step-5 mass inputs change.
Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings never pooled.  No particle."""
import os, sys, json, math, csv
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "hiw1_MUTATE" if MUT else "hiw1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
LN10 = math.log(10.0)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0_MOND = 1.2e-10
S_SYS_ROT, S_INC_HUD = 0.10, 0.27

# ------------------------------------------------------------- UDP1 (copied): law, boot_median
def gl(gN):
    gN = np.asarray(gN, float)
    if MUT: return gN
    return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals); sds = np.asarray(sds); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(np.median(vals)), ci95=[float(q[0]), float(q[2])], n=int(n))

# ------------------------------------------------------------- inputs
DATA = os.path.join(REPO, "real_research", "data")
FRD = os.path.join(CL, "FRD1_frida_udg_sealed_prediction")
def vtab(fn):
    L = [l.rstrip("\n").split("\t") for l in open(fn) if not l.startswith("#") and l.strip()]
    h = [x.strip() for x in L[0]]
    return [dict(zip(h, [x.strip() for x in r])) for r in L[3:]]
T2 = {  # FRD1's transcription of FRIDA I Table 2: D_H, eD, M_HI[1e8], (lo, hi), i_HI, ei, R_HI, R50, Rb
 "AGC 103435": (28.5, 3.5, 2.0, (0.5, 0.5), 30, 11, 4.5, 2.9, 3.3), "AGC 114905": (75.7, 5.2, 10.0, (1.3, 1.4), 31, 4, 11.4, 7.5, 8.5),
 "AGC 121790": (40.0, 3.9, 9.2, (1.7, 1.9), 37, 3, 9.4, 6.1, 6.2), "AGC 189096": (60.0, 4.7, 9.2, (1.4, 1.5), 43, 3, 10.3, 7.0, 7.7),
 "AGC 198477": (77.9, 5.3, 35.8, (4.7, 5.0), 49, 4, 19.0, 12.1, 13.5), "AGC 198540": (63.4, 4.8, 17.6, (2.5, 2.8), 27, 5, 15.0, 14.2, 19.2),
 "AGC 219199": (39.3, 3.9, 5.7, (1.1, 1.2), 24, 7, 7.3, 4.7, 5.0), "AGC 226721": (43.5, 4.0, 5.1, (0.9, 1.0), 50, 5, 7.3, 4.9, 5.3),
 "AGC 238961": (67.8, 4.9, 9.1, (1.3, 1.4), 43, 6, 9.4, 6.1, 5.0), "AGC 238984": (107.0, 6.3, 11.1, (1.3, 1.4), 45, 7, 11.4, 8.6, 7.0),
 "AGC 242019": (28.9, 7.5, 6.7, (3.0, 3.9), 64, 3, 8.8, 6.3, 5.9), "AGC 258576": (79.4, 5.4, 22.1, (2.9, 3.1), 55, 2, 16.5, 11.7, 12.5)}
SIG = {}
for nm in T2:
    a = np.loadtxt(os.path.join(FRD, "inputs", "sigma_hi", nm.replace(" ", "") + "_SigmaHI.dat"), comments="#")
    SIG[nm] = (a[:, 0], a[:, 1])

# median FRIDA Sigma_HI profile in units of R_50,HI (normalised to unit HI mass)
XG = np.linspace(0.01, 2.6, 260)
def prof_on(nm, xg):
    R, S = SIG[nm]; x = R / T2[nm][7]
    s = np.interp(xg, x, S, left=S[0], right=0.0); s[xg > x[-1]] = 0.0
    return s / TRAPZ(s * xg, xg)
PALL = np.array([prof_on(nm, XG) for nm in T2])
PMED = np.median(PALL, axis=0)
XLAST_MED = float(np.median([SIG[nm][0][-1] / T2[nm][7] for nm in T2]))
RATIO_R50_RHI = float(np.median([T2[nm][7] / T2[nm][6] for nm in T2]))

# ------------------------------------------------------------- forward model of the HI profile (units of V_f)
NPHI = 72
PHI = (np.arange(NPHI) + 0.5) * 2 * math.pi / NPHI
def make_profile(xg, sig):
    m = sig > 0
    xg, sig = xg[m], sig[m]
    ls = np.log(np.maximum(sig, 1e-6)); lx = np.log(xg)
    X = -np.gradient(gaussian_filter1d(ls, 2), lx)           # -dln Sigma / dln R
    X = np.maximum(X, 0.0)
    w = sig * xg * np.gradient(xg)
    return dict(x=xg, w=w / w.sum(), X=X)
PROF_MED = make_profile(XG, PMED)

DU = 0.004
def w50_units(sini, s, rt, adc, prof):
    """W50 / V_f for a disc seen at sin i, turbulence s = sigma / V_f, V_c(x) = 1 - exp(-x / rt)."""
    x, w, X = prof["x"], prof["w"], prof["X"]
    vc = 1.0 - np.exp(-x / rt)
    v2 = vc * vc - (s * s * X if adc else 0.0)
    vr = np.sqrt(np.maximum(v2, 0.0))
    umax = sini + 6 * s + 0.05
    nb = int(2 * umax / DU) + 1
    edges = np.linspace(-umax, umax, nb + 1)
    u = (vr[:, None] * sini * np.cos(PHI)[None, :]).ravel()
    ww = np.repeat(w, NPHI) / NPHI
    h, _ = np.histogram(u, bins=edges, weights=ww)
    if s > 0: h = gaussian_filter1d(h, s / (edges[1] - edges[0]), mode="constant")
    c = 0.5 * (edges[1:] + edges[:-1])
    r = c >= 0; cr, hr = c[r], h[r]
    pk = hr.max(); idx = np.where(hr >= 0.5 * pk)[0][-1]
    if idx + 1 >= len(hr): return 2 * cr[idx]
    f = (hr[idx] - 0.5 * pk) / (hr[idx] - hr[idx + 1])
    return 2 * (cr[idx] + f * (cr[idx + 1] - cr[idx]))

# tables T(cos i, log s) for the median profile
CI = np.linspace(0.0, 0.985, 60)
LS = np.linspace(math.log(0.02), math.log(3.0), 60)
TABS = {}
def table(rt, adc):
    k = (rt, adc)
    if k not in TABS:
        T = np.empty((len(CI), len(LS)))
        for a, c in enumerate(CI):
            si = math.sqrt(1 - c * c)
            for b, l in enumerate(LS):
                T[a, b] = w50_units(si, math.exp(l), rt, adc, PROF_MED)
        TABS[k] = T
    return TABS[k]
def interp_T(T, ci, s):
    ci = np.clip(np.asarray(ci, float), CI[0], CI[-1]); l = np.clip(np.log(s), LS[0], LS[-1])
    fa = (ci - CI[0]) / (CI[1] - CI[0]); a = np.minimum(fa.astype(int), len(CI) - 2); ta = fa - a
    fb = (l - LS[0]) / (LS[1] - LS[0]); b = int(min(int(fb), len(LS) - 2)); tb = fb - b
    return ((1 - ta) * (1 - tb) * T[a, b] + ta * (1 - tb) * T[a + 1, b] + (1 - ta) * tb * T[a, b + 1] + ta * tb * T[a + 1, b + 1])

# inclination grid for the statistical model
NCI = 200
CIG = (np.arange(NCI) + 0.5) / NCI
def qobs(ci, q0): return np.sqrt(ci * ci * (1 - q0 * q0) + q0 * q0)
def wmedian(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); return float(np.interp(0.5 * c[-1], c, v[o]))

def solve_vf_fixed(W, sini, sig, rt, adc):
    T = table(rt, adc); ci = math.sqrt(max(1 - sini * sini, 0.0))
    f = lambda V: V * float(interp_T(T, ci, sig / V)) - W
    lo, hi = 0.3, 2000.0
    if f(lo) > 0: return lo        # width below the turbulent floor: V_f -> 0 (floor)
    return brentq(f, lo, hi, xtol=1e-4)
def stat_wmodel(V, sig, rt, adc, q0, beta):
    T = table(rt, adc)
    Wi = V * interp_T(T, CIG, sig / V)
    w = np.maximum(Wi, 1e-3) ** (-0.75) * qobs(CIG, q0) ** beta
    return Wi, w
def solve_vf_stat(W, sig, rt, adc, q0, beta):
    f = lambda V: wmedian(*stat_wmodel(V, sig, rt, adc, q0, beta)) - W
    lo, hi = 0.3, 2000.0
    if f(lo) > 0: return lo
    return brentq(f, lo, hi, xtol=1e-4)
def frac_round(V, sig, rt, adc, q0, beta, cut=0.7):
    Wi, w = stat_wmodel(V, sig, rt, adc, q0, beta)
    return float(np.sum(w * (qobs(CIG, q0) > cut)) / np.sum(w))

# ------------------------------------------------------------- HUD rows (UDP1 copy)
GR_DEF, MSUN_R, MLR = 0.35, 4.65, 0.77
DUR = {r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_sdss_durbala2020_t1.tsv"))}
HUD = []; FRL = {}
for r in vtab(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")):
    if not r["AGC"].isdigit(): continue
    nm = "AGC " + r["AGC"]
    W, eW, D, lhi, rh, Mg, Ag = (float(r[k]) for k in ("W50", "e_W50", "Dist", "logMHI", "rh", "gMAG", "Ag"))
    if nm in T2: FRL[nm] = dict(W=W, eW=eW, rh=rh); continue
    Lr = 10 ** (-0.4 * (Mg - Ag - GR_DEF - MSUN_R))
    ba = DUR.get(r["AGC"], {}).get("b/a", "")
    HUD.append(dict(name=nm, W=W, eW=eW, D=D, MHI=10 ** lhi, Lr=Lr, rh=rh, ba=float(ba) if ba else None,
                    s=math.sqrt(math.sqrt(((2 / LN10) * eW / W) ** 2 + S_INC_HUD ** 2) ** 2 + S_SYS_ROT ** 2)))
FRT = {(r["galaxy"], r["footing"]): r for r in csv.DictReader(open(os.path.join(FRD, "prediction_table.csv")))}
FRJ = json.load(open(os.path.join(FRD, "frd1_results.json")))
FRN = [n for n in ("AGC 103435", "AGC 121790", "AGC 189096", "AGC 198540", "AGC 219199", "AGC 226721", "AGC 238961",
                   "AGC 238984", "AGC 242019", "AGC 258576") if n in FRL]   # UDP1's FRIDA rows (Leisman W50 present)
FRIDA_PROF = {nm: make_profile(XG, prof_on(nm, XG)) for nm in FRN}

def hud_pred(h, law, foot, Pm):
    dfac = 70.0 / Pm["H0"]
    Mb = MLR * Pm["ml"] * h["Lr"] * dfac ** 2 + Pm["he"] * Pm["hi"] * h["MHI"] * dfac ** 2
    R = 3 * h["rh"] * dfac * KPC
    gN = G * Mb * MSUN / R ** 2
    if law == "N": g = gN
    else:
        a0 = A0_MOND if law == "M" else A0[foot]
        g = float(gl(np.array([gN / a0]))[0]) * a0
    return g, R, Mb
def hud_R50HI(h, Pm):   # Wang+2016 HI size-mass (D_HI at 1 Msun/pc^2, kpc) x FRIDA's median R50 / R_HI
    MHI = Pm["hi"] * h["MHI"] * (70.0 / Pm["H0"]) ** 2
    return 0.5 * 10 ** (0.506 * math.log10(MHI) - 3.293) * RATIO_R50_RHI

def hud_vc(h, Pm, betas):
    """data-side circular speed at R = 3 r_h (km/s) under the chain Pm."""
    sig, rt, adc = Pm["sig"], Pm["rt"], Pm["adc"]
    est = Pm["inc"]
    if est == "udp1":
        return h["W"] / (2 * 0.866)
    if est == "durbala":
        if h["ba"] is None: return None
        q0 = Pm["q0"]; c2 = (h["ba"] ** 2 - q0 ** 2) / (1 - q0 ** 2)
        ci = min(math.sqrt(max(c2, 0.0)), math.cos(math.radians(20.0)))
        Vf = solve_vf_fixed(h["W"], math.sqrt(1 - ci * ci), sig, rt, adc)
    else:
        Vf = solve_vf_stat(h["W"], sig, rt, adc, Pm["q0"], betas[(Pm["q0"], sig, rt, adc, est)])
    if Pm.get("asym"): return Vf
    R = 3 * h["rh"] * (70.0 / Pm["H0"]); x = R / hud_R50HI(h, Pm)
    return Vf * (1 - math.exp(-x / rt))

def calibrate_beta(Pm, target):
    if Pm["inc"] == "stat_beta0": return 0.0
    sig, rt, adc, q0 = Pm["sig"], Pm["rt"], Pm["adc"], Pm["q0"]
    def frac(beta):
        fs = []
        for h in HUD:
            V = solve_vf_stat(h["W"], sig, rt, adc, q0, beta)
            fs.append(frac_round(V, sig, rt, adc, q0, beta))
        return float(np.mean(fs))
    f0 = frac(0.0)
    if f0 >= target: return 0.0
    lo, hi = 0.0, 12.0
    if frac(hi) < target: return hi
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if frac(mid) < target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

# ------------------------------------------------------------- FRIDA rows
def frida_vc(nm, Pm):
    """observed V_c averaged over R_50,HI..R_last (FRD1's V_flat window) from Leisman W50 at FRIDA i."""
    W = FRL[nm]["W"]; inc, ei = T2[nm][4], T2[nm][5]
    i = inc + Pm["di"] * ei
    i = min(max(i, 5.0), 89.0)
    if Pm["inc"] == "udp1_frida": return W / (2 * math.sin(math.radians(inc)))
    prof = FRIDA_PROF[nm]; sig, rt, adc = Pm["sig"], Pm["rt"], Pm["adc"]
    si = math.sin(math.radians(i))
    f = lambda V: V * w50_units(si, sig / V, rt, adc, prof) - W
    Vf = 0.3 if f(0.3) > 0 else brentq(f, 0.3, 2000.0, xtol=1e-3)
    xl = SIG[nm][0][-1] / T2[nm][7]; xx = np.linspace(1.0, max(xl, 1.0001), 50)
    return Vf * float(np.mean(1 - np.exp(-xx / rt)))
def frida_pred(nm, law, foot, Pm):
    """UDP1 (copied): FRD1 full-disc law scaled local law at R_last; mass factor from M/L and HI scale."""
    t = FRT[(nm, foot)]; gj = FRJ["galaxies"][nm]
    Rl = float(t["Rlast_kpc"]) * KPC; Vn = float(t["Vflat_newton"]) * 1e3
    Ms, Mg = gj["Mstar_central"], gj["Mgas"]
    fm = (Ms * Pm["ml"] + Mg * Pm["hi"] * Pm["he"] / 1.33) / (Ms + Mg)
    gN = Vn ** 2 / Rl * fm
    gB_frd = (float(t["Vflat_law"]) * 1e3) ** 2 / Rl
    scale = gB_frd / (float(gl(np.array([Vn ** 2 / Rl / A0[foot]]))[0]) * A0[foot])
    if law == "N": return gN, Rl
    a0 = A0_MOND if law == "M" else A0[foot]
    return float(gl(np.array([gN / a0]))[0]) * a0 * scale, Rl
def frida_s(nm):
    W, eW = FRL[nm]["W"], FRL[nm]["eW"]; inc, ei = T2[nm][4], T2[nm][5]
    sm = (2 / LN10) * math.sqrt((eW / W) ** 2 + (math.radians(ei) / math.tan(math.radians(inc))) ** 2)
    return math.sqrt(sm ** 2 + S_SYS_ROT ** 2)

# ------------------------------------------------------------- the chain
CENTRAL = dict(inc="stat", q0=0.35, rt=0.5, sig=8.0, adc=True, H0=70.0, hi=1.0, he=1.33, ml=1.0, di=0.0)
UDP1_SET = dict(CENTRAL, inc="udp1")
VARIANTS = [  # (name, changes, direction label)
    ("inc = UDP1 i 60 deg", dict(inc="udp1")), ("inc = Durbala b/a per galaxy", dict(inc="durbala")),
    ("inc stat, beta = 0", dict(inc="stat_beta0")), ("q0 = 0.2", dict(q0=0.2)), ("q0 = 0.5", dict(q0=0.5)),
    ("R_t = 0.25 R50", dict(rt=0.25)), ("R_t = 1.0 R50", dict(rt=1.0)), ("sigma = 6", dict(sig=6.0)),
    ("sigma = 10", dict(sig=10.0)), ("ADC off", dict(adc=False)), ("H0 = 67", dict(H0=67.0)), ("H0 = 74", dict(H0=74.0)),
    ("HI x0.9", dict(hi=0.9)), ("HI x1.1", dict(hi=1.1)), ("helium 1.36", dict(he=1.36)), ("M/L x0.5", dict(ml=0.5)),
    ("M/L x2", dict(ml=2.0)), ("FRIDA i - 1 sigma", dict(di=-1.0)), ("FRIDA i + 1 sigma", dict(di=1.0))]
BAR = None
def target_frac():
    v = [h["ba"] for h in HUD if h["ba"] is not None]
    return float(np.mean(np.array(v) > 0.7)), len(v)
BETAS = {}
def beta_for(Pm, target):
    est = Pm["inc"]
    if est not in ("stat", "stat_beta0"): return
    k = (Pm["q0"], Pm["sig"], Pm["rt"], Pm["adc"], est)
    if k not in BETAS: BETAS[k] = calibrate_beta(Pm, target)

def run_chain(Pm, target, laws=("B", "N", "M"), feet=("canonical", "alt")):
    beta_for(Pm, target)
    out = {}
    hv = [hud_vc(h, Pm, BETAS) for h in HUD]
    fv = {nm: frida_vc(nm, Pm) for nm in FRN}
    for foot in feet:
        for law in laws:
            if law != "B" and foot == "alt": continue
            dh, sh = [], []
            for h, V in zip(HUD, hv):
                if V is None: continue
                g, R, _ = hud_pred(h, law, foot, Pm)
                dh.append(math.log10((V * 1e3) ** 2 / R / g)); sh.append(h["s"])
            df, sf = [], []
            for nm in FRN:
                g, R = frida_pred(nm, law, foot, Pm)
                df.append(math.log10((fv[nm] * 1e3) ** 2 / R / g)); sf.append(frida_s(nm))
            out[(law, foot)] = dict(H=boot_median(dh, sh), F=boot_median(df, sf), Hrows=dh, Frows=df)
    out["_hv"] = hv; out["_fv"] = fv
    return out

def word(ch_central, ch_best):
    Hc, Fc = ch_central["H"]["ci95"][1], ch_central["F"]["ci95"][1]
    Hb, Fb = ch_best["H"]["ci95"][1], ch_best["F"]["ci95"][1]
    if Hc >= -0.10 and Fc >= -0.10: return "LOW EXPLAINED BY CONVERSION"
    if Hb < -0.10 and Fb < -0.10: return "LOW STANDS"
    return "NO VERDICT"

def fmt(b): return f"{b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] (n {b['n']})"

if __name__ == "__main__":
    P(f"HIW1 {'MUTATE (nu = 1)' if MUT else ''}  HUD rows {len(HUD)}, FRIDA rows {len(FRN)}; median FRIDA profile from 12; "
      f"x_last median {XLAST_MED:.2f} R50; R50/R_HI median {RATIO_R50_RHI:.3f}")
    tf, nba = target_frac(); P(f"Durbala b/a for {nba} of {len(HUD)} HUDs; fraction b/a > 0.7 = {tf:.3f} (beta target); median b/a "
                               f"{np.median([h['ba'] for h in HUD if h['ba'] is not None]):.2f}")
    # KB2: thin limit
    kb2 = w50_units(0.7, 1e-4, 1e-3, False, PROF_MED) / (2 * 0.7)
    P(f"KB2 sigma -> 0, flat curve, ADC off: W50 / (2 V sin i) = {kb2:.4f}  {'PASS' if abs(kb2 - 1) < 0.02 else 'FAIL'}")
    # KB1: UDP1 reproduction
    base = run_chain(dict(UDP1_SET), tf, laws=("B", "N"))
    PmF = dict(UDP1_SET); PmF["inc"] = "udp1_frida"
    fv0 = {nm: frida_vc(nm, PmF) for nm in FRN}
    df0 = []
    for nm in FRN:
        g, R = frida_pred(nm, "B", "canonical", PmF); df0.append(math.log10((fv0[nm] * 1e3) ** 2 / R / g))
    kh = base[("B", "canonical")]["H"]["median"]; kf = float(np.median(df0))
    P(f"KB1 UDP1 reproduction: HUD median {kh:+.4f} (UDP1 -0.698), FRIDA median {kf:+.4f} (UDP1 -0.376): "
      f"{'PASS' if abs(kh + 0.698) < 0.005 and abs(kf + 0.376) < 0.005 else 'FAIL'}")
    P(f"     Newton HUD median under UDP1's conversion: {base[('N', 'canonical')]['H']['median']:+.3f}")
    if MUT:
        c = run_chain(dict(CENTRAL), tf, laws=("B", "N"), feet=("canonical",))
        d = max(abs(a - b) for a, b in zip(c[("B", "canonical")]["Hrows"], c[("N", "canonical")]["Hrows"]))
        P(f"KB3 MUTATE: max |Delta_B - Delta_N| over HUD rows = {d:.2e}  {'PASS' if d < 1e-12 else 'FAIL'}")
        open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit()

    # central
    cen = run_chain(dict(CENTRAL), tf)
    kcen = (CENTRAL["q0"], CENTRAL["sig"], CENTRAL["rt"], CENTRAL["adc"], "stat")
    P(f"KB4 beta (central) = {BETAS[kcen]:.3f}; model fraction b/a > 0.7 reproduces {tf:.3f}"
      + (" (beta clipped at 0: random orientation already gives >= target)" if BETAS[kcen] == 0 else ""))
    hv = np.array([v for v in cen["_hv"]]); w = np.array([h["W"] for h in HUD])
    P(f"central V_c / (W50 / 2 x 0.866), HUD median {np.median(hv / (w / (2 * 0.866))):.3f}")
    P("")
    P("== Central chain (stat inclination q0 0.35, R_t 0.5 R50, sigma 8, ADC on, H0 70) ==")
    for (law, foot), lab in ((("B", "canonical"), "form B canonical"), (("B", "alt"), "form B alt"),
                             (("N", "canonical"), "Newton"), (("M", "canonical"), "MOND a0 1.2e-10")):
        P(f"  {lab:18s} HUD {fmt(cen[(law, foot)]['H'])}   FRIDA {fmt(cen[(law, foot)]['F'])}")
    P("")
    P("== One-at-a-time variants (form B canonical; HUD | FRIDA medians [95 % upper]) ==")
    res = {"central": cen}
    for nm_, ch in VARIANTS:
        Pm = dict(CENTRAL); Pm.update(ch)
        r = run_chain(Pm, tf, laws=("B",), feet=("canonical", "alt")); res[nm_] = r
        a, b = r[("B", "canonical")]["H"], r[("B", "canonical")]["F"]
        P(f"  {nm_:30s} HUD {a['median']:+.3f} [{a['ci95'][1]:+.3f}] n {a['n']:3d} | FRIDA {b['median']:+.3f} [{b['ci95'][1]:+.3f}]")
    # most favourable corner: per element, the end that raised the HUD (and FRIDA) median most
    groups = [["inc = UDP1 i 60 deg", "inc = Durbala b/a per galaxy", "inc stat, beta = 0", "q0 = 0.2", "q0 = 0.5"],
              ["R_t = 0.25 R50", "R_t = 1.0 R50"], ["sigma = 6", "sigma = 10"], ["ADC off"], ["H0 = 67", "H0 = 74"],
              ["HI x0.9", "HI x1.1"], ["helium 1.36"], ["M/L x0.5", "M/L x2"], ["FRIDA i - 1 sigma", "FRIDA i + 1 sigma"]]
    best = dict(CENTRAL); picks = []
    c0H = cen[("B", "canonical")]["H"]["median"]; c0F = cen[("B", "canonical")]["F"]["median"]
    for gname in groups:
        sc = [(res[g][("B", "canonical")]["H"]["median"] - c0H + res[g][("B", "canonical")]["F"]["median"] - c0F, g) for g in gname]
        d, g = max(sc)
        if d > 0:
            ch = dict(VARIANTS)[g]
            if "inc" in ch or "q0" in ch:   # inclination estimator and q0 combine only within the stat model
                pass
            best.update(ch); picks.append(g)
    P(f"  most favourable corner picks: {picks}")
    bc = run_chain(best, tf); res["best"] = bc
    for (law, foot), lab in ((("B", "canonical"), "form B canonical"), (("B", "alt"), "form B alt"),
                             (("N", "canonical"), "Newton"), (("M", "canonical"), "MOND a0 1.2e-10")):
        P(f"  corner {lab:18s} HUD {fmt(bc[(law, foot)]['H'])}   FRIDA {fmt(bc[(law, foot)]['F'])}")
    # least favourable corner (for the bracket's lower end)
    worst = dict(CENTRAL); wp = []
    for gname in groups:
        sc = [(res[g][("B", "canonical")]["H"]["median"] - c0H + res[g][("B", "canonical")]["F"]["median"] - c0F, g) for g in gname]
        d, g = min(sc)
        if d < 0: worst.update(dict(VARIANTS)[g]); wp.append(g)
    wc = run_chain(worst, tf, laws=("B",), feet=("canonical",)); res["worst"] = wc
    P(f"  least favourable corner {wp}: HUD {fmt(wc[('B', 'canonical')]['H'])}  FRIDA {fmt(wc[('B', 'canonical')]['F'])}")
    P("")
    # words
    for foot in ("canonical", "alt"):
        W0 = word(cen[("B", foot)], bc[("B", foot)])
        flips = []
        for nm_, ch in VARIANTS:
            Wv = word(res[nm_][("B", foot)], bc[("B", foot)])
            if Wv != W0: flips.append(f"{nm_} -> {Wv}")
        P(f"WORD [{foot}]: {W0}" + (f"  FRAGILE: {'; '.join(flips)}" if flips else "  (no single flip)"))
    # reported variants
    P("")
    P("== Reported (not in the word) ==")
    Pm = dict(CENTRAL, asym=True); r = run_chain(Pm, tf, laws=("B",), feet=("canonical",))
    P(f"  HUD V_c = asymptotic V_f (not V_c at 3 r_h): HUD {fmt(r[('B', 'canonical')]['H'])}")
    Pm = dict(CENTRAL, di=-2.0); r = run_chain(Pm, tf, laws=("B",), feet=("canonical",))
    P(f"  FRIDA i - 2 sigma: FRIDA {fmt(r[('B', 'canonical')]['F'])}")
    # Hu+2023 b/a > 0.7 fraction (0.56 of 203 HUDs-B, re-measured SDSS mosaics) as the beta target
    BETAS_SAVE = dict(BETAS); BETAS.clear()
    r = run_chain(dict(CENTRAL), 114 / 203, laws=("B",), feet=("canonical",))
    P(f"  beta target = Hu+2023's 114/203 = 0.562 (beta {BETAS[kcen]:.2f}): HUD {fmt(r[('B', 'canonical')]['H'])}")
    for q in (0.2, 0.5):
        Pm = dict(CENTRAL, q0=q); r = run_chain(Pm, 114 / 203, laws=("B",), feet=("canonical",))
        P(f"     with q0 {q}: beta {BETAS[(q, 8.0, 0.5, True, 'stat')]:.2f}, HUD {fmt(r[('B', 'canonical')]['H'])}")
    BETAS.clear(); BETAS.update(BETAS_SAVE)
    # Durbala subset b/a <= 0.7 (Hu+2023's cut)
    keep = [h for h in HUD if h["ba"] is not None and h["ba"] <= 0.7]
    full = list(HUD); HUD[:] = keep
    r = run_chain(dict(CENTRAL, inc="durbala"), tf, laws=("B",), feet=("canonical",))
    P(f"  Durbala per-galaxy i, only b/a <= 0.7 (Hu's cut): HUD {fmt(r[('B', 'canonical')]['H'])}")
    HUD[:] = full
    # the inclination the HUD class would need (UDP1 conversion otherwise): sin i such that median -> 0
    need = 0.866 / 10 ** (-c0H / 2)
    P(f"  sin i that would zero the central HUD median at fixed conversion: {need:.3f} (i = {math.degrees(math.asin(min(need, 1))):.1f} deg) "
      f"for every galaxy")

    # route E: empirical K from dwarfs with resolved kinematics + a100 W50
    P("")
    P("== Route E (empirical): K = V_c,resolved / [W50_a100 / (2 sin i)] ==")
    A100 = {r["AGC"].strip(): r for r in vtab(os.path.join(DATA, "alfalfa_a100_haynes2018.tsv"))}
    cal = []
    for ln in open(os.path.join(DATA, "faint_rotators_mcquinn2022", "apjac9285t2_mrt.txt")):
        p = ln.split()
        if len(p) < 18 or not p[0].startswith("AGC"): continue
        ag = p[0][3:]
        if ag in A100 and A100[ag]["W50"]:
            cal.append(dict(src="McQuinn22", name=p[0], i=float(p[4]), V=float(p[14]), W=float(A100[ag]["W50"]), edge=True))
    dpos = [(float(r["RAJ2000"]), float(r["DEJ2000"]), r["AGC"].strip(), float(r["Dist"])) for r in DUR.values() if r["RAJ2000"]]
    dra = np.array([d[0] for d in dpos]); dde = np.array([d[1] for d in dpos])
    for r in vtab(os.path.join(DATA, "sparc_lelli2016_table1_pos.tsv")):
        try:
            ra, de, Vf, inc, Q, D = float(r["_RAJ2000"]), float(r["_DEJ2000"]), float(r["Vflat"]), float(r["i"]), int(r["Qual"]), float(r["Dist"])
        except ValueError: continue
        if Vf <= 0 or Vf > 80 or Q >= 3 or inc < 30: continue
        sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(de)) * np.sin(np.radians(dde)) + np.cos(np.radians(de)) * np.cos(np.radians(dde)) * np.cos(np.radians(dra - ra)), -1, 1))) * 60
        j = int(np.argmin(sep))
        if sep[j] > 1.0: continue
        ag = dpos[j][2]
        if ag in A100 and A100[ag]["W50"] and abs(dpos[j][3] - D) / D < 0.5:
            cal.append(dict(src="SPARC", name=r["Name"], i=inc, V=Vf, W=float(A100[ag]["W50"]), edge=False))
    Ks, Km = [], []
    for c in cal:
        si = math.sin(math.radians(c["i"])); k = c["V"] / (c["W"] / (2 * si)); Ks.append(k)
        Vf = solve_vf_fixed(c["W"], si, 8.0, 0.5, True)
        Vm = Vf * (1 - math.exp(-XLAST_MED / 0.5)) if c["edge"] else Vf
        Km.append(Vm / (c["W"] / (2 * si)))
        P(f"  {c['src']:9s} {c['name']:10s} i {c['i']:4.0f} W50 {c['W']:5.0f} V_res {c['V']:5.1f}  K {k:.2f}  route-M K {Km[-1]:.2f}")
    if Ks:
        bk = boot_median(Ks, np.zeros(len(Ks)))
        P(f"  median K = {bk['median']:.3f} [{bk['ci95'][0]:.3f}, {bk['ci95'][1]:.3f}] (n {len(Ks)}); route M central median K = "
          f"{np.median(Km):.3f}; difference {abs(np.median(Km) / bk['median'] - 1) * 100:.0f} % "
          f"{'FLAG (> 15 %)' if abs(np.median(Km) / bk['median'] - 1) > 0.15 else '(within 15 %)'}")
        lowW = [k for k, c in zip(Ks, cal) if c["W"] < 80]
        if lowW: P(f"  W50 < 80 km/s subset: median K {np.median(lowW):.3f} (n {len(lowW)})")
        P(f"  HUD median shift if route E's K replaces route M (UDP1 i): {2 * math.log10(bk['median']):+.3f} dex")

    # resolved-curve check
    P("")
    P("== Resolved UDG curves vs width-based V (route M central at the paper's i) ==")
    RES = [("AGC 114905", 31.0, 26.9, "Mancera Pina+2024 outer V_c (UD1)"),
           ("AGC 242019", 64.0, None, "FRIDA I i; Shi+2021 V_max: see RESULT (literature)")]
    for nm, i, Vr, src in RES:
        W = FRL[nm]["W"] if nm in FRL else None
        if W is None: continue
        si = math.sin(math.radians(i)); Vf = solve_vf_fixed(W, si, 8.0, 0.5, True)
        P(f"  {nm}: W50 {W:.0f}, W50/(2 sin i) {W / 2 / si:.1f}, route M V_f {Vf:.1f}" + (f", resolved {Vr} ({src}); ratio {Vf / Vr:.2f}" if Vr else f"  [{src}]"))

    js = {"lane": "HIW1", "date": "2026-11-19", "beta": {str(k): v for k, v in BETAS.items()},
          "central": {f"{k[0]}_{k[1]}": {"H": v["H"], "F": v["F"]} for k, v in cen.items() if isinstance(k, tuple)},
          "best": {f"{k[0]}_{k[1]}": {"H": v["H"], "F": v["F"]} for k, v in bc.items() if isinstance(k, tuple)},
          "variants": {n: {"H": res[n][("B", "canonical")]["H"], "F": res[n][("B", "canonical")]["F"]} for n, _ in VARIANTS}}
    json.dump(js, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
    with open(os.path.join(HERE, TAG + "_table.csv"), "w") as f:
        f.write("name,set,W50,Vc_udp1,Vc_central,D_B_can_udp1,D_B_can_central,D_N_central,D_M_central\n")
        for k, h in enumerate(HUD):
            f.write(f"{h['name']},HUD,{h['W']},{h['W'] / 1.732:.2f},{cen['_hv'][k]:.2f},{base[('B', 'canonical')]['Hrows'][k]:.4f},"
                    f"{cen[('B', 'canonical')]['Hrows'][k]:.4f},{cen[('N', 'canonical')]['Hrows'][k]:.4f},{cen[('M', 'canonical')]['Hrows'][k]:.4f}\n")
        for k, nm in enumerate(FRN):
            f.write(f"{nm},FRIDA,{FRL[nm]['W']},{fv0[nm]:.2f},{cen['_fv'][nm]:.2f},{df0[k]:.4f},{cen[('B', 'canonical')]['Frows'][k]:.4f},"
                    f"{cen[('N', 'canonical')]['Frows'][k]:.4f},{cen[('M', 'canonical')]['Frows'][k]:.4f}\n")
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
