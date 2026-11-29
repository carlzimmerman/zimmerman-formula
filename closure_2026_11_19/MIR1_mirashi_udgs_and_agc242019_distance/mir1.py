#!/usr/bin/env python3
"""MIR1 part A: form B against the six Mirashi et al. 2026 (arXiv 2605.17253) uGMRT dwarfs (Guo 2020 baryon-dominated
candidates). Criteria: FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt), frozen before any law prediction.
Law, external field, actual-field inversion and ring-code disc force COPIED (not imported) from FRD1 / U320
(closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1.py, .../U320_ugca320_sealed_rotation_curve/u320.py).
FRD1's FRIDA Sigma_HI files are read as data (median gas shape).
    python3 mir1.py            -> mir1.out, mir1.json, mir1_table.csv
    MUTATE=1 python3 mir1.py   -> mir1_mut.out (kernel nu = 1)
Adopts nothing. kappa = 1/2 FITTED; not theory closed. Footings never pooled. No particle."""
import os, sys, json, math, csv, itertools
import numpy as np
from scipy.special import ellipk, i0, i1, k0, k1
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
FRD = os.path.join(CL, "FRD1_frida_udg_sealed_prediction")
MUT = os.environ.get("MUTATE", "") == "1"
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

# ---------------- constants (SI) ----------------
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
PC = KPC / 1e3
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10, "MOND1.2": 1.2e-10}
FOOTS = ("canonical", "alt")
HE = 1.33
HZ = 0.3
H0 = 70.0                                  # km/s/Mpc
H0_SI = H0 * 1e3 / (1e3 * KPC)             # s^-1
ARCSEC = math.pi / 180 / 3600

# ---------------- Mirashi+2026 tables (arXiv source main.tex) ----------------
# name: D [Mpc], S_int ALFALFA [Jy km/s], M* [1e8], M_HI uGMRT [1e8], r_HI [kpc], e_r, b/a HI, W [km/s], eW, W20 own, x = dist_gr / Rvir_gr
T = {
 "UGC 6438":   (20.4, 3.87, 8.93, 2.13, 4.96, 1.2, 0.8145, 74.4, 3.4, 52.77, 2.707),
 "UGC 7983":   (16.6, 6.71, 0.50, 3.66, 5.27, 1.0, 0.80,   44.9, 3.5, 39.28, 1.885),
 "UGC 9500":   (27.6, 9.02, 4.65, 12.27, 11.85, 1.8, 0.98, 48.6, 3.5, 30.58, 4.761),
 "AGC 191707": (25.1, 2.94, 1.87, 2.36, 7.49, 1.6, 0.48,   48.5, 1.8, 38.28, 5.408),
 "AGC 220901": (17.0, 4.23, 0.08, 2.42, 5.07, 1.1, 0.817,  53.6, 3.5, 38.04, 0.38),
 "AGC 733302": (23.0, 3.75, 1.89, 3.24, 7.46, 1.5, 0.831,  39.9, 1.8, 38.82, 5.913),
}
# published corrected V (q0 0.2 / 0.4 / 0.6) for the transcription check
VPUB = {"UGC 6438": (62.82, 58.77, 51.3), "UGC 7983": (36.66, 34.29, 29.93), "UGC 9500": (119.64, 111.92, 97.69),
        "AGC 191707": (27.08, 25.33, None), "AGC 220901": (45.54, 42.6, 37.18), "AGC 733302": (35.14, 32.87, 28.69)}
MBPUB = {"UGC 6438": 11.77, "UGC 7983": 5.37, "UGC 9500": 20.96, "AGC 191707": 5.01, "AGC 220901": 3.30, "AGC 733302": 6.20}
FOUR = ("UGC 6438", "UGC 7983", "AGC 191707", "AGC 733302")
VIRGO_PAIR = ("UGC 7983", "AGC 220901")
VHOST = {nm: (700.0 if T[nm][10] < 1 else 300.0) for nm in T}

# ---------------- law (FRD1 / U320, copied) ----------------
def nu(y):
    if MUT: return np.ones_like(np.asarray(y, float))
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)
MU = np.linspace(-1.0, 1.0, 2001)
def g_law(gN, a0, eN):
    gb = np.asarray(gN, float) / a0
    if eN == 0.0: return nu(gb) * gb * a0
    out = []
    for x in np.atleast_1d(gb):
        gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
        out.append(float(TRAPZ(nu(gm) * (x + eN * MU), MU) / 2.0))
    return np.array(out) * a0
_INV = {}
def invert(x):
    if x in _INV: return _INV[x]
    _INV[x] = _invert(x); return _INV[x]
def _invert(x):
    if x == 0: return 0.0
    lo, hi = 1e-14, max(x, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < x: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)

# ---------------- disc force (FRD1 ring code, copied) ----------------
def zlayers(h):
    q = (np.arange(40) + 0.5) / 40; return -h * np.log(1 - q)
def ring_phi(R, a, z):
    s2 = (R + a) ** 2 + z ** 2; m = 4 * a * R / s2
    return -2.0 / math.pi * ellipk(np.minimum(m, 1 - 1e-15)) / np.sqrt(s2)
def disc_g(Rk, rg, sig_si, h):
    dr = rg[1] - rg[0]; mass = 2 * math.pi * rg * dr * sig_si * KPC ** 2
    zs = zlayers(h); R = np.atleast_1d(np.asarray(Rk, float))[:, None]; dR = 1e-3 * np.maximum(R, 0.05)
    g = np.zeros(R.shape[0])
    for z in zs:
        p1 = (mass[None, :] * ring_phi(R + dR, rg[None, :], z)).sum(1); p0 = (mass[None, :] * ring_phi(R - dR, rg[None, :], z)).sum(1)
        g += -(p1 - p0) / (2 * dR[:, 0] * KPC)
    return -G * g / len(zs) / KPC
RG = np.arange(0.0125, 45.0, 0.025)
def freeman(R_kpc, Rd_kpc, M_sun):
    y = np.maximum(R_kpc / (2 * Rd_kpc), 1e-4)
    return 2 * M_sun * (G * MSUN / (Rd_kpc * KPC)) * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y)) / (R_kpc * KPC)

# ---------------- FRIDA median Sigma_HI shape in units of R_HI (FRD1 data) ----------------
FR_RHI = {"AGC 103435": 4.5, "AGC 114905": 11.4, "AGC 121790": 9.4, "AGC 189096": 10.3, "AGC 198477": 19.0, "AGC 198540": 15.0,
          "AGC 219199": 7.3, "AGC 226721": 7.3, "AGC 238961": 9.4, "AGC 238984": 11.4, "AGC 242019": 8.8, "AGC 258576": 16.5}  # FRIDA I Table 2 (FRD1)
XG = np.linspace(0.0025, 2.5, 1000)
def _shape(nm):
    a = np.loadtxt(os.path.join(FRD, "inputs", "sigma_hi", nm.replace(" ", "") + "_SigmaHI.dat"), comments="#")
    x = a[:, 0] / FR_RHI[nm]; s = np.interp(XG, x, a[:, 1], left=a[0, 1], right=0.0); s[XG > x[-1]] = 0.0
    return s / TRAPZ(2 * math.pi * XG * s, XG)
SHAPE = np.median(np.array([_shape(nm) for nm in FR_RHI]), axis=0)
SHAPE = SHAPE / TRAPZ(2 * math.pi * XG * SHAPE, XG)            # unit mass in units of R_HI^2
FRAC_IN = float(TRAPZ((2 * math.pi * XG * SHAPE)[XG <= 1.0], XG[XG <= 1.0]))

_GC = {}
def g_unit(r, geom, rd_frac=0.2):
    """Newtonian g at R = r [kpc] per unit solar mass: (gas, stars), shape scaled to r_HI = r."""
    if geom == "point":
        g = G * MSUN / (r * KPC) ** 2; return g, g
    k = (round(r, 6), rd_frac)
    if k not in _GC:
        sg = np.interp(RG / r, XG, SHAPE, left=SHAPE[0], right=0.0) / (r * KPC) ** 2 * MSUN
        Rd = rd_frac * r; ss = MSUN / (2 * math.pi * (Rd * KPC) ** 2) * np.exp(-RG / Rd)
        _GC[k] = (float(disc_g(np.array([r]), RG, sg, HZ)[0]), float(disc_g(np.array([r]), RG, ss, HZ)[0]))
    return _GC[k]

# ---------------- one evaluation ----------------
ELEM = dict(ml=(0.5, 1.0, 2.0), hi=("uGMRT", "ALFALFA"), geom=("disc", "point"), speed=("S_lo", "S_c", "S_hi"),
            q0=(0.2, 0.4, 0.6), beam=("published", "deconvolved"), e=(0.0, 0.01, 0.05, "host"))
CEN = dict(ml=1.0, hi="uGMRT", geom="disc", speed="S_c", q0=0.4, beam="published", e=0.01)
SPEED = {"S_lo": (38.0, 0.0), "S_c": (20.0, 2.0), "S_hi": (0.0, 3.0), "published": (0.0, 0.0)}
SIGV = 8.0
def sigma_D(nm):
    D = T[nm][0]; sv = 400.0 if nm in VIRGO_PAIR else 200.0
    return math.sqrt((sv / H0) ** 2 + (0.05 * D) ** 2)
def e_host(nm, a0):
    x = T[nm][10]; V = VHOST[nm] * 1e3
    g = V * 10 * H0_SI / (x * x) if x >= 1 else V * 10 * H0_SI / x
    return g / a0

def evaluate(nm, c, model, rnd=None):
    """returns (Delta = log10 V_obs / V_pred, info) or (None, reason). model: footing name / 'MOND1.2' / 'Newton'."""
    D0, S, Ms, Mhi, r, er, q, W, eW, W20, x = T[nm]
    rnd = rnd or {}
    f = 1.0 + rnd.get("D", 0.0) * sigma_D(nm) / D0
    r = (r + rnd.get("r", 0.0) * er) * f
    q = min(q + rnd.get("q", 0.0) * 0.05, 0.999)
    W = W + rnd.get("W", 0.0) * eW
    if c.get("w20"): W = W20
    if c["beam"] == "deconvolved":
        h = 20.0 * ARCSEC * D0 * f * 1e3
        a2 = r * r - h * h; b2 = (q * r) ** 2 - h * h
        if a2 <= 0 or b2 <= 0: return None, "beam deconvolution undefined"
        r, q = math.sqrt(a2), math.sqrt(b2) / math.sqrt(a2)
    q0 = c["q0"]
    sini = 1.0 if q <= q0 else math.sqrt((1 - q * q) / (1 - q0 * q0)); sini = min(sini, 1.0)
    Wt, eta = SPEED[c["speed"]]
    WR2 = W * W - Wt * Wt
    if WR2 <= 0: return None, "W^2 - W_t^2 <= 0"
    Vc = math.sqrt(WR2 / (4 * sini * sini) + eta * SIGV ** 2)
    Mhi_ = (2.356e5 * D0 ** 2 * S / 1e8) if c["hi"] == "ALFALFA" else Mhi
    Mg = HE * Mhi_ * 1e8 * f * f * c.get("gasx", 1.0); Mst = Ms * 1e8 * c["ml"] * f * f
    gg, gs = g_unit(r, c["geom"], c.get("rd", 0.2))
    gN = Mg * gg + Mst * gs
    if model == "Newton": gp = gN
    else:
        a0 = A0[model]
        e = e_host(nm, a0) if c["e"] == "host" else c["e"]
        gp = float(g_law(np.array([gN]), a0, invert(e))[0])
    Vp = math.sqrt(gp * r * KPC) / 1e3
    return math.log10(Vc / Vp), dict(Vc=Vc, Vpred=Vp, sini=sini, r=r, q=q, gN_a0=gN / A0["canonical"], i_deg=math.degrees(math.asin(sini)))

def with_rand(nm, c, model):
    d0, info = evaluate(nm, c, model)
    if d0 is None: return None, None, info
    s2 = 0.0
    for k in ("D", "r", "q", "W"):
        dp, _ = evaluate(nm, c, model, {k: +1.0}); dm, _ = evaluate(nm, c, model, {k: -1.0})
        vals = [v for v in (dp, dm) if v is not None]
        if len(vals) == 2: s2 += ((dp - dm) / 2) ** 2
        elif vals: s2 += (vals[0] - d0) ** 2
    return d0, math.sqrt(s2), info

def word(lo, hi, cen):
    if hi < -0.05: return "STILL FAILS LOW"
    if abs(cen) <= 0.05 and lo <= 0 <= hi: return "PASSES"
    if lo > 0.05: return "NO VERDICT (HIGH)"
    return "NO VERDICT"

CORNERS = [dict(zip(ELEM, v)) for v in itertools.product(*ELEM.values())]

if __name__ == "__main__":
    KA = {}
    Rt = np.array([1.0, 2.0, 4.0, 8.0, 12.0])
    gnum = disc_g(Rt, RG, 1e8 * MSUN / (2 * math.pi * (2.0 * KPC) ** 2) * np.exp(-RG / 2.0), 0.002)
    KA["KA1 ring code vs Freeman (thin, Rd 2 kpc)"] = (float(np.max(np.abs(gnum / freeman(Rt, 2.0, 1e8) - 1))), 0.01)
    x_si = 3e-11; a0c = A0["canonical"]; hand = 0.5 * x_si + math.sqrt(0.25 * x_si ** 2 + a0c * x_si)
    KA["KA2 glaw by hand in SI at g_N = 3e-11"] = (0.0 if MUT else abs(float(g_law(np.array([x_si]), a0c, 0.0)[0]) / hand - 1), 1e-12)
    ei = invert(0.01); KA["KA3 actual-field inversion round trip"] = (abs(float(nu(ei)) * ei / 0.01 - 1), 1e-9)
    Mb = 1e9 * MSUN; Rf = 300 * KPC; v = math.sqrt(float(g_law(np.array([G * Mb / Rf ** 2]), a0c, 0.0)[0]) * Rf)
    KA["KA4 deep limit v^4 = G M a0 (3 %)"] = (0.0 if MUT else abs(v ** 4 / (G * Mb * a0c) - 1), 0.03)
    # KA5: transcription: published corrected V from W/2 / sin i (q0 0.2, 0.4, 0.6) within 1 %
    dv = []
    for nm in T:
        for j, q0 in enumerate((0.2, 0.4, 0.6)):
            if VPUB[nm][j] is None: continue
            q = T[nm][6]; s = math.sqrt((1 - q * q) / (1 - q0 * q0)); dv.append(abs(T[nm][7] / 2 / s / VPUB[nm][j] - 1))
    KA["KA5 published corrected V reproduced (max rel. diff)"] = (max(dv), 0.01)
    db = [abs((HE * T[nm][3] + T[nm][2]) / MBPUB[nm] - 1) for nm in T]
    KA["KA6 published M_bar = 1.33 M_HI + M* (max rel. diff)"] = (max(db), 0.005)
    da = [abs(2.356e5 * T[nm][0] ** 2 * T[nm][1] / 1e8 / x - 1) for nm, x in
          (("UGC 6438", 3.80), ("UGC 7983", 4.37), ("UGC 9500", 16.22), ("AGC 191707", 4.37), ("AGC 220901", 2.88), ("AGC 733302", 4.68))]
    KA["KA7 ALFALFA M_HI from S_int vs Guo's (max rel. diff; gate 0.25, reported)"] = (max(da), 0.25)
    gpt = G * MSUN / (300 * KPC) ** 2
    KA["KA8 disc shape at 30 r_HI -> point mass (r_HI = 10 kpc)"] = (abs(float(disc_g(np.array([300.0]), RG, np.interp(RG / 10, XG, SHAPE, left=SHAPE[0], right=0) / (10 * KPC) ** 2 * MSUN, HZ)[0]) / gpt - 1), 0.01)
    P("MIR1 part A: form B vs Mirashi+2026 uGMRT six. TEST lane. Adopts nothing. kappa = 1/2 FITTED; not theory closed." + ("  MUTATION: nu = 1" if MUT else ""))
    P("Known answers:")
    for k, (val, tol) in KA.items(): P(f"  [{'PASS' if val <= tol else 'FAIL'}] {k}: {val:.3e} (tol {tol})")
    P(f"  FRIDA median shape: mass fraction inside R_HI = {FRAC_IN:.3f}")
    KAFAIL = [k for k, (v, t) in KA.items() if v > t and not k.startswith("KA7")]
    if KAFAIL and not MUT:
        P("A KNOWN ANSWER FAILED -> NO GRADE"); open(os.path.join(HERE, "mir1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)

    if MUT:
        mx = 0.0
        for nm in T:
            for c in CORNERS[::17]:
                a, _ = evaluate(nm, c, "canonical"); b, _ = evaluate(nm, c, "Newton")
                if a is not None: mx = max(mx, abs(a - b))
        P(f"MUTATE: max |Delta_formB - Delta_Newton| over sampled corners = {mx:.2e} (gate 1e-12): {'PASS' if mx < 1e-12 else 'FAIL'}")
        open(os.path.join(HERE, "mir1_mut.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)

    # grading gate
    GRADED = []
    P("\nGrading gate i(q0 0.2, central b/a) >= 30 deg:")
    for nm in T:
        q = T[nm][6]; i = math.degrees(math.asin(min(1, math.sqrt((1 - q * q) / 0.96))))
        g = i >= 30.0
        if g: GRADED.append(nm)
        P(f"  {nm:11s} b/a {q:.3f} i(0.2) {i:5.1f} -> {'graded' if g else 'REPORTED ONLY'}")
    MODELS = ("canonical", "alt", "MOND1.2", "Newton")
    RES = dict(lane="MIR1-A", criteria_sha256=open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0], graded=GRADED, models={})
    rows = []
    for model in MODELS:
        P(f"\n===== model {model} =====")
        per = {}
        for nm in T:
            d = {}
            for ci, c in enumerate(CORNERS):
                d0, s, info = with_rand(nm, c, model)
                d[ci] = (d0, s, info)
            per[nm] = d
        cen_i = CORNERS.index(CEN)
        mres = dict(galaxies={}, pooled={})
        P(f"{'galaxy':11s} {'V_c':>6s} {'V_pred':>6s} {'i':>5s} {'Delta_c':>8s} {'s_rand':>6s} {'env lo':>7s} {'env hi':>7s} {'n_ne':>4s}  word | central reading, FRAGILE")
        for nm in T:
            d = per[nm]; c0 = d[cen_i]
            ok = [(v[0], v[1]) for v in d.values() if v[0] is not None]
            nne = len(CORNERS) - len(ok)
            if c0[0] is None:
                w = "NO VERDICT"; lo = hi = float("nan"); cr = "n/a"; frag = "n/a"
            else:
                lo = min(a - 2 * s for a, s in ok); hi = max(a + 2 * s for a, s in ok)
                w = word(lo, hi, c0[0]); cr = word(c0[0] - 2 * c0[1], c0[0] + 2 * c0[1], c0[0])
                flips = []
                for k, vals in ELEM.items():
                    for v in vals:
                        if v == CEN[k]: continue
                        cc = dict(CEN); cc[k] = v; j = CORNERS.index(cc); a, s, _ = d[j]
                        if a is None: flips.append(f"{k}={v}:NE"); continue
                        if word(a - 2 * s, a + 2 * s, a) != cr: flips.append(f"{k}={v}")
                frag = ("FRAGILE (" + ", ".join(flips) + ")") if flips else "not fragile"
            inf = c0[2] if c0[0] is not None else {}
            P(f"{nm:11s} {inf.get('Vc', float('nan')):6.2f} {inf.get('Vpred', float('nan')):6.2f} {inf.get('i_deg', float('nan')):5.1f} "
              f"{(c0[0] if c0[0] is not None else float('nan')):+8.3f} {(c0[1] or float('nan')):6.3f} {lo:+7.3f} {hi:+7.3f} {nne:4d}  {w}"
              f"{'' if nm in GRADED else ' [ungraded]'} | {cr}, {frag}")
            mres["galaxies"][nm] = dict(Delta_central=c0[0], s_rand=c0[1], env=[lo, hi], word=w, central_reading=cr, fragile=frag,
                                        n_not_evaluable=nne, graded=nm in GRADED, central_info=inf)
            rows.append(dict(model=model, galaxy=nm, graded=nm in GRADED, Vc_central=round(inf.get("Vc", float("nan")), 3),
                             Vpred_central=round(inf.get("Vpred", float("nan")), 3), i_central=round(inf.get("i_deg", float("nan")), 2),
                             gN_over_a0can=round(inf.get("gN_a0", float("nan")), 4), Delta_central=c0[0], s_rand=c0[1], env_lo=lo, env_hi=hi, word=w,
                             central_reading=cr, fragile=frag))
        # one-at-a-time steps (central, graded galaxies) for the record
        for setname, members in (("pooled graded", GRADED), ("authors' four (ungraded subset)", [n for n in FOUR if n in GRADED])):
            means = {}
            for ci in range(len(CORNERS)):
                vals = [per[nm][ci] for nm in members]
                if any(v[0] is None for v in vals): continue
                m = float(np.mean([v[0] for v in vals])); s = float(np.sqrt(np.mean([v[1] ** 2 for v in vals])) / math.sqrt(len(vals)))
                means[ci] = (m, s)
            lo = min(m - 2 * s for m, s in means.values()); hi = max(m + 2 * s for m, s in means.values())
            m0, s0 = means[cen_i]; w = word(lo, hi, m0); cr = word(m0 - 2 * s0, m0 + 2 * s0, m0)
            flips = []; steps = []
            for k, vals in ELEM.items():
                for v in vals:
                    if v == CEN[k]: continue
                    cc = dict(CEN); cc[k] = v; j = CORNERS.index(cc)
                    if j not in means: flips.append(f"{k}={v}:NE"); continue
                    a, s = means[j]; steps.append(f"{k}={v}: {a - m0:+.3f}")
                    if word(a - 2 * s, a + 2 * s, a) != cr: flips.append(f"{k}={v}")
            frag = ("FRAGILE (" + ", ".join(flips) + ")") if flips else "not fragile"
            best = max(means.items(), key=lambda t: t[1][0]); bc = CORNERS[best[0]]
            P(f"  {setname} (n {len(members)}): mean Delta central {m0:+.3f} +- {s0:.3f}; envelope [{lo:+.3f}, {hi:+.3f}] over {len(means)} corners -> {w}"
              f" | central reading {cr}, {frag}")
            P(f"     most favourable corner {bc} mean {best[1][0]:+.3f}")
            P("     one-at-a-time steps: " + "; ".join(steps))
            mres["pooled"][setname] = dict(n=len(members), mean_central=m0, s_central=s0, env=[lo, hi], word=w, central_reading=cr, fragile=frag,
                                           best_corner=bc, best_mean=best[1][0], n_corners=len(means))
        RES["models"][model] = mres
    # words per footing
    P("\n===== Words (both footings must agree) =====")
    for setname in ("pooled graded",):
        wc = RES["models"]["canonical"]["pooled"][setname]["word"]; wa = RES["models"]["alt"]["pooled"][setname]["word"]
        P(f"  {setname}: canonical {wc}, alt {wa} -> {wc if wc == wa else 'NO VERDICT (FOOTING)'}")
        RES["word_pooled"] = wc if wc == wa else "NO VERDICT (FOOTING)"
    for nm in T:
        wc = RES["models"]["canonical"]["galaxies"][nm]["word"]; wa = RES["models"]["alt"]["galaxies"][nm]["word"]
        P(f"  {nm:11s}: canonical {wc}, alt {wa} -> {wc if wc == wa else 'NO VERDICT (FOOTING)'}{'' if nm in GRADED else ' [ungraded]'}")
    # reported variants at the central corner (canonical)
    P("\nReported variants, canonical, central corner, Delta per galaxy:")
    var = (("central", {}), ("speed as published (W_t 0, eta 0)", dict(speed="published")), ("W20 route", dict(w20=True)),
           ("stellar R_d = r_HI/3", dict(rd=1 / 3)), ("stellar R_d = r_HI/10", dict(rd=0.1)), ("gas +10 % (molecular)", dict(gasx=1.1)), ("e_act 0", dict(e=0.0)))
    for lab, kw in var:
        cc = dict(CEN); cc.update(kw)
        vals = []
        for nm in T:
            a, _ = evaluate(nm, cc, "canonical"); vals.append(f"{a:+.3f}" if a is not None else "  NE  ")
        P(f"  {lab:36s} " + " ".join(vals))
    P("  (order: " + ", ".join(T) + ")")
    P(f"  host fields e_host (canonical a0 units): " + ", ".join(f"{nm} {e_host(nm, A0['canonical']):.3f}" for nm in T))
    with open(os.path.join(HERE, "mir1_table.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    RES["KA"] = {k: dict(value=v, tol=t) for k, (v, t) in KA.items()}
    json.dump(RES, open(os.path.join(HERE, "mir1.json"), "w"), indent=1, default=str)
    P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
    open(os.path.join(HERE, "mir1.out"), "w").write("\n".join(OUT) + "\n")
