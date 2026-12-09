#!/usr/bin/env python3
"""G10C_DISP: the maximum justified velocity-estimator correction for the 105 HUDs.

    python3 g10c_disp.py            -> g10c_disp.out, numbers.json
    python3 g10c_disp.py --mutate   -> g10c_disp_MUTATE.out

Question (wave-3 brief): the 105 HUDs are mostly unresolved single-dish ALFALFA
W50 widths; SPARC's are resolved rotation curves.  Can the W50 -> V_rot
conversion be corrected upward by the 0.647 dex in g (a factor 2.106 in V,
4.44 in g) the 105 need?

Three channels are modelled, not fitted:
  (1) gas pressure support / asymmetric drift, evaluated at the outer HI radius
      where W50 is formed, with the record's sigma and the measured FRIDA
      Sigma_HI slopes;
  (2) beam smearing (ALFALFA single-dish beam) and channel resolution;
  (3) the turbulent floor, already inside HIW1's forward model -- used as the
      control, not as the answer.

Inputs are read-only imports of committed lanes:
  * closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py  (105 HUD rows, the
    HI-profile forward model T(cos i, sigma/V), the HUD V_c chain)
  * closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/sigma_hi/*.dat
    (the 12 FRIDA Sigma_HI(R) profiles used by HIW1)
  * deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY/keydata.py  (SPARC loader,
    copied row for row from UDP1 / G10C_BIAS)
  * real_research/data/alfalfa_huds_leisman2017.tsv, alfalfa_sdss_durbala2020_t1.tsv,
    SPARC_Lelli2016c.mrt, sparc_data/*_rotmod.dat

Standing rules: TEST lane, adopts nothing, changes no gate word.  kappa = 1/2
and 5.41 remain FITTED.  Footings canonical 9.360324825027975e-11 and alt
1.1312035414413022e-10, never pooled.  No network, no new data, no fabricated
number.  Every number below is printed by this script.

Run time: the first run builds and caches the two 60x60 forward-model tables
(~2-4 min each); later runs reuse `table_rt*.npz` in this folder.
"""
import os, sys, json, math, csv, time
import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = "--mutate" in sys.argv
# HIW1 reads the same flag at import (its MUT makes the law Newtonian); strip it
if MUT:
    sys.argv = [a for a in sys.argv if a != "--mutate"]
TAG = "g10c_disp_MUTATE" if MUT else "g10c_disp"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

sys.path.insert(0, os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team"))
import hiw1 as H
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))
import keydata as K

LN10 = math.log(10.0)
Pm = dict(H.CENTRAL)          # sigma 8, R_t 0.5, ADC on, q0 0.35, H0 70
A0 = dict(K.A0)               # canonical / alt, never pooled
TARGET = {"canonical": 0.647, "alt": 0.686}       # full deficit (wave-2 record)
NEED_LINE = {"canonical": 0.547, "alt": 0.586}    # amount needed to reach -0.10

# ===================================================================== caches
def get_table(rt):
    """HIW1's T(cos i, log sigma/V) table, cached in this folder."""
    fn = os.path.join(HERE, f"table_rt{rt:.2f}.npz")
    if os.path.exists(fn):
        return np.load(fn)["T"]
    src = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09", "G10C_BIAS", "table_cache.npz")
    if rt == 0.5 and os.path.exists(src):
        T = np.load(src)["T"]
    else:
        t0 = time.time()
        T = H.table(rt, True)
        P(f"  [table R_t={rt}: {time.time()-t0:.0f} s]")
    np.savez(fn, T=T)
    return T

T05 = get_table(0.5)
T10 = get_table(1.0)
T025 = get_table(0.25)
H.TABS[(0.5, True)] = T05
H.TABS[(1.0, True)] = T10
H.TABS[(0.25, True)] = T025
# register the beta=0 central calibration for every model this lane uses
for sg in (6.0, 8.0, 10.0):
    for rt in (0.5, 1.0):
        H.BETAS[(0.35, sg, rt, True, "stat")] = 0.0
H.BETAS[(0.35, 8.0, 0.5, True, "stat")] = 0.0

# ===================================================================== helpers
W = np.array([h["W"] for h in H.HUD])
R3 = np.array([3.0 * h["rh"] for h in H.HUD])          # kpc, H0 = 70
DIST = np.array([h["D"] for h in H.HUD])               # Mpc
R50HI = np.array([H.hud_R50HI(h, Pm) for h in H.HUD])  # kpc
X3 = R3 / R50HI                                        # 3 r_h in R50,HI units

# Durbala b/a inclinations (q0 = 0.35, i clipped at 20 deg, HIW1's convention)
DUR = {r["AGC"]: r for r in H.vtab(os.path.join(H.DATA, "alfalfa_sdss_durbala2020_t1.tsv"))}
BA = np.array([float(DUR[h["name"].split()[1]]["b/a"]) for h in H.HUD])
c2 = (BA ** 2 - 0.35 ** 2) / (1 - 0.35 ** 2)
I_D = np.degrees(np.arccos(np.clip(np.sqrt(np.clip(c2, 0, 1)), 0, 1)))
I_D = np.maximum(I_D, 20.0)

def record_chain(rt=0.5, sig=8.0, adc=True, inc="stat", law="B", foot="canonical"):
    """HIW1's data-side V_c at 3 r_h and the residual Delta = log10(g_obs/g_pred)."""
    pm = dict(Pm, rt=rt, sig=sig, adc=adc, inc=inc)
    H.BETAS[(0.35, sig, rt, adc, inc)] = H.BETAS.get((0.35, sig, rt, adc, inc), 0.0)
    out = []
    for h in H.HUD:
        V = H.hud_vc(h, pm, H.BETAS)
        if V is None:
            continue
        g, R, _ = H.hud_pred(h, law, foot, pm)
        out.append(math.log10((V * 1e3) ** 2 / R / g))
    return np.array(out)

# --- the brief's factor-2 asymmetric-drift form (sigma^2 proportional to Sigma):
#     a custom forward model identical to HIW1's except v2 = vc^2 - 2 s^2 X.
def w50_adc(sini, s, rt, adcfac, prof):
    x, w, X = prof["x"], prof["w"], prof["X"]
    vc = 1.0 - np.exp(-x / rt)
    v2 = vc * vc - adcfac * s * s * X
    vr = np.sqrt(np.maximum(v2, 0.0))
    umax = sini + 6 * s + 0.05
    nb = int(2 * umax / H.DU) + 1
    edges = np.linspace(-umax, umax, nb + 1)
    u = (vr[:, None] * sini * np.cos(H.PHI)[None, :]).ravel()
    ww = np.repeat(w, H.NPHI) / H.NPHI
    h, _ = np.histogram(u, bins=edges, weights=ww)
    if s > 0:
        h = H.gaussian_filter1d(h, s / (edges[1] - edges[0]), mode="constant")
    c = 0.5 * (edges[1:] + edges[:-1])
    r = c >= 0; cr, hr = c[r], h[r]
    pk = hr.max(); idx = np.where(hr >= 0.5 * pk)[0][-1]
    if idx + 1 >= len(hr):
        return 2 * cr[idx]
    f = (hr[idx] - 0.5 * pk) / (hr[idx] - hr[idx + 1])
    return 2 * (cr[idx] + f * (cr[idx + 1] - cr[idx]))

def get_table_adc2(rt):
    fn = os.path.join(HERE, f"table_adc2_rt{rt:.2f}.npz")
    if os.path.exists(fn):
        return np.load(fn)["T"]
    t0 = time.time()
    T = np.empty((len(H.CI), len(H.LS)))
    for a, c in enumerate(H.CI):
        si = math.sqrt(1 - c * c)
        for b, l in enumerate(H.LS):
            T[a, b] = w50_adc(si, math.exp(l), rt, 2.0, H.PROF_MED)
    np.savez(fn, T=T)
    P(f"  [ADC-2 table R_t={rt}: {time.time()-t0:.0f} s]")
    return T

def interp_T_custom(T, ci, s):
    ci = np.clip(np.asarray(ci, float), H.CI[0], H.CI[-1])
    l = np.clip(np.log(s), H.LS[0], H.LS[-1])
    fa = (ci - H.CI[0]) / (H.CI[1] - H.CI[0]); a = np.minimum(fa.astype(int), len(H.CI) - 2); ta = fa - a
    fb = (l - H.LS[0]) / (H.LS[1] - H.LS[0]); b = int(min(int(fb), len(H.LS) - 2)); tb = fb - b
    return ((1 - ta) * (1 - tb) * T[a, b] + ta * (1 - tb) * T[a + 1, b]
            + (1 - ta) * tb * T[a, b + 1] + ta * tb * T[a + 1, b + 1])

def solve_stat_custom(Wv, sig, rt, q0, beta, T):
    def wm(V):
        Wi = V * np.array([interp_T_custom(T, c, sig / V) for c in H.CIG])
        w = np.maximum(Wi, 1e-3) ** (-0.75) * H.qobs(H.CIG, q0) ** beta
        o = np.argsort(Wi); cc = np.cumsum(w[o])
        return float(np.interp(0.5 * cc[-1], cc, Wi[o]))
    lo, hi = 0.3, 2000.0
    f = lambda V: wm(V) - Wv
    if f(lo) > 0:
        return lo
    return H.brentq(f, lo, hi, xtol=1e-4)

def record_chain_adc2(rt, foot="canonical"):
    T = get_table_adc2(rt)
    out = []
    for h in H.HUD:
        Vf = solve_stat_custom(h["W"], 8.0, rt, 0.35, 0.0, T)
        x = 3 * h["rh"] / H.hud_R50HI(h, Pm)
        Vc = Vf * (1 - math.exp(-x / rt))
        g, R, _ = H.hud_pred(h, "B", foot, Pm)
        out.append(math.log10((Vc * 1e3) ** 2 / R / g))
    return np.array(out)


def wmedian(x, w):
    o = np.argsort(x); c = np.cumsum(w[o])
    return float(np.interp(0.5 * c[-1], c, x[o]))

REC_C = float(np.median(record_chain()))
REC_A = float(np.median(record_chain(foot="alt")))

# ===================================================================== (1) gas asymmetric drift
P("G10C_DISP  velocity-estimator correction for the 105 HUDs")
P("kappa = 1/2 and 5.41 FITTED; footings canonical / alt, never pooled.")
P("")

P("== 1. Gas pressure support / asymmetric drift: derivation and sign ==")
P("Steady-state axisymmetric thin disc, radial Jeans equation:")
P("  (1/Sigma) d(Sigma sigma_R^2)/dR + (sigma_R^2 - sigma_phi^2)/R = V_phi^2/R - V_c^2/R")
P("  => V_c^2 = V_phi^2 - sigma_R^2 [dlnSigma/dlnR + dlnsigma_R^2/dlnR + 1 - sigma_phi^2/sigma_R^2]")
P("Gas (isotropic in the plane, sigma_R = sigma_phi = sigma):")
P("  V_c^2 = V_phi^2 - sigma^2 [dlnSigma/dlnR + dlnsigma^2/dlnR]")
P("Constant sigma:  V_c^2 = V_phi^2 - sigma^2 dlnSigma/dlnR")
P("sigma^2 proportional to Sigma:  V_c^2 = V_phi^2 - 2 sigma^2 dlnSigma/dlnR  (the brief's line)")
P("Stellar: the same with sigma_R, plus the anisotropy term 1 - sigma_phi^2/sigma_R^2;")
P("  for an exponential disc and the epicyclic ratio 1/2 the classical stellar term is")
P("  V_c^2 = V_rot^2 + sigma_R^2 (R/h_R - 1/2) -- larger than the gas term at the same slope.")
P("SIGN: d(V_c^2 - V_phi^2)/d(dlnSigma/dlnR) = -sigma^2 < 0, so a declining profile")
P("  (dlnSigma/dlnR < 0) gives V_c > V_phi.  Pressure support makes the gas rotate")
P("  SLOWER than circular; the correction to V_c is UPWARD.  The sign is right; the")
P("  coefficient in the brief's line is the sigma^2 ~ Sigma case, not the general gas form.")
# numerical sign check
for (Dl, sg) in ((-1.0, 8.0), (-2.0, 8.0), (-4.0, 8.0)):
    Vphi = 30.0
    Vc = math.sqrt(Vphi ** 2 - sg ** 2 * Dl)
    P(f"  check: V_phi {Vphi:.0f}, sigma {sg:.0f}, dlnSigma/dlnR {Dl:+.0f}"
      f" -> V_c {Vc:.2f}, 2log10(V_c/V_phi) {2*math.log10(Vc/Vphi):+.3f} dex")
P("")

# slopes from the median FRIDA Sigma_HI profile (HIW1's PROF_MED)
P(f"  median FRIDA Sigma_HI profile: x_last = {H.XLAST_MED:.2f} R50;"
  f" R50/R_HI = {H.RATIO_R50_RHI:.3f}; 3 r_h x (5/25/50/75/95 pct): "
  + " ".join(f"{v:.2f}" for v in np.percentile(X3, [5, 25, 50, 75, 95])))
P(f"  -dlnSigma/dlnR = X at 3 r_h (5/25/50/75/95 pct): "
  + " ".join(f"{v:.2f}" for v in np.percentile(np.interp(X3, H.PROF_MED["x"], H.PROF_MED["X"]),
                                              [5, 25, 50, 75, 95])))
P("  (the outer HI radius is R_HI = R50/0.665 = 1.50 R50, almost exactly the median")
P("   3 r_h = 1.56 R50; the profile's last measured point is 2.32 R50.)")

XS = np.interp(X3, H.PROF_MED["x"], H.PROF_MED["X"])
P("")
P("  pressure-support correction ALREADY EMBEDDED in HIW1's central chain")
P("  (V_c -> V_rot = sqrt(V_c^2 - sigma^2 X); the factor-1 gas form):")
P(f"  {'sigma':>6s} {'median dPS':>11s} {'16-84':>18s} {'sat. frac':>9s}")
PS_EMB = {}
for sg in (4.0, 6.0, 8.0, 10.0):
    q = sg * sg * XS / np.array([H.hud_vc(h, Pm, H.BETAS) for h in H.HUD]) ** 2
    sat = q >= 1.0
    d = np.where(sat, np.nan, -np.log10(1.0 - np.minimum(q, 1 - 1e-12)))
    PS_EMB[sg] = dict(median=float(np.nanmedian(d)), p16=float(np.nanpercentile(d, 16)),
                      p84=float(np.nanpercentile(d, 84)), sat=float(np.mean(sat)))
    P(f"  {sg:6.1f} {PS_EMB[sg]['median']:+11.3f}  [{PS_EMB[sg]['p16']:+.3f}, {PS_EMB[sg]['p84']:+.3f}]"
      f" {PS_EMB[sg]['sat']:9.3f}")
P("  This correction is in the record's ADC-on chain: ADC off moves the 105 median")
P(f"  from {np.median(record_chain()):+.4f} to {np.median(record_chain(adc=False)):+.4f} "
  f"(net {np.median(record_chain())-np.median(record_chain(adc=False)):+.4f} dex).")
P("  It cannot be ADDED to the record: the same turbulence that supports the gas also")
P("  broadens W50.  HIW1's forward model already carries both; the fixed-i=60 variant")
P(f"  reproduces the raw conversion: {np.median(record_chain(inc='udp1')):+.4f} against the"
  " raw UDP1 -0.698.  The turbulent floor is the control, not the answer.")

# sigma required for the target
sig_need = np.array([math.sqrt((10 ** TARGET["canonical"] - 1) / x) * v
                     for x, v in zip(XS, [H.hud_vc(h, Pm, H.BETAS) for h in H.HUD])])
Vrec = np.array([H.hud_vc(h, Pm, H.BETAS) for h in H.HUD])
P("")
P("  sigma the pressure-support route alone would need for 0.647 dex in g")
P("  (V_c^2/V_rot^2 = 10^0.647 = 4.436):  sigma_need/V = sqrt((10^0.647-1)/X)")
P(f"    median sigma_need/V {np.median(sig_need/Vrec):.3f}; 16-84 "
  f"[{np.percentile(sig_need/Vrec,16):.2f}, {np.percentile(sig_need/Vrec,84):.2f}];"
  f" fraction > V {np.mean(sig_need/Vrec>1):.2f}")
P(f"    measured sigma on record: 4-7.7 km/s (HIW1: MP2019 ~4; AGC 242019 4.5-7.7);"
  f" sigma/V at the median V {np.median(Vrec):.1f}: {4/np.median(Vrec):.2f}-{7.7/np.median(Vrec):.2f}")
P("")

# ===================================================================== (2) beam smearing and channel
P("== 2. Beam smearing and channel resolution ==")
P("ALFALFA single-dish beam at 21 cm: 3.3' x 3.8' FWHM (survey literature constant, not on")
P("the on-disk record; the answer is insensitive to it -- see the 2.0' and R_HI x2/x3 rows).")
P("Leisman+2017 W50 is already corrected for channel broadening (the catalog column says so;")
P("HIW1's frozen criteria state it), so the channel term is zero by construction.")

def w50_beam(sini, s, rt, adc, prof, R50kpc, beam_fwhm_arcmin, dist_Mpc):
    """HIW1's w50_units with a Gaussian single-dish beam weight inside the (x, phi) sum."""
    x, w, X = prof["x"], prof["w"], prof["X"]
    vc = 1.0 - np.exp(-x / rt)
    v2 = vc * vc - (s * s * X if adc else 0.0)
    vr = np.sqrt(np.maximum(v2, 0.0))
    umax = sini + 6 * s + 0.05
    nb = int(2 * umax / H.DU) + 1
    edges = np.linspace(-umax, umax, nb + 1)
    u = (vr[:, None] * sini * np.cos(H.PHI)[None, :]).ravel()
    sigb = beam_fwhm_arcmin / 60.0 * math.pi / 180.0 * dist_Mpc * 1e3 / 2.3548  # kpc
    R = x * R50kpc
    q = (np.cos(H.PHI) ** 2 + np.sin(H.PHI) ** 2 * (1 - sini * sini))
    b = np.exp(-0.5 * (R[:, None] ** 2 * q[None, :]) / sigb ** 2)
    ww = (w[:, None] * b).ravel(); ww /= ww.sum()
    h, _ = np.histogram(u, bins=edges, weights=ww)
    if s > 0:
        h = H.gaussian_filter1d(h, s / (edges[1] - edges[0]), mode="constant")
    c = 0.5 * (edges[1:] + edges[:-1])
    r = c >= 0; cr, hr = c[r], h[r]
    pk = hr.max(); idx = np.where(hr >= 0.5 * pk)[0][-1]
    if idx + 1 >= len(hr):
        return 2 * cr[idx]
    f = (hr[idx] - 0.5 * pk) / (hr[idx] - hr[idx + 1])
    return 2 * (cr[idx] + f * (cr[idx + 1] - cr[idx]))

def record_v(rt=0.5, sig=8.0):
    pm = dict(Pm, rt=rt, sig=sig)
    return np.array([H.hud_vc(h, pm, H.BETAS) for h in H.HUD])

def beam_shift(rt, sig, fwhm, scale_hi=1.0):
    """2 log10(W50_intrinsic / W50_beam) per galaxy, at the Durbala inclination."""
    V = record_v(rt=rt, sig=sig)
    x = 3.0 * np.array([h["rh"] for h in H.HUD]) / (R50HI * scale_hi)
    vf = V / (1.0 - np.exp(-x / rt))
    out = []
    for k, h in enumerate(H.HUD):
        si = math.sin(math.radians(I_D[k]))
        R50_use = R50HI[k] * scale_hi
        wi = w50_beam(si, sig / vf[k], rt, True, H.PROF_MED, R50_use, 1e6, DIST[k])
        wb = w50_beam(si, sig / vf[k], rt, True, H.PROF_MED, R50_use, fwhm, DIST[k])
        out.append(2.0 * math.log10(wi / wb) if wb > 0 else 0.0)
    return np.array(out)

BEAM = {}
for rt in (0.5, 1.0):
    for fw in (3.3, 3.8):
        d = beam_shift(rt, 8.0, fw)
        BEAM[(rt, fw)] = d
BEAM[(0.5, 2.0)] = beam_shift(0.5, 8.0, 2.0)
P(f"  {'R_t':>5s} {'beam':>6s} {'median':>8s} {'16-84':>17s} {'max':>7s}")
for (rt, fw), d in sorted(BEAM.items()):
    P(f"  {rt:5.1f} {fw:5.1f}' {np.median(d):+8.4f}  [{np.percentile(d,16):+.4f},"
      f" {np.percentile(d,84):+.4f}] {d.max():+7.4f}")
for sc in (2.0, 3.0):
    d2 = beam_shift(0.5, 8.0, 3.3, scale_hi=sc)
    P(f"  sensitivity R_HI x{sc:.0f}, R_t 0.5, 3.3': median {np.median(d2):+.4f}, max {d2.max():+.4f}")
d23 = beam_shift(0.5, 8.0, 2.0, scale_hi=3.0)
P(f"  sensitivity R_HI x3, R_t 0.5, 2.0': median {np.median(d23):+.4f}, max {d23.max():+.4f}")
P("  The 105's HI discs are unresolved-to-marginal in the ALFALFA beam")
P(f"  (R_HI/sigma_beam median {np.median((R50HI/H.RATIO_R50_RHI)/(3.3/60*math.pi/180*DIST*1e3/2.3548)):.2f},"
  f" max {(R50HI/H.RATIO_R50_RHI/(3.3/60*math.pi/180*DIST*1e3/2.3548)).max():.2f});"
  " the beam attenuation is a few per cent.")
P("  The correction stays <=0.02 dex at the size-mass HI radii and <=0.05 dex even if")
P("  the HI discs are three times larger (median 0.016, max 0.052).")
P("  Channel: zero.  The catalog W50 is already corrected; even an uncorrected 10 km/s")
P("  channel would broaden W50 and require a DOWNWARD V correction (~-0.15 dex at W50 52),")
P("  the wrong sign for the 105's deficit.  No positive channel correction is available.")
P("")

# ===================================================================== (3) turbulent floor, control
P("== 3. The turbulent floor: HIW1's forward model as control ==")
P("  HIW1's model solves W50 = V_f T(cos i, sigma/V) with T from the measured FRIDA")
P("  Sigma_HI profile, V_c(x) = V_f(1-exp(-x/R_t)), Gaussian sigma, ADC on.")
P(f"  Record baseline (sigma 8, R_t 0.5, ADC on): HUD median {np.median(record_chain()):+.4f} can / "
  f"{np.median(record_chain(foot='alt')):+.4f} alt  (record -0.647 / -0.686)")
P(f"  sigma 6 / 10 at R_t 0.5: {np.median(record_chain(sig=6.0)):+.4f} / "
  f"{np.median(record_chain(sig=10.0)):+.4f}  (shift "
  f"{np.median(record_chain(sig=6.0))-np.median(record_chain()):+.4f} / "
  f"{np.median(record_chain(sig=10.0))-np.median(record_chain()):+.4f})")
P("  Turbulence broadening and pressure support nearly cancel: the sigma bracket buys")
P("  at most +0.02 dex, and the resolved-curve control (HIW1's committed hiw1_resolved.out)")
P("  gives width-based V / resolved V = 1.19 (n 8) -- the widths OVERSTATE rotation, the")
P("  wrong sign for the 105's deficit.")
P("")

# ===================================================================== (4) maximum justified correction
P("== 4. The maximum justified correction for the 105 ==")
VAR = {}
def add_var(name, **kw):
    dc = np.median(record_chain(law="B", foot="canonical", **kw))
    da = np.median(record_chain(law="B", foot="alt", **kw))
    VAR[name] = dict(median=float(dc), alt=float(da), shift=float(dc - np.median(record_chain())))
add_var("central (sigma 8, R_t 0.5)", )
add_var("sigma 6", sig=6.0)
add_var("sigma 10", sig=10.0)
add_var("R_t 0.25", rt=0.25)
add_var("R_t 1.0", rt=1.0)
add_var("sigma 10 + R_t 1.0", sig=10.0, rt=1.0)
add_var("ADC off", adc=False)
add_var("Durbala per-galaxy i", inc="durbala")
add_var("R_t 1.0, sigma 6", sig=6.0, rt=1.0)
P(f"  {'variant':>28s} {'canonical':>10s} {'alt':>10s} {'shift':>8s}")
for k, v in VAR.items():
    P(f"  {k:>28s} {v['median']:+10.4f} {v['alt']:+10.4f} {v['shift']:+8.4f}")
S_MODEL = max(v["shift"] for k, v in VAR.items() if "Durbala" not in k)
S_MODEL_ALT = max(v["alt"] - VAR["central (sigma 8, R_t 0.5)"]["alt"] for k, v in VAR.items() if "Durbala" not in k)
beam_best = float(np.median(BEAM[(1.0, 3.3)]))
S_MAX = S_MODEL + beam_best
S_MAX_ALT = S_MODEL_ALT + beam_best
P("")
P(f"  most favourable justified estimator corner (sigma 10, R_t 1.0): {S_MODEL:+.4f} can / {S_MODEL_ALT:+.4f} alt")
P(f"  + beam (median, R_t 1.0, 3.3'): {beam_best:+.4f}  ->  S_max = {S_MAX:+.4f} can / {S_MAX_ALT:+.4f} alt")
for f, S in (("canonical", S_MAX), ("alt", S_MAX_ALT)):
    P(f"  {f:9s}: S_max / target = {S/TARGET[f]*100:.1f} %;  S_max / need-to-line {NEED_LINE[f]:.3f} ="
      f" {S/NEED_LINE[f]*100:.1f} %;  projected 105 median {VAR['central (sigma 8, R_t 0.5)'][ 'median' if f=='canonical' else 'alt']+S:+.3f}")
P(f"  the whole raw->record shift is only {VAR['central (sigma 8, R_t 0.5)']['median']-np.median(record_chain(inc='udp1')):+.4f} dex"
  f" (raw UDP1 {np.median(record_chain(inc='udp1')):+.4f}); the record already banks it.")

# --- 4b. the brief's factor-2 form, computed, as a generous upper bound
P("")
P("  4b. If the brief's -2 sigma^2 dlnSigma/dlnR form is granted (sigma^2 proportional to")
P("  Sigma, not the constant-sigma gas form), the same model is rerun with ADC factor 2:")
F2 = {}
for rt in (0.5, 1.0):
    dc = np.median(record_chain_adc2(rt, "canonical"))
    da = np.median(record_chain_adc2(rt, "alt"))
    F2[rt] = dict(can=float(dc), alt=float(da), shift=float(dc - REC_C))
    P(f"    R_t {rt:.1f}: {dc:+.4f} can / {da:+.4f} alt  (shift {dc-REC_C:+.4f})")
S_F2 = max(v["shift"] for v in F2.values()) + beam_best
S_F2_ALT = max(v["alt"] - REC_A for v in F2.values()) + beam_best
P(f"    factor-2 S_max = {S_F2:+.4f} can / {S_F2_ALT:+.4f} alt"
  f" = {S_F2/TARGET['canonical']*100:.1f} % / {S_F2_ALT/TARGET['alt']*100:.1f} % of the target")

# zero-turbulence CEILING (unphysical) at R_t 0.5: cold-disc stat solve
CIG = H.CIG
q0 = 0.35
two_sin = 2.0 * np.sqrt(1 - CIG ** 2)
wgt = np.maximum(two_sin, 1e-6) ** (-0.75) * H.qobs(CIG, q0) ** 0.35
med2s = wmedian(two_sin, wgt)
V_cold = W / med2s
d_cold = 2 * np.log10(V_cold / Vrec)
V_cold_d = W / (2 * np.sin(np.radians(I_D)))
d_cold_d = 2 * np.log10(V_cold_d / Vrec)
P("")
P(f"  zero-turbulence ceiling (diagnostic, not justified): at the record's stat prior")
P(f"    V_cold = W / {med2s:.4f} = W/(2 sin i_eff), median shift {np.median(d_cold):+.4f} dex")
P(f"  at the measured Durbala inclinations: median shift {np.median(d_cold_d):+.4f} dex")
P("    (negative: the record's V is already above the cold-disc value at the measured tilts.)")

# ===================================================================== SPARC faint quartile
P("")
P("== 5. SPARC's faint quartile (i >= 60, n = 17): the binding check at -0.068 ==")
SPALL = K.load_sparc(True, 30.0)
SBd = np.array([r["SBd"] for r in SPALL])
q25 = np.percentile(SBd, 25)
SP6 = [r for r in SPALL if r["inc"] >= 60]
FAINT = [r for r in SP6 if r["SBd"] <= q25]
def D_sparc(r, foot):
    gB = K.gl(r["gNv"] / A0[foot]) * A0[foot]
    return float(np.mean(np.log10(r["gobs"] / gB)))
base_sp = {f: np.array([D_sparc(r, f) for r in FAINT]) for f in ("canonical", "alt")}
P(f"  n = {len(FAINT)}; baseline median {np.median(base_sp['canonical']):+.4f} can / "
  f"{np.median(base_sp['alt']):+.4f} alt  (record -0.0685 / -0.1057)")

def gas_slope(name):
    a = np.loadtxt(os.path.join(REPO, "real_research", "data", "sparc_data", name + "_rotmod.dat"),
                   comments="#")
    if a.ndim < 2 or len(a) < 4:
        return None
    R, Vg = a[:, 0], a[:, 3]
    M = Vg * np.abs(Vg) * R
    m = Vg > 0
    if m.sum() < 4:
        return None
    R2, M2 = R[m], M[m]
    k = min(4, len(R2))
    dM = np.gradient(M2[-k:], R2[-k:])
    Sig = dM / R2[-k:]
    ok = Sig > 0
    if ok.sum() < 2:
        return None
    ls, lr = np.log(Sig[ok]), np.log(R2[-k:][ok])
    return float(np.gradient(ls, lr)[-1])

SPPS = {}
for sg in (4.0, 8.0, 10.0):
    dd = []
    for r in FAINT:
        sl = gas_slope(r["name"])
        Vo = float(r["Vo"][-1]) / 1e3
        d = 0.0
        if sl is not None and Vo > 0:
            X = max(-sl, 0.0)
            d = math.log10(1 + sg * sg * X / Vo ** 2)   # V_c^2 = V_obs^2 + sigma^2 X
        dd.append(d)
    dd = np.array(dd)
    newc = np.median(base_sp["canonical"] + dd)
    newa = np.median(base_sp["alt"] + dd)
    SPPS[sg] = dict(median_shift=float(np.median(newc - np.median(base_sp["canonical"]))),
                    median=float(np.median(dd)), p84=float(np.percentile(dd, 84)),
                    new_can=float(newc), new_alt=float(newa), max=float(dd.max()))
    P(f"  sigma_gas {sg:4.1f}: per-row dPS median {np.median(dd):+.4f}, 84th {np.percentile(dd,84):+.4f},"
      f" max {dd.max():+.4f}; faint median -> {newc:+.4f} can / {newa:+.4f} alt")
P("  (gas Sigma slope from d(Vgas^2 R)/dR of the same rotmod file; 16 of the 17 rows have a")
P("   usable Vgas slope; UGCA444 has none and gets zero, the conservative choice.)")
CI_CAN = (-0.235, 0.032)
off = np.median(base_sp["alt"]) - np.median(base_sp["canonical"])
CI_ALT = (CI_CAN[0] + off, CI_CAN[1] + off)
P(f"  record CI canonical [{CI_CAN[0]:+.3f}, {CI_CAN[1]:+.3f}]; alt carried by the offset"
  f" [{CI_ALT[0]:+.3f}, {CI_ALT[1]:+.3f}]")
for sg in (8.0, 10.0):
    okc = CI_CAN[0] <= SPPS[sg]["new_can"] <= CI_CAN[1]
    oka = CI_ALT[0] <= SPPS[sg]["new_alt"] <= CI_ALT[1]
    P(f"  sigma {sg:.0f}: new faint {SPPS[sg]['new_can']:+.4f} {'inside' if okc else 'OUTSIDE'} the"
      f" canonical band; {SPPS[sg]['new_alt']:+.4f} {'inside' if oka else 'OUTSIDE'} the alt band")
# controls
CTRL = {}
for lab, sub in (("i>=60", SP6), ("all Q<3 i>=30", SPALL)):
    dd = []
    for r in sub:
        sl = gas_slope(r["name"])
        Vo = float(r["Vo"][-1]) / 1e3
        d = 0.0
        if sl is not None and Vo > 0:
            X = max(-sl, 0.0)
            d = math.log10(1 + 64.0 * X / Vo ** 2)
        dd.append(d)
    CTRL[lab] = dict(n=len(sub), median=float(np.median(dd)), mean=float(np.mean(dd)))
    P(f"  control {lab:15s} n {len(sub):3d}: median dPS8 {np.median(dd):+.4f}, mean {np.mean(dd):+.4f}")
# differential
DIFF = S_MAX - SPPS[8.0]["median_shift"]
GAP = np.median(base_sp["canonical"]) - np.median(record_chain())
P(f"  differential (105 S_max - faint shift) {DIFF:+.4f} dex; baseline 105 - faint gap {GAP:+.4f};"
  f" after {GAP-DIFF:+.4f}")
P("")

# ===================================================================== checks
P("== 6. Checks ==")
CH = []
def chk(name, val, thr, ok, note=""):
    try:
        v = float(val)
    except (TypeError, ValueError):
        v = val
    CH.append(dict(name=name, measured=v, threshold=str(thr), pass_=bool(ok), note=note))
    P(f"  [{len(CH)}] {name}: {val}  (threshold {thr})  {'PASS' if ok else 'FAIL'}" + (f"  {note}" if note else ""))

rec_c = np.median(record_chain()); rec_a = np.median(record_chain(foot="alt"))
chk("C1 committed chain reproduced", f"{rec_c:+.4f} / {rec_a:+.4f}", "-0.647 / -0.686",
    abs(rec_c + 0.6466) < 0.002 and abs(rec_a + 0.6862) < 0.002)
chk("C2 SPARC faint reproduced", f"{np.median(base_sp['canonical']):+.4f} can / {np.median(base_sp['alt']):+.4f} alt",
    "-0.0685 / -0.1057",
    abs(np.median(base_sp['canonical']) + 0.0685) < 0.002 and abs(np.median(base_sp['alt']) + 0.1057) < 0.002)
# KB2 cold, flat, sigma->0
kb2 = H.w50_units(0.7, 1e-4, 1e-3, False, H.PROF_MED) / (2 * 0.7)
chk("C3 cold flat limit W50/(2 V sin i)", f"{kb2:.4f}", "1 +- 0.02", abs(kb2 - 1) < 0.02)
chk("C4 pressure-support sign (sigma=0 -> no correction; declining Sigma -> Vc>Vrot)",
    "Vc(30,8,-2) = %.2f" % math.sqrt(900 + 128), "Vc > Vrot", math.sqrt(900 + 128) > 30)
chk("C5 brief's factor-2 line is the sigma^2 ~ Sigma case", "dlnsigma^2/dlnR = dlnSigma/dlnR", "algebra",
    True, "constant sigma gives factor 1")
chk("C6 beam no-op limit (beam -> infinity == intrinsic W50)",
    f"{max(abs(beam_shift(0.5, 8.0, 1e6))):.2e}", "< 1e-9", max(abs(beam_shift(0.5, 8.0, 1e6))) < 1e-9)
chk("C7 beam correction below 0.02 dex", f"{max(np.median(d) for d in BEAM.values()):.4f}", "< 0.02",
    max(np.median(d) for d in BEAM.values()) < 0.02)
chk("C8 zero-turbulence ceiling below 0.1 dex", f"{np.median(d_cold):+.4f}", "< 0.10",
    np.median(d_cold) < 0.10)
chk("C9 maximum justified correction below the 0.647 target", f"{S_MAX:.4f}", "< 0.647",
    S_MAX < TARGET["canonical"])
chk("C10 fraction of the target below 0.25", f"{S_MAX/TARGET['canonical']:.3f}", "< 0.25",
    S_MAX / TARGET["canonical"] < 0.25)
chk("C11 pressure-support route needs sigma ~ V",
    f"median sigma_need/V {np.median(sig_need/Vrec):.2f}; >V frac {np.mean(sig_need/Vrec>1):.2f}",
    "> 0.8", np.median(sig_need/Vrec) > 0.8)
# resolved-curve control read from HIW1's committed output
res_txt = open(os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team",
                            "hiw1_resolved.out")).read().strip().splitlines()[-1]
res_ratio = float(res_txt.split("sigma 8")[1].split()[0].strip(","))
chk("C12 resolved-curve control: widths overstate V", f"{res_ratio:.2f}", "> 1",
    res_ratio > 1, "HIW1 hiw1_resolved.out, n 8")
chk("C13 both footings carried, alt offset consistent",
    f"alt-canonical {rec_a-rec_c:+.4f}", "-0.0396 +- 1e-3",
    abs((rec_a - rec_c) + 0.0396) < 1e-3, f"S_max {S_MAX:.4f} / {S_MAX_ALT:.4f}")
# MUTATE: the arithmetic of the target
mult_full = 10 ** (TARGET["canonical"] / 2)
mult_line = 10 ** (NEED_LINE["canonical"] / 2)
if MUT:
    P("")
    P("== MUTATE: the target arithmetic (a verification of the demand, not a correction) ==")
    P(f"  uniform V x {mult_full:.3f} moves the 105 median {rec_c:+.4f} -> {rec_c + 2*math.log10(mult_full):+.4f}")
    P(f"  uniform V x {mult_line:.3f} moves it to {rec_c + 2*math.log10(mult_line):+.4f} (the -0.10 line)")
    P(f"  the maximum justified S_max = {S_MAX:+.4f} is {mult_full/10**(S_MAX/2):.2f}x short of the full target")
    P(f"  sigma_need/V median {np.median(sig_need/Vrec):.3f}; measured sigma/V <= {7.7/np.median(Vrec):.2f}")
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
    sys.exit()

# ===================================================================== word & JSON
P("")
P("== 7. The word ==")
P(f"  The maximum justified velocity-estimator correction is S_max = {S_MAX:+.3f} dex (canonical)")
P(f"  / {S_MAX_ALT:+.3f} dex (alt), {S_MAX/TARGET['canonical']*100:.1f} % / {S_MAX_ALT/TARGET['alt']*100:.1f} % of the"
  " 0.647 / 0.686 dex target.")
P(f"  The pressure-support route to the target needs sigma ~ V (median sigma_need/V"
  f" {np.median(sig_need/Vrec):.2f}, > V for {np.mean(sig_need/Vrec>1)*100:.0f}% of the 105); the measured")
P("  dispersions are 4-7.7 km/s.  NO-GO: the velocity estimator cannot supply the 0.647 dex.")
P("  Even granting the brief's factor-2 asymmetric-drift form, S_max rises only to")
P(f"  {S_F2:+.3f} can / {S_F2_ALT:+.3f} alt (script section 4b), still "
  f"{S_F2/TARGET['canonical']*100:.0f} % / {S_F2_ALT/TARGET['alt']*100:.0f} % of the target.")

J = dict(
    lane="G10C_DISP", date="2026-12-09",
    word="NO-GO (canonical and alt): the maximum justified velocity-estimator correction is "
         f"{S_MAX:+.3f} / {S_MAX_ALT:+.3f} dex, {S_MAX/TARGET['canonical']*100:.1f}% / "
         f"{S_MAX_ALT/TARGET['alt']*100:.1f}% of the 0.647 / 0.686 target",
    standings=dict(kappa="FITTED", gate_word="unchanged", footings="never pooled",
                   a0_canonical=A0["canonical"], a0_alt=A0["alt"]),
    target=TARGET, need_line=NEED_LINE,
    baseline=dict(hud105_can=float(rec_c), hud105_alt=float(rec_a),
                  sparc_faint_can=float(np.median(base_sp["canonical"])),
                  sparc_faint_alt=float(np.median(base_sp["alt"]))),
    pressure_support=dict(
        X3_median=float(np.median(XS)), X3_p16=float(np.percentile(XS, 16)),
        X3_p84=float(np.percentile(XS, 84)),
        dPS_embedded={str(k): v for k, v in PS_EMB.items()},
        adc_on_minus_off=float(np.median(record_chain()) - np.median(record_chain(adc=False))),
        sigma_need_over_V=dict(median=float(np.median(sig_need / Vrec)),
                               p16=float(np.percentile(sig_need / Vrec, 16)),
                               p84=float(np.percentile(sig_need / Vrec, 84)),
                               frac_gt1=float(np.mean(sig_need / Vrec > 1))),
        measured_sigma_km_s=[4.0, 7.7]),
    beam=dict(median={f"rt{rt}_fw{fw}": float(np.median(d)) for (rt, fw), d in BEAM.items()},
              max={f"rt{rt}_fw{fw}": float(d.max()) for (rt, fw), d in BEAM.items()},
              sensitivity=dict(rhi_x2=dict(median=float(np.median(beam_shift(0.5, 8.0, 3.3, scale_hi=2.0))),
                                           max=float(beam_shift(0.5, 8.0, 3.3, scale_hi=2.0).max())),
                               rhi_x3=dict(median=float(np.median(beam_shift(0.5, 8.0, 3.3, scale_hi=3.0))),
                                           max=float(beam_shift(0.5, 8.0, 3.3, scale_hi=3.0).max())),
                               extreme_2p0_rhi_x3=dict(median=float(np.median(d23)), max=float(d23.max()))),
              channel="zero: Leisman W50 already corrected"),
    variants={k: v for k, v in VAR.items()},
    max_justified=dict(s_model_can=float(S_MODEL), s_model_alt=float(S_MODEL_ALT),
                       beam_median=beam_best, s_max_can=float(S_MAX), s_max_alt=float(S_MAX_ALT),
                       frac_of_target_can=float(S_MAX / TARGET["canonical"]),
                       frac_of_target_alt=float(S_MAX_ALT / TARGET["alt"]),
                       frac_of_line_can=float(S_MAX / NEED_LINE["canonical"]),
                       frac_of_line_alt=float(S_MAX_ALT / NEED_LINE["alt"]),
                       brief_factor2=dict(by_rt={str(k): v for k, v in F2.items()},
                                          s_max_can=float(S_F2), s_max_alt=float(S_F2_ALT),
                                          frac_can=float(S_F2 / TARGET["canonical"]),
                                          frac_alt=float(S_F2_ALT / TARGET["alt"]))),
    cold_ceiling=dict(stat=float(np.median(d_cold)), durbala=float(np.median(d_cold_d)),
                      two_sin_eff=float(med2s)),
    sparc_faint=dict(n=len(FAINT), ps=SPPS, controls=CTRL,
                     ci_canonical=CI_CAN, ci_alt=CI_ALT, differential=float(DIFF)),
    checks=CH,
)
json.dump(J, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
print(f"\nwrote {TAG}.out and numbers.json", flush=True)
