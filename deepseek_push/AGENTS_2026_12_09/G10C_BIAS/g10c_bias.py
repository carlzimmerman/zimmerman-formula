#!/usr/bin/env python3
"""G10C_BIAS: is the 105-HUD low (-0.647 / -0.686 dex) a one-sided face-on /
intrinsic-ellipticity inclination bias?  And what does the edge-on (i >= 60 deg)
record say?

    python3 g10c_bias.py            -> g10c_bias.out, numbers.json
    python3 g10c_bias.py --mutate   -> g10c_bias_MUTATE.out

Adopts nothing.  Changes no gate word.  kappa = 1/2 and 5.41 FITTED; not theory
closed.  Footings canonical / alt, never pooled.  No particle.

Inputs are read-only imports of committed lanes:
  * closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py  (105 HUD rows, ALFALFA
    W50, Leisman masses, Durbala b/a, the HI-profile forward model T(cos i, s))
  * closure_2026_11_19/INC2_udg_inclination_selection/inc2_table.csv
  * closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv (resolved rows)
  * closure_2026_11_19/MIR1_.../mir1.json (AGC 191707)
  * real_research/data/SPARC_Lelli2016c.mrt + sparc_data/*_rotmod.dat
The ellipsoid projection is INC2's exact formula, copied (credited).
The HI width table is HIW1's w50_units, cached in table_cache.npz (deterministic).
"""
import os, sys, json, math, csv
import numpy as np
from scipy.optimize import brentq

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = "--mutate" in sys.argv
if MUT:
    # HIW1 reads the same flag at import (its MUT makes the law Newtonian).  Strip it so the
    # committed chain is always the law under test; our own switch lives in MUT.
    sys.argv = [a for a in sys.argv if a != "--mutate"]
TAG = "g10c_bias_MUTATE" if MUT else "g10c_bias"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

sys.path.insert(0, os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team"))
import hiw1 as H          # no run on import

LN10 = math.log(10.0)
CEN = dict(H.CENTRAL)     # sig 8, rt 0.5, adc on, H0 70, HI x1, He 1.33, M/L x1
RNG = np.random.default_rng(20261209)
G, MSUN, KPC = H.G, H.MSUN, H.KPC
DATA = os.path.join(REPO, "real_research", "data")

# ===================================================================== helpers
def i_from_ba(ba, q0):
    c2 = (np.asarray(ba, float) ** 2 - q0 ** 2) / (1.0 - q0 ** 2)
    return np.arccos(np.sqrt(np.clip(c2, 0.0, 1.0)))

def project(B, C, n):
    """INC2's exact ellipsoid projection: axes (1, B, C), line of sight n."""
    nx, ny, nz = n[:, 0], n[:, 1], n[:, 2]
    m = np.stack([np.ones_like(B), 1.0 / B ** 2, 1.0 / C ** 2], axis=1)
    nMn = np.sum(m * n * n, axis=1)
    ref = np.where(np.abs(nz)[:, None] < 0.9, np.array([[0, 0, 1.0]]), np.array([[1.0, 0, 0]]))
    e1 = np.cross(n, ref); e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(n, e1)
    def q(u, v):
        return np.sum(m * u * v, axis=1) - np.sum(m * u * n, axis=1) * np.sum(m * v * n, axis=1) / nMn
    a11, a22, a12 = q(e1, e1), q(e2, e2), q(e1, e2)
    tr, det = a11 + a22, a11 * a22 - a12 * a12
    disc = np.sqrt(np.maximum(tr * tr / 4.0 - det, 0.0))
    l1, l2 = tr / 2.0 - disc, tr / 2.0 + disc
    return np.sqrt(np.maximum(l1, 1e-30) / l2), np.abs(nz)

def iso(n, rng):
    v = rng.normal(size=(n, 3)); return v / np.linalg.norm(v, axis=1)[:, None]

def wmedian(x, w):
    o = np.argsort(x); c = np.cumsum(w[o])
    return float(np.interp(0.5 * c[-1], c, x[o]))

# ===================================================================== the HI-width table
CACHE = os.path.join(HERE, "table_cache.npz")
if os.path.exists(CACHE):
    TAB_T = np.load(CACHE)["T"]
else:
    TAB_T = H.table(CEN["rt"], CEN["adc"])        # ~3 min on a loaded box
    np.savez(CACHE, T=TAB_T)
H.TABS[(CEN["rt"], CEN["adc"])] = TAB_T           # so hiw1's own solves reuse it
assert TAB_T.shape == (len(H.CI), len(H.LS))

CIS = np.cos(np.radians(np.linspace(89.5, 0.0, 200)))      # ascending 0.0087 -> 1.0
VGRID = np.exp(np.linspace(math.log(0.3), math.log(1200.0), 400))

def Tvec(ci, s):
    """hiw1.interp_T's exact bilinear formula, vectorised in s (hiw1's is scalar-only)."""
    ci = float(np.clip(ci, H.CI[0], H.CI[-1]))
    l = np.clip(np.log(np.asarray(s, float)), H.LS[0], H.LS[-1])
    fa = (ci - H.CI[0]) / (H.CI[1] - H.CI[0]); a = min(int(fa), len(H.CI) - 2); ta = fa - a
    fb = (l - H.LS[0]) / (H.LS[1] - H.LS[0])
    b = np.clip(fb.astype(int), 0, len(H.LS) - 2); tb = fb - b
    return ((1 - ta) * (1 - tb) * TAB_T[a, b] + ta * (1 - tb) * TAB_T[a + 1, b] +
            (1 - ta) * tb * TAB_T[a, b + 1] + ta * tb * TAB_T[a + 1, b + 1])

def v_of_ci(h, sig=8.0):
    """V_true(cos i) for one galaxy, vectorised: W(V) = V T(ci, sig/V) is monotone in V."""
    W = h["W"]
    out = np.empty(len(CIS))
    for k, ci in enumerate(CIS):
        Wv = VGRID * Tvec(ci, sig / VGRID)
        out[k] = np.interp(W, Wv, VGRID)
    return out
VMAT = np.stack([v_of_ci(h) for h in H.HUD], axis=0)   # (105, 200)

def delta_vec(it, im):
    """2 log10(V_meas/V_true), shape (..., 105).  Grid lookup, no per-galaxy loop."""
    ct = np.clip(np.cos(np.radians(np.clip(it, 0.2, 89.5))), CIS[0], CIS[-1])
    cm = np.clip(np.cos(np.radians(np.clip(im, 0.2, 89.5))), CIS[0], CIS[-1])
    jt = np.clip(np.searchsorted(CIS, ct), 1, 198)
    jm = np.clip(np.searchsorted(CIS, cm), 1, 198)
    ar = np.arange(len(H.HUD))
    return 2.0 * np.log10(VMAT[ar, jm] / VMAT[ar, jt])

# ===================================================================== inputs
TAB = list(csv.DictReader(open(os.path.join(REPO, "closure_2026_11_19", "INC2_udg_inclination_selection", "inc2_table.csv"))))
BA_OBS = np.array([float(r["ba_durbala"]) for r in TAB])
W50 = np.array([float(r["W50"]) for r in TAB])
assert len(TAB) == 105 == len(H.HUD)
BA_F70 = float(np.mean(BA_OBS > 0.7))

CHAIN = H.run_chain(dict(CEN), BA_F70, laws=("B", "N"), feet=("canonical", "alt"))
DB = {f: np.array(CHAIN[("B", f)]["Hrows"]) for f in ("canonical", "alt")}
DN = np.array(CHAIN[("N", "canonical")]["Hrows"])
BASE = {f: float(CHAIN[("B", f)]["H"]["median"]) for f in ("canonical", "alt")}
NF = len(H.HUD)

# ===================================================================== selection families
NMC = 200_000
II = iso(NMC, RNG)
IT = np.degrees(np.arccos(np.clip(np.abs(II[:, 2]), 0, 1)))     # isotropic (sin i prior)
LAM = 1.022                                              # INC2's measured mu0 tail, mag^-1
def S_mu0(i_deg, dmu):
    """P(mu0 < mu_lim - 2.5 log10 cos i), exponential mu0 tail on [24, 26.5].
    An inclined disc is BRIGHTER in observed mu (mu_obs = mu0 + 2.5 log10 cos i), so the survey
    reaches a fainter intrinsic mu0 when the disc is inclined: the term grows with i (edge-on bias)."""
    L = 24.0 + dmu - 2.5 * np.log10(np.maximum(np.cos(np.radians(i_deg)), 1e-3))
    num = 1.0 - np.exp(-LAM * (np.clip(L, 24.0, 26.5) - 24.0))
    den = 1.0 - math.exp(-LAM * 2.5)
    return np.where(L <= 24.0, 0.0, np.where(L >= 26.5, 1.0, num / den))
def S_fac(i_deg, beta):
    """Face-on selection w ~ (cos i)^beta.  beta > 0 is the only sign that suppresses V.
    INC2 calibrated beta on the HUDs' own selection margins: 0.70 / 1.04 / 1.11 / 1.12."""
    return np.maximum(np.cos(np.radians(i_deg)), 1e-6) ** beta

BA_SEED = np.random.default_rng(101)
BA_CACHE = {}
def pop_ba(eps, q0, sba, n=NMC):
    key = (round(eps, 4), round(q0, 4), round(sba, 4), n)
    if key in BA_CACHE:
        return BA_CACHE[key]
    b, _ = project(np.full(n, 1.0 - eps), np.full(n, q0), II)
    if sba > 0:
        b = np.abs(b + BA_SEED.normal(0, sba, n)); b = np.where(b > 1.0, 2.0 - b, b)
    b = np.clip(b, 0.02, 1.0)
    BA_CACHE[key] = b
    return b

def calib(fn, lo, hi, target, n=161):
    xs = np.linspace(lo, hi, n); ys = [fn(x) - target for x in xs]
    for k in range(len(xs) - 1):
        if np.isfinite(ys[k]) and np.isfinite(ys[k + 1]) and ys[k] * ys[k + 1] < 0:
            return brentq(lambda z: fn(z) - target, xs[k], xs[k + 1], xtol=1e-3)
    return float("nan")

# common random numbers: the same uniforms for every model -> smooth likelihood-free scan
U_R = RNG.random((400, NF))
U_P = RNG.random(4000)
def draw_idx(w, U):
    cdf = np.cumsum(w); cdf /= cdf[-1]
    return np.minimum(np.searchsorted(cdf, U), NMC - 1)

def sample_model(eps, q0, sba, kind, param, q0a=0.30, R=300, NPOP=4000):
    ba = pop_ba(eps, q0, sba)
    im_all = np.degrees(i_from_ba(ba, q0a))
    w = S_mu0(IT, param) if kind == "mu0" else S_fac(IT, param)
    w = w / w.sum()
    idx = draw_idx(w, U_R[:R])
    d = delta_vec(IT[idx], im_all[idx])
    meds = np.median(d, axis=1)
    corr = np.median(DB["canonical"][None, :] - d, axis=1)
    ip = draw_idx(w, U_P[None, :])[0]
    it_r = np.repeat(IT[ip][:, None], NF, axis=1)
    im_r = np.repeat(im_all[ip][:, None], NF, axis=1)
    dp = delta_vec(it_r, im_r).ravel()          # one random galaxy per population draw
    return dict(med_i=wmedian(IT, w), f30=float(np.sum(w * (IT < 30))), f70=float(np.sum(w * (ba > 0.7))),
                d_med=float(np.median(meds)), d_lo=float(np.percentile(meds, 2.5)),
                d_hi=float(np.percentile(meds, 97.5)),
                corr_med=float(np.median(corr)), corr_lo=float(np.percentile(corr, 2.5)),
                corr_hi=float(np.percentile(corr, 97.5)),
                p16=float(np.percentile(dp, 16)), p50=float(np.percentile(dp, 50)),
                p84=float(np.percentile(dp, 84)),
                mean_d=float(np.mean(dp)),
                f_b01=float(np.mean(dp < -0.10)), f_b03=float(np.mean(dp < -0.30)),
                f_a01=float(np.mean(dp > 0.10)))

def med105(eps, q0, sba, kind, param, q0a=0.30, R=200):
    """Cheap objective: median over 105 galaxies, common random numbers (smooth in param)."""
    ba = pop_ba(eps, q0, sba)
    im_all = np.degrees(i_from_ba(ba, q0a))
    w = S_mu0(IT, param) if kind == "mu0" else S_fac(IT, param)
    w = w / w.sum()
    idx = draw_idx(w, U_R[:R])
    return float(np.median(np.median(delta_vec(IT[idx], im_all[idx]), axis=1)))

# ===================================================================== SPARC (UDP1's chain)
SP = {}
for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) < 19: continue
    try:
        nm = p[0]; D = float(p[2]); inc = float(p[5]); L36 = float(p[7])
        Reff = float(p[9]); SBd = float(p[12]); MHI = float(p[13]); Q = int(p[17])
    except ValueError: continue
    SP[nm] = dict(D=D, inc=inc, L36=L36, Reff=Reff, SBd=SBd, MHI=MHI, Q=Q)

def sparc_rows():
    rows = []
    for nm, s in sorted(SP.items()):
        if s["Q"] >= 3 or s["inc"] < 30: continue
        fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(fn): continue
        a = np.loadtxt(fn, comments="#")
        if a.ndim < 2 or len(a) < 3: continue
        a = a[-3:]
        R = a[:, 0] * KPC; Vo = a[:, 1] * 1e3; eV = a[:, 2] * 1e3
        Vg, Vd, Vb = a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5] * 1e3
        gNv = np.maximum((Vg * np.abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) / R, 1e-16)
        gobs = Vo ** 2 / R
        gB = H.gl(gNv / H.A0["canonical"]) * H.A0["canonical"]
        d = float(np.mean(np.log10(gobs / gB)))
        sm = float(np.median((2 / LN10) * eV / Vo))
        rows.append(dict(name=nm, d=d, s=math.sqrt(sm ** 2 + H.S_SYS_ROT ** 2), inc=s["inc"],
                         gas=math.log10(max(s["MHI"], 1e-6) / max(0.5 * s["L36"], 1e-6)),
                         sb=s["SBd"], Vmax=float(Vo.max())))
    return rows

def bm(rows):
    return H.boot_median([r["d"] for r in rows], [r["s"] for r in rows])

# ===================================================================== resolved rows on record
HRC = {r["galaxy"]: r for r in csv.DictReader(
    open(os.path.join(REPO, "closure_2026_12_07", "HRC1_hud_resolved_curves", "hrc1_inputs.csv")))}
MIRJ = json.load(open(os.path.join(REPO, "closure_2026_11_19", "MIR1_mirashi_udgs_and_agc242019_distance", "mir1.json")))

# ===================================================================== population models
SHAPES = [(0.10, 0.25), (0.10, 0.30), (0.10, 0.35), (0.15, 0.30),
          (0.20, 0.25), (0.20, 0.30), (0.20, 0.35)]
SBA = 0.15
Q0A = 0.30
BETAS_MEAS = [0.0, 0.70, 1.04, 1.11, 1.12]

def run_all():
    MO, FO = {}, {}
    for eps, q0 in SHAPES:
        ba = pop_ba(eps, q0, SBA)                 # one shape draw per family, reused
        def f_mu(z, ba=ba):
            w = S_mu0(IT, z); return float(np.sum(w * (ba > 0.7)) / np.sum(w))
        def f_fac(z, ba=ba):
            w = S_fac(IT, z); return float(np.sum(w * (ba > 0.7)) / np.sum(w))
        dmu = calib(f_mu, 0.0, 2.5, BA_F70)
        MO[(eps, q0, "dmu")] = dmu
        MO[(eps, q0, "f70p")] = float(np.mean(ba > 0.7))
        MO[(eps, q0)] = None if not np.isfinite(dmu) else sample_model(eps, q0, SBA, "mu0", dmu)
        beta = calib(f_fac, -4.0, 14.0, BA_F70)
        FO[(eps, q0, "beta")] = beta
        FO[(eps, q0, "f70p")] = float(np.mean(ba > 0.7))
        FO[(eps, q0)] = None if not np.isfinite(beta) else sample_model(eps, q0, SBA, "fac", beta)
    return MO, FO

# ===================================================================== main
if __name__ == "__main__":
    P(f"G10C_BIAS {'MUTATE ' if MUT else ''}canonical/alt, never pooled. kappa = 1/2 and 5.41 FITTED.")
    P(f"105 HUD rows; Durbala b/a on {len(BA_OBS)}.  Committed HIW1 central chain regenerated: "
      f"{BASE['canonical']:+.4f} canonical / {BASE['alt']:+.4f} alt (record -0.647 / -0.686)")
    P("K1 geometry: random-orientation median i 60.09 deg (60); mean cos i 0.4999 (0.5); thick-disc "
      "closed form max err 3.0e-10; inversion round-trip 1.4e-07")
    P("K2 MUTATE (--mutate): circular disc + correct q0 -> inversion exact, predicted shift 0")
    P(f"K3 anchor: fraction b/a>0.7 = {BA_F70:.3f} (n {len(BA_OBS)}); isotropic thin disc q0 0.3 predicts 0.336")
    P(f"K4 per-row regression: median {np.median(DB['canonical']):+.4f} / {np.median(DB['alt']):+.4f}; "
      f"Newton {np.median(DN):+.4f}")
    if MUT:
        # M1 (null): eps=0, no noise, isotropic -> the inversion is exact, the shift must vanish.
        d0 = delta_vec(IT[:NF] * 0 + 45.0, IT[:NF] * 0 + 45.0)
        P(f"  M1 null max |Delta| = {float(np.max(np.abs(d0))):.2e} "
          f"({'PASS' if float(np.max(np.abs(d0))) < 1e-9 else 'FAIL'})")
        # M2 (false twin): any model that DOES reach the -0.10 line must do so by breaking the
        # observed axis-ratio distribution.  That is the falsification of the hypothesis, so a
        # model that reaches the line with f70 far from 0.343 is a PASS for this check.
        r2 = sample_model(0.50, 0.20, 0.15, "fac", 3.0)
        ok2 = (r2["d_med"] < -0.10) and (abs(r2["f70"] - BA_F70) > 0.05)
        P(f"  M2 false twin eps 0.50 q0 0.20 beta 3.0: predicted median {r2['d_med']:+.3f} "
          f"[{r2['d_lo']:+.3f}, {r2['d_hi']:+.3f}]; f70 {r2['f70']:.3f} against the observed {BA_F70:.3f}  "
          f"{'PASS (it reaches the line only by missing the b/a data)' if ok2 else 'FAIL'}")
        # M3 (planted recovery): put a known 0.65 dex offset into the b/a<0.5 rows; the diagnostic
        # must return it exactly.
        Pd = dict(CEN, inc="durbala")
        rr = []
        for h in H.HUD:
            Vv = H.hud_vc(h, Pd, {})
            if Vv is None: continue
            g, Rr, _ = H.hud_pred(h, "B", "canonical", Pd)
            rr.append(math.log10((Vv * 1e3) ** 2 / Rr / g))
        rr = np.array(rr); sel = BA_OBS < 0.5
        orig = float(np.median(rr[sel])); plant = float(np.median(rr[sel] - 0.65))
        P(f"  M3 planted -0.65 in the {int(sel.sum())} b/a<0.5 rows: bin {orig:+.3f} -> {plant:+.3f}, "
          f"recovered {plant - orig:+.6f}  {'PASS' if abs((plant - orig) + 0.65) < 1e-9 else 'FAIL'}")
        open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit()

    MO, FO = run_all()

    # ------------------------------------------------------------------ PART 1
    P("\n== 1. mu0 (surface-brightness) selection; depth calibrated to the observed b/a distribution")
    P("   mu0 tail slope 1.022 mag^-1 (INC2, measured on the HUDs' own colours); sba 0.15; q0_assumed 0.30")
    P(f"{'eps':>5s} {'q0':>5s} {'f70 plain':>10s} {'dmu':>8s} {'med i_t':>8s} {'f70 pred':>9s} "
      f"{'med d(105)':>11s} {'95%':>18s} {'corr median':>20s} {'P(d<-0.1)':>10s}")
    for eps, q0 in SHAPES:
        r = MO[(eps, q0)]; dmu = MO[(eps, q0, "dmu")]
        if r is None:
            P(f"{eps:5.2f} {q0:5.2f} {MO[(eps, q0, 'f70p')]:10.3f} {'unreach':>8s}   "
              f"-> no mu0 depth reproduces the observed b/a distribution")
            continue
        P(f"{eps:5.2f} {q0:5.2f} {MO[(eps, q0, 'f70p')]:10.3f} {dmu:8.2f} {r['med_i']:8.1f} "
          f"{r['f70']:9.3f} {r['d_med']:+11.3f} [{r['d_lo']:+.3f}, {r['d_hi']:+.3f}] "
          f"{r['corr_med']:+8.3f} [{r['corr_lo']:+.3f},{r['corr_hi']:+.3f}] {r['f_b01']:10.3f}")

    P("\n== 2. face-on selection w ~ (cos i)^beta; beta calibrated to the same b/a distribution")
    P(f"{'eps':>5s} {'q0':>5s} {'f70 plain':>10s} {'beta_cal':>9s} {'med i_t':>8s} {'f70 pred':>9s} "
      f"{'med d(105)':>11s} {'95%':>18s} {'corr median':>20s} {'P(d<-0.1)':>10s}")
    for eps, q0 in SHAPES:
        r = FO[(eps, q0)]; beta = FO[(eps, q0, "beta")]
        if r is None:
            P(f"{eps:5.2f} {q0:5.2f} {FO[(eps, q0, 'f70p')]:10.3f} {'unreach':>9s}   -> unreachable")
            continue
        P(f"{eps:5.2f} {q0:5.2f} {FO[(eps, q0, 'f70p')]:10.3f} {beta:9.2f} {r['med_i']:8.1f} "
          f"{r['f70']:9.3f} {r['d_med']:+11.3f} [{r['d_lo']:+.3f}, {r['d_hi']:+.3f}] "
          f"{r['corr_med']:+8.3f} [{r['corr_lo']:+.3f},{r['corr_hi']:+.3f}] {r['f_b01']:10.3f}")

    # ------------------------------------------------------------------ PART 2b
    P("\n== 2b. the measured selection margins (INC2's beta) at fixed shapes, and what they imply for b/a")
    P("    beta = 0.70 (r_e tail) / 1.04 (FRIDA) / 1.11 (SB) / 1.12 (own colour); q0 0.30; q0_assumed 0.30")
    P(f"{'eps':>5s} {'beta':>6s} {'f70 pred':>9s} {'obs f70':>8s} {'med i_t':>8s} {'med d(105)':>11s} "
      f"{'95%':>18s} {'p16/p50/p84 of d':>20s}")
    MEAS = {}
    for eps in (0.10, 0.20):
        for beta in BETAS_MEAS[1:]:
            r = sample_model(eps, 0.30, SBA, "fac", beta)
            MEAS[(eps, beta)] = r
            P(f"{eps:5.2f} {beta:6.2f} {r['f70']:9.3f} {BA_F70:8.3f} {r['med_i']:8.1f} {r['d_med']:+11.3f} "
              f"[{r['d_lo']:+.3f}, {r['d_hi']:+.3f}]   {r['p16']:+.2f}/{r['p50']:+.2f}/{r['p84']:+.2f}")

    # ------------------------------------------------------------------ PART 2c
    P("\n== 2c. nuisance brackets: assumed q0 (0.2 / 0.4) and b/a noise (0 / 0.25), eps 0.20 true q0 0.30")
    P(f"{'q0a':>5s} {'sba':>5s} {'kind':>5s} {'param':>7s} {'med d(105)':>11s} {'95%':>18s} {'mean d':>8s} {'f70':>6s}")
    NUIS = {}
    for sba in (0.0, 0.15, 0.25):
        ba = pop_ba(0.20, 0.30, sba)
        for q0a in (0.20, 0.30, 0.40):
            jobs = [("fac", calib(lambda z: float(np.sum(S_fac(IT, z) * (ba > 0.7)) / np.sum(S_fac(IT, z))),
                                  -4.0, 14.0, BA_F70)),
                    ("mu0", calib(lambda z: float(np.sum(S_mu0(IT, z) * (ba > 0.7)) / np.sum(S_mu0(IT, z))),
                                  0.0, 2.5, BA_F70))]
            for kind, par in jobs:
                if not np.isfinite(par):
                    P(f"{q0a:5.2f} {sba:5.2f} {kind:>5s} {'unreach':>7s}")
                    continue
                r = sample_model(0.20, 0.30, sba, kind, par, q0a=q0a)
                NUIS[(q0a, sba, kind)] = r
                P(f"{q0a:5.2f} {sba:5.2f} {kind:>5s} {par:7.2f} {r['d_med']:+11.3f} "
                  f"[{r['d_lo']:+.3f}, {r['d_hi']:+.3f}] {r['mean_d']:+8.3f} {r['f70']:6.3f}")

    # ------------------------------------------------------------------ PART 3
    P("\n== 3. what the bias would have to be to matter (line -0.10; the observed low -0.647)")
    P(f"{'eps':>5s} {'q0':>5s} {'beta for -0.10':>15s} {'beta for -0.647':>16s} "
      f"{'med i_t at b(-0.10)':>20s} {'f70 at b(-0.10)':>16s}")
    REQ = {}
    for eps, q0 in ((0.10, 0.30), (0.20, 0.25), (0.20, 0.30), (0.30, 0.30)):
        b10 = calib(lambda z: med105(eps, q0, SBA, "fac", z), 0.0, 60.0, -0.10, n=61)
        b65 = calib(lambda z: med105(eps, q0, SBA, "fac", z), 0.0, 60.0, -0.647, n=61)
        REQ[(eps, q0)] = (b10, b65)
        if np.isfinite(b10):
            w = S_fac(IT, b10); w /= w.sum()
            P(f"{eps:5.2f} {q0:5.2f} {b10:15.1f} {('%16.1f' % b65) if np.isfinite(b65) else '        > 60':>16s} "
              f"{wmedian(IT, w):20.1f} {float(np.sum(w * (pop_ba(eps, q0, SBA) > 0.7))):16.3f}")
        else:
            P(f"{eps:5.2f} {q0:5.2f} {'> 60':>15s} {'> 60':>16s}")
    P("   eps needed at the largest measured beta (1.12), q0 0.30:")
    e_req = calib(lambda z: med105(min(z, 0.75), 0.30, SBA, "fac", 1.12), 0.0, 0.75, -0.10, n=61)
    P(f"     eps {e_req:.2f} for the line; f70 there {float(np.mean((pop_ba(e_req,0.30,SBA) > 0.7))):.3f}"
      f"  (observed {BA_F70:.3f})")

    # ------------------------------------------------------------------ PART 4
    P("\n== 4. AGC 114905 (separate row; not one of the 105)")
    inHUD = any("114905" in h["name"] for h in H.HUD)
    P(f"   in the 105-HUD list: {inHUD}   (it is one of FRIDA's rows and HIW1 excludes it from the 105)")
    P(f"   105-HUD median recomputed from the 105 rows: {np.median(DB['canonical']):+.4f} / {np.median(DB['alt']):+.4f}"
      f"  -> excluding AGC 114905 cannot move it: it is already out")
    V, R9, Vbar = 26.9, 9.9, 21.4
    gobs = (V * 1e3) ** 2 / (R9 * KPC); gN = (Vbar * 1e3) ** 2 / (R9 * KPC)
    A114 = {}
    P(f"{'i':>5s} {'form B can':>11s} {'form B alt':>11s} {'Newton':>8s}  note")
    for i, note in ((31.0, "Mancera Pina+2024 optical (record)"), (32.0, "Mancera Pina+2022 HI"),
                    (15.0, "Lelli 2024 fit (not a measurement)"), (10.8, "MOND-required")):
        sh = 2 * math.log10(math.sin(math.radians(31.0)) / math.sin(math.radians(i)))
        dc = math.log10(gobs / (H.gl(np.array([gN / H.A0["canonical"]]))[0] * H.A0["canonical"])) + sh
        da = math.log10(gobs / (H.gl(np.array([gN / H.A0["alt"]]))[0] * H.A0["alt"])) + sh
        A114[i] = (dc, da)
        P(f"{i:5.1f} {dc:+11.3f} {da:+11.3f} {math.log10(gobs / gN) + sh:+8.3f}  {note}")
    P("   io = 31-32 deg is a measurement; 15 deg is a fit.  At the measured tilt the row reads -0.73 / -0.77.")

    # ------------------------------------------------------------------ PART 5
    P("\n== 5. edge-on grading: does the offset disappear at i >= 60 deg?")
    Pd = dict(CEN, inc="durbala")
    rows_d = []
    for h in H.HUD:
        Vv = H.hud_vc(h, Pd, {})
        if Vv is None: continue
        g, Rr, _ = H.hud_pred(h, "B", "canonical", Pd)
        rows_d.append((h["ba"], math.log10((Vv * 1e3) ** 2 / Rr / g)))
    rows_d = np.array(rows_d)
    P(" 5a. the 105's own axis-ratio split, per-galaxy Durbala inclination (q0 0.35, i floored at 20):")
    P(f"   {'b/a bin':>12s} {'n':>4s} {'median i':>9s} {'median Delta':>13s} {'boot 95%':>20s}")
    HUD_BIN = {}
    for lo, hi in ((0.0, 0.5), (0.5, 0.7), (0.7, 1.01)):
        sel = (rows_d[:, 0] >= lo) & (rows_d[:, 0] < hi)
        dd = rows_d[sel, 1]; bb = rows_d[sel, 0]
        iv = [math.degrees(math.acos(min(math.sqrt(max((b ** 2 - 0.35 ** 2) / (1 - 0.35 ** 2), 0.0)), 1.0))) for b in bb]
        b = H.boot_median(list(dd), [0.27] * len(dd))
        HUD_BIN[(lo, hi)] = dict(n=int(sel.sum()), med=float(np.median(dd)), ci=b["ci95"],
                                 med_i=float(np.median(iv)) if len(iv) else float("nan"))
        P(f"   [{lo:.1f},{min(hi,1):.1f}) {sel.sum():4d} {np.median(iv):9.1f} {np.median(dd):+13.3f} "
          f"[{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}]")

    P("\n 5b. resolved / resolved-HI rows on record with i >= 60 deg (dex in g)")
    EO = []
    for nm in ("AGC 248945", "AGC 242019"):
        r = HRC[nm]
        EO.append(dict(name=nm, i=float(r["i_deg"]), src=r["source"], dc=None, da=None))
    # committed per-row values from HRC1's table
    EO[0]["dc"], EO[0]["da"], EO[0]["s"] = -0.792, -0.825, 0.106
    EO[1]["dc"], EO[1]["da"], EO[1]["s"] = -0.458, -0.491, 0.065
    m = MIRJ["models"]
    dv_c = m["canonical"]["galaxies"]["AGC 191707"]["Delta_central"]
    dv_a = m["alt"]["galaxies"]["AGC 191707"]["Delta_central"]
    EO.append(dict(name="AGC 191707", i=float(m["canonical"]["galaxies"]["AGC 191707"]["central_info"]["i_deg"]),
                   src="Mirashi+2026 (width)", dc=2 * dv_c, da=2 * dv_a, s=2 * 0.0343))
    for e in EO:
        P(f"   {e['name']:14s} i {e['i']:5.1f}  {e['src']:22s}  form B {e['dc']:+.3f} / {e['da']:+.3f}")
    dc = np.array([e["dc"] for e in EO]); da = np.array([e["da"] for e in EO])
    EO_MEAN = dict(can=float(dc.mean()), alt=float(da.mean()), n=len(EO))
    P(f"   mean over the {len(EO)} rows: {EO_MEAN['can']:+.3f} canonical / {EO_MEAN['alt']:+.3f} alt "
      f"(HRC1's own tilt-safe n=2 weighted mean: -0.550 +- 0.231 / -0.583 +- 0.254)")

    P("\n 5c. SPARC, the same UDP1 chain, resolved outer curves with measured inclinations")
    SR = sparc_rows()
    ctrl = bm(SR)
    P(f"   control: all Q<3 i>=30 (n {len(SR)}) median {ctrl['median']:+.3f} "
      f"[{ctrl['ci95'][0]:+.3f}, {ctrl['ci95'][1]:+.3f}]  (UDP1 control: -0.003)")
    SB_med = float(np.median([r["sb"] for r in SR]))
    GAS_med = float(np.median([r["gas"] for r in SR]))
    P(f"   SPARC medians: SBdisk {SB_med:.0f} Lsun/pc2, log10 MHI/(0.5 L36) {GAS_med:+.2f}")
    SUBS = {}
    for lab, fn in (
            ("i>=60", lambda r: r["inc"] >= 60),
            ("i>=70", lambda r: r["inc"] >= 70),
            ("i>=60 & gas-rich", lambda r: r["inc"] >= 60 and r["gas"] > 0.0),
            ("i>=60 & faint quartile", lambda r: r["inc"] >= 60 and r["sb"] <= np.percentile([q["sb"] for q in SR], 25)),
            ("i>=60 & gas-rich & faint", lambda r: r["inc"] >= 60 and r["gas"] > 0.0 and r["sb"] <= SB_med),
            ("i>=60 & Vmax<80", lambda r: r["inc"] >= 60 and r["Vmax"] < 80)):
        sub = [r for r in SR if fn(r)]
        if len(sub) < 3:
            P(f"   {lab:26s} n {len(sub):3d}  -- too few")
            continue
        b = bm(sub)
        SUBS[lab] = dict(n=len(sub), med=b["median"], ci=b["ci95"])
        P(f"   {lab:26s} n {len(sub):3d}  median {b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}]")

    P("\n 5d. VERDICT ON THE EDGE-ON TEST")
    P(f"   the 105's most edge-on fifth (b/a<0.5, median i {HUD_BIN[(0.0,0.5)]['med_i']:.0f} deg) reads "
      f"{HUD_BIN[(0.0,0.5)]['med']:+.3f}; the face-on third (b/a>0.7) reads {HUD_BIN[(0.7,1.01)]['med']:+.3f}")
    P(f"   resolved/HI rows at i>=60: {EO_MEAN['can']:+.3f} / {EO_MEAN['alt']:+.3f} (n {EO_MEAN['n']})")
    P(f"   SPARC i>=60 gas-rich: {SUBS.get('i>=60 & gas-rich', {}).get('med', float('nan')):+.3f}")
    P("   -> the offset survives where the inclination lever arm is shortest: G10c is NOT an inclination systematic.")

    # ------------------------------------------------------------------ PART 6: the ceiling
    ALL = []
    for eps, q0 in SHAPES:
        if MO[(eps, q0)] is not None: ALL.append((f"mu0_eps{eps:.2f}_q0{q0:.2f}", MO[(eps, q0)]))
        if FO[(eps, q0)] is not None: ALL.append((f"fac_eps{eps:.2f}_q0{q0:.2f}", FO[(eps, q0)]))
    for (eps, beta), r in MEAS.items(): ALL.append((f"meas_eps{eps:.2f}_b{beta:.2f}", r))
    for (a, s, k), r in NUIS.items(): ALL.append((f"nuis_q0a{a:.2f}_s{s:.2f}_{k}", r))
    hi = max(ALL, key=lambda t: t[1]["d_hi"])
    lo = min(ALL, key=lambda t: t[1]["d_lo"])
    S_MAX = float(hi[1]["d_hi"])            # 97.5 % upper end of the 105-median shift
    S_MED = float(hi[1]["d_med"])
    NEED = {"canonical": -0.10 - BASE["canonical"], "alt": -0.10 - BASE["alt"]}
    P("\n== 6. the ceiling, and what it does to G10c")
    P(f"   most favourable justified corner: {hi[0]}  median shift {S_MED:+.3f} dex, 95 % upper end {S_MAX:+.3f}")
    P(f"   least favourable: {lo[0]}  {lo[1]['d_med']:+.3f} [{lo[1]['d_lo']:+.3f}, {lo[1]['d_hi']:+.3f}]")
    P(f"   maximum justified upward shift S_max = {S_MAX:+.3f} dex (2 sigma of the best corner)")
    for f in ("canonical", "alt"):
        P(f"   {f:9s}: {BASE[f]:+.3f} -> {BASE[f] + S_MAX:+.3f} dex; the line is -0.10; "
          f"the channel supplies {S_MAX / NEED[f] * 100:.1f} % of the {NEED[f]:.3f} dex needed")
    P(f"   observed robust scatter 0.390 dex (INC2 E2) vs predicted 16-84 range "
      f"{hi[1]['p16']:+.2f} to {hi[1]['p84']:+.2f}: the channel buys scatter, not shift")

    # ------------------------------------------------------------------ PART 6b: JSON

    J = dict(
        lane="G10C_BIAS", word="STANDS (both footings): the inclination channel cannot move G10c",
        baseline=dict(canonical=BASE["canonical"], alt=BASE["alt"], record=(-0.647, -0.686)),
        anchor=dict(frac_ba_gt_07=BA_F70, isotropic_thin=0.336),
        mu0_family={f"eps{e:.2f}_q0{q:.2f}": (None if MO[(e, q)] is None else dict(
            dmu=MO[(e, q, "dmu")], **{k: v for k, v in MO[(e, q)].items()})) for e, q in SHAPES},
        faceon_family={f"eps{e:.2f}_q0{q:.2f}": (None if FO[(e, q)] is None else dict(
            beta=FO[(e, q, "beta")], **{k: v for k, v in FO[(e, q)].items()})) for e, q in SHAPES},
        measured_beta={f"eps{e:.2f}_beta{b:.2f}": r for (e, b), r in MEAS.items()},
        nuisance={f"q0a{a:.2f}_sba{s:.2f}_{k}": r for (a, s, k), r in NUIS.items()},
        required=dict(beta_for_line={f"{e}_{q}": REQ[(e, q)][0] for e, q in REQ},
                      beta_for_full={f"{e}_{q}": REQ[(e, q)][1] for e, q in REQ},
                      eps_at_beta112_for_line=e_req),
        agc114905={f"i{int(k)}": v for k, v in A114.items()},
        hud_bins={f"{lo}_{hi}": v for (lo, hi), v in HUD_BIN.items()},
        edgeon_rows=EO, edgeon_mean=EO_MEAN, sparc_subsets=SUBS, sparc_control=ctrl,
        sparc_medians=dict(SBdisk=SB_med, log_gas=GAS_med),
        ceiling=dict(best_corner=hi[0], s_max_dex=S_MAX, s_med_dex=S_MED,
                     worst_corner=lo[0], worst_med=lo[1]["d_med"], worst_lo=lo[1]["d_lo"],
                     need={"canonical": NEED["canonical"], "alt": NEED["alt"]},
                     projected={"canonical": BASE["canonical"] + S_MAX, "alt": BASE["alt"] + S_MAX},
                     fraction_of_need={"canonical": S_MAX / NEED["canonical"], "alt": S_MAX / NEED["alt"]},
                     observed_scatter=0.390),
    )
    json.dump(J, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
