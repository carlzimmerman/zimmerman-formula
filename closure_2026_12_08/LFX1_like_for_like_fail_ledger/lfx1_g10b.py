#!/usr/bin/env python3
"""LFX1 row G10b: LCDM's PREDICTED-halo value of FG1's Upsilon tilt on SPARC, on QX11's own chain.
Criteria: LFX1_CRITERIA.md (section "G10b", "Fixed LCDM ingredients", "Controls"). kappa = 1/2 FITTED.
LCDM has no footing: one number beside form B's (+0.170 canonical, +0.090 alt; line |t| <= 0.15).

Chain (read-only, imported): closure_2026_11_06/QX8_sparc_exact_field/qx8.py (load_sparc, fit_one, pooled, UPS grid);
QX11's tilt / bootstrap are copied verbatim below (qx11.py runs main() only under __main__, but it loads pickles at
import, so its two small functions are copied, not imported).

Only the model log g changes: lg[r, U] = log10(GB[r, U] + g_halo(r; M*(U))).
  GB (QX8)   = (sign(Vgas) Vgas^2 + U Vdisk^2 + 1.4 U Vbul^2) / R          (rotmod V at M/L = 1)
  M*(U)      = U * L36 * ((1 - fb) + 1.4 fb), fb = Vbul(R_last)^2 / (Vbul^2 + Vdisk^2)(R_last)
               (LNG1's `build` recipe for the disk/bulge split of L36, with ud = U and ub = 1.4 U as QX8 scales GB;
                gas is not stellar)
  primary    SHMR-M (Moster 2013, KRR1's MO constants at z = 0) inverted for M200c, c-DM (Dutton & Maccio 2014 200c,
             h 0.7), NFW at 200 x critical (H0 70)  [LNG1's "M+NFW"]
  variants   DC14 (LNG1's dc14 / halo_g, X = log M* - log Mh), SHMR-B (Behroozi 2013 z = 0, M_vir read as M200c,
             no conversion, as the criteria fix), c-D (Duffy 2008 200c z = 0).
The fit mask is QX8's OK (built on GB > 0), unchanged.

Run from the repo root:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 nice -n 15 python3 \
      closure_2026_12_08/LFX1_like_for_like_fail_ledger/lfx1_g10b.py      -> lfx1_g10b.out / lfx1_g10b.json
"""
import os, sys, json, math
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import qx8 as Q8                                                   # noqa: E402  (read-only import)

OUT = []
P = lambda s="": (print(s, flush=True), OUT.append(str(s)))
UPS = Q8.UPS
NBOOT, SEED = 4000, 20261106
BIN = ((20, 60), (60, 100), (100, 150), (150, 200), (200, 250), (250, 400))
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
LINE = 0.15

# ------------------------------------------------------------------ QX11 (copied verbatim)
def nu_qx11(gN, a0):
    return 0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300))


def tilt(rows, uk):
    lo = np.array([p[uk] for p in rows if p["good"] and 0 < p["Vflat"] < 100])
    hi = np.array([p[uk] for p in rows if p["good"] and p["Vflat"] > 150])
    return float(np.median(lo) - np.median(hi)), lo, hi


def boot(lo, hi, rng):
    t = np.array([np.median(lo[rng.integers(0, len(lo), len(lo))]) - np.median(hi[rng.integers(0, len(hi), len(hi))])
                  for _ in range(NBOOT)])
    return float(np.std(t)), t


# ------------------------------------------------------------------ K(f): the law, UDP1's nu (copied, quoted)
# udp1.py line 63: "y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)"
def nu_udp1(y):
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)


def nu_lane(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / np.asarray(y, float))


# ------------------------------------------------------------------ LCDM ingredients (fixed; SI as CFG476 / LNG1)
G, MSUN, H = 6.674e-11, 1.989e30, 0.7
RHOC = 3 * (H * 100 * 1e3 / 3.0857e22) ** 2 / (8 * math.pi * G)      # kg/m^3, H0 70
MO = dict(M10=11.590, N10=0.0351, b10=1.376, g10=0.608)                # KRR1's MO at z = 0 (a = 0)


def moster(lMh):
    M = 10 ** lMh; M1 = 10 ** MO["M10"]
    return math.log10(2 * MO["N10"] * M / ((M / M1) ** (-MO["b10"]) + (M / M1) ** MO["g10"]))


def behroozi(lM):                                                       # LCU1 / LNG1 constants (z = 0)
    le, lM1, al, de, ga = -1.777, 11.514, -1.412, 3.508, 0.316
    f = lambda x: -math.log10(10 ** (al * x) + 1) + de * (math.log10(1 + math.exp(x))) ** ga / (1 + math.exp(min(10 ** (-x), 700.0)))
    return le + lM1 + f(lM - lM1) - f(0.0)


def inv(f, lMs, lo=8.0, hi=16.5):                                       # KRR1's clamp at the SHMR's ends
    if f(hi) < lMs: return hi
    if f(lo) > lMs: return lo
    return brentq(lambda x: f(x) - lMs, lo, hi, xtol=1e-10)


def c_DM(Mh): return 10 ** (0.905 - 0.101 * math.log10(Mh * H / 1e12))
def c_D(Mh): return 5.71 * (Mh / (2e12 / H)) ** (-0.084)


def fnfw(x): return np.log(1 + x) - x / (1 + x)


XG = np.logspace(-5, 2.5, 600)
def menc(a, b, g):                                                       # LNG1 (copied)
    rho = XG ** (-g) * (1 + XG ** a) ** (-(b - g) / a); f = XG ** 3 * rho
    return np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(np.log(XG)))])


def dc14(X):                                                             # LNG1 (copied)
    Xc = min(max(X, -4.1), -1.3)
    a = 2.94 - math.log10((10 ** (Xc + 2.33)) ** -1.08 + (10 ** (Xc + 2.33)) ** 2.29)
    b = 4.23 + 1.34 * Xc + 0.26 * Xc ** 2
    g = -0.06 + math.log10((10 ** (Xc + 2.56)) ** -0.68 + 10 ** (Xc + 2.56))
    return a, b, g, math.exp(3.4 * (Xc + 4.5)) * 1e-5


def halo_g(Mh, r, c, prof, X=None):                                       # LNG1's halo_g (NFW / DC14 branches)
    R200 = (3 * Mh * MSUN / (4 * math.pi * 200 * RHOC)) ** (1 / 3); rs = R200 / c
    if prof == "NFW":
        return G * Mh * MSUN * fnfw(r / rs) / fnfw(c) / r ** 2
    a, b, g, cb = dc14(X); m = menc(a, b, g); rs = R200 / (c * (1 + cb))
    return G * Mh * MSUN * np.interp(r / rs, XG, m) / np.interp(R200 / rs, XG, m) / r ** 2


RECIPES = {"primary M+c-DM+NFW": ("M", "DM", "NFW"), "DC14 (M+c-DM)": ("M", "DM", "DC14"),
           "SHMR-B (+c-DM+NFW)": ("B", "DM", "NFW"), "c-D (M+NFW)": ("M", "D", "NFW")}


def fb_of(q):
    vb2 = q["Vbul"][-1] ** 2; vd2 = q["Vdisk"][-1] ** 2
    return vb2 / max(vb2 + vd2, 1e-9)


def mstar(q, U):                                                         # M*(U) in Msun, LNG1 split with ud = U, ub = 1.4 U
    L = q["meta"]["L36"] * 1e9; fb = fb_of(q)
    return max(L * (U * (1 - fb) + 1.4 * U * fb), 1e6)


def g_halo_grid(q, recipe, mscale=1.0):
    """(npts, nups) halo acceleration (m/s^2) at QX8's radii, one halo per UPS node."""
    shmr, cr, prof = recipe; f = moster if shmr == "M" else behroozi
    out = np.zeros((len(q["Rm"]), len(UPS))); info = []
    for j, U in enumerate(UPS):
        Ms = mstar(q, U); lMs = math.log10(Ms); lMh = inv(f, lMs); Mh = 10 ** lMh * mscale
        if Mh <= 0:
            continue
        c = c_DM(Mh) if cr == "DM" else c_D(Mh)
        out[:, j] = halo_g(Mh, q["Rm"], c, prof, X=lMs - math.log10(Mh))
        info.append(lMh)
    return out, info


def lg_model(q, gh):
    return np.log10(np.maximum(q["GB"] + gh, 1e-300))


def run_tilt(GALS, lgs, label, rng=None):
    fits, rows = [], []
    for q, lg in zip(GALS, lgs):
        r = Q8.fit_one(q, lg); fits.append(r); m = q["meta"]
        rows.append(dict(name=q["name"], Vflat=m["Vflat"], good=bool(m["Q"] <= 2 and m["Inc"] >= 30), U=float(UPS[r[2]])))
    S = Q8.pooled(fits); t, lo, hi = tilt(rows, "U")
    res = dict(label=label, tilt=t, S=S, n_lo=int(len(lo)), n_hi=int(len(hi)), medU_lo=float(np.median(lo)), medU_hi=float(np.median(hi)),
               bins={f"{l}-{h}": float(np.median([p["U"] for p in rows if p["good"] and l <= p["Vflat"] < h])) for l, h in BIN},
               word="PASSES" if abs(t) <= LINE else "FAILS", per_galaxy={p["name"]: p["U"] for p in rows})
    if rng is not None:
        sd, bs = boot(lo, hi, rng); res.update(boot_sd=sd, frac_over_line=float(np.mean(np.abs(bs) > LINE)))
    return res


def show(r):
    b = f" (boot sd {r['boot_sd']:.3f}; {100 * r['frac_over_line']:.1f}% of draws |t|>0.15)" if "boot_sd" in r else ""
    P(f"  {r['label']}: tilt {r['tilt']:+.3f}{b}; median U lo {r['medU_lo']:.3f} (n {r['n_lo']}), hi {r['medU_hi']:.3f} (n {r['n_hi']}) -> {r['word']}")
    P(f"    bins (median U): " + ", ".join(f"{k} {v:.3f}" for k, v in r["bins"].items()))
    P(f"    pooled S (information): rms {r['S']['rms']:.4f} @ median U {r['S']['U_median']:.2f}")


def main():
    GALS = Q8.load_sparc(); n = len(GALS)
    P(f"LFX1 G10b: LCDM's predicted-halo value of FG1's Upsilon tilt on QX11's chain. n galaxies {n}. kappa = 1/2 FITTED.")
    P("M*(U) = U L36 ((1 - fb) + 1.4 fb), fb = Vbul^2/(Vbul^2+Vdisk^2) at the last point (LNG1's split, ud = U, ub = 1.4 U as QX8's GB).")
    RES = dict(lane="LFX1", row="G10b", controls={}, lcdm={}, mock={}, mutate={})

    # K0(d): harness reproduces QX11's law tilt and S (QX11's lgl plugged in)
    Q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))
    k0 = {}
    for foot, a0 in A0.items():
        lgl = [np.log10(np.maximum(nu_qx11(q["GB"], a0) * q["GB"], 1e-300)) for q in GALS]
        r = run_tilt(GALS, lgl, f"K0(d) law [{foot}]")
        ref = Q11["footings"][foot]
        ok = abs(r["tilt"] - ref["tilt_law"]) <= 1e-9 and abs(r["S"]["rms"] - ref["S_law"]["rms"]) <= 1e-9 and abs(r["S"]["U_median"] - ref["S_law"]["U_median"]) <= 1e-9
        k0[foot] = dict(tilt=r["tilt"], ref_tilt=ref["tilt_law"], S=r["S"], ref_S=ref["S_law"], ok=ok)
        P(f"K0(d) [{foot}] law tilt {r['tilt']:+.3f} vs QX11 {ref['tilt_law']:+.3f}; S rms {r['S']['rms']:.10f} vs {ref['S_law']['rms']:.10f}, "
          f"U {r['S']['U_median']:.2f} vs {ref['S_law']['U_median']:.2f} -> {'PASS' if ok else 'FAIL'}")
    RES["controls"]["K0d"] = k0
    # K(f)
    ys = np.array([1e-3, 0.1, 1.0, 10.0, 1e3]); dnu = float(np.max(np.abs(nu_lane(ys) - nu_udp1(ys))))
    kf = dnu <= 1e-12; RES["controls"]["Kf"] = dict(max_abs=dnu, ok=kf)
    P(f"K(f) nu = 0.5 + sqrt(0.25 + 1/y) vs udp1.py nu at y {list(ys)}: max |d| {dnu:.1e} -> {'PASS' if kf else 'FAIL'}")

    # primary + variants
    lg_store = {}; mh_store = {}
    for name, rc in RECIPES.items():
        lgs = []; lmh = []
        for q in GALS:
            gh, info = g_halo_grid(q, rc); lgs.append(lg_model(q, gh)); lmh.append(info[int(np.where(UPS == 0.50)[0][0])])
        lg_store[name] = lgs; mh_store[name] = lmh
        rng = np.random.default_rng(SEED)
        r = run_tilt(GALS, lgs, name, rng=rng)
        r["lMh_at_U050"] = dict(median=float(np.median(lmh)), min=float(np.min(lmh)), max=float(np.max(lmh)))
        RES["lcdm"][name] = r
        P(""); show(r)
        P(f"    log10 M200c at U 0.50: median {np.median(lmh):.2f}, range {np.min(lmh):.2f} to {np.max(lmh):.2f}")
    prim = "primary M+c-DM+NFW"; pw = RES["lcdm"][prim]["word"]
    flips = [k for k in RECIPES if k != prim and RES["lcdm"][k]["word"] != pw]
    word = pw + (f" (FRAGILE: {', '.join(flips)} read differently)" if flips else "")
    RES["lcdm_word"] = word

    # planted mock at U = 0.50 (an exact UPS node)
    i50 = int(np.where(UPS == 0.50)[0][0])
    mock_U = []; bad = []
    for q, lg in zip(GALS, lg_store[prim]):
        qm = dict(q, GO=10 ** lg[:, i50]); r = Q8.fit_one(qm, lg); mock_U.append(float(UPS[r[2]]))
        if r[2] != i50: bad.append(q["name"])
    rows = [dict(Vflat=q["meta"]["Vflat"], good=bool(q["meta"]["Q"] <= 2 and q["meta"]["Inc"] >= 30), U=u) for q, u in zip(GALS, mock_U)]
    tm = tilt(rows, "U")[0]; mok = (not bad) and abs(tm) <= 1e-12
    RES["mock"] = dict(U_node=0.50, n_not_returned=len(bad), not_returned=bad, tilt=tm, ok=mok)
    P(f"\nPlanted mock (data = LCDM primary at U = 0.50, an exact UPS node): {n - len(bad)} of {n} return U = 0.50"
      f"{' (' + ', '.join(bad) + ')' if bad else ''}; tilt {tm:+.3f} -> {'PASS' if mok else 'FAIL'}")

    # MUTATE: halo mass x 0 -> Newton
    dmax = 0.0; lgN = []
    for q in GALS:
        gh, _ = g_halo_grid(q, RECIPES[prim], mscale=0.0); lg = lg_model(q, gh); lgN.append(lg)
        ref = np.log10(np.maximum(q["GB"], 1e-300)); m = q["OK"]
        dmax = max(dmax, float(np.max(np.abs(lg[m] - ref[m]) / np.abs(ref[m]))) if m.any() else 0.0)
    rN = run_tilt(GALS, lgN, "MUTATE halo x 0 (Newton)")
    bites = abs(rN["tilt"] - RES["lcdm"][prim]["tilt"]) > 1e-12
    RES["mutate"] = dict(max_rel_vs_newton=dmax, equal=dmax <= 1e-9, tilt=rN["tilt"], S=rN["S"], word=rN["word"], bites=bites)
    P(f"\nMUTATE halo mass x 0: max rel |lg - log10 GB| on QX8's mask {dmax:.1e} (line 1e-9) -> {'PASS' if dmax <= 1e-9 else 'FAIL'}; "
      f"tilt {rN['tilt']:+.3f} vs primary {RES['lcdm'][prim]['tilt']:+.3f} -> {'BITES' if bites else 'DOES NOT BITE'}; Newton word {rN['word']}")

    ok = all(v["ok"] for v in k0.values()) and kf and mok and dmax <= 1e-9 and bites
    RES["controls_ok"] = ok
    p = RES["lcdm"][prim]
    P(f"\nG10b LCDM (no footing): tilt {p['tilt']:+.3f} (boot sd {p['boot_sd']:.3f}) line |t| <= 0.15 -> {word if ok else 'NO WORD (a control failed)'}")
    P("Form B on the record: +0.170 canonical (graded FAILS; decision 12-08a NOT DECIDED (RED TEAM)), +0.090 alt PASSES.")
    P("kappa = 1/2 FITTED. Adopts nothing.")
    json.dump(RES, open(os.path.join(HERE, "lfx1_g10b.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "lfx1_g10b.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0 if ok else 2)


if __name__ == "__main__":
    main()
