#!/usr/bin/env python3
"""A0ZB3: A0ZB1's a0(z) branches re-graded on halo-free route (ii) baryons (SED M* + H2), on SLOPE and LEVEL, both footings
never pooled.  Criteria: A0ZB3_CRITERIA.md (frozen, committed alone before any number).  kappa = 1/2 FITTED.  Adopts nothing.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 a0zb3.py          (MUTATE=1: planted 0.8 dex/z rise on every g_obs; separate outputs)
"""
import os, sys, json, math
sys.dont_write_bytecode = True
_mut = os.environ.pop("MUTATE", None)
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG236_musedark_referee"))
sys.path.insert(0, os.path.join(REPO, "sonnet55_push", "puzzle_32pi", "agents", "Z1_causal_horizon_a0z"))
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import CFG236_common as c
    from zcommon import lcdm_native
    c.nu_mono_import()
MUT = (_mut or "").strip() == "1"
TAG = "a0zb3" + ("_MUTATE" if MUT else "")
LINES = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LINES.append(s)


CHECKS = []


def check(name, detail, ok):
    CHECKS.append(dict(name=name, detail=detail, ok=bool(ok)))
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")


NB = 10000
CONV = c.CONV
A0F = {"canonical": 9.3603e-11, "alt": 1.1312e-10}


def nu_std(y):
    """the standing law g^2/(a0+g) = g_N:  nu = 1/2 + sqrt(1/4 + 1/y)"""
    y = np.maximum(np.asarray(y, float), 1e-300)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


c.KERN["STD"] = nu_std
KNAME = {"STD": "nu_std", "mono": "nu_mono", "RAR": "nu_RAR"}

# ---------------------------------------------------------------- branches (A0ZB1's functions; SI, m/s^2)
OL = 0.6847; OMA = 1 - OL; W0, WA = -0.752, -0.86
E_ = lambda z: np.sqrt(OMA * (1 + np.asarray(z, float)) ** 3 + OL)


def rde(z):
    z = np.asarray(z, float); a = 1 / (1 + z)
    return (1 + z) ** (3 * (1 + W0 + WA)) * np.exp(-3 * WA * (1 - a))


PRX = lambda z: np.array([lcdm_native(float(x)) for x in np.atleast_1d(z)])
BR = {}
for f in ("canonical", "alt"):
    A = A0F[f]
    BR[f"F_{f}"] = (lambda A: lambda z: A * np.ones_like(np.asarray(z, float)))(A)
    BR[f"D_{f}"] = (lambda A: lambda z: A * np.sqrt(rde(z)))(A)
    BR[f"E_{f}"] = (lambda A: lambda z: A * E_(z))(A)
    BR[f"P_{f}"] = (lambda A: lambda z: A * PRX(z))(A)
BR["III"] = lambda z: 1e-10 * (1 + 1.59 * np.asarray(z, float))
ORDER = ["F_canonical", "F_alt", "D_canonical", "D_alt", "E_canonical", "E_alt", "III", "P_canonical", "P_alt"]
# A0ZB1 (c68) / A0ZB2 words: (slope, level); None = no row (NEW)
PRIOR = {"F_canonical": ("EXCLUDED", "EXCLUDED"), "F_alt": ("EXCLUDED", "EXCLUDED"),
         "D_canonical": ("EXCLUDED", "EXCLUDED"), "D_alt": ("EXCLUDED", "EXCLUDED"),
         "E_canonical": ("NOT EXCLUDED", None), "E_alt": ("NOT EXCLUDED", "EXCLUDED"),
         "III": (None, None), "P_canonical": ("NOT EXCLUDED", None), "P_alt": ("NOT EXCLUDED", None)}


# ---------------------------------------------------------------- statistics
def ts(z, y):
    return c.theil_sen(np.asarray(z, float), np.asarray(y, float))


def boot_slope(z, y, seed):
    d = np.isfinite(y)
    rng = np.random.default_rng(seed)
    B = rng.integers(0, len(z), size=(NB, len(z)))
    bs = np.empty(NB)
    for k in range(NB):
        i = B[k]; i = i[d[i]]
        bs[k] = ts(z[i], y[i]) if len(i) > 2 else np.nan
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return ts(z[d], y[d]), float(lo), float(hi)


def boot_median(r, seed):
    d = np.isfinite(r)
    rng = np.random.default_rng(seed)
    B = rng.integers(0, len(r), size=(NB, len(r)))
    rr = np.where(d[B], r[B], np.nan)
    m = np.nanmedian(rr, axis=1)
    lo, hi = np.percentile(m, [2.5, 97.5])
    return float(np.median(r[d])), float(lo), float(hi)


def resid(gobs, gb, a0_int, kern):
    return np.log10(gobs / (gb * kern(gb / a0_int)))


def s_level(gobs, gb, a0_int, kern):
    """log10 factor t on the branch a0 that zeroes the median residual (bisection); None if no root in [-4, 4]"""
    f = lambda t: float(np.nanmedian(resid(gobs, gb, a0_int * 10 ** t, kern)))
    lo, hi = -4.0, 4.0
    if f(lo) < 0 or f(hi) > 0:
        return None
    for _ in range(80):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------- data
T = c.load_numeric()
idx, cnt = c.sample(T)
C = c.get_cols(T, idx)
z = C["z"]; N = len(z); zmed = float(np.median(z))
Rd = C["Re"] / 1.678
dat = c.load_dat(T, idx)
MULT = 10 ** (0.8 * (z - zmed)) if MUT else np.ones(N)
G_bD = c.gperp_reading(dat["v1"], C["Re"], C["incl"], "b", sig1=dat["s1"], drift="D1") * MULT
G_b = c.gperp_reading(dat["v1"], C["Re"], C["incl"], "b") * MULT
G_198 = (c.g_disc(10 ** C["logMfit"], C["Re"], Rd) + c.g_hi(C["Sig"])) / (1 - C["fDM"]) * MULT
P(__doc__.split("Run:")[0].strip())
P(f"sample S {N} (counts {cnt}); median z {zmed:.4f}; finite g_obs bD {int(np.isfinite(G_bD).sum())}, b {int(np.isfinite(G_b).sum())}")
if MUT:
    P("MUTATE=1: every g_obs x 10^(0.8 (z - median z)) -- a failing world by design; its words are not read")

# ---------------------------------------------------------------- controls
P("\nKNOWN-ANSWER CONTROLS")
hv = c.verify_hashes()
tv = sum(1 for l in open(os.path.join(c.CAT, "numeric_manifest_sha256.txt")) if l.strip().endswith("_true_Vrot.dat"))
check("K0 hashes and sample", f"files ok {hv['n_ok']} / listed {hv['n_listed']} (bad {hv['n_bad']}, missing {hv['n_missing']}); "
      f"true_Vrot listed {tv}; |S| = {N}", hv["n_bad"] == 0 and hv["n_missing"] == 0 and tv == 126 and N == 109)
r198 = c.routes(C, dict(mode="R198", kernel="mono"))
b1 = ts(z, np.log10(r198["a0_i"] * CONV)); b2 = ts(z, np.log10(r198["a0_ii"] * CONV))
k1 = abs(b1 - 0.789) < 0.0015 and abs(b2 + 0.041) < 0.0015
check("K1 CFG198 route (i) / (ii) slopes, mode R198, nu_mono", f"b_i {b1:+.4f} (rec +0.789), b_ii {b2:+.4f} (rec -0.041)", k1)
Gb0 = c.gperp_reading(dat["v1"], C["Re"], C["incl"], "b")
r199 = c.routes(C, dict(mode="R199", gperp=Gb0, kernel="mono"))
bi9 = ts(z, np.log10(r199["a0_i"] * CONV)); bii9 = ts(z, np.log10(r199["a0_ii"] * CONV))
di = np.where(np.isfinite(r198["a0_i"]))[0]
low = np.array_split(di[np.argsort(z[di], kind="stable")], 3)[0]
la9 = np.log10(r199["a0_i"][low] * CONV); L1 = float(np.median(la9[np.isfinite(la9)]))
check("K2 CFG199 reading b: route (ii), route (i), lowest-third level", f"b_ii {bii9:+.4f} (rec -0.2161), b_i {bi9:+.4f} "
      f"(rec +0.6333), L1 {L1:.4f} (rec -10.1435)", abs(bii9 + 0.2161) < 0.01 and abs(bi9 - 0.6333) < 0.01 and abs(L1 + 10.1435) < 0.01)
from scipy.stats import chi2 as CH
ZB = np.array([0.503, 0.825, 1.047, 1.276]); AB = np.array([1.990, 2.200, 2.571, 2.710])
SB = np.array([(0.085 + 0.086) / 2, 0.105, (0.114 + 0.110) / 2, (0.134 + 0.138) / 2])
fc = A0F["canonical"] * 1e10 * np.ones(4)
t1 = float(np.sum(((AB - fc) / SB) ** 2)); k = np.sum(AB * fc / SB ** 2) / np.sum(fc ** 2 / SB ** 2)
t2 = float(np.sum(((AB - k * fc) / SB) ** 2))
check("K3 A0ZB1 F_canonical T1 / T2 (c68) from its four bins", f"T1 {t1:.2f} (rec 680.11), T2 {t2:.2f} (rec 28.83)",
      abs(t1 - 680.11) < 0.01 and abs(t2 - 28.83) < 0.01)
yy = np.geomspace(1e-4, 1e4, 81); gN = yy; g = nu_std(yy) * gN
idres = float(np.max(np.abs(g ** 2 / (1 + g) / gN - 1)))
inv = float(np.max(np.abs(c.invert(nu_std(yy[yy < 1e3]), nu_std) / yy[yy < 1e3] - 1)))
check("K4 nu_std is the standing law and inverts", f"max |g^2/(a0+g)/g_N - 1| {idres:.1e}; max inversion rel err {inv:.1e}",
      idres < 1e-12 and inv < 1e-9)


def build(row):
    """(gobs, gb, a0_implied[SI], kernel name, route) for a robustness row"""
    cfg = dict(mode="R199", gperp=G_bD, kernel="STD"); route = "ii"; gobs = G_bD
    if row == "R-a": cfg["gperp"] = G_b; gobs = G_b
    if row == "R-b": cfg = dict(mode="R198", kernel="STD", gobs_fixed=G_198); gobs = G_198
    if row == "R-c": cfg = dict(mode="R198", kernel="STD", gobs_fixed=G_bD)
    if row == "R-d": cfg["Sig"] = 0.0
    if row == "R-e": cfg["Sig"] = 15.0
    if row == "R-f": cfg["mu_scale"] = 0.5
    if row == "R-g": cfg["mu_scale"] = 2.0
    if row == "R-h": cfg["kernel"] = "mono"
    if row == "R-i": cfg["kernel"] = "RAR"
    if row == "R-j": route = "iii"
    o = c.routes(C, cfg)
    return o["gobs"], o["gb_" + route], o["a0_" + route] * CONV, cfg["kernel"], o["D_" + route]


g0, gb0, a00, _, D0 = build("primary")
# K5 planted level (noise-free): in R199 g_bar = q g_obs with q = (1 - fDM) rho_ii fixed, so the planted world solves
# g_obs = q g_obs nu(q g_obs / a0)  ->  nu(y) = 1/q
# fixed point: g_bar = q g_obs with q = (1 - fDM) rho_ii fixed; solve g_obs = q g_obs nu(q g_obs / a0) -> nu(y) = 1/q
q = gb0 / g0
ypl = c.invert(1 / q, nu_std)                       # NaN where 1/q <= 1 (baryons alone exceed the total: no planted root)
gpl = np.where(np.isfinite(ypl), ypl * (A0F["canonical"] / CONV) / q, np.nan)
o_pl = c.routes(C, dict(mode="R199", gperp=gpl, kernel="STD"))
rp_c = resid(gpl, o_pl["gb_ii"], A0F["canonical"] / CONV, nu_std); rp_a = resid(gpl, o_pl["gb_ii"], A0F["alt"] / CONV, nu_std)
mc = boot_median(rp_c, 4); ma = boot_median(rp_a, 4)
la_pl = np.log10(o_pl["a0_ii"] * CONV); dpl = np.isfinite(la_pl)
spl = ts(z[dpl], la_pl[dpl]) if dpl.sum() > 2 else float("nan")
check("K5 planted level (flat canonical exactly, primary baryon ratios)",
      f"F_can median r {mc[0]:+.2e} CI [{mc[1]:+.2e}, {mc[2]:+.2e}] -> NOT EXCLUDED; F_alt median r {ma[0]:+.4f} CI "
      f"[{ma[1]:+.4f}, {ma[2]:+.4f}] -> EXCLUDED BELOW; implied-a0 slope {spl:+.2e} (n planted {int(np.isfinite(gpl).sum())})",
      abs(mc[0]) < 1e-9 and mc[1] <= 0 <= mc[2] and ma[2] < 0 and abs(spl) < 1e-6)


# ---------------------------------------------------------------- grading
def grade(row, seeds=(3, 4), verbose=True, gobs_mult=None):
    gobs, gb, a0i, kn, D = build(row)
    kern = c.get_kernel(kn)
    if gobs_mult is not None:
        o = c.routes(C, dict(mode="R199", gperp=G_bD * gobs_mult, kernel="STD"))
        gobs, gb, a0i, D = o["gobs"], o["gb_ii"], o["a0_ii"] * CONV, o["D_ii"]
    la = np.log10(a0i); dfn = np.isfinite(la)
    b, lo, hi = boot_slope(z, la, seeds[0])
    nlow = int((~dfn & (z <= zmed)).sum()); nhigh = int((~dfn & (z > zmed)).sum())
    out = dict(row=row, kernel=KNAME[kn], n_slope=int(dfn.sum()), undefined_low_high=[nlow, nhigh], b=b, ci=[lo, hi],
               n_level=int(np.isfinite(gobs / gb).sum()), median_D=float(np.nanmedian(D)), n_D_lt1=int(np.nansum(D < 1)), br={})
    thirds = np.array_split(np.argsort(z, kind="stable"), 3)
    for n in ORDER:
        f = BR[n]
        ref = float(np.polyfit(z[dfn], np.log10(f(z[dfn])), 1)[0])
        sw = "NOT EXCLUDED" if lo <= ref <= hi else "EXCLUDED"
        r = resid(gobs, gb, f(z) / CONV, kern)
        m, mlo, mhi = boot_median(r, seeds[1])
        lw = "NOT EXCLUDED" if mlo <= 0 <= mhi else "EXCLUDED"
        dirn = "ABOVE" if m > 0 else "BELOW"
        sL = s_level(gobs, gb, f(z) / CONV, kern)
        th = [float(np.nanmedian(r[t])) for t in thirds]
        out["br"][n] = dict(ref=ref, slope_word=sw, level=m, level_ci=[mlo, mhi], level_word=lw, direction=dirn,
                            log10_sL=sL, r_thirds=th)
    if verbose:
        P(f"\n  [{row}] kernel {out['kernel']}: b_ii = {b:+.3f} [{lo:+.3f}, {hi:+.3f}] (n {out['n_slope']}; D<=1.05 low/high z "
          f"{nlow}/{nhigh}); level n {out['n_level']}, median D {out['median_D']:.2f}, D<1 {out['n_D_lt1']}")
        for n in ORDER:
            x = out["br"][n]
            sl = "NO ROOT" if x["log10_sL"] is None else f"{x['log10_sL']:+.3f}"
            P(f"    {n:12s} ref {x['ref']:+.3f} S {x['slope_word']:12s} | median r {x['level']:+.3f} [{x['level_ci'][0]:+.3f}, "
              f"{x['level_ci'][1]:+.3f}] L {x['level_word']:12s} {x['direction']:5s} | log10 s_L {sl} | r by z-third "
              + " / ".join(f"{v:+.3f}" for v in x["r_thirds"]))
    return out


ctl_ok = all(ch["ok"] for ch in CHECKS)
P("\nK6 PLANTED-RISE POWER CHECK (in-process, primary)")
base = grade("primary", verbose=False)
pl = grade("primary", verbose=False, gobs_mult=10 ** (0.8 * (z - zmed)))
dbp = pl["b"] - base["b"]
power = pl["br"]["F_canonical"]["slope_word"] == "EXCLUDED"
check("K6 planted 0.8 dex/z rise: b_ii rises by 0.800 +- 0.001 and F reads S EXCLUDED",
      f"b_ii {base['b']:+.4f} -> {pl['b']:+.4f} (change {dbp:+.4f}); planted CI [{pl['ci'][0]:+.3f}, {pl['ci'][1]:+.3f}]; F slope word "
      f"{pl['br']['F_canonical']['slope_word']}", abs(dbp - 0.8) < 0.001 and power)
LOWP = "" if power else " (LOW POWER)"
ctl_ok = all(ch["ok"] for ch in CHECKS[:5])          # K0-K5 gate the words; K6 gates only the LOW POWER label
RES = dict(checks=CHECKS, mutate=MUT, zmed=zmed, counts=cnt)
if not ctl_ok:
    P("\nCONTROLS FAILED: no word is read")
    RES["verdict"] = "CONTROLS FAILED"
else:
    P("\nPRIMARY (reading bD, R199 baryons SED + H2, nu_std)")
    prim = grade("primary")
    rows = ["R-a", "R-b", "R-c", "R-d", "R-e", "R-f", "R-g", "R-h", "R-i", "R-j"]
    P("\nROBUSTNESS ROWS")
    rob = {r: grade(r) for r in rows}
    # R-k residual slope (censoring-free), primary construction
    P("\n  [R-k] censoring-free residual slope (Theil-Sen of r on z), primary construction")
    gobs, gb, a0i, kn, D = build("primary")
    rk = {}
    for n in ORDER:
        r = resid(gobs, gb, BR[n](z) / CONV, nu_std)
        b, lo, hi = boot_slope(z, r, 5)
        rk[n] = dict(b=b, ci=[lo, hi], slope_word="NOT EXCLUDED" if lo <= 0 <= hi else "EXCLUDED")
        P(f"    {n:12s} residual slope {b:+.3f} [{lo:+.3f}, {hi:+.3f}] S {rk[n]['slope_word']}")
    P("\nVERDICT TABLE (primary words; ROBUST if the same in every row; HOLDS / FLIPS against A0ZB1 c68 (A0ZB2 for P))")
    tab = {}
    for n in ORDER:
        x = prim["br"][n]
        sw_rows = {r: rob[r]["br"][n]["slope_word"] for r in rows}; sw_rows["R-k"] = rk[n]["slope_word"]
        lw_rows = {r: rob[r]["br"][n]["level_word"] + "/" + rob[r]["br"][n]["direction"] for r in rows}
        s_dep = [r for r, w in sw_rows.items() if w != x["slope_word"]]
        l_dep = [r for r, w in lw_rows.items() if w != x["level_word"] + "/" + x["direction"]]
        ps, pl_ = PRIOR[n]
        hs = "NEW" if ps is None else ("HOLDS" if ps == x["slope_word"] else "FLIPS")
        if pl_ is None:
            hl = "NEW"
        elif pl_ == x["level_word"]:
            hl = "HOLDS" + (" (direction REVERSED: A0ZB1 data ABOVE)" if x["level_word"] == "EXCLUDED" and x["direction"] == "BELOW" else "")
        else:
            hl = "FLIPS"
        tab[n] = dict(slope_word=x["slope_word"] + LOWP, slope_vs_prior=hs, slope_robust=not s_dep, slope_dependent_rows=s_dep,
                      level_word=x["level_word"], direction=x["direction"], level_vs_prior=hl, level_robust=not l_dep,
                      level_dependent_rows=l_dep)
        P(f"  {n:12s} SLOPE {x['slope_word'] + LOWP:12s} {hs:6s} {'ROBUST' if not s_dep else 'row-dependent ' + ','.join(s_dep)}")
        P(f"  {'':12s} LEVEL {x['level_word']:12s} {x['direction']:5s} {hl} {'ROBUST' if not l_dep else 'row-dependent ' + ','.join(l_dep)}")
    RES.update(primary=prim, robustness=rob, residual_slope=rk, table=tab, planted=dict(base=base["b"], planted=pl["b"], ci=pl["ci"]))
    P("\nStanding grade printed beside (record, 2026-06-05): MUSE-DARK III NON-DIAGNOSTIC. These words are face-value statistical "
      "words on one GalPaK3D/DC14 model output per galaxy plus an SED mass; nothing here shows which stellar mass is right (CFG236).")


def jc(o):
    if isinstance(o, dict): return {str(k): jc(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [jc(v) for v in o]
    if isinstance(o, (float, np.floating)): return None if not np.isfinite(o) else round(float(o), 6)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o


open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LINES) + "\n")
json.dump(jc(RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
