#!/usr/bin/env python3
"""LIP2 POST HOC red-team of the LCDM lines (DEPARTURES.md D2, committed alone first). Committed before its run.
None of this is a word of the lane; the frozen word stands. Every reading here was chosen after the graded run.

  nice -n 15 python3 -I -B lip2_posthoc.py      -> lip2_posthoc.out / lip2_posthoc.json

Executes lip2.py up to its mutation block (so the population, the stacks and the grading are the lane's own), then:
 (a) share of the stacked signal carried by lenses above log M* 11.0, 11.2, 11.4 (L3 and form B);
 (b) L3 and form B re-graded with the population capped at log M* < 11.5, 11.3, 11.0;
 (c) L3 with every stellar mass lowered by 0.1, 0.2, 0.3 dex before the halo is assigned;
 (d) veto-aware L3: P(M_h | M*) times exp(-f N_sat), N_sat = expected number of accreted subhaloes whose galaxy
     (same relation, 0.15 dex scatter) exceeds half the lens's stellar mass. Unevolved subhalo mass function, per
     ln(m_acc / M_0), in two published forms, read from the papers on 2026-12-20:
       G08  Giocoli, Tormen and van den Bosch (2008) eq. (2): 0.21 x^-0.8 exp(-6.283 x^3), x = m / (0.8 M_0)
       JB14 Jiang and van den Bosch (arXiv:1403.6827) eq. (A1), Table A1, all orders: 0.22 psi^-0.91 exp(-6 psi^3)
     f = 1: every accreted subhalo is a surviving companion that the survey sees (the most the veto can do in this
     model); f = 0.5: half. The host-contamination term is left as in L3.
 (e) the single NFW (mass and concentration free, not cut, no stars, z 0.19) closest to the data and to each LCDM
     stack under the data covariance, to state the gap as a mass. Li et al.'s own fit is printed beside.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing."""
import contextlib, io, json, math, os, sys, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, "lip2.py"); T0 = time.time(); OUT = []; RES = {}
def P(s=""): OUT.append(str(s)); print(s, flush=True)
src = open(LANE).read(); cut = src.index("# ---------------- mutations M1 and M2")
L = {"__file__": LANE, "__name__": "lip2_lib"}; _a = sys.argv; sys.argv = [LANE]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], LANE, "exec"), L)
sys.argv = _a
G = L["G"]; NS = L["NS"]; Rl = L["Rl"]; D1 = L["D1"]; C1 = L["C1"]; FOOTS = L["FOOTS"]; GR = L["GR"]; GIDX = L["GIDX"]; ALL = L["ALL"]
full = L["full"]; w_eq = L["w_eq"]; stack_L = L["stack_L"]; lmI = np.asarray(L["lm"], float)[L["I"]]; ZEFF = L["ZEFF"]
P(f"LIP2 POST HOC (D2). lane prefix executed: {len(lmI):,} lenses  [{time.time() - T0:.0f} s]. None of this is a word of the lane.")
def line(tag, r):
    P(f"  {tag}: " + " ".join(f"{g} {r['ABS'][g]['A']:.3f}+-{r['ABS'][g]['sigma']:.3f}" for g in GR) + f" | chi2 {r['ABS_chi2']:.1f}/{len(ALL)} | shape chi2 {r['SHAPE_chi2']:.1f}/9 -> {r['word'].split(' ON ')[0]}")
def keep(r): return dict(A={g: r["ABS"][g]["A"] for g in GR}, sigma={g: r["ABS"][g]["sigma"] for g in GR}, chi2_abs=r["ABS_chi2"], chi2_shape=r["SHAPE_chi2"], word=r["word"])
def gmean(v, g): return float(np.mean(v[GIDX[g]]))

# ---------------- reference stacks
S3 = stack_L("L3", w_eq); R3 = full(S3["model"], D1, C1); SB = {f: G["stack"](f, "c", w_eq) for f in FOOTS}; RB = {f: full(SB[f], D1, C1) for f in FOOTS}
P(f"\nreference (as graded)  [{time.time() - T0:.0f} s]"); line("L3            ", R3)
for f in FOOTS: line(f"form B {f:9s}", RB[f])
RES["reference"] = dict(L3=keep(R3), formB={f: keep(RB[f]) for f in FOOTS}, L3_log_mean_Mh=S3["log_mean_Mh"])
q = np.percentile(lmI, [5, 25, 50, 75, 95, 99]); P("catalogue log M* of the lenses, percentiles 5/25/50/75/95/99: " + " ".join(f"{x:.2f}" for x in q)); RES["logMstar_percentiles"] = q.tolist()

# ---------------- (a) who carries the stack
P("\n(a) share of the stacked model signal carried by lenses above a stellar mass (share of lenses in brackets)"); RES["a_shares"] = {}
for t in (11.0, 11.2, 11.4):
    m = lmI >= t; fN = float(m.mean()); w = m.astype(float); s3 = stack_L("L3", w)["model"]
    row = dict(frac_lenses=fN, L3={g: fN * gmean(s3, g) / gmean(S3["model"], g) for g in ("G200", "G1M")})
    for f in FOOTS:
        sb = G["stack"](f, "c", w); row[f] = {g: fN * gmean(sb, g) / gmean(SB[f], g) for g in ("G200", "G1M")}
    RES["a_shares"][str(t)] = row
    P(f"  log M* >= {t} [{fN:.3f}]: L3 {row['L3']['G200']:.2f} at 0.15-0.25 Mpc, {row['L3']['G1M']:.2f} at 0.5-1.1 Mpc; form B "
      + " / ".join(f"{row[f]['G200']:.2f}, {row[f]['G1M']:.2f}" for f in FOOTS))

# ---------------- (b) capped population, both models
P(f"\n(b) population capped in stellar mass, both models re-graded on Li's profile  [{time.time() - T0:.0f} s]"); RES["b_caps"] = {}
for cap in (11.5, 11.3, 11.0):
    m = lmI < cap; w = m.astype(float); r3 = full(stack_L("L3", w)["model"], D1, C1); row = dict(frac_removed=float(1 - m.mean()), L3=keep(r3))
    P(f"  cap log M* < {cap} (removes {1 - m.mean():.4f} of the lenses)"); line("  L3            ", r3)
    for f in FOOTS:
        rb = full(G["stack"](f, "c", w), D1, C1); row[f] = keep(rb); row[f]["dchi2_abs"] = r3["ABS_chi2"] - rb["ABS_chi2"]; line(f"  form B {f:9s}", rb)
    RES["b_caps"][str(cap)] = row

# ---------------- (c) stellar-mass scale
P(f"\n(c) L3 with every stellar mass lowered before the halo is assigned  [{time.time() - T0:.0f} s]"); RES["c_shift"] = {}; mst0 = L["mst_of"]
for s in (0.1, 0.2, 0.3):
    L["mst_of"] = (lambda lg, s=s: NS["mstar_of_mgal"](10 ** lg) * 10 ** (-s)); L["_PROF"].clear(); L["_TWOH"].clear()
    S = stack_L("L3", w_eq); r = full(S["model"], D1, C1); RES["c_shift"][str(s)] = dict(keep(r), log_mean_Mh=S["log_mean_Mh"])
    line(f"shift -{s} dex (log mean M_h {S['log_mean_Mh']:.2f})", r)
L["mst_of"] = mst0; L["_PROF"].clear(); L["_TWOH"].clear()

# ---------------- (d) veto-aware
XS = np.geomspace(1e-5, 1.0, 500); LNX = np.log(XS)
SHMF = {"G08": 0.21 * (XS / 0.8) ** (-0.8) * np.exp(-6.283 * (XS / 0.8) ** 3), "JB14": 0.22 * XS ** (-0.91) * np.exp(-6.0 * XS ** 3)}
def nsat(Mh, Mst_cen, z, form):
    lms = np.log10(NS["mstar_of_mh"](np.log10(Mh[:, None] * XS[None, :]), z))
    return np.trapz(SHMF[form][None, :] * ndtr((lms - math.log10(0.5 * Mst_cen)) / 0.15), LNX, axis=1)
mix0 = L["halo_mix"]; VETO = dict(f=0.0, form="G08")
def mix_veto(Mst, z, scat, grid=None):
    Mh, w = mix0(Mst, z, scat, grid)
    if VETO["f"] > 0 and scat > 0:
        w = w * np.exp(-VETO["f"] * nsat(Mh, Mst, z, VETO["form"])); w = w / w.sum()
    return Mh, w
def kept_fraction(form, f):
    """Stack-mean probability that a lens passes the veto in this model (companions inside its own halo only)."""
    pair = np.c_[np.round(L["LGB"][False], 2), L["zb"]]; u, inv = np.unique(pair, axis=0, return_inverse=True); W = np.bincount(inv.ravel()) / len(lmI); tot = 0.0
    for k in range(len(u)):
        Mst = mst0(float(u[k, 0])); Mh, w = mix0(Mst, float(u[k, 1]), 0.15); tot += W[k] * float(np.sum(w * np.exp(-f * nsat(Mh, Mst, float(u[k, 1]), form))))
    return tot
P(f"\n(d) veto-aware L3: P(M_h | M*) x exp(-f N_sat)  [{time.time() - T0:.0f} s]"); RES["d_veto"] = {}
for form in ("G08", "JB14"):
    P(f"  N_sat above half the lens's stellar mass, lens log M* 10.8 / 11.3 at z 0.2, {form}: " + "; ".join(
        f"log M_h {lh}: {nsat(np.array([10.0 ** lh]), 10 ** 10.8, 0.2, form)[0]:.2f} / {nsat(np.array([10.0 ** lh]), 10 ** 11.3, 0.2, form)[0]:.2f}" for lh in (12.5, 13.0, 13.5, 14.0, 14.5)))
L["halo_mix"] = mix_veto
for form, f in (("G08", 1.0), ("G08", 0.5), ("JB14", 1.0), ("JB14", 0.5)):
    VETO.update(f=f, form=form); L["_PROF"].clear(); L["_TWOH"].clear()
    S = stack_L("L3", w_eq); r = full(S["model"], D1, C1); kf = kept_fraction(form, f)
    row = dict(keep(r), log_mean_Mh=S["log_mean_Mh"], model_kept_fraction=kf, dchi2_abs={ft: r["ABS_chi2"] - RB[ft]["ABS_chi2"] for ft in FOOTS})
    RES["d_veto"][f"{form}_f{f}"] = row
    line(f"{form} f = {f} (log mean M_h {S['log_mean_Mh']:.2f}; model's own kept fraction {kf:.2f})", r)
    P("      Dchi2 (this line - form B) on D-ABS: " + " / ".join(f"{row['dchi2_abs'][ft]:+.1f}" for ft in FOOTS))
VETO.update(f=0.0); L["halo_mix"] = mix0; L["_PROF"].clear(); L["_TWOH"].clear()
P(f"  for scale: the catalogue veto kept {len(lmI):,} of 573,706 candidates = {len(lmI) / 573706:.2f} (it also removes lenses for companions in other haloes and for incomplete spectroscopy)")

# ---------------- (e) the gap as a mass
Ci = np.linalg.inv(C1[np.ix_(ALL, ALL)]); mn = lambda y: np.log1p(y) - y / (1 + y)
def nfw_esd(lM, lc):
    M = 10 ** lM; c = 10 ** lc; R2 = (3 * M / (4 * math.pi * 200 * NS["rhoc"](ZEFF))) ** (1 / 3); rs = R2 / c
    return L["esd_of"](lambda r: M * mn(np.asarray(r, float) / rs) / mn(c), Rl)
def fit(vec):
    fun = lambda p: (lambda d: float(d @ Ci @ d))((vec - nfw_esd(p[0], p[1]))[ALL])
    best = min((minimize(fun, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=600)) for x0 in ((12.5, 0.7), (13.2, 0.5))), key=lambda o: o.fun)
    return dict(log10_M200c=float(best.x[0]), c=float(10 ** best.x[1]), distance=float(best.fun))
P(f"\n(e) single NFW closest to each profile (mass and concentration free; data covariance; 15 bins)  [{time.time() - T0:.0f} s]"); RES["e_nfw"] = {}
vecs = {"Li's data (clean1)": D1, "L3 stack": S3["model"], "L1 stack": stack_L("L1", w_eq)["model"], "form B canonical stack": SB["canonical"]}
for k, v in vecs.items():
    RES["e_nfw"][k] = fit(v); P(f"  {k:24s} log M200c {RES['e_nfw'][k]['log10_M200c']:.2f}, c {RES['e_nfw'][k]['c']:.1f}  (distance {RES['e_nfw'][k]['distance']:.1f})")
P("  Li et al.'s own fit to clean1: log M200c 12.50, c 4.8 (inner bins); 12.53, c 4.0 (all bins)")
P(f"  the record's inverted relation at the median lens (log M* 10.80, z 0.19): log M_h {NS['mh_of_mstar'](10 ** 10.80, 0.19):.2f}")
P(f"done [{time.time() - T0:.0f} s]. POST HOC; the frozen word stands. Adopts nothing.")
RES["seconds"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(HERE, "lip2_posthoc.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "lip2_posthoc.out"), "w").write("\n".join(OUT) + "\n")
