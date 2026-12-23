#!/usr/bin/env python3
"""ETM1 step 2: known answers KA1 to KA5 and the ties, before the shift is read. ETM1_TMP=... nice -n 10 python3 -W ignore -B etm1_checks.py -> etm1_checks.out. No shift of the real galaxies is printed. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import etm1_core as E; from etm1_core import *
OUT = []; bad = []
def P(s=""): print(s, flush=True); OUT.append(s)
def verdict(n, ok): (bad.append(n) if not ok else None); return "PASS" if ok else "FAIL"
ls = np.log10(d["m_Sigma_Re"]); q1 = Q >= 1; L0 = d["m_Lum_tot_MGE"]
f = 10 ** (d["h2_log_Mt_rhalf"] - d["h2_log_ML_dyn"] - L0)[q1]; a = np.nanpercentile(f, [5, 50, 95]); P(f"KA1 share of the light inside the half-light sphere, 5/50/95 per cent: {a[0]:.3f} {a[1]:.3f} {a[2]:.3f}: {verdict('KA1', abs(a[1] - .5) < .01)}")
fd = lambda s: .086 + np.log10((s / 131.38) ** -1.0 * (.5 + .5 * (s / 131.38) ** 12.47) ** ((.07 + 1.0) / 12.47)); n = 0; t = []
for lo in np.arange(1.7, 2.3, .1): k = q1 & (ls >= lo) & (ls < lo + .1); m = np.nanmedian(d["h4_fdm_Re"][k]); c = float(fd(10 ** np.median(ls[k]))); n += abs(m - c) < .05; t.append(f"{lo + .05:.2f}: {m:.2f} ({c:.2f}, n {k.sum()})")
P("KA2 halo share inside R_e, median of the table (DynPop V's curve), per lg sigma: " + "; ".join(t) + f": {verdict('KA2', n >= 5)}")
k = (Q == 3) & RED & (d["m_nsa_sersic_n"] > 2.5) & (np.abs(d["h4_log_ML_stellar"] - d["h5_log_ML_stellar"]) < .05); y = np.log10(2) + d["h4_log_Ms_rhalf"] + LK - (d["m_W"] + .20); c, kk = line(np.c_[np.ones(NG), ls - 2.255], np.where(k, y, np.nan)); I = np.flatnonzero(kk); rng = np.random.default_rng(1); s = np.std([np.linalg.lstsq(np.c_[np.ones(len(j)), ls[j] - 2.255], y[j], rcond=None)[0] for j in (rng.choice(I, len(I)) for _ in range(300))], axis=0)
P(f"KA3 weighed stars over Salpeter (Wisconsin + 0.20), quality 3 early types, halo model, n {kk.sum()}: {c[0]:+.3f} +- {s[0]:.3f} at 180 km/s, slope {c[1]:+.3f} +- {s[1]:.3f}; DynPop V: -0.103 +- 0.006 and +0.445 +- 0.058: slope {verdict('KA3 slope', abs(c[1] - .445) < .15)}, value {verdict('KA3 value', abs(c[0] + .103) < .10)}")
k = q1 & RED & np.isfinite(d["m_Mr"]); ln = -.4 * (d["m_Mr"] + 5 * np.log10(.7) - 4.65)
for nm, Lx in (("as in the table (h, dust put right; no K-correction)", L0 + 2 * LK + .4 * 2.285 * np.nan_to_num(d["m_ebv"])), ("with the K-correction", LIGHT[1])):
    r = Lx - ln; v = [clip(r[k & (Z > a) & (Z <= b)])[0] for a, b in ((.02, .04), (.04, .07), (.07, .12), (.12, .15))]; c, kk = line(np.c_[np.ones(NG), Z - .06], np.where(k & (Z > .02) & (Z < .13), r, np.nan)); P(f"KA4 table's r light over NSA's, {nm}: z 0.02-0.04, -0.07, -0.12, -0.15: " + " ".join(f"{x:+.3f}" for x in v) + f"; from z 0.03 to 0.10 it changes by {c[1] * .07:+.3f} dex"); kl = c[1] * .07
P(f"   {verdict('KA4', abs(kl) < .02)}")
for foot in A0:                                   # planted galaxies: known stars, the law's own pull
    M = 10 ** 10.9; r = 5.; g = G * M * MS / 2 / (r * KPC) ** 2; gt = g / 2 + np.sqrt(g * g / 4 + A0[foot] * g); Mt = gt * (r * KPC) ** 2 / G / MS; b = Mt * gt / (gt + A0[foot]); P(f"KA5a [{foot}] planted stars returned over true {2 * b / M:.4f}, law's extra {np.log10(Mt / (M / 2)):+.3f} dex: {verdict('KA5a', abs(2 * b / M - 1) < .01)}")
rng = np.random.default_rng(3)
for t, nm in ((1, "early"), (0, "late")):
    ref = np.nanmean([scale("WG", t), scale("WK", t)], axis=0); y = ref + .15 + .1 * rng.standard_normal(NG); o = shift(y, t, q1 & (RED if t else ~RED)); P(f"KA5b planted +0.15 on the Wisconsin routes, {nm}: {o['WG']:+.3f} {o['WK']:+.3f}, mean {(o['WG'] + o['WK']) / 2:+.3f}: {verdict('KA5b', abs((o['WG'] + o['WK']) / 2 - .15) < .015)}")
for t, nm in ((1, "early"), (0, "late")):       # addendum A1: planted on each Wisconsin route apart
    for r in ("WG", "WK"): o = shift(scale(r, t) + .15 + .1 * rng.standard_normal(NG), t, q1 & (RED if t else ~RED)); P(f"KA5c (addendum A1) planted +0.15 on {r} alone, {nm}: {o[r]:+.3f}: {verdict('KA5c', abs(o[r] - .15) < .015)}")
P("\nthe ties: gate's scale less the catalogue at log mass 10.8 and z 0.06; slope in mass; change per 0.05 in z; scatter; galaxies")
for t, nm in ((1, "early"), (0, "late")):
    for r in ("WG", "WK", "DG", "DK"): c0, cb, n, s = tie(r, t); e = cb.std(0); P(f"  {nm:5s} {r}: {c0[0]:+.3f} +- {e[0]:.3f}; {c0[1]:+.3f}; {c0[2] * .05:+.3f} +- {e[2] * .05:.3f}; {s:.3f}; {n:,}")
    c0, cb, n, s = mlgate(t); P(f"  {nm:5s} L: the gate's own log mass per r light at 10.8 and z 0.06 (carried down from 0.1 to 0.3) {c0[0]:+.3f} +- {cb.std(0)[0]:.3f}; {c0[1]:+.3f}; {c0[2] * .05:+.3f}; {s:.3f}; {n:,}")
    k = q1 & (RED if t else ~RED); P(f"  {nm:5s} direct: MaNGA with GAMA {np.sum(k & np.isfinite(d['m_G']) & np.isfinite(d['m_W']))}, with KiDS {np.sum(k & np.isfinite(d['m_K']) & np.isfinite(d['m_W']))}")
P("\nthe gate's own lenses per bin (9.5-10.3, -10.6, -10.8, -11.0)")
for t, nm in ((1, "early"), (0, "late")): sh, mm, sp = LENS[t]; w = SHARE * sh * mm; ib = np.digitize(d["L_m"], EDG) - 1; P(f"  {nm:5s} share " + " ".join(f"{x:.2f}" for x in sh) + "; log mean mass " + " ".join(f"{np.log10(x):.2f}" for x in mm) + "; weight in S " + " ".join(f"{x:.2f}" for x in w / w.sum()) + "; central speed km/s " + " ".join(f"{10 ** x:.0f}" for x in sp) + "; with a speed " + " ".join(str(int(np.sum((d['L_t'] == t) & (ib == i) & np.isfinite(d['L_s'])))) for i in range(4)))
P("\nfailed: " + (", ".join(bad) or "none")); open(os.path.join(HERE, "etm1_checks.out"), "w").write("\n".join(OUT) + "\n")
