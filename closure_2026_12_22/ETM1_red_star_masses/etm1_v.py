#!/usr/bin/env python3
"""ETM1 route V, step 2 (ADDENDUM_A1.md): the gate's own early lenses weighed by central speed and size, calibrated on MaNGA's weighed stars; shift against their own published KiDS mass. ETM1_TMP=... nice -n 10 python3 -W ignore -B etm1_v.py check | real | SABOTAGE -> etm1_v_check.out, etm1_v.out / .json, etm1_v_SABOTAGE.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; import etm1_core as E; from etm1_core import *
MODE = sys.argv[1]; E.BIAS = -.2 if MODE == "SABOTAGE" else 0.; v = dict(np.load(os.path.join(TMP, "vprep.npz"))); OUT = []; NB = 200
def P(s=""): print(s, flush=True); OUT.append(s)
CASES = [("law", "canonical"), ("law", "alt"), ("halo", "-"), ("none", "-")]; NAME = {"law": "the law's extra taken off", "halo": "ordinary halo model (rival)", "none": "no extra pull at all"}
lR = np.log10(d["m_Re_arcsec_MGE"] / 206265 * d["m_DA"] * 1e3 * K7); lRa = np.log10(d["m_Re_arcsec_MGE"]); wts = LENS[1]; WT = SHARE * wts[0] * wts[1]
def debl(f, psf): return .5 * np.log10(np.maximum(f ** 2 - psf ** 2, .05 ** 2))
def sizeconst(psf=.4, small=False):
    x = lRa - debl(v["m_fr"], psf); k = np.isfinite(x) & (Q >= 0) & RED & (d["m_Re_arcsec_MGE"] < (4 if small else 99)); return clip(x[k], n=3.) + (float(np.std(x[k]) / np.sqrt(k.sum())), float(1.4826 * np.median(np.abs(x[k] - np.median(x[k])))))
def lens_logR(c, psf=.4): z = v["z"]; return debl(v["fr"], psf) + c + np.log10(DLk(z) / (1 + z) ** 2 * 1e3 / 206265)
from astropy.cosmology import FlatLambdaCDM; zz = np.linspace(1e-3, .5, 3000); _D = FlatLambdaCDM(H0=70, Om0=.3).luminosity_distance(zz).value; DLk = lambda z: np.interp(z, zz, _D)
def design(ls, lr): return np.c_[np.ones(len(ls)), ls - 2.2, lr - .7]
def calib(y, sel, idx=None, forced=False):
    i = np.arange(NG) if idx is None else idx; i = i[sel[i] & np.isfinite(y[i]) & np.isfinite(d["m_lsig"][i]) & np.isfinite(lR[i]) & (y[i] > 10.2) & (y[i] < 12.)]; A = design(d["m_lsig"][i], lR[i])
    if forced: x, _ = clip(y[i] - 2 * A[:, 1] - A[:, 2]); return np.array([x, 2., 1.]), i
    return line(A, y[i])[0], i
def shiftV(cf, lr, k, mass=None, linear=False, idx=None, wt=WT):
    m = v["cor"] if mass is None else mass; i = np.flatnonzero(k & np.isfinite(v["ls"]) & np.isfinite(lr)); i = i if idx is None else i[idx % len(i)] if len(i) else i; q = design(v["ls"][i], lr[i]) @ cf - m[i]; b = np.digitize(m[i], EDG) - 1; o, n = [], []
    for j in range(4):
        x, c = clip(q[b == j]); x = float(np.log10(np.mean(10 ** q[b == j][np.abs(q[b == j] - x) < .6]))) if linear and c else x; o.append(x); n.append(c)
    o, n = np.array(o), np.array(n); g = np.isfinite(o) & (n >= 15); return float(np.sum((wt * o)[g]) / wt[g].sum()), o, n
c0 = sizeconst(); EARLY = v["ur"] > 2.; LONE = v["iso"]; GOOD = (np.abs(v["zp"] - v["z"]) < .05)
def word(S, e): return "NOT DECIDED" if e > .05 else "TOO SMALL" if S - .15 > 2 * e else "TOO LARGE" if .15 - S > 2 * e else "SUPPORTED" if S > 2 * e else "NOT DECIDED"
if MODE == "check":
    for p in (.3, .4, .5): a, b = sizeconst(p), sizeconst(p, True); P(f"size scale, PSF {p}: MaNGA's half-light radius over KiDS's {10 ** a[0]:.3f} (n {a[1]}, scatter {a[3]:.3f} dex); from galaxies under 4 arcsec {10 ** b[0]:.3f} (n {b[1]})")
    ok = True
    for case, foot in CASES:
        y = stars(case, foot); cf, i = calib(y, (Q >= 1) & RED); res = y[i] - design(d["m_lsig"][i], lR[i]) @ cf; P(f"calibration [{foot}] {NAME[case]}: log Y = {cf[0]:.3f} + {cf[1]:.2f} (log s - 2.2) + {cf[2]:.2f} (log R - 0.7); n {len(i)}, scatter {1.4826 * np.median(np.abs(res)):.3f}; residual by redshift below 0.05 {np.median(res[Z[i] < .05]):+.3f}, above 0.09 {np.median(res[Z[i] > .09]):+.3f}")
        lr2 = debl(v["m_fr"], .4) + c0[0] + np.log10(d["m_DA"] * 1e3 * K7 / 206265); k = (Q >= 1) & RED & np.isfinite(lr2) & np.isfinite(d["m_lsig"]) & np.isfinite(y); q = (design(d["m_lsig"], lr2) @ cf - y)[k]; m, n = clip(q); ok &= abs(m) < .03; P(f"   check 6: MaNGA's galaxies in KiDS by route V less their own weighing: {m:+.3f} +- {np.std(q) / np.sqrt(n):.3f} (n {n}): {'PASS' if abs(m) < .03 else 'FAIL'}")
    k = LONE & EARLY & GOOD; lr = lens_logR(c0[0]); y = stars("law", "canonical"); cf, _ = calib(y, (Q >= 1) & RED); s0 = v["ls"].copy(); v["ls"] = 2.2 + (v["cor"] + .15 - cf[0] - cf[2] * (lr - .7)) / cf[1]; S, o, n = shiftV(cf, lr, k); v["ls"] = s0; P(f"planted: speeds from the published mass + 0.15 give {S:+.4f}: {'PASS' if abs(S - .15) < .01 else 'FAIL'}"); ok &= abs(S - .15) < .01
    b = np.digitize(v["cor"], EDG) - 1; P("lenses per bin: " + " ".join(str(int(np.sum(k & (b == j) & np.isfinite(s0) & np.isfinite(lr)))) for j in range(4)) + f"; median redshift {np.median(v['z'][k]):.3f} (16 to 84 per cent {np.percentile(v['z'][k], 16):.3f} to {np.percentile(v['z'][k], 84):.3f}); median size {10 ** np.nanmedian(lr[k]):.1f} kpc, {np.nanmedian(v['fr'][k]):.2f} arcsec in KiDS"); P("all pass" if ok else "a check fails"); open(os.path.join(HERE, "etm1_v_check.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
R = {}; k = LONE & EARLY & GOOD; lr = lens_logR(c0[0]); zm = np.median(v["z"][k]); base = (Q >= 1) & RED
Lz = v["r"] - 5 * np.log10(DLk(v["z"]) * 1e5) - KR(v["z"]); see = np.zeros(len(k), bool); b = np.digitize(v["cor"], EDG) - 1        # a bin's lenses count as seen by SDSS up to the redshift where 95 per cent of its absolute magnitudes stay brighter than 17.77
for j in range(4): q = k & (b == j) & (v["z"] < .2); M95 = np.percentile(Lz[q], 95) if q.sum() > 20 else np.nan; see |= (b == j) & (M95 + 5 * np.log10(DLk(v["z"]) * 1e5) + KR(v["z"]) < 17.77)
for case, foot in CASES:
    y = stars(case, foot); cf, _ = calib(y, base); S, o, n = shiftV(cf, lr, k); rng = np.random.default_rng(21); N = int(np.sum(k & np.isfinite(v["ls"]) & np.isfinite(lr))); bs = [shiftV(calib(y, base, rng.integers(0, NG, NG))[0], lens_logR(c0[0] + c0[2] * rng.standard_normal()), k, idx=rng.integers(0, N, N)) for _ in range(NB)]; er = dict(chance=float(np.std([x[0] for x in bs])))
    er["model"] = float(np.std([shiftV(calib(stars(case, foot, (h,)), base)[0], lr, k)[0] for h in (HALO if case == "halo" else SIX)], ddof=1)); fo = shiftV(calib(y, base, forced=True)[0], lr, k)[0]; er["form"] = .5 * abs(fo - S); s3, s5 = (shiftV(cf, lens_logR(sizeconst(p)[0], p), k)[0] for p in (.3, .5)); sm = shiftV(cf, lens_logR(sizeconst(.4, True)[0]), k)[0]; er["size, PSF"] = .5 * abs(s3 - s5); er["size, small galaxies"] = abs(sm - S); lo, hi = shiftV(cf, lr, k & (v["z"] < zm)), shiftV(cf, lr, k & (v["z"] >= zm)); g = np.isfinite(lo[1]) & np.isfinite(hi[1]) & (lo[2] >= 15) & (hi[2] >= 15); zd = float(np.sum((WT * (hi[1] - lo[1]))[g]) / WT[g].sum()); er["redshift"] = .5 * abs(zd); er["gas"] = .01; er["scale"] = .02; e = float(np.sqrt(sum(x * x for x in er.values())))
    rows = {"published mass at the photographic redshift": shiftV(cf, lr, k, mass=v["pub"])[0], "only where SDSS sees every galaxy": shiftV(cf, lr, k & see)[0], "all early types, not only lone": shiftV(cf, lr, EARLY & GOOD)[0], "quality 3 calibration": shiftV(calib(y, (Q == 3) & RED)[0], lr, k)[0], "u - r above 2.2": shiftV(cf, lr, k & (v["ur"] > 2.2))[0], "mean of the masses": shiftV(cf, lr, k, linear=True)[0], "powers 2 and 1": fo, "outer half without the extra weight": float(np.log10((1 + 10 ** S) / 2)), "nearer half": lo[0], "farther half": hi[0]}
    W0 = word(S, e); fr = [q for q, x in rows.items() if np.isfinite(x) and word(x, e) != W0]; R[f"{case}|{foot}"] = dict(S=S, e=e, errors=er, bins=o.tolist(), n=n.tolist(), eb=np.nanstd([x[1] for x in bs], axis=0).tolist(), rows=rows, word=W0, fragile=fr, calib=cf.tolist(), zdiff=zd)
    P(f"\n[{foot}] the gate's own early lenses, {NAME[case]}: S = {S:+.3f} +- {e:.3f} dex -> {W0}{' [FRAGILE]' if fr else ''}   ({(S - .15) / e:+.1f} errors from +0.15, {S / e:.1f} from 0)"); P("   per bin " + " ".join(f"{x:+.3f} +- {s:.3f} ({c})" for x, s, c in zip(o, R[f'{case}|{foot}']['eb'], n)) + f"; farther less nearer half {zd:+.3f}"); P("   errors: " + ", ".join(f"{a} {x:.3f}" for a, x in er.items())); P("   rows: " + "; ".join(f"{a} {x:+.3f}{' *' if a in fr else ''}" for a, x in rows.items()))
l8 = shiftV(np.array([0, 0, 0.]), lr, k); lt = LONE & ~EARLY & GOOD; y = stars("law", "canonical"); P(f"\nlenses used {int(np.sum(k & np.isfinite(v['ls'])))}, of them where SDSS sees every galaxy {int(np.sum(k & see))}; median redshift {zm:.3f}")
P("\n* row changes the word. Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
nm = "etm1_v" + ("_SABOTAGE" if MODE == "SABOTAGE" else ""); open(os.path.join(HERE, nm + ".out"), "w").write("\n".join(OUT) + "\n"); json.dump(R, open(os.path.join(HERE, nm + ".json"), "w"), indent=1)
