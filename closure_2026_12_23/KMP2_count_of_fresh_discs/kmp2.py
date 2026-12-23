#!/usr/bin/env python3
"""KMP2: how many discs not yet used could settle KMP1B's crowding slope? Rules: COUNTING_RULES.md (committed before any count)
python3 -B kmp2.py
No speed is read: widths enter only by their relative errors. Cuts, masses, crowding number and fit are those of KMP1B's blind program (b_samples.py, b_lib.py).
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, sys, io, json
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(TOP, "_external_data")
sys.path.insert(0, os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding"))
import b_samples as B, b_lib as L, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits
OUT = []
def say(*a): t = " ".join(map(str, a)); print(t, flush=True); OUT.append(t)
C = 299792.458
def cmb(ra, dec, cz):
    """heliocentric cz to the frame of the microwave background; apex in J2000 of l 264.02, b 48.25"""
    return cz + 369.8 * (B.unit(ra, dec) @ B.unit(np.array([167.94]), np.array([-6.93]))[0])
def viz(f, names=None):
    q = [l.rstrip("\n") for l in open(os.path.join(EXT, "kmp2", f)) if not l.startswith("#") and l.strip()]; d = pd.DataFrame([l.split("\t") for l in q[3:]], columns=q[0].split("\t"))
    for c in d.columns:
        if c not in ("Name", "HIPASS", "RAJ2000", "DEJ2000", "Tel"): d[c] = pd.to_numeric(d[c].str.strip(), errors="coerce")
    return d
def sexa(s, h): p = s.str.strip().str.split(r"[ :]+", expand=True); sg = np.where(p[0].str.startswith("-"), -1, 1); return h * sg * (p[0].astype(float).abs() + p[1].astype(float) / 60 + p[2].astype(float) / 3600)
flux = lambda F, D: np.log10(2.356e5 * D ** 2 * np.maximum(F, 1e-9))

a = B.atlas(); axyz = B.unit(a.ra, a.dec); tree = cKDTree(axyz); acz, d26 = a.cz.values, a.d26.values
def partner(ra, dec, cz, rad, near=180., largest=True):
    """atlas partner within rad arcsec (like redshift where known) and whether another atlas galaxy of like redshift lies within `near`"""
    x = B.unit(ra, dec); k = np.full(len(x), -1); nb = np.zeros(len(x), bool); cz = np.asarray(cz, float)
    for i, l in enumerate(tree.query_ball_point(x, B.chord(max(rad, near)))):
        if not l: continue
        l = np.array(l); dv = abs(acz[l] - cz[i]); s = np.linalg.norm(axyz[l] - x[i], axis=1); c = (s <= B.chord(rad)) & ~(dv > 500)
        if c.any(): q = l[c]; k[i] = q[np.argmax(d26[q])] if largest else q[np.argmin(s[c])]; nb[i] = np.any((l != k[i]) & ~(dv > 1000) & (s <= B.chord(near)))
    return k, nb

# ---------- what is used already
used = set()
S = {"F": B.fashi(a, tree, log=lambda *_: 0), "A": B.alfalfa(a, tree, log=lambda *_: 0), "N": B.fashi(a, tree, 8, 15, log=lambda *_: 0)}
for d in S.values(): used |= set(d.k)
say("used already:", ", ".join(f"{n} {len(d)}" for n, d in S.items()), "- atlas galaxies", len(used))
f = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv")); both = set(pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_alfalfa.csv")).FASHI_ID)
h = B.tsv("alfalfa_a100_haynes2018.tsv"); p = [l.split("\t")[:3] for l in open(B.P("real_research/data/alfalfa_a100_positions.tsv")) if not l.startswith("#") and l.strip()][3:]; p = pd.DataFrame(p, columns=["AGC", "ra_s", "de_s"]); p["AGC"] = p.AGC.str.strip().str.lstrip("0"); p["ra_o"], p["de_o"] = sexa(p.ra_s, 15.), sexa(p.de_s, 1.); h = h.merge(p[["AGC", "ra_o", "de_o"]], on="AGC"); rc, dc = "ra_o", "de_o"; say("ALFALFA sources with an optical place", len(h))
c1 = f[f.fashi_id.isin(B.NUM["calibrators_fashi_id"])]; c2 = h[h.AGC.isin(set(map(str, B.NUM["calibrators_alfalfa_agc"])))]
cal = set(partner(c1.ra, c1.dec, c1.v_opt, 90)[0]) | set(partner(c2[rc], c2[dc], c2.Vhel, 60)[0]); used |= cal - {-1}; say("with the calibrating galaxies", len(used))

# ---------- the catalogues, one table each: place, cz, hydrogen mass, relative width error, signal, flag, search radius
T = {}
g = f[f.fashi_id.isin(both)]; T["1 FASHI, left out before"] = (dict(ra=g.ra, dec=g.dec, cz=g.v_opt, D=g.distance, mhi=g.mass, rel=g.W_50_err / g.W_50, snr=g.snr, eg=g.mass_err), 90, 180, True)
g = h[h.HI == 1]; T["1 ALFALFA, left out before"] = (dict(ra=g[rc], dec=g[dc], cz=g.Vhel, D=g.Dist, mhi=g.logMHI, rel=g.e_W50 / g.W50, snr=g.SNR), 30, 180, False)
g = viz("cf4_tf.tsv"); D = cmb(g._RA, g._DE, g.HRV) / 70; T["2 Cosmicflows-4"] = (dict(ra=g._RA, dec=g._DE, cz=g.HRV, D=D, mhi=flux(10 ** (.4 * (17.40 - g.m21)), D), rel=g.e_Wmx / g.Wmx), 30, 180, False)
g = pd.concat([pd.read_csv(os.path.join(EXT, "wrb1", q)) for q in ("AS102.wallaby_pdr2_sourcecatalogue_v01.csv", "AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv")]); g = g[g.qflag == 0]; T["3 WALLABY pilot"] = (dict(ra=g.ra, dec=g.dec, cz=70 * g.dist_h, D=g.dist_h, mhi=g.log_m_hi), 30, 180, True)
g = pd.DataFrame({c: np.array(v).astype(float) for c, v in ((c, fits.open(os.path.join(EXT, "kmp2", "mangaHIall.fits"))[1].data[c]) for c in ("OBJRA", "OBJDEC", "VHI", "WF50", "EV", "SNR", "FHI", "conflag", "LOGMHI"))}); g = g[(g.LOGMHI > 0) & (g.WF50 > 0) & (g.conflag == 0) & (g.EV > 0)]; D = cmb(g.OBJRA, g.OBJDEC, g.VHI) / 70
T["4 HI-MaNGA"] = (dict(ra=g.OBJRA, dec=g.OBJDEC, cz=g.VHI, D=D, mhi=flux(g.FHI, D), rel=2 * g.EV / g.WF50, snr=g.SNR), 20, 180, False)
for lab, fn in (("5 HIPASS south", "hicat.tsv"), ("5 HIPASS north", "nhicat.tsv")):
    g = viz(fn).rename(columns=dict(Q="Qual")); g = g[(g.Qual == 1) & (g.cf == 0) & (g.W50max > 0)]; ra, dec = sexa(g.RAJ2000, 15.), sexa(g.DEJ2000, 1.); D = cmb(ra, dec, g.RV50max) / 70; sn = g.Speak / g.RMS
    P2 = .5 * np.maximum(g.W20max - g.W50max, 1.); T[lab] = (dict(ra=ra, dec=dec, cz=g.RV50max, D=D, mhi=flux(g.Sint, D), rel=2 * 3 * np.sqrt(P2 * 18.) / sn / g.W50max, snr=sn), 300, 480, True)

# ---------- cuts and expected error
big = L.Big()
def cuts(d, take):
    """KMP1B's cuts one after another; numbers left after each"""
    s = a.iloc[np.maximum(d.k.values, 0)].reset_index(drop=True); d = d.reset_index(drop=True); d["ra_"], d["dec_"] = s.ra, s.dec; d["inc"] = B.tilt(s.ba.values); d["lms"] = B.logms(s.r0.values, s.gr.values, d.D.values); d["mb"], d["x"] = B.mbx(d.lms, d.lmhi); d["ebv"], d["good"] = s.ebv, s.good; n = [("rows", len(d))]
    for lab, q in (("atlas partner", d.k >= 0), ("20-120 Mpc", (d.D >= 20) & (d.D <= 120)), ("fresh", ~d.k.isin(take) & ~d.k.duplicated()), ("tilt 45-80", (d.inc >= 45) & (d.inc <= 80)), ("light, E(B-V)", d.good & (d.ebv < .15)), ("masses", (d.mb >= 9) & (d.mb <= 11.5) & (d.lmhi > 7)), ("width error, signal", (d.rel < .10) & (d.snr >= 10)), ("no neighbour", ~d.nb)): d = d[q.reindex(d.index)]; n.append((lab, len(d)))
    return d.reset_index(drop=True), n
def weight(d, tel, spread, a0):
    """size of the weights on the misses: the expected error goes with it. Places and masses only"""
    d = d.copy(); d["ra"], d["dec"] = d.ra_, d.dec_; _, SS = L.forecast(d, tel, a0); X, k = L.design(d, d.x.values); g = L.groups(d); y = np.log10(1 + L.overmean(big.count(L.unit(d.ra, d.dec), d.D.values, big.own(d.ra, d.dec, d.cz)), d.D.values, np.ones(len(d), bool))[0])
    s = L.Slope(np.zeros(len(d)), y, SS, spread[k], X, g, L.pos(d), boot=False); return float(np.linalg.norm(s.v)), float(y.std())
R = {}; REF = {}
for ft, a0 in L.A0.items():
    m = L.Prep(S["F"], "F", a0, big); sp = np.array([np.median(m.s[m.k == i]) if (m.k == i).any() else np.median(m.s) for i in range(10)]); v = m.slope(boot=False); err = json.load(open(os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding", "b_main.json"))); REF[ft] = (sp, .0393 if ft == "canonical" else .0388, float(np.linalg.norm(v.v)))
# the ruler tried on ALFALFA, whose true error is known
q = S["A"]; q = q[(q.D >= 20) & (q.D <= 120)].reset_index(drop=True); q["ra_"], q["dec_"] = q.ra, q.dec; sp, e0, w0 = REF["canonical"]; say(f"ruler tried on ALFALFA's {len(q)} used discs: expected {e0 * weight(q, 'A', sp, L.A0['canonical'])[0] / w0:.4f}, true 0.0355")
take = set(used); ALL = []
for lab, (c, rad, near, largest) in T.items():
    d = pd.DataFrame({k: np.asarray(v, float) for k, v in c.items()}); d = d[np.isfinite(d[["ra", "dec", "cz", "D", "mhi"]]).all(axis=1)].rename(columns=dict(mhi="lmhi")).reset_index(drop=True); listed = "rel" in d
    d["rel"] = d.rel if "rel" in d else 0.; d["snr"] = d.snr if "snr" in d else 99.; d["egas"] = d.eg if "eg" in d else .06
    d = d.sort_values("rel", kind="stable").reset_index(drop=True); d["k"], d["nb"] = partner(d.ra, d.dec, d.cz, rad, near, largest); d, n = cuts(d, take); take |= set(d.k); d["cat"] = lab; ALL.append(d); R[lab] = dict(steps=n, n=len(d))
    say(f"{lab:28s} " + " > ".join(f"{x} {y}" for x, y in n) + ("" if listed else "   (no width error listed: taken as good, so an upper number)"))
    if len(d) >= 150:
        for ft, a0 in L.A0.items():
            sp, e0, w0 = REF[ft]; w, sy = weight(d, "F", sp, a0); R[lab][ft] = e0 * w / w0
        say(f"{'':28s} expected error alone {R[lab]['canonical']:.3f} (alt {R[lab]['alt']:.3f}); middle distance {d.D.median():.0f} Mpc; spread of y {sy:.2f}; south of dec -20: {int((d.dec_ < -20).sum())}")
F = pd.concat(ALL, ignore_index=True); say(f"\nTOTAL fresh discs, catalogues 1 to 5: {len(F)}; middle distance {F.D.median():.0f} Mpc; light half below mb {F.mb.median():.2f}")
def together(rows): 
    q = [r for r in rows if "canonical" in R[r]]; return {ft: sum(R[r][ft] ** -2 for r in q) ** -.5 for ft in L.A0}
W = lambda e: "ENOUGH" if e <= .033 else "ENOUGH FOR THE FULL SLOPE ONLY" if e <= .044 else "TOO FEW"
for ft, e in together(T).items():
    say(f"  [{ft}] catalogues 1 to 5 together (each with its own levels; those under 150 discs left out): expected error {e:.4f}: {W(e)}; with a spread 1.3 times as large {1.3 * e:.4f}: {W(1.3 * e)}. Errors seen for a slope of -0.133 / -0.10 / -0.063: " + " / ".join(f"{s / e:.1f}" for s in (.133, .1, .063)) + " (wider spread " + " / ".join(f"{s / e / 1.3:.1f}" for s in (.133, .1, .063)) + ")"); R["together|" + ft] = dict(err=e, word=W(e), word_wide=W(1.3 * e))
for lab, rows in (("without catalogue 1 (other telescopes only)", [r for r in T if r[0] != "1"]), ("Cosmicflows-4 alone", ["2 Cosmicflows-4"])):
    say(f"  {lab}: {sum(R[r]['n'] for r in rows)} discs, expected error {together(rows)['canonical']:.4f} (alt {together(rows)['alt']:.4f})"); R[lab] = together(rows)

# ---------- 6. optical rotation, apart
o = np.load(os.path.join(EXT, "kmp2", "kmp2_optical.npz")); d = pd.DataFrame(dict(k=o["g"], rel=o["rel"], z=o["z"], ser=o["ser"])); s = a.iloc[d.k.values].reset_index(drop=True); d["ra"], d["dec"], d["cz"] = s.ra, s.dec, d.z * C; d["D"] = cmb(d.ra, d.dec, d.cz) / 70; d["snr"] = 99.; d["egas"] = .2
ms = B.logms(s.r0.values, s.gr.values, d.D.values); d["lmhi"] = np.where(np.isfinite(ms), np.minimum(4.7484 -0.5213 * ms, 1.) + ms, np.nan); d["nb"] = partner(d.ra, d.dec, d.cz, 5, 180, False)[1]; d = d[d.ser < 2]
for lab, tk in (("not in KMP1B", used), ("nor in catalogues 1 to 5", take)):
    q, n = cuts(d.copy(), tk); say(f"6 DESI optical rotation, {lab}: " + " > ".join(f"{x} {y}" for x, y in n)); R["6|" + lab] = n
    if len(q) >= 150: sp, e0, w0 = REF["canonical"]; w = weight(q, "F", sp, L.A0["canonical"])[0]; R["6 err|" + lab] = e0 * w / w0; say(f"   expected error if its speeds scattered like FASHI's: {e0 * w / w0:.3f} (they are measured further in, so the law's a0 moves them less: a lower limit)")
dv = lambda v: v.tolist() if hasattr(v, "tolist") else str(v)
json.dump(R, open(os.path.join(HERE, "kmp2.json"), "w"), indent=1, default=dv); open(os.path.join(HERE, "kmp2.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
