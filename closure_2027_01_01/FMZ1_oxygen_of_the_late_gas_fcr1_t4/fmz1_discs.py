"""FMZ1 addendum 2 (ADDENDUM_2_against_hox1_discs.md): the three against HOX1's 45 gas-rich discs, one scale.

    python3 -B fmz1_discs.py         -> fmz1_discs.out, fmz1_discs_lines.csv
    python3 -B fmz1_discs.py sab     D2: every disc's oxygen -0.3   -> fmz1_discs_SAB.out

Line fits: fmz1_lines.fit_spectrum (the same as for the diffuse galaxies). Calibration, cuts, reference: fmz1.py's own (imported).
Shown, no vote. The oxygen does not depend on the footing.
"""
import os, sys, glob, io, contextlib, warnings, importlib.util, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); B = os.path.join(ROOT, "_external_data", "fmz1", "discs")
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"; sys.argv = sys.argv[:1]; C = 299792.458
def mod(n):
    s = importlib.util.spec_from_file_location(n, os.path.join(HERE, n + ".py")); m = importlib.util.module_from_spec(s)
    with contextlib.redirect_stdout(io.StringIO()): s.loader.exec_module(m)
    return m
F1 = mod("fmz1"); FL = mod("fmz1_lines")
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
rng = np.random.default_rng(20270102)
Dd = pd.read_csv(os.path.join(B, "discs.csv")).set_index("name")
Sn = pd.read_csv(os.path.join(B, "sdss_near.csv")) if os.path.getsize(os.path.join(B, "sdss_near.csv")) > 5 else pd.DataFrame()
Dn = pd.read_csv(os.path.join(B, "desi_near.csv"), dtype={"targetid": str}) if os.path.getsize(os.path.join(B, "desi_near.csv")) > 5 else pd.DataFrame()
if len(Sn): Sn = Sn[Sn["class"].astype(str).str.upper() != "STAR"]          # DEPARTURES 10a
if len(Dn): Dn = Dn[Dn["spectype"].astype(str).str.upper() != "STAR"]
def sep(n, ra, de):
    g = Dd.loc[n]; return np.hypot((ra - g.ra) * np.cos(np.radians(g.dec)), de - g.dec) * 3600
rows = []
if len(Sn):
    for _, s in Sn.drop_duplicates(["name", "specobjid"]).iterrows():
        p = os.path.join(B, "spectra", "spec-%04d-%05d-%04d.fits" % (s.plate, s.mjd, s.fiberid))
        if not os.path.exists(p): continue
        r = FL.fit_spectrum(p, s.z); rows.append(dict(name=s["name"], fibre="SDSS %d-%d-%d" % (s.plate, s.mjd, s.fiberid), ra=s.ra, dec=s.dec, z=s.z, fit=r,
            mpa=dict(ha=s.h_alpha_flux, n2=s.nii_6584_flux, hb=s.h_beta_flux, o3=s.oiii_5007_flux), mpae=dict(ha=s.h_alpha_flux_err * 2.473, n2=s.nii_6584_flux_err * 2.039, hb=s.h_beta_flux_err * 1.882, o3=s.oiii_5007_flux_err * 1.566)))
if len(Dn):
    Dn = Dn.drop_duplicates(["targetid", "survey", "program"])
    for p in sorted(glob.glob(os.path.join(B, "desi_spectra", "*.npz"))):
        tid, sv, pg = os.path.basename(p)[:-4].split("_"); s = Dn[(Dn.targetid == tid) & (Dn.survey == sv) & (Dn.program == pg)]
        if not len(s): s = Dn[Dn.targetid == tid]
        if not len(s): continue
        s = s.iloc[0]; r = FL.fit_spectrum(p, s.z); rows.append(dict(name=s["name"], fibre="DESI %s %s %s" % (tid, sv, pg), ra=s.mean_fiber_ra, dec=s.mean_fiber_dec, z=s.z, fit=r, mpa=None, mpae=None))
out = []
for r in rows:
    f = r["fit"]; g = lambda k: f.get(k, (np.nan, np.nan))
    fl = dict(ha=g("h_alpha")[0], n2=g("nii_6584")[0], hb=g("h_beta")[0], o3=g("oiii_5007")[0], o4363=np.nan, o2=np.nan, o2b=np.nan)
    er = dict(ha=g("h_alpha")[1], n2=g("nii_6584")[1], hb=g("h_beta")[1], o3=g("oiii_5007")[1], o4363=np.nan, o2=np.nan, o2b=np.nan)
    v = F1.values(fl, er); s_ = sep(r["name"], r["ra"], r["dec"]); gd = Dd.loc[r["name"]]
    vm = F1.values(dict(r["mpa"], o4363=np.nan, o2=np.nan, o2b=np.nan), dict(r["mpae"], o4363=np.nan, o2=np.nan, o2b=np.nan)) if r["mpa"] and np.isfinite(r["mpa"]["ha"]) else None
    out.append(dict(name=r["name"], fibre=r["fibre"], sep=s_, inner=s_ <= 0.5 * gd.Reff, outer=s_ <= max(60., 2 * gd.Reff), lgMs=gd.lgMs, N2=v["N2"], eN2=v["eN2"],
                    N2_mpa=vm["N2"] if vm else np.nan, ha=fl["ha"], snha=fl["ha"] / er["ha"] if er["ha"] else np.nan, snn2=fl["n2"] / er["n2"] if er["n2"] else np.nan))
O = pd.DataFrame(out); O.to_csv(os.path.join(HERE, "fmz1_discs_lines.csv"), index=False, float_format="%.6g")
rel = F1.rels["N2"][0]; cut = -0.3 if SAB else 0.
def discs(mask):
    s = O[mask & np.isfinite(O.N2) & (O.lgMs >= 7.0) & (O.lgMs <= 9.6)]
    if not len(s): return pd.DataFrame(columns=["name", "lgMs", "N2", "eN2", "D"])
    g = s.groupby("name").agg(lgMs=("lgMs", "first"), N2=("N2", "median"), eN2=("eN2", "median")).reset_index(); g["N2"] += cut
    g["D"] = g.N2 - rel(g.lgMs.values); return g
TH = pd.DataFrame(dict(name=["UGC 8602", "AGC 234238", "UGC 8605"], lgMs=[8.69, 8.288, 8.76], N2=[8.181, 8.107, 8.300], eN2=[0.074, 0.10, 0.067]))
TH["D"] = TH.N2 - rel(TH.lgMs.values)
def reading(a, ea, b, eb, n=10000):
    if len(b) < 5: tag = "CANNOT TELL (fewer than 5 discs)"
    else: tag = None
    D = np.median(a) - np.median(b) if len(b) else np.nan
    if len(b):
        ia = rng.integers(0, len(a), (n, len(a))); ib = rng.integers(0, len(b), (n, len(b)))
        sa = np.sqrt(ea ** 2 + .01); sb = np.sqrt(eb ** 2 + .01)
        bs = np.median(a[ia] + rng.normal(size=ia.shape) * sa[ia], 1) - np.median(b[ib] + rng.normal(size=ib.shape) * sb[ib], 1); lo, hi = np.percentile(bs, [2.5, 97.5])
    else: lo = hi = np.nan
    if tag is None:
        tag = "THE DIFFUSE ONES ARE POORER THAN THE DISCS" if (D <= -0.15 and hi < 0) else "AS RICH AS THE DISCS" if lo > -0.15 else "CANNOT TELL"
    return tag, D, lo, hi
P("FMZ1 addendum 2: the three against HOX1's 45 gas-rich discs, one scale (shown, no vote; the lane's word stays CANNOT TELL). The oxygen does not depend on the footing.%s" % ("  SABOTAGE D2: every disc -0.3." if SAB else ""))
P("  discs with a NED place: %d of %d; SDSS spectra fitted %d, DESI spectra fitted %d" % (np.isfinite(Dd.ra).sum(), len(Dd), sum(r["fibre"].startswith("SDSS") for r in rows), sum(r["fibre"].startswith("DESI") for r in rows)))
P("  fibres at the disc's speed: %d within 2 Reff (or 1 arcmin); %d within 0.5 Reff; with an N2 value: %d and %d" % (O.outer.sum(), O.inner.sum(), (O.outer & np.isfinite(O.N2)).sum(), (O.inner & np.isfinite(O.N2)).sum()))
m = np.isfinite(O.N2_mpa) & np.isfinite(O.N2)
P("  D1 the MPA-JHU table against the lane's fit, same fibres (%d): median difference %s  %s" % (m.sum(), "%+.3f" % np.median(O.N2_mpa[m] - O.N2[m]) if m.sum() else "-", ("PASS" if abs(np.median(O.N2_mpa[m] - O.N2[m])) <= 0.05 else "FAIL") if m.sum() else "not evaluable (no such fibre)"))
for lab, mask in (("within 0.5 Reff (the row)", O.inner), ("within 2 Reff (shown)", O.outer)):
    G = discs(mask); P(""); P("  discs %s: %d measured" % (lab, len(G)))
    for _, g in G.sort_values("lgMs").iterrows(): P("    %-12s lgM* %.2f  N2 %.3f +- %.3f  Delta_disc %+.3f" % (g["name"], g.lgMs, g.N2, g.eN2, g.D))
    if len(G):
        t, D, lo, hi = reading(TH.D.values, TH.eN2.values, G.D.values, G.eN2.values)
        P("    median Delta: the three %+.3f, the discs %+.3f; D = %+.3f, interval %+.3f to %+.3f -> %s" % (np.median(TH.D), np.median(G.D), D, lo, hi, t))
        near = [G.D[np.abs(G.lgMs - x) <= 0.5].values for x in TH.lgMs]
        P("    matched in star mass (discs within 0.5 dex of each): " + "; ".join("%s: %d discs, median %s, diffuse minus discs %s" % (n, len(v), "%+.3f" % np.median(v) if len(v) else "-", "%+.3f" % (d - np.median(v)) if len(v) else "-") for n, v, d in zip(TH.name, near, TH.D)))
        if lab.startswith("within 0.5"): main = (t, D, len(G))
    elif lab.startswith("within 0.5"): main = ("CANNOT TELL (no disc measured)", np.nan, 0)
P(""); P("  READING (shown, no vote; the same on alt and canonical): %s" % main[0])
# scale gap: Lee's six against the discs' own N2 (any fibre within 2 Reff)
lee = {"DDO154": 7.67, "UGC04305": 7.93, "NGC2366": 7.91, "UGCA444": 7.83, "IC2574": 8.15, "NGC3109": 8.06}
G2 = O[O.outer & np.isfinite(O.N2)].groupby("name").N2.median()
gap = [G2[n] - v for n, v in lee.items() if n in G2.index]
P(""); P("  the gap of scales, the discs' own N2 minus Lee's direct value: %s" % (", ".join("%s %+.3f" % (n, G2[n] - v) for n, v in lee.items() if n in G2.index) or "no disc of Lee's six has an N2 value"))
gm = np.median(gap) if gap else np.nan
berg = lambda m: 5.61 + 0.29 * m
P("  the three against Berg's direct relation: without the gap %s; with the measured gap (%s) %s" % (", ".join("%+.3f" % (o - berg(m)) for o, m in zip(TH.N2, TH.lgMs)),
  "%+.3f" % gm if gap else "none", ", ".join("%+.3f" % (o - gm - berg(m)) for o, m in zip(TH.N2, TH.lgMs)) if gap else "-"))
# D2 on planted sets
pt = reading(np.full(3, -0.35) + 0.0, np.full(3, 0.05), np.zeros(5), np.full(5, 0.05))[0]; pt2 = reading(np.full(3, -0.35), np.full(3, 0.05), np.full(5, -0.3), np.full(5, 0.05))[0]
P("  D2 on planted sets: discs at 0, the three at -0.35 -> %s; discs at -0.3 -> %s  %s" % (pt, pt2, "BITES" if pt.startswith("THE DIFFUSE") and not pt2.startswith("THE DIFFUSE") else "DOES NOT BITE"))
P(""); P("FMZ1 addendum 2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "fmz1_discs_SAB.out" if SAB else "fmz1_discs.out"), "w").write("\n".join(L) + "\n")
