"""FMZ1 grader (FROZEN_CRITERIA.md, DEPARTURES.md). FCR1's sealed test T4.

    python3 -B fmz1.py          checks, the word, fragile rows, what is shown   -> fmz1.out
    python3 -B fmz1.py sab      sabotage S1: every diffuse galaxy's oxygen +0.3  -> fmz1_SAB.out

Inputs (all on disk): fmz1_places.csv (fmz1_places.py), fmz1_lines.csv (fmz1_lines.py, the lane's own fits of SDSS and DESI spectra),
_external_data/fmz1/sdss_control.csv (fmz1_fetch_control.py), fmz1_literature.csv (oxygen as printed; may hold no rows).
The oxygen does not depend on the footing: alt and canonical get the same numbers and the same word, written once for each.
"""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
rng = np.random.default_rng(20270102)
ARC = 180 / np.pi * 3600; C = 299792.458
# optical middles from NED's preferred place, for galaxies placed by the ALFALFA catalogue or a name (DEPARTURES 1)
NED = {"AGC 122966": (32.36583333, 31.85777778), "AGC 242019": (218.4713356, 1.488019765), "UGC 8605": (204.2262499, 32.095556),
       "UGC 8602": (204.1895399, 32.091111), "AGC 188821": (124.8195833, 11.88333333), "AGC 234238": (196.0926477, 28.76409856),
       "AGC 267972": (242.5145833, 13.11083333), "AGC 8055": (194.01792, 3.811944), "AGC 231989": (196.135601, 26.771520)}
# AGC 231989: no NED lookup was made; its SDSS photometric parent's place is used (shown only: its [NII] is not seen)

# ---------------------------------------------------------------- calibrations
def oh_n2(n2): return 8.90 + 0.57 * n2                      # Pettini & Pagel 2004, N2 = log([NII]6584/Halpha)
def oh_o3n2(o3n2): return 8.73 - 0.32 * o3n2                # Pettini & Pagel 2004, O3N2 = log(([OIII]5007/Hb)/([NII]6584/Ha))
def kauff(x): return 0.61 / (x - 0.05) + 1.3                # Kauffmann 2003 line
def oh_te(o3, o4363, o2, hb):
    """direct method, Izotov et al. 2006 low-density forms; t in 1e4 K. o3 = [OIII]4959+5007."""
    R = o3 / o4363; t = 1.432 / (np.log10(R) - 0.85) if R > 10 ** 0.85 else np.nan
    if not np.isfinite(t): return np.nan
    t2 = -0.577 + t * (2.065 - 0.498 * t)
    opp = np.log10(o3 / hb) + 6.200 + 1.251 / t - 0.55 * np.log10(t) - 0.014 * t
    op = np.log10(o2 / hb) + 5.961 + 1.676 / t2 - 0.40 * np.log10(t2) - 0.034 * t2
    return 12 + np.log10(10 ** (opp - 12) + 10 ** (op - 12))

def values(f, e, sn=3.):
    """N2, O3N2, direct oxygen from fluxes f[line], errors e[line]; nan where the page's lines are missing."""
    ok = lambda k: np.isfinite(f.get(k, np.nan)) and e.get(k, 0) > 0 and f[k] / e[k] >= sn
    out = dict(N2=np.nan, eN2=np.nan, O3N2=np.nan, eO3N2=np.nan, Te=np.nan, eTe=np.nan, bpt=np.nan)
    if ok("ha") and ok("n2"):
        r = np.log10(f["n2"] / f["ha"]); er = np.hypot(e["n2"] / f["n2"], e["ha"] / f["ha"]) / np.log(10)
        four = ok("hb") and ok("o3")
        if four:
            y = np.log10(f["o3"] / f["hb"]); out["bpt"] = float(y < kauff(r) and r < 0.05)
            if not out["bpt"]: return out
            o3n2 = y - r; eo = np.hypot(er, np.hypot(e["o3"] / f["o3"], e["hb"] / f["hb"]) / np.log(10))
            out["O3N2"], out["eO3N2"] = oh_o3n2(o3n2), 0.32 * eo
        out["N2"], out["eN2"] = oh_n2(r), 0.57 * er
        if four and ok("o4363") and (ok("o2") or ok("o2b")):
            o2 = f["o2"] if ok("o2") else f["o2b"]
            out["Te"] = oh_te(f["o3"] * (1 + 1 / 2.98), f["o4363"], o2, f["hb"]); out["eTe"] = 0.1
    return out

def n2_upper(f, e):
    """3-sigma upper limit on N2 oxygen where Halpha is seen (S/N >= 3) and [NII] is not (shown only)"""
    if not (f["ha"] / e["ha"] >= 3) or f["n2"] / e["n2"] >= 3: return np.nan
    return oh_n2(np.log10((max(f["n2"], 0) + 3 * e["n2"]) / f["ha"]))

# ---------------------------------------------------------------- reference: SDSS dwarfs
def reference():
    d = pd.read_csv(os.path.join(ROOT, "_external_data", "fmz1", "sdss_control.csv"))
    sc = dict(h_alpha=2.473, h_beta=1.882, oiii_5007=1.566, nii_6584=2.039)   # DEPARTURES 3
    f = dict(ha=d.h_alpha_flux.values, n2=d.nii_6584_flux.values, hb=d.h_beta_flux.values, o3=d.oiii_5007_flux.values,
             o4363=d.oiii_4363_flux.values, o2=(d.oii_3726_flux + d.oii_3729_flux).values, o2b=np.full(len(d), np.nan))
    e = dict(ha=d.h_alpha_flux_err.values * sc["h_alpha"], n2=d.nii_6584_flux_err.values * sc["nii_6584"],
             hb=d.h_beta_flux_err.values * sc["h_beta"], o3=d.oiii_5007_flux_err.values * sc["oiii_5007"],
             o4363=d.oiii_4363_flux_err.values, o2=np.hypot(d.oii_3726_flux_err, d.oii_3729_flux_err).values, o2b=np.full(len(d), np.nan))
    rows = []
    for i in range(len(d)):
        v = values({k: f[k][i] for k in f}, {k: e[k][i] for k in e}); v["lgMs"] = d.lgm_tot_p50.values[i]; rows.append(v)
    R = pd.DataFrame(rows); return R

def relation(R, cal):
    """running median in 0.25 dex bins, 7.0 to 9.6, linear between bin centres"""
    m = np.isfinite(R[cal]) & (R.lgMs >= 7.0) & (R.lgMs <= 9.6)
    edges = np.arange(7.0, 9.6 + 1e-9, 0.25); cen, med, n = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s = m & (R.lgMs >= a) & (R.lgMs < b)
        if s.sum() >= 10: cen.append((a + b) / 2); med.append(np.median(R[cal][s])); n.append(int(s.sum()))
    cen, med = np.array(cen), np.array(med)
    return (lambda x: np.interp(x, cen, med)), cen, med, n

# ---------------------------------------------------------------- the diffuse galaxies
def galaxies(rule=True):
    Pl = pd.read_csv(os.path.join(HERE, "fmz1_places.csv")); Pl = Pl.drop_duplicates("name").set_index("name")   # S15 rows come first: S15 mass kept
    Ln = pd.read_csv(os.path.join(HERE, "fmz1_lines.csv"), dtype={"targetid": str}); rows = []
    for _, r in Ln.iterrows():
        g = Pl.loc[r["name"]]
        if abs(r.z * C - g.cz) > 300 if np.isfinite(g.cz) else False: continue
        ra0, de0 = NED.get(r["name"], (g.ra, g.dec)) if g.how != "A.csv" else (g.ra, g.dec)
        sep = np.hypot((r.ra - ra0) * np.cos(np.radians(de0)), r.dec - de0) * 3600
        lim = 0.5 * g.Ropt if np.isfinite(g.Ropt) else 3.0
        if rule and sep > lim: continue
        f = dict(ha=r.h_alpha_flux, n2=r.nii_6584_flux, hb=r.h_beta_flux, o3=r.oiii_5007_flux, o4363=r.oiii_4363_flux,
                 o2=r.get("oii_3727_flux", np.nan), o2b=np.nan)
        e = dict(ha=r.h_alpha_err, n2=r.nii_6584_err, hb=r.h_beta_err, o3=r.oiii_5007_err, o4363=r.oiii_4363_err, o2=r.get("oii_3727_err", np.nan), o2b=np.nan)
        v = values(f, e); v.update(name=r["name"], sample=g["sample"], lgMs=g.lgMs, sep=sep, lim=lim, src=r.source, up=n2_upper(f, e),
                                   fibre=("%s %s" % (r.source, r.targetid if r.source == "DESI" else "%d-%d-%d" % (r.plate, r.mjd, r.fiber))))
        rows.append(v)
    F = pd.DataFrame(rows)
    lit = os.path.join(HERE, "fmz1_literature.csv")
    if os.path.exists(lit):
        T = pd.read_csv(lit, comment="#")
        for _, t in T.iterrows():
            g = Pl.loc[t["name"]]; v = dict(name=t["name"], sample=g["sample"], lgMs=g.lgMs, sep=0., lim=0., src="lit: " + t.source, up=np.nan, fibre=t.source,
                                             N2=np.nan, eN2=np.nan, O3N2=np.nan, eO3N2=np.nan, Te=np.nan, eTe=np.nan, bpt=np.nan)
            v[t.calib], v["e" + t.calib] = t.OH, t.eOH; F = pd.concat([F, pd.DataFrame([v])], ignore_index=True)
    return F

def per_galaxy(F, cal):
    """one value per galaxy: the median over its fibres (error: the median error)"""
    s = F[np.isfinite(F[cal])]
    if not len(s): return pd.DataFrame({"name": pd.Series(dtype=str), "sample": pd.Series(dtype=str), "lgMs": pd.Series(dtype=float), cal: pd.Series(dtype=float), "e" + cal: pd.Series(dtype=float)})
    return s.groupby("name").agg(sample=("sample", "first"), lgMs=("lgMs", "first"), **{cal: (cal, "median"), "e" + cal: ("e" + cal, "median")}).reset_index()

def word(delta, err, nboot=10000):
    n = len(delta)
    if n == 0: return "CANNOT TELL", n, np.nan, (np.nan, np.nan)
    delta, err = np.asarray(delta, float), np.asarray(err, float)
    med = np.median(delta)
    idx = rng.integers(0, n, size=(nboot, n)); sig = np.sqrt(err ** 2 + 0.10 ** 2)
    b = np.median(delta[idx] + rng.normal(size=(nboot, n)) * sig[idx], axis=1); lo, hi = np.percentile(b, [2.5, 97.5])
    if n < 5: return "CANNOT TELL", n, med, (lo, hi)
    if med <= -0.20 and hi < 0: return "THE PREDICTION HOLDS", n, med, (lo, hi)
    if lo > -0.20: return ("THE PREDICTION FAILS, REFUTED" if med >= 0 else "THE PREDICTION FAILS"), n, med, (lo, hi)
    return "CANNOT TELL", n, med, (lo, hi)

def grade(G, rel, cal, shift=0., mshift=0., sab=0.):
    if not len(G): return word(np.array([]), np.array([])) + (np.array([]),)
    d = G[cal].values.astype(float) + sab - rel(G.lgMs.values.astype(float) + mshift) - shift
    return word(d, G["e" + cal].values) + (d,)

# ================================================================ run
P("FMZ1: FCR1's sealed test T4. Is the gas of the slow gas-rich ultra-diffuse galaxies at least 0.2 dex poorer in oxygen than SDSS dwarfs of the same star mass?")
P("The oxygen does not depend on the footing (alt a0 = 1.1312e-10, canonical 9.3603e-11): the same numbers and word hold for each.%s" % ("  SABOTAGE S1: +0.3 dex on every diffuse galaxy." if SAB else ""))
R = reference()
rels = {cal: relation(R, cal) for cal in ("N2", "O3N2", "Te")}
for cal in ("N2", "O3N2", "Te"):
    f, cen, med, n = rels[cal]
    if not len(cen): rels[cal] = (lambda x: np.full(np.shape(x), np.nan)), cen, med, n
    P("  reference %-5s %5d dwarfs; relation at lgM* " % (cal, int(np.isfinite(R[cal]).sum())) + " ".join("%.3f:%.3f(%d)" % (a, b, k) for a, b, k in zip(cen, med, n)))
# checks
P(""); P("Checks")
f, _, _, _ = rels["N2"]; k1 = np.nanmedian(R.N2[np.isfinite(R.N2)] - f(R.lgMs[np.isfinite(R.N2)])); P("  K1 reference against itself: median Delta %+.4f  %s" % (k1, "PASS" if abs(k1) <= 0.02 else "FAIL"))
k2 = (abs(oh_n2(-1.0) - 8.33) < 0.005, abs(oh_o3n2(1.0) - 8.41) < 0.005); P("  K2 N2 = -1 gives %.3f, O3N2 = 1 gives %.3f  %s" % (oh_n2(-1.0), oh_o3n2(1.0), "PASS" if all(k2) else "FAIL"))
pl1 = -0.35 + 0.10 * rng.normal(size=10); pl2 = 0.05 + 0.10 * rng.normal(size=10)
w1 = word(pl1, np.full(10, 0.05))[0]; w2 = word(pl2, np.full(10, 0.05))[0]; w1s = word(pl1 + 0.3, np.full(10, 0.05))[0]
P("  K3 planted: 10 at -0.35 -> %s; 10 at +0.05 -> %s  %s" % (w1, w2, "PASS" if (w1 == "THE PREDICTION HOLDS" and w2 == "THE PREDICTION FAILS, REFUTED") else "FAIL"))
P("  S1 on the planted set (used if the real N < 5): HOLDS -> %s  %s" % (w1s, "BITES" if w1s.startswith("THE PREDICTION FAILS") else "DOES NOT BITE"))
checks_ok = abs(k1) <= 0.02 and all(k2) and w1 == "THE PREDICTION HOLDS" and w2 == "THE PREDICTION FAILS, REFUTED"

F = galaxies(rule=True); sab = 0.3 if SAB else 0.
P(""); P("Fibres that count (at the HI speed, within half the optical radius of the middle), per fibre:")
for _, r in F.iterrows():
    P("  %-12s %-16s lgM* %.2f  %-22s sep %5.1f (limit %4.1f)  N2 %s  O3N2 %s  direct %s  N2 upper limit %s" % (
        r["name"], r["sample"], r.lgMs, r.fibre, r.sep, r.lim, "%.3f+-%.3f" % (r.N2, r.eN2) if np.isfinite(r.N2) else "  -  ",
        "%.3f+-%.3f" % (r.O3N2, r.eO3N2) if np.isfinite(r.O3N2) else "  -  ", "%.3f" % r.Te if np.isfinite(r.Te) else " - ", "%.3f" % r.up if np.isfinite(r.up) else " - "))
res = {}
P(""); P("The vote (N2, the pool)")
G = per_galaxy(F, "N2"); w, n, med, (lo, hi), d = grade(G, rels["N2"][0], "N2", sab=sab); res["main"] = w
for (_, g), x in zip(G.iterrows(), d): P("  %-12s lgM* %.2f  N2 oxygen %.3f  reference %.3f  Delta %+.3f" % (g["name"], g.lgMs, g.N2 + sab, rels["N2"][0](g.lgMs), x))
P("  N = %d, median Delta %s, 95 per cent interval %s" % (n, "%+.3f" % med if n else "-", "%+.3f to %+.3f" % (lo, hi) if n else "-"))
P("  WORD on alt: %s" % w); P("  WORD on canonical: %s (the same numbers; the oxygen does not depend on the footing)" % w)
P(""); P("FRAGILE rows")
turns = []
for lab, cal, kw in (("O3N2 in place of N2", "O3N2", {}), ("direct method in place of N2", "Te", {}), ("star masses +0.2 dex", "N2", dict(mshift=0.2)), ("star masses -0.2 dex", "N2", dict(mshift=-0.2))):
    Gi = per_galaxy(F, cal); wi, ni, mi, (li, hi_), _ = grade(Gi, rels[cal][0], cal, sab=sab, **kw)
    counts = not (cal != "N2" and ni < 5)
    P("  %-30s N %d  median %s  -> %s%s" % (lab, ni, "%+.3f" % mi if ni else "-", wi if counts else "not evaluable (N < 5)", "  TURNS" if counts and wi != w else ""))
    if counts and wi != w: turns.append(lab)
Gs = G[G["sample"].str.startswith("S15")]; ws, ns, ms, _, _ = grade(Gs, rels["N2"][0], "N2", sab=sab)
P("  %-30s N %d  median %s  -> %s" % ("S15 alone", ns, "%+.3f" % ms if ns else "-", ws if ns >= 5 else "not evaluable (N < 5)"))
if ns >= 5 and ws != w: turns.append("S15 alone")
for i in range(len(G)):
    wi = grade(G.drop(G.index[i]), rels["N2"][0], "N2", sab=sab)[0]
    if wi != w: turns.append("without " + G.name.iloc[i])
P("  dropping any one galaxy: %s" % ("turns with " + ", ".join(t for t in turns if t.startswith("without")) if any(t.startswith("without") for t in turns) else "no turn"))
P("  FRAGILE: %s" % ("yes (" + "; ".join(turns) + ")" if turns else "no"))
# shown
P(""); P("Shown, no vote")
Fa = galaxies(rule=False); Ga = per_galaxy(Fa, "N2"); wa, na, ma, (la, ha), da = grade(Ga, rels["N2"][0], "N2", sab=sab)
P("  (a) every fibre at the HI speed within 1 arcmin: N %d, median Delta %s, interval %s -> %s" % (na, "%+.3f" % ma if na else "-", "%+.3f to %+.3f" % (la, ha) if na else "-", wa))
for (_, g), x in zip(Ga.iterrows(), da): P("      %-12s lgM* %.2f  N2 %.3f  Delta %+.3f" % (g["name"], g.lgMs, g.N2 + sab, x))
U = Fa[np.isfinite(Fa.up)].groupby("name").agg(lgMs=("lgMs", "first"), up=("up", "min"), sep=("sep", "min"), lim=("lim", "first")).reset_index()
U["dup"] = U.up + sab - rels["N2"][0](U.lgMs)
P("  (b) 3-sigma upper limits on N2 oxygen where Halpha is seen and [NII] is not (%d galaxies; the best limit per galaxy):" % len(U))
for _, u in U.sort_values("dup").iterrows(): P("      %-12s lgM* %.2f  oxygen below %.3f  = relation %+.3f  (nearest fibre %.1f arcsec, limit %.1f)" % (u["name"], u.lgMs, u.up + sab, u.dup, u.sep, u.lim))
P("      limits at least 0.2 below the relation: %d of %d; limits above the relation (no information): %d" % ((U.dup <= -0.2).sum(), len(U), (U.dup > 0).sum()))
# the same cut in the reference: how often is [NII] missing where Halpha is seen, at these masses?
d0 = pd.read_csv(os.path.join(ROOT, "_external_data", "fmz1", "sdss_control.csv")); m = (d0.lgm_tot_p50 < 8.8)
sha = d0.h_alpha_flux / (d0.h_alpha_flux_err * 2.473); sn2 = d0.nii_6584_flux / (d0.nii_6584_flux_err * 2.039)
P("      reference dwarfs below lgM* 8.8 with Halpha seen: %d; of them [NII] not seen: %.0f per cent" % ((m & (sha >= 3)).sum(), 100 * ((m & (sha >= 3) & (sn2 < 3)).sum() / max(1, (m & (sha >= 3)).sum()))))
P("")
P("Checks all pass: %s" % checks_ok)
P("FMZ1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "fmz1_SAB.out" if SAB else "fmz1.out"), "w").write("\n".join(L) + "\n")
