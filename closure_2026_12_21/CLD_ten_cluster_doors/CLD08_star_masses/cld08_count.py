#!/usr/bin/env python3
"""CLD08 part (a): the stars of eRASS1 clusters counted galaxy by galaxy in the DESI DR1 bright-galaxy group table, against SBC1's star shares (S1). Rules: PLAN.md.
    python3 -I cld08_count.py -> cld08_count.out, cld08_count.json, cld08_clusters.tsv     (about 1 min; cld08_scale.py first)
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
from scipy.spatial import cKDTree
from scipy.special import gammaincc
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); X = os.path.join(REPO, "_external_data"); OUT = []; RES = {}; C = FlatLambdaCDM(70, .3); SUN = 4.65; CK = 299792.458; H7 = -2 * math.log10(.7); sys.dont_write_bytecode = True
def P(s=""): print(s, flush=True); OUT.append(s)
SC = json.load(open(os.path.join(HERE, "cld08_scale.json")))["ssp"]; UZ = lambda z: np.interp(z, SC["z"], SC["U"]); KZ = lambda z: np.interp(z, SC["z"], SC["K"])
_n = {"__file__": os.path.join(REPO, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_stars.py"), "__name__": "sbc1_ro"}; exec(compile(open(_n["__file__"]).read(), "sbc1_ro", "exec"), _n); A22 = _n["mstar_a22"]; Ez = _n["Ez"]
A22B = lambda M, z: 1e12 * math.exp(-.92 + .49 * math.log(M * Ez(z) / 1e14)) / Ez(z)                       # Akino's central-galaxy relation (E(z) as for the total)
# ---------------- the galaxy table
d = fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; G = {k: np.array(d[k]).astype(float) for k in ("RA", "DEC", "Z", "APP_MAG_R", "G_R", "LOGMSTAR", "Z_ASSIGNED_FLAG", "QUIESCENT")}; del d
vec = lambda r, e: np.c_[np.cos(np.radians(e)) * np.cos(np.radians(r)), np.cos(np.radians(e)) * np.sin(np.radians(r)), np.sin(np.radians(e))]; V = vec(G["RA"], G["DEC"]); T = cKDTree(V); SP = (G["Z_ASSIGNED_FLAG"] == 0) | (G["Z_ASSIGNED_FLAG"] == -1)
zt = np.linspace(.001, .52, 1500); MU = lambda z, t=C.distmod(np.linspace(.001, .52, 1500)).value: np.interp(z, zt, t); DAz = lambda z: C.angular_diameter_distance(z).value
BAND = .08; lum = lambda m, gr, z: 10 ** (-.4 * (m + BAND - MU(z) - np.where(gr < .75, .5, 1.) * KZ(z) - SUN))
L0 = lum(G["APP_MAG_R"], G["G_R"], np.clip(G["Z"], .002, .5)); red = SP & (G["QUIESCENT"] > 0) & (G["Z"] > .03) & (G["Z"] < .2) & (L0 > 10 ** (.4 * (20 + SUN))) & (G["LOGMSTAR"] > 7)
FSF = 10 ** (G["LOGMSTAR"] + H7); ZERO = math.log10(FSF[red].sum() / (L0 * UZ(G["Z"]))[red].sum()); grc = np.clip(G["G_R"], .2, 1.2); CC = math.log10((L0 * UZ(G["Z"]))[red].sum() / (L0 * 10 ** (1.097 * grc))[red].sum()); MSF = np.where(G["LOGMSTAR"] > 7, FSF, L0 * UZ(G["Z"]) * 10 ** ZERO) * 10 ** -ZERO; bad = float(np.mean(G["LOGMSTAR"][SP] <= 7))
P(f"star-mass column (FastSpecFit, Chabrier, h = 1) on red galaxies: {ZERO:+.3f} dex above the Chabrier single burst ({red.sum()} galaxies, ratio of sums); rows without a mass {bad:.4f}; colour route lg M/L = 1.097 (g-r) {CC:+.3f}"); RES["zero"] = ZERO
# ---------------- one position
def dproj(c, n=4000):
    """sphere / cylinder inside R500 for an NFW with c500 = c (line of sight unbounded)"""
    m = math.log(1 + c) - c / (1 + c); g = math.log(c / 2) + (math.acosh(1 / c) / math.sqrt(1 - c * c) if c < 1 else math.acos(1 / c) / math.sqrt(c * c - 1)); return m / g
MSTAR, QE = -21.7, .8
def faint(z, al=-1.05): x0 = 10 ** (-.4 * ((19.5 + BAND - MU(z) - KZ(z)) - (MSTAR - QE * z))); return 1 / gammaincc(al + 2, x0)
def look(ra, de, th): c = vec(np.array([ra]), np.array([de]))[0]; i = np.array(T.query_ball_point(c, 2 * math.sin(math.radians(th) / 2)), int); e = np.array([-math.sin(math.radians(ra)), math.cos(math.radians(ra)), 0.]); n = np.cross(c, e); return (i, V[i] @ e, V[i] @ n) if len(i) else (i, np.zeros(0), np.zeros(0))
def covered(ra, de, z, r5, lo=200):
    a = DAz(z); t0, t1 = math.degrees(r5 / a), min(math.degrees(5 / a), 3.); i, x, y = look(ra, de, t1); r = np.degrees(np.hypot(x, y)); s = r > t0
    k = ((np.arctan2(y[s], x[s]) + math.pi) / (2 * math.pi) * 8).astype(int) % 8; A = math.pi * (t1 ** 2 - t0 ** 2) / 8; return len(i) > 0 and np.bincount(k, minlength=8).min() / A > lo and (~s).sum() / (math.pi * t0 ** 2) > .75 * lo
RE, ME = [0, .3, .6, 1.0001], [0, 17.5, 18.5, 99]
def gather(ra, de, z, r5, photo, ring=(2., 4.)):
    a = DAz(z); i, x, y = look(ra, de, math.degrees(ring[1] / a) + .01); r = np.hypot(x, y) * a
    if photo:
        for w in (.03, .02, .01):
            s = (r < r5) & SP[i] & (abs(G["Z"][i] - z) < w * (1 + z))
            if s.sum() >= 3: z = float(np.median(G["Z"][i][s]))
        a = DAz(z); r = np.hypot(x, y) * a
    disc = r < r5; rg = (r > ring[0]) & (r < ring[1]); k = disc | rg; i, r, disc = i[k], r[k], disc[k]; mem = abs(G["Z"][i] - z) < .01 * (1 + z); zone = np.where(disc, np.digitize(r / r5, RE) - 1, 3); mg = np.digitize(G["APP_MAG_R"][i], ME) - 1; return dict(i=i, r=r, disc=disc, mem=mem, zone=zone, mg=mg, z=z, area=(r5 ** 2) / (ring[1] ** 2 - ring[0] ** 2))
def cells(g, skip=-1): u = g["i"] != skip; sp = SP[g["i"]] & u; k = g["zone"] * 3 + g["mg"]; return np.bincount(k[u], minlength=12).astype(float), np.bincount(k[sp], minlength=12).astype(float)
def count(g, stack, mass, mode="weights", al=-1.05, c=2.8, cut=None):
    """star mass (or light) of one position: central, satellites in the sphere, both corrected; mode 'assigned' takes the table's own redshifts for lost galaxies"""
    i, z = g["i"], g["z"]; cd = g["mem"] & g["disc"] & (g["r"] < .2); b = -1
    if cd.any(): j = np.where(cd)[0]; b = i[j[np.argmin(G["APP_MAG_R"][i[j]])]]
    n, s = cells(g, b); wt = np.where(s >= 4, n / np.maximum(s, 1), stack); q = g["mem"] & (i != b) & (SP[i] if mode == "weights" else True); m = mass[i] * (1 if cut is None else mass[i] > cut); w = wt[g["zone"] * 3 + g["mg"]] if mode == "weights" else np.ones(len(i))
    cyl = float((w * m)[q & g["disc"]].sum()); bk = float((w * m)[q & ~g["disc"]].sum()) * g["area"]; return (mass[b] if b >= 0 else np.nan), (cyl - bk) * dproj(c) * (faint(z, al) if cut is None else 1), cyl, bk, int((q & g["disc"]).sum()), b
# ---------------- the clusters
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; q = lambda n: np.array(E[n], float); zc, mg, m5, r5, ra, de, pc = (q(n) for n in ("BEST_Z", "MGAS500", "M500", "R500", "RA", "DEC", "PCONT")); ty = np.array([str(t).strip() for t in E["BEST_Z_TYPE"]]); nm = np.array([str(t).strip() for t in E["NAME"]])
J = [j for j in np.where((zc > .03) & (zc < .2) & (mg > 0) & (m5 > 0) & (r5 > 0) & (pc < .5) & (de > -20))[0] if covered(ra[j], de[j], zc[j], r5[j] / 1e3)]; Mg, M5 = mg[J] * 1e11, m5[J] * 1e13; lg = np.log10(Mg); ph = ty[J] == "photo_z"; GA = [gather(ra[j], de[j], zc[j], r5[j] / 1e3, p) for j, p in zip(J, ph)]
NS = sum(np.array(cells(g)) for g in GA); STK = NS[0] / np.maximum(NS[1], 1); P(f"\nclusters used: {len(J)} (z {zc[J].min():.3f} to {zc[J].max():.3f}, median {np.median(zc[J]):.3f}; photometric redshift {ph.sum()}); targets per spectrum, rings x magnitudes: " + " | ".join(" ".join(f"{v:.2f}" for v in STK[3 * k:3 * k + 3]) for k in range(4)))
A = np.array([A22(M, g["z"], 0.) for M, g in zip(M5, GA)]); AB = np.array([A22B(M, g["z"]) for M, g in zip(M5, GA)])
def allc(GA=GA, mass=MSF, **kw): o = [count(g, STK, mass, **kw) for g in GA]; b = np.array([v[0] for v in o]); return b, np.array([v[1] for v in o]), o
bins = [("< 12.2 (printed only)", lg < 12.2), ("12.2-12.8", (lg >= 12.2) & (lg < 12.8)), ("12.8-13.2", (lg >= 12.8) & (lg < 13.2)), ("> 13.2", lg >= 13.2)]; rng = np.random.default_rng(8)
def ratio(num, den, s): i = np.where(s)[0]; r = math.log10(num[i].sum() / den[i].sum()); bs = [num[k].sum() / den[k].sum() for k in rng.choice(i, (2000, len(i)))]; return r, float(np.std(np.log10(np.maximum(bs, 1e-3))))
def head(tot, use=None, show=False):
    v = [ratio(tot, A, s & (True if use is None else use)) for _, s in bins[1:]]; w = np.array([1 / e ** 2 for _, e in v]); return float((w * [r for r, _ in v]).sum() / w.sum()), float(w.sum() ** -.5), v
bc, sat, raw = allc(); miss = ~np.isfinite(bc); cen = np.where(miss, AB, bc); TOT = cen + sat; a0, ea, vb = head(TOT)
P("\nlg M_gas            n   median z  lg M500   members  central share   counted over Akino, sum       medians   star share M*/M_gas: counted, S1 (with its 7 %)")
for n, s in bins: r, e = ratio(TOT, A, s); P(f"  {n:22s} {s.sum():3d}   {np.median(zc[J][s]):.3f}   {np.log10(np.median(M5[s])):.2f}    {np.median([o[4] for o, u in zip(raw, s) if u]):5.0f}      {cen[s].sum() / TOT[s].sum():.2f}         {r:+.3f} +- {e:.3f}      {np.median(np.log10(np.maximum(TOT[s], 1e10) / A[s])):+.3f}      {TOT[s].sum() / Mg[s].sum():.3f}, {1.07 * A[s].sum() / Mg[s].sum():.3f}"); RES[f"bin {n}"] = [r, e, int(s.sum()), float(np.median(lg[s]))]
P(f"HEADLINE (a), statistical error only: {a0:+.3f} +- {ea:.3f} dex (three bins; chi-square of the bins about it {sum(((r - a0) / e) ** 2 for r, e in vb):.1f} for 2)"); xb = np.array([np.median(lg[s]) for _, s in bins[1:]]); W = np.array([1 / e ** 2 for _, e in vb]); yb = np.array([r for r, _ in vb]); xm = (W * xb).sum() / W.sum(); sl = (W * (xb - xm) * yb).sum() / (W * (xb - xm) ** 2).sum(); es = (W * (xb - xm) ** 2).sum() ** -.5; P(f"slope with lg M_gas: {sl:+.3f} +- {es:.3f} per dex"); RES.update(a=a0, ea=ea, slope=[sl, es, xm])
u = lg >= 12.2; k = u & ~miss; P(f"central galaxies found: {k.sum()} of {u.sum()}; lg (counted / Akino's central relation): sum {math.log10(bc[k].sum() / AB[k].sum()):+.3f}, median {np.median(np.log10(bc[k] / AB[k])):+.3f}, scatter {np.std(np.log10(bc[k] / AB[k])):.2f}; satellites against Akino's total minus central: {math.log10(sat[u].sum() / (A - AB)[u].sum()):+.3f}"); RES["central"] = [math.log10(bc[k].sum() / AB[k].sum()), float(np.median(np.log10(bc[k] / AB[k])))]
# ---------------- second route, variations, mutation
LC = L0 * 10 ** (1.097 * grc + CC); LM = L0.copy(); R2 = {}
def var(lab, tot, use=None): h_, e_, v_ = head(tot, use); R2[lab] = [h_, e_]; P(f"  {lab:75s} {h_:+.3f} +- {e_:.3f}   bins " + " ".join(f"{r:+.3f}" for r, _ in v_))
P("\nother ways to the same number"); b2, s2, _ = allc(mass=LC); var("SECOND ROUTE: light x colour-based ratio", np.where(miss, AB, b2) + s2); b2, s2, _ = allc(mode="assigned"); var("the table's own redshifts for galaxies without spectra", np.where(miss, AB, b2) + s2)
b2, s2, _ = allc(mass=L0 * 10 ** 0); ub = np.array([UZ(g["z"]) for g in GA]); var("light x one Chabrier burst ratio for every galaxy", np.where(miss, AB, b2 * ub) + s2 * ub); b2, s2, _ = allc(mass=MSF * 10 ** ZERO); var("the column's own (FastSpecFit) mass scale", np.where(miss, AB, b2) + s2); b2, s2, _ = allc(cut=1e10); var("like for like with Akino: only galaxies above 1e10, no faint end", np.where(miss, AB, b2) + s2)
for al in (-.9, -1.2): b2, s2, _ = allc(al=al); var(f"faint end alpha {al}", np.where(miss, AB, b2) + s2)
for c in (1.8, 3.8): b2, s2, _ = allc(c=c); var(f"satellites' concentration {c} (sphere/cylinder {dproj(c):.3f}; 2.8: {dproj(2.8):.3f})", np.where(miss, AB, b2) + s2)
G3 = [gather(ra[j], de[j], zc[j], r5[j] / 1e3, p, ring=(3., 5.)) for j, p in zip(J, ph)]; b2, s2, _ = allc(G3); var("background ring 3 to 5 Mpc", np.where(miss, AB, b2) + s2)
var("z < 0.12", TOT, zc[J] < .12); var("z >= 0.12", TOT, zc[J] >= .12); var("contamination flag < 0.1", TOT, pc[J] < .1); var("spectroscopic cluster redshifts only", TOT, ~ph); dn = np.array([covered(ra[j], de[j], zc[j], r5[j] / 1e3, 400) for j in J]); var("denser coverage (400 per deg2)", TOT, dn); var("M500 above 1e14", TOT, M5 > 1e14); RES["variations"] = R2
rg = np.random.default_rng(80); SR = []; n0 = 0
for kk, (j, p) in enumerate(zip(J, ph)):
    m = 0
    while m < 5:
        n0 += 1; t = rg.integers(len(G["RA"])); a_, d_ = G["RA"][t] + rg.uniform(-.7, .7) / math.cos(math.radians(G["DEC"][t])), G["DEC"][t] + rg.uniform(-.7, .7)
        if covered(a_, d_, zc[j], r5[j] / 1e3): g = gather(a_, d_, zc[j], r5[j] / 1e3, p); b, s, *_ = count(g, STK, MSF); SR.append(((0 if not np.isfinite(b) else b) + s, kk)); m += 1
SR = np.array(SR); f = SR[:, 0].reshape(-1, 5).mean(1); real = np.where(miss, 0, cen)[u].sum() + sat[u].sum(); bs = [f[u][rng.integers(0, u.sum(), u.sum())].sum() for _ in range(2000)]; P(f"\nMUTATE: same clusters at random covered positions: {f[u].sum() / real:+.4f} +- {np.std(bs) / real:.4f} of the real sum: {'BITES' if abs(f[u].sum()) < 2 * np.std(bs) and abs(f[u].sum()) < .05 * real else 'CHECK'}"); RES["mutate"] = [f[u].sum() / real, float(np.std(bs) / real)]
with open(os.path.join(HERE, "cld08_clusters.tsv"), "w") as o:
    o.write("name\tz\tz_type\tlgMgas\tlgM500\tR500_kpc\tn_members\tlg_central\tlg_total\tlg_Akino_total\n")
    for j, g, x_, M, b, t, a_, r in zip(J, GA, lg, M5, bc, TOT, A, raw): o.write(f"{nm[j]}\t{g['z']:.4f}\t{ty[j]}\t{x_:.3f}\t{math.log10(M):.3f}\t{r5[j]:.0f}\t{r[4]}\t{math.log10(b) if np.isfinite(b) else float('nan'):.3f}\t{math.log10(max(t, 1e9)):.3f}\t{math.log10(a_):.3f}\n")
json.dump(RES, open(os.path.join(HERE, "cld08_count.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld08_count.out"), "w").write("\n".join(OUT) + "\n")
