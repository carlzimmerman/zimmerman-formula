#!/usr/bin/env python3
"""SB1: the record's self-built Milky Way circular-velocity curve (FROZEN_CRITERIA.md 76de9a3cd8, AMENDMENT_A1.md 3004ed1287).
THIS IS sb1_curve_a2.py (AMENDMENT_A2.md, A2.10): sb1_curve.py with the DR4 identifier read corrected and nothing else changed.

    python3 -B sb1_curve.py --catalog OU.fits --run dr3            the DR3 gate against Ou+24 Table 1
    python3 -B sb1_curve.py --catalog OU.fits --run dr3 --mutate   v_phi x 1.05: the gate must FAIL (bites)
    python3 -B sb1_curve.py --catalog OU.fits --run dr4 --pm DR4_PM.csv   only after a PASS is written and hashed

Outputs go next to this file: sb1_<run>[_MUTATE].out / .json. No Gaia DR4 row is read in --run dr3.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import hashlib, json, math, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
import numpy as np
from astropy.io import fits
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = sys.argv[1:]
def opt(k, d=None): return ARGS[ARGS.index(k) + 1] if k in ARGS else d
RUN = opt("--run", "dr3"); MUT = "--mutate" in ARGS; TAG = f"sb1_{RUN}" + ("_MUTATE" if MUT else "")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

# ---- frozen constants (FROZEN_CRITERIA section 3, Ou+24) ----
R0, ZSUN = 8.178, 0.0208                    # kpc
VSUN = (5.1, 247.3, 7.8)                    # km/s, Ou+24 (v_x, v_y, v_z)
ALPHA_MAX, VZ_MAX, ZMAX, TAN6, WEDGE = 0.12, 100.0, 1.0, math.tan(math.radians(6.0)), 30.0
RMIN, BINW, NMIN, HNU = 6.0, 0.5, 5, 3.0
NBOOT, NMC, SEED = 100, 50, 20261125
MUT_FAC = 1.05

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""): h.update(c)
    return h.hexdigest()

def frame():
    return Galactocentric(galcen_distance=R0 * u.kpc, z_sun=ZSUN * u.kpc,
                          galcen_v_sun=CartesianDifferential(list(VSUN) * (u.km / u.s)))

def to_cyl(ra, dec, plx, pmra, pmdec, rv):
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=(1.0 / plx) * u.kpc, pm_ra_cosdec=pmra * u.mas / u.yr,
                 pm_dec=pmdec * u.mas / u.yr, radial_velocity=rv * u.km / u.s, frame="icrs").transform_to(frame())
    x, y, z = c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)
    vx, vy, vz = c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)
    R = np.hypot(x, y); phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R           # astropy: Sun at x = -R0 moving toward +y, so x*vy - y*vx < 0 for disc rotation; sign flipped so v_phi > 0 (run 1 had it unflipped: K3 caught it)
    return R, phi, z, vR, vphi, vz

def load(path):
    d = fits.open(path, memmap=True)[1].data
    cols = dict(ra=d["ra_g3"], dec=d["dec_g3"], plx=d["spec_parallax"], eplx=d["spec_parallax_err"],
                pmra=d["GAIAEDR3_PMRA"], epmra=d["GAIAEDR3_PMRA_ERROR"], pmdec=d["GAIAEDR3_PMDEC"],
                epmdec=d["GAIAEDR3_PMDEC_ERROR"], rho=d["pmra_pmdec_corr"], rv=d["VHELIO_AVG"], erv=d["VERR"],
                alpha=d["ALPHA_M"], vr_ou=d["vr"], vphi_ou=d["vphi"], vz_ou=d["vz"], sid=d["GAIAEDR3_SOURCE_ID_x"])
    return {k: np.asarray(v).astype(np.int64 if k == "sid" else np.float64) for k, v in cols.items()}

def bins_for(R):
    edges = list(np.arange(RMIN, R.max() + BINW, BINW)); out = []; i = 0
    while i < len(edges) - 1:
        j = i + 1
        while j < len(edges) - 1 and ((R >= edges[i]) & (R < edges[j])).sum() < NMIN: j += 1
        if ((R >= edges[i]) & (R < edges[j])).sum() >= NMIN: out.append((edges[i], edges[j]))
        i = j
    return out

def curve(R, vR, vphi, CRR, Cpp, edges):
    Rm, vR2, vp2 = [], [], []
    for a, b in edges:
        m = (R >= a) & (R < b)
        Rm.append(R[m].mean()); vR2.append(np.mean(vR[m] ** 2) - np.mean(CRR[m])); vp2.append(np.mean(vphi[m] ** 2) - np.mean(Cpp[m]))
    Rm, vR2, vp2 = map(np.array, (Rm, vR2, vp2))
    ok = vR2 > 0
    import os as _o
    if _o.environ.get("DIAG_RMAX"): ok = ok & (Rm < float(_o.environ["DIAG_RMAX"]))
    if _o.environ.get("DIAG_PRINT"): print("DIAG vR2 by bin:", [(round(r,1), round(v,0)) for r, v in zip(Rm, vR2)][-6:])
    A, B = np.polyfit(Rm[ok], np.log(vR2[ok]), 1)        # ln <v_R^2> = A R + B  ->  scale length h = -1/A
    h = -1.0 / A if A < 0 else float("inf")
    vc2 = vp2 - vR2 * (1.0 - Rm / HNU - Rm / h)
    return Rm, np.sqrt(np.clip(vc2, 0, None)), h

def slope(R, v, lo=15.0, hi=27.5):
    m = (R >= lo) & (R <= hi) & (v > 0)
    return float(np.polyfit(np.log(R[m]), np.log(v[m]), 1)[0]) if m.sum() >= 3 else float("nan")

def main():
    cat = opt("--catalog")
    P(f"SB1 {RUN}{' MUTATE' if MUT else ''}: catalogue sha256 {sha(cat)[:16]}; criteria 76de9a3cd8, A1 3004ed1287")
    P("kappa = 1/2 FITTED; not theory closed. Nothing here says the data favour the framework.")
    D = load(cat); N0 = len(D["ra"]); P(f"rows {N0}")
    if RUN == "dr4":
        pm = np.genfromtxt(opt("--pm"), delimiter=",", names=True)
        with open(opt("--pm"), encoding="utf-8") as fh:   # A2.10: identifiers as exact integers; float64 cannot hold a 19-digit Gaia id
            col = fh.readline().strip().split(",").index("source_id")
            ids = [int(ln.split(",")[col]) for ln in fh if ln.strip()]
        if len(ids) != np.atleast_1d(pm["pmra"]).size: raise SystemExit("A2.10: identifier rows do not match the proper-motion rows")
        idx = {s: i for i, s in enumerate(ids)}
        take = np.array([idx.get(int(s), -1) for s in D["sid"]])
        for k in ("pmra", "pmdec"):
            D[k] = np.where(take >= 0, pm[k][np.clip(take, 0, None)], np.nan); D["e" + k] = np.where(take >= 0, pm[k + "_error"][np.clip(take, 0, None)], np.nan)
        D["rho"] = np.where(take >= 0, pm["pmra_pmdec_corr"][np.clip(take, 0, None)], np.nan)
    good = np.isfinite(D["plx"]) & (D["plx"] > 0) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["rv"]) & np.isfinite(D["alpha"])
    for k in D: D[k] = D[k][good]
    P(f"finite astrometry, parallax > 0, rv, alpha: {good.sum()}")
    R, phi, z, vR, vphi, vz = to_cyl(D["ra"], D["dec"], D["plx"], D["pmra"], D["pmdec"], D["rv"])
    # K2: the Sun's own velocity in the frame
    s = SkyCoord(x=-R0 * u.kpc, y=0 * u.kpc, z=ZSUN * u.kpc, v_x=VSUN[0] * u.km / u.s, v_y=VSUN[1] * u.km / u.s, v_z=VSUN[2] * u.km / u.s, frame=frame())
    k2 = max(abs(s.v_x.to_value(u.km / u.s) - VSUN[0]), abs(s.v_y.to_value(u.km / u.s) - VSUN[1]))
    P(f"K2 frame round trip of the solar velocity: {k2:.3g} km/s -> {'PASS' if k2 <= 0.01 else 'FAIL'}")
    # disc sample
    dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))     # Sun sits at phi = pi
    disc = (D["alpha"] < ALPHA_MAX) & (np.abs(vz) < VZ_MAX) & ((np.abs(z) < ZMAX) | (np.abs(z) / R < TAN6)) & (dphi < WEDGE) & (R > RMIN)
    P(f"disc sample: {disc.sum()} (Ou+24: 33,335)")
    if RUN == "dr3":
        dvr, dvp, dvz = [np.median(np.abs(a[disc] - b[disc])) for a, b in ((vR, D["vr_ou"]), (vphi, -D["vphi_ou"]), (vz, D["vz_ou"]))]
        sgn = np.median(np.sign(D["vphi_ou"][disc]))
        k3 = max(dvr, dvp, dvz) <= 0.5
        P(f"K3 frame vs Ou's columns (median |diff|): vR {dvr:.3f}, vphi {dvp:.3f} (Ou's vphi sign {sgn:+.0f}), vz {dvz:.3f} km/s -> {'PASS' if k3 else 'FAIL'}")
        if not k3:
            P("K3 FAILED: SB1 is not reproducing Ou's frame; the lane stops before the gate (A1)."); finish(dict(K3=False)); return 1
    sel = {k: v[disc] for k, v in D.items()}; R, phi, z, vR, vphi, vz = R[disc], phi[disc], z[disc], vR[disc], vphi[disc], vz[disc]
    if MUT: vphi = vphi * MUT_FAC; P(f"MUTATE: v_phi x {MUT_FAC}")
    # measurement covariance per star by Monte Carlo (Eilers+19 Eq. 5)
    rng = np.random.default_rng(SEED); n = len(R)
    e1 = rng.standard_normal((NMC, n)); e2 = rng.standard_normal((NMC, n))
    pa = sel["pmra"] + sel["epmra"] * e1; pd = sel["pmdec"] + sel["epmdec"] * (sel["rho"] * e1 + np.sqrt(np.clip(1 - sel["rho"] ** 2, 0, None)) * e2)
    pl = sel["plx"] + sel["eplx"] * rng.standard_normal((NMC, n)); pl = np.where(pl > 0.01, pl, 0.01)
    rv = sel["rv"] + sel["erv"] * rng.standard_normal((NMC, n))
    t = lambda A: np.broadcast_to(A, (NMC, n)).ravel()
    _, _, _, mR, mP, _ = to_cyl(t(sel["ra"]), t(sel["dec"]), pl.ravel(), pa.ravel(), pd.ravel(), rv.ravel())
    mR, mP = mR.reshape(NMC, n), mP.reshape(NMC, n)
    if MUT: mP = mP * MUT_FAC
    CRR, Cpp = mR.var(axis=0), mP.var(axis=0)
    edges = bins_for(R)
    Rm, vc, h = curve(R, vR, vphi, CRR, Cpp, edges)
    P(f"bins {len(edges)}; <v_R^2> scale length {h:.1f} kpc (Ou+24 ~25)")
    boots = []
    for b in range(NBOOT):
        ii = rng.integers(0, n, n); eb = edges
        _, vcb, _ = curve(R[ii], vR[ii], vphi[ii], CRR[ii], Cpp[ii], eb); boots.append(vcb)
    boots = np.array(boots); lo, hi = np.nanpercentile(boots, 16, axis=0), np.nanpercentile(boots, 84, axis=0)
    for i, (a, b) in enumerate(edges):
        P(f"  R {Rm[i]:6.2f} [{a:.1f},{b:.1f})  v_c {vc[i]:7.2f}  +{hi[i] - vc[i]:5.2f} -{vc[i] - lo[i]:5.2f}  N {int(((R >= a) & (R < b)).sum())}")
    res = dict(R=Rm.tolist(), vc=vc.tolist(), lo=lo.tolist(), hi=hi.tolist(), edges=edges, h_vR2=h, n_disc=int(n))
    s_sb1 = slope(Rm, vc); s_boot = np.array([slope(Rm, bb) for bb in boots]); es = float(np.nanstd(s_boot))
    res.update(slope_15_27p5=s_sb1, slope_err=es, slope_15_22=slope(Rm, vc, 15.0, 22.0))
    if RUN == "dr3":
        T = json.load(open(os.path.join(HERE, "ou24_table1.json")))["rows"]; K1 = sum(r["N"] for r in T) == 33335
        P(f"K1 Ou+24 Table 1 transcription: star counts sum to {sum(r['N'] for r in T)} -> {'PASS' if K1 else 'FAIL'}")
        chi, worst, npres = [], 0.0, 0
        for r in T:
            if not (Rm.min() <= r["R"] <= Rm.max()): continue
            v = float(np.interp(r["R"], Rm, vc)); vlo = float(np.interp(r["R"], Rm, lo)); vhi = float(np.interp(r["R"], Rm, hi))
            so = r["sig_plus"] if v > r["vc"] else r["sig_minus"]; ss = 0.5 * (vhi - vlo)
            sig = math.hypot(so, ss); dz = (v - r["vc"]) / sig; chi.append(dz * dz); worst = max(worst, abs(dz)); npres += 1
        RO = np.array([r["R"] for r in T]); VO = np.array([r["vc"] for r in T]); s_ou = slope(RO, VO)
        c1 = npres > 0 and np.sum(chi) / npres <= 1.5; c2 = worst <= 3.0; c3 = npres >= 33; c4 = abs(s_sb1 - s_ou) <= es
        gate = bool(K1 and c1 and c2 and c3 and c4)
        P(f"GATE: chi2/N {np.sum(chi) / max(npres, 1):.2f} (<= 1.5: {c1}); worst bin {worst:.2f} sigma (<= 3: {c2}); radii present {npres}/37 (>= 33: {c3}); slope 15-27.5 SB1 {s_sb1:.3f} +- {es:.3f} vs Ou {s_ou:.3f} (within 1 sigma: {c4})")
        P(f"GATE {'PASS' if gate else 'FAIL'}" + (" (MUTATE run: a PASS here means the gate does not bite)" if MUT else ""))
        res.update(gate=dict(chi2N=float(np.sum(chi) / max(npres, 1)), worst=worst, present=npres, slope_ou=s_ou, c1=bool(c1), c2=bool(c2), c3=bool(c3), c4=bool(c4), K1=bool(K1), PASS=gate))
    finish(res)
    return (0 if res.get("gate", {}).get("PASS", True) else 1) if not MUT else (1 if not res["gate"]["PASS"] else 0)

def finish(res):
    json.dump(res, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    sys.exit(main())
