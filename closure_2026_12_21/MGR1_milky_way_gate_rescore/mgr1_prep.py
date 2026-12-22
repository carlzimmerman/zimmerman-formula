#!/usr/bin/env python3
"""MGR1 prep: the star-level numbers behind SB1's Gaia DR4 curve, by SB1's own functions, seeds and order of draws (sb1_curve_a2.py, sha256 4b431be2..., unedited), so that the curve can be
recomputed for another density slope.  python3 -B mgr1_prep.py OU.fits SB1_PM_DR4.csv OUT.npz     inputs and output outside the repository. No score is computed here."""
import hashlib, importlib.util, json, math, os, sys, time
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); SRC = os.path.join(ROOT, "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py")
assert hashlib.sha256(open(SRC, "rb").read()).hexdigest() == "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa", "sb1_curve_a2.py is not the pinned file"
cat, pmf, out = sys.argv[1:4]; sys.argv = [SRC]; _s = importlib.util.spec_from_file_location("sb1", SRC); B = importlib.util.module_from_spec(_s); _s.loader.exec_module(B); t0 = time.time()
D = B.load(cat); pm = np.genfromtxt(pmf, delimiter=",", names=True)
with open(pmf, encoding="utf-8") as fh: col = fh.readline().strip().split(",").index("source_id"); ids = [int(l.split(",")[col]) for l in fh if l.strip()]
idx = {s: i for i, s in enumerate(ids)}; take = np.array([idx.get(int(s), -1) for s in D["sid"]]); c = np.clip(take, 0, None)
for k in ("pmra", "pmdec"): D[k] = np.where(take >= 0, pm[k][c], np.nan); D["e" + k] = np.where(take >= 0, pm[k + "_error"][c], np.nan)
D["rho"] = np.where(take >= 0, pm["pmra_pmdec_corr"][c], np.nan)
good = np.isfinite(D["plx"]) & (D["plx"] > 0) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["rv"]) & np.isfinite(D["alpha"]); D = {k: v[good] for k, v in D.items()}
R, phi, z, vR, vphi, vz = B.to_cyl(D["ra"], D["dec"], D["plx"], D["pmra"], D["pmdec"], D["rv"]); dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))
disc = (D["alpha"] < B.ALPHA_MAX) & (np.abs(vz) < B.VZ_MAX) & ((np.abs(z) < B.ZMAX) | (np.abs(z) / R < B.TAN6)) & (dphi < B.WEDGE) & (R > B.RMIN); sel = {k: v[disc] for k, v in D.items()}; R, phi, z, vR, vphi, vz = (x[disc] for x in (R, phi, z, vR, vphi, vz))
rng = np.random.default_rng(B.SEED); n = len(R); NMC = B.NMC; e1 = rng.standard_normal((NMC, n)); e2 = rng.standard_normal((NMC, n))
pa = sel["pmra"] + sel["epmra"] * e1; pd = sel["pmdec"] + sel["epmdec"] * (sel["rho"] * e1 + np.sqrt(np.clip(1 - sel["rho"] ** 2, 0, None)) * e2); pl = sel["plx"] + sel["eplx"] * rng.standard_normal((NMC, n)); pl = np.where(pl > .01, pl, .01); rv = sel["rv"] + sel["erv"] * rng.standard_normal((NMC, n))
t = lambda A: np.broadcast_to(A, (NMC, n)).ravel(); _, _, _, mR, mP, _ = B.to_cyl(t(sel["ra"]), t(sel["dec"]), pl.ravel(), pa.ravel(), pd.ravel(), rv.ravel()); CRR, Cpp = mR.reshape(NMC, n).var(axis=0), mP.reshape(NMC, n).var(axis=0)
boots = np.array([rng.integers(0, n, n) for _ in range(B.NBOOT)], dtype=np.int32); np.savez(out, R=R, th=-np.degrees(np.angle(np.exp(1j * (phi - math.pi)))), z=z, vR=vR, vphi=vphi, vz=vz, CRR=CRR, Cpp=Cpp, boots=boots, sid=sel["sid"], plx=sel["plx"], eplx=sel["eplx"], edges=np.array(B.bins_for(R)))
print(f"MGR1 prep: {len(good)} rows, {int(good.sum())} finite, disc sample {n}; {time.time() - t0:.0f} s")
