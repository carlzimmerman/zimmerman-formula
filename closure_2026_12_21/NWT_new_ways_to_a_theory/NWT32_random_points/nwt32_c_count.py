#!/usr/bin/env python3
"""NWT32 part C step 1: neighbour counts around list V8, with the record's counting block (ISO1's iso1_nb.py, executed read-only as SYN13 does it, blank masses filled with MASS_BEST).
The lenses are counted in PARTS independent parts and added. python3 nwt32_c_count.py PART PARTS -> cache/nb_PART.npz. Counts only.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
from astropy.io import fits
part, parts = int(sys.argv[1]), int(sys.argv[2]); ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb.py")
s = open(ISO).read().replace("finish(1)", "raise SystemExit('ISO1 check failed')"); i1 = s.index("# ---------------- SLS1's neighbour counting"); i2 = s.index("# ---------------- (b) known answer"); N = {"__file__": ISO, "__name__": "iso1_nb_lib"}; exec(compile(s[:i1], ISO, "exec"), N)
MED = N["lM_"]; best = np.array(fits.open(os.path.join(DD, "KiDS_DR4_brightsample_LePhare.fits"))[1].data["MASS_BEST"], "f8") + 0.15; bl = ~(MED > 7) & (best > 7); lM = MED.copy(); lM[bl] = best[bl]; N["lM_"] = lM; exec(compile(s[i1:i2], ISO, "exec"), N)
l = np.load(os.path.join(C, "lens.npz")); lm = l["lM"] - 0.095; row = l["row"]; inp = np.isin(row, N["ip"]); q = np.flatnonzero(inp & (l["mbin"] >= 0)); print(f"V8 lenses in the counting pool: {inp.sum():,} of {len(row):,}", flush=True)
pat = N["assign_patches"](l["ra"], l["dec"]); q = q[np.random.default_rng(5).permutation(len(q)) % parts == part]; q.sort(); ur = N["ur_"][row]; ur = np.where(np.isfinite(ur), ur, 2.0); typ = np.where(ur > 2.0, 1, 0)
o, sm, npr = N["count"](dict(z=l["z"][q], chi=N["DC_iso"](np.append(l["z"], N["zP"].max()))[:-1][q], typ=typ[q], Mgal=N["mgal_of"](lm[q]), patch=pat[q], catl=row[q], ur=ur[q]))
np.savez_compressed(os.path.join(C, f"nb_{part}.npz"), **{k: o[k] for k in ("Ng", "RHO", "ME", "ex230")}); print(f"part {part}: {len(q):,} lenses, excess baryons per lens {float((o['ex230'].astype('f8').sum((0,1))*10**(o['ME'][:-1]+.05)).sum()/len(q)):.3e}", flush=True)
