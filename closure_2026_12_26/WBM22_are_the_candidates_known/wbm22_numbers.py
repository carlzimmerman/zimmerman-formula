"""WBM22 step 2: do the 338 numbers exist in Gaia DR3 and DR2, as the same star (1 arcsec after motion, 1 mag)? These big tables take one number a call. argv: dr3 | dr2 (resumable). Prints counts only."""
from wbm22_lib import *
C = stars(); w = sys.argv[1]; T = {"dr3": ("I/355/gaiadr3", 2016.0, "Source,RA_ICRS,DE_ICRS,Gmag,RUWE,IPDfmp,NSS,Dup"), "dr2": ("I/345/gaia2", 2015.5, "Source,RA_ICRS,DE_ICRS,Gmag")}[w]
F = OUT / ("numbers_%s.json" % w); A = json.loads(F.read_text()) if F.exists() else {}; KNOWN = "4472832130942575872"  # Barnard's star, in both releases


def one(s, u):
    r = rows(curl(u, ["-source=" + T[0], "-out=" + T[2], "Source=" + s], 60)); return None if r is None else r


if __name__ == "__main__":
    dead = 0
    for s in [str(i) for i in C["id"]]:
        if s in A: continue
        for u in URLS[::-1]:
            r = one(s, u)
            if r == [] and not one(KNOWN, u): r = None                    # an empty answer counts only if the same server still finds a known star
            if r is not None: break
        if r is None: dead += 1
        else: A[s] = r[0] if r else {}; F.write_text(json.dumps(A)); dead = 0
        if dead >= 5: print("five stars in a row without an answer: stopping, resumable", flush=True); break
    n = ok = 0
    for i, s in enumerate(map(str, C["id"].tolist())):
        r = A.get(s)
        if not r: continue
        n += 1; dt = T[1] - 2017.5; c = np.cos(np.radians(C["dec"][i])); x = (float(r["RA_ICRS"]) - C["ra"][i]) * c * 3600 - C["pmra"][i] * dt / 1e3; y = (float(r["DE_ICRS"]) - C["dec"][i]) * 3600 - C["pmdec"][i] * dt / 1e3
        if np.hypot(x, y) < 1 and abs(float(r["Gmag"] or 99) - C["phot_g_mean_mag"][i]) < 1: ok += 1
    print(w, "answered", len(A), "of", len(C["id"]), "| number exists", n, "| same star", ok)
