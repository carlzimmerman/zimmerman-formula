"""SMD2, step 1: which way of turning a redshift into a distance is best near the WALLABY fields? No rotation speed is read, of any galaxy.
Judges: galaxies of Cosmicflows-4 (Tully and others 2023, on disk) with a distance from stars or supernovae (tip of the red giants, Cepheids, masers, surface brightness fluctuations, SN Ia). Line-width (Tully-Fisher) and fundamental-plane distances are not used: they lean on speeds.
Ways: sun = speed seen from the Sun over H (WALLABY's own); lg = in the frame of the Local Group; cmb; infall = Mould and others 2000 (Virgo, Great Attractor, Shapley); map300, map150 = SND2's stream map of 2M++ with its two spreads.
nice python3 -W ignore -B smd2_contest.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import os, sys, csv, math; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); EX = os.path.join(REPO, "..", "_external_data"); C = 299792.458
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_23", "SND2_discs_on_tested_distances")); import snd2_map as M
WAYS = ("sun", "lg", "cmb", "infall", "map300", "map150")
def gal(l, b): l, b = np.radians(l), np.radians(b); return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]) @ M.GX      # direction in J2000 axes
APEX_LG, APEX_CMB = 316. * gal(93., -4.), 369.82 * gal(264.021, 48.253)      # Karachentsev and Makarov 1996; Planck 2018
class Flow:
    """distances, in Mpc for H = 100, from the direction and the speed seen from the Sun"""
    def __init__(s): z = np.load(os.path.join(M.PUB, "map.npz")); s.m = object.__new__(M.Map); s.m.v, s.m.d, s.m.beta, s.m.vext = z["v"], z["d"], M.BETA, M.VEXT
    def __call__(s, u, v, way):
        v = np.asarray(v, float); lg = v + u @ APEX_LG; cmb = v + u @ APEX_CMB
        if way == "sun": return v / 100
        if way == "lg": return lg / 100
        if way == "cmb": return cmb / 100
        if way == "infall":
            o = lg.copy()
            for ra, dec, va, fid in ((187.08, 12.67, 957., 200.), (200., -44., 4380., 400.), (202.5, -31., 13600., 85.)):
                c = u @ M.unit(np.array([ra]), np.array([dec]))[0]; r = np.maximum(np.sqrt(lg ** 2 + va ** 2 - 2 * lg * va * c), 150.); o = o + fid * (c + (lg - va * c) / r * np.minimum(va / r, 5.))
            return o / 100
        return 10 ** s.m.distance(u, cmb, sig=float(way[3:]))
def fields():
    """directions of every WALLABY disc that the lag tests read: SMD1's and the ring store's"""
    S = {r["name"]: r for f in ("wallaby_dr2/wallaby_dr2_source_catalogue.csv",) for r in csv.DictReader(open(os.path.join(EX, f)))}
    for f in ("AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv", "AS102.wallaby_pdr2_sourcecatalogue_v01.csv"):
        for r in csv.DictReader(open(os.path.join(REPO, "_external_data", "wrb1", f))): S.setdefault(r["name"], r)
    new = [r["name"] for r in csv.DictReader(open(os.path.join(H, "..", "SMD1_the_lag_in_small_discs", "smd1_discs.csv"))) if r["set"] == "W"]; R = np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True); old = [str(n) for n, q in zip(R["name"], R["src"]) if int(q) == 2]
    n = new + old; ra, dec, d = (np.array([float(S[x][k]) for x in n]) for k in ("ra", "dec", "dist_h")); return n, M.unit(ra, dec), 70 * d, np.arange(len(n)) < len(new)
def cf4():
    o = []
    for l in open(os.path.join(EX, "cosmicflows4", "table2.dat")):
        f = lambda a, b: float(l[a - 1:b].strip() or "nan"); w = [(k, f(a, b), f(c, d)) for k, a, b, c, d in (("TRGB", 103, 107, 109, 112), ("Cepheid", 114, 119, 121, 125), ("maser", 127, 131, 133, 136), ("SBF", 78, 83, 85, 89), ("SNIa", 42, 47, 49, 52))]; w = [q for q in w if q[1] == q[1]]
        if w: q = min(w, key=lambda t: t[2]); o.append((int(l[0:7]), int(l[8:15]), f(23, 27), f(138, 145), f(147, 154), q[0], 10 ** (q[1] / 5 - 5), q[2]))
    k = list(zip(*o)); return dict(pgc=np.array(k[0]), grp=np.array(k[1]), cmb=np.array(k[2]), ra=np.array(k[3]), dec=np.array(k[4]), kind=np.array(k[5]), D=np.array(k[6]), e=np.array(k[7]))
def mad(x): return 1.4826 * np.median(abs(x - np.median(x)))
def judges(F, near=12., emax=.30):
    """one vote for each Cosmicflows group; not our own discs; not within 6 degrees of M87 (the Virgo cluster's own motions)"""
    n, U, V, new = fields(); c = cf4(); u = M.unit(c["ra"], c["dec"]); v = c["cmb"] - u @ APEX_CMB; sep = np.degrees(np.arccos(np.clip(u @ U.T, -1, 1))); m87 = np.degrees(np.arccos(np.clip(u @ M.unit(np.array([187.706]), np.array([12.391]))[0], -1, 1)))
    k = (sep.min(1) < near) & (c["e"] <= emax) & (v > 300) & (v < 6000) & (m87 > 6) & (sep.min(1) > 1 / 60.); return {a: b[k] for a, b in c.items()}, u[k], v[k]
if __name__ == "__main__":
    F = Flow(); c, u, v = judges(F); g = np.unique(c["grp"]); print("judges: %d galaxies in %d groups, %s" % (len(v), len(g), {k: int((c["kind"] == k).sum()) for k in np.unique(c["kind"])}))
    res = {w: np.log10(c["D"]) - np.log10(F(u, v, w)) for w in WAYS}; vote = lambda x: np.array([np.median(x[c["grp"] == q]) for q in g]); V = vote(v); one = {w: vote(res[w]) for w in WAYS}
    print("log(measured distance / distance of the way for H = 100); scatter = 1.48 x middle miss, in dex. H is what makes the middle miss 0")
    for lab, k in (("all", V > 0), ("seen speed below 1200", V < 1200), ("1200 to 2000", (V >= 1200) & (V < 2000)), ("below 2000", V < 2000), ("2000 to 6000", V >= 2000)):
        print("%s: %d groups" % (lab, k.sum()))
        for w in WAYS:
            x = one[w][k]; r = np.random.default_rng(1); b = [mad(r.choice(x, len(x))) for _ in range(500)]; print("   %-7s middle %+.3f (H %.0f)  scatter %.3f +- %.3f   root mean square %.3f" % (w, np.median(x), 100 / 10 ** np.median(x), mad(x), np.std(b), np.sqrt(np.mean((x - np.median(one[w])) ** 2))))
