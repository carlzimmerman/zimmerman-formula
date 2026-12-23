"""KMP3W, AFTER THE FACT: four ways of setting distances. Listed (FASHI's flow model); own cz / 70; mean cz of the disc's group; ALFALFA's distances (its own flow model with groups) for set one.
Groups: 2MRS galaxies of any brightness within 1 Mpc across and 700 km/s; three or more give a mean. python3 -B -W ignore kmp3_after_dist2.py -> kmp3_after_dist2.out"""
from kmp3_lib import *; OUT.clear(); F = fresh()
def cmb(ra, dec, cz): return cz + 369.8 * (B.unit(ra, dec) @ B.unit(np.array([167.94]), np.array([-6.93]))[0])
t = pd.read_csv(os.path.join(TOP, "real_research/data/2mrs_catalog.csv")).dropna(); U = B.unit(t.RAJ2000.values, t.DEJ2000.values); V = cmb(t.RAJ2000.values, t.DEJ2000.values, t.cz.values); sky = cKDTree(U)
def gmean(u, v, own=None):
    """mean velocity of the group round each place"""
    o = v.copy(); hit = np.zeros(len(v), bool)
    for i, l in enumerate(sky.query_ball_point(u, np.clip(70. / np.maximum(v, 700.), 0, .06))):
        l = np.array(l, int); w = V[l][abs(V[l] - v[i]) < 700]
        if len(w) >= 3:
            for _ in range(3): c = np.median(np.r_[w, v[i]]); w = V[l][abs(V[l] - c) < 700]
            if len(w) >= 3: o[i] = np.mean(w); hit[i] = True
    return o, hit
def remass(d, D): d = d.copy(); D = np.maximum(np.asarray(D, float), 5.); dl = 2 * np.log10(D / d.D.values); d["D"] = D; d["lms"] += dl; d["lmhi"] += dl; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); return d[(d.D >= 20) & (d.D <= 120) & (d.mb >= 9) & (d.mb <= 11.5)].reset_index(drop=True)
def put(k, r): say(f"{k:58s} " + "  ".join(f"{o['q']:+.3f} +- {o['err']:.3f}" for o in r[:-1]) + f"   TOGETHER {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f} ({r[-1]['z']:+.1f})  n {r[-1]['n']}")
class BG(L.Big):
    """big galaxies with group velocities for their place and brightness"""
    def __init__(s):
        g, h = gmean(U, V); D = g / 70.; k = (D >= 5) & (D <= 140); M = np.where(k, t.Ktmag.values - 5 * np.log10(np.maximum(D, 1e-3)) - 25, 99); k &= M < -24; s.u, s.D, s.cz, s.M = U[k], D[k], t.cz.values[k], M[k]; s.tree = cKDTree(s.u * s.D[:, None]); s.sky = cKDTree(s.u); s.n = k.sum(); say(f"2MRS galaxies with a group mean: {h.mean():.2f}; big ones {s.n}")
if __name__ == "__main__":
    bg = BG(); ex = (("shape", "size"),)
    hub = lambda d: remass(d, cmb(d.ra, d.dec, d.cz) / 70); grp = lambda d: remass(d, gmean(B.unit(d.ra, d.dec), cmb(d.ra, d.dec, d.cz))[0] / 70)
    for lab, f, big in (("listed", lambda d: d, None), ("own cz / 70", hub, None), ("group mean cz / 70, big galaxies too", grp, bg)):
        P = [prep(f(F[s]), s, big=big) for s in SETS]; put(lab, many(P)); put("   lone", many(P, [p.use & lone(p) for p in P])); put("   line shape and size out", many([prep(f(F[s]), s, big=big, extra=("shape", "size")) for s in SETS])); say("      split: " + show(split([prep(f(F[s]), s, big=big, cut=1e9) for s in SETS])))
    d = F["one"]; h = B.tsv("alfalfa_a100_haynes2018.tsv").drop_duplicates("AGC").set_index("AGC"); DA = d.AGC.astype(str).str.replace(".0", "", regex=False).map(h.Dist); k = (DA > 0).values; say("set one with an ALFALFA distance", int(k.sum()), "; listed less ALFALFA's, Mpc, middle and spread", round(float(np.median(d.D[k] - DA[k])), 1), round(float(np.std(d.D[k] - DA[k])), 1)); a = d[k].reset_index(drop=True)
    for lab, dd in (("set one, listed", a), ("set one, ALFALFA's distances", remass(a, DA[k].values)), ("set one, own cz / 70", hub(a)), ("set one, group mean", grp(a))): put(lab, many([prep(dd, "one")]))
    # old discs the same way
    O = old()
    for lab, f, big in (("OLD discs, listed", lambda d: d, None), ("OLD discs, own cz / 70", hub, None), ("OLD discs, group mean", grp, bg)): put(lab, many([prep(f(O[s]), s, big=big) for s in "FA"]))
    open(HERE + "/kmp3_after_dist2.out", "w").write("\n".join(OUT) + "\n")
