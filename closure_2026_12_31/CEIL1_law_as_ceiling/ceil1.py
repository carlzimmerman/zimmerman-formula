"""CEIL1: is the law a ceiling? See CRITERIA.md (frozen first)."""
import numpy as np, glob, os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MRT = os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")
ROT = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod")
KPC = 3.0857e19
def table1():
    out = {}
    for line in open(MRT):
        p = line.split()
        if len(p) < 18: continue
        try:
            int(p[1]); D, eD = float(p[2]), float(p[3]); inc, einc = float(p[5]), float(p[6]); Q = int(p[17])
        except ValueError: continue
        out[p[0]] = (D, eD, inc, einc, Q)
    return out
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def galaxies(a0, T):
    res = []
    for f in sorted(glob.glob(os.path.join(ROT, "*_rotmod.dat"))):
        name = os.path.basename(f).replace("_rotmod.dat", "")
        if name not in T: continue
        D, eD, inc, einc, Q = T[name]
        if Q >= 3 or inc < 30: continue
        d = np.loadtxt(f, comments="#")
        if d.ndim == 1: d = d[None, :]
        R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        star = 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb)
        vb2 = Vg * np.abs(Vg) + star
        ok = (vb2 > 0) & (V > 0) & (R > 0)
        gN = vb2 * 1e6 / (R * KPC); gobs = V**2 * 1e6 / (R * KPC)
        deep = ok & (gN < 0.1 * a0)
        n = deep.sum()
        if n < 3: continue
        r = np.mean(np.log10(gobs[deep]) - np.log10(gN[deep] * nu(gN[deep] / a0)))
        sv = np.sqrt(np.mean((2 * eV[deep] / V[deep] / np.log(10))**2) / n)
        sD = eD / D / np.log(10)
        si = 2 / np.tan(np.radians(inc)) * np.radians(einc) / np.log(10)
        sml = 0.5 * 0.1 * np.mean(np.clip(star[deep] / vb2[deep], 0, 1))
        res.append((name, r, np.sqrt(sv**2 + sD**2 + si**2 + sml**2), n))
    return res
def skew(x):
    x = np.asarray(x); m = x.mean(); s = x.std()
    return np.mean((x - m)**3) / s**3
def run(a0, rng):
    G = galaxies(a0, table1())
    r = np.array([g[1] for g in G]); s = np.array([g[2] for g in G]); N = len(r)
    z = (r - np.median(r)) / s
    gam = skew(z); up = int((z > 3).sum()); dn = int((z < -3).sum())
    null = np.array([skew(rng.standard_normal(N)) for _ in range(20000)])
    lo, hi = np.percentile(null, [2.5, 97.5])
    pw = []
    for _ in range(2000):
        m = s * rng.standard_normal(N) - np.abs(rng.normal(0, 0.15, N))
        pw.append(skew((m - np.median(m)) / s))
    pmed = float(np.median(pw)); bites = pmed < lo
    if not bites: verdict = "NOT DECIDED (no power)"
    elif gam > hi or (up >= 3 and up > 3 * dn): verdict = "REFUTED"
    elif gam < lo and dn > up: verdict = "SUPPORTED"
    else: verdict = "NOT DECIDED"
    # intrinsic scatter after errors (method of moments on r)
    tot = np.var(r, ddof=1); err = np.mean(s**2)
    intr = np.sqrt(max(tot - err, 0))
    print(f"a0={a0:.2e}  N={N}  median r={np.median(r):+.3f} dex  sd r={np.sqrt(tot):.3f}  mean err={np.sqrt(err):.3f}  intrinsic={intr:.3f}")
    print(f"  gamma={gam:+.3f}  null 2.5/97.5 = {lo:+.3f}/{hi:+.3f}  n_up3={up} n_dn3={dn}  power median gamma={pmed:+.3f} bites={bites}")
    print(f"  VERDICT: {verdict}")
    srt = sorted(zip(z, [g[0] for g in G], r))
    print("  lowest z:", [(n, round(float(zz), 1), round(float(rr), 2)) for zz, n, rr in srt[:5]])
    print("  highest z:", [(n, round(float(zz), 1), round(float(rr), 2)) for zz, n, rr in srt[-5:]])
    return verdict
if __name__ == "__main__":
    rng = np.random.default_rng(20261231)
    v = [run(a0, rng) for a0 in (0.94e-10, 1.13e-10)]
    print("BOTH FOOTINGS:", v[0] if v[0] == v[1] else "NOT DECIDED (footings disagree: %s / %s)" % tuple(v))
