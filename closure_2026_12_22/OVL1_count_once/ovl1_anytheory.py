#!/usr/bin/env python3
"""OVL1, how far does raw cosmic shear let the law reach, for any theory at all? (FROZEN_CRITERIA_LIGHT.md section 10, part B; information only)
    nice -n 5 python3 -W ignore -B ovl1_anytheory.py -> ovl1_anytheory.out, .json
No field equation and no web. Every central galaxy with 3e9 to 1e11 Msun of ordinary matter keeps its counted halo, and light round it feels max(law(b), b + c) out to R_end: extra mass dM(<r) = r^2 (max(law(b), b + c) - b - c) / G, nothing beyond R_end, nothing between galaxies, none round satellites, none in groups. Haloes: Tinker et al. 2008, 200 times critical; halo relation and concentration of the lane.
One-halo terms only (extra with its own halo, extra with itself); extra power over HMcode's = R - 1, dying out by z 2.2 as in ovl1_light.py. Data, fits, robust set, word rule and Planck: ovl1_light.py, library part executed unchanged. Beside the rule: the mean matter round such a halo added to c, once from linear correlations (too little close in), once from HMcode's (too much: it counts the groups that ordinary matter sits in).
Fourth version (section 11): the same count with the law ending where law(b) = e, the web's pull on the galaxy (e = 0.004, 0.008, 0.016 a0). ovl1_light.py run g1 spreads settled matter evenly over the web and does not see this part.
Known answers H1 (halo model power within 35 per cent of HMcode, k 0.2 to 5, z 0.3), H2 (centrals above 1e10 Msun within a factor 1.5 of Baldry et al. 2012), H3 (R_end 0 gives d = 0). kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; sys.argv = [sys.argv[0]]; OUT, RES, BAD = [], {}, []
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"                                              # before numpy, or the forked workers hang
import numpy as np
s = open(os.path.join(HERE, "ovl1_light.py")).read(); G = {"__file__": os.path.join(HERE, "ovl1_light.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 light in the web')], "ovl1_light.py", "exec"), G)
fit, klass, KEEP, KK, Z, Om, h, KG, ZT, SG, LNP, on = (G[k] for k in ("fit", "klass", "KEEP", "KK", "Z", "Om", "h", "KG", "ZT", "SG", "LNP", "on")); ONE = np.ones_like(KK)
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n])
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GN, MS, MPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e22; GMS = GN * MS / MPC ** 2                       # pull in m/s^2 of 1 Msun at 1 Mpc
RHC = 3 * (100 * h * 1e3 / MPC) ** 2 / (8 * math.pi * GN) * MPC ** 3 / MS; RHM = RHC * Om; E2 = lambda z: Om * (1 + z) ** 3 + 1 - Om; law = lambda b, a0: b / 2 + np.sqrt(b * b / 4 + a0 * b)
J = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LM = np.array(J["lgMb"]), np.array(J["lgM200"]["a"])
KL = np.geomspace(1e-4, 80, 3000); FL = os.path.join(G["C"], "linear_power.npz")                                       # linear power in a process of its own: CAMB opens threads, and a pool forked after that hangs
if not os.path.exists(FL): import subprocess; subprocess.run([sys.executable, "-B", "-c", f"import camb, numpy as np; p = camb.CAMBparams(); p.set_cosmology(H0={100 * h}, ombh2={G['ob']}, omch2={G['oc']}, mnu=0.06, omk=0); p.InitPower.set_params(ns={G['ns']}, As=2.1e-9); p.set_matter_power(redshifts=[0.0], kmax=60.0); r = camb.get_results(p); k = np.geomspace(1e-4, 80, 3000); np.savez({FL!r}, P=r.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False, extrap_kmax=200.0).P(0, k) * ({G['S8']} / r.get_sigma8_0()) ** 2)"], check=True)
PL = np.load(FL)["P"]
LGM = np.linspace(9.5, 15.6, 180); M = 10 ** LGM; RL = (3 * M / (4 * math.pi * RHM)) ** (1 / 3); x = KL[None] * RL[:, None]; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; S0 = np.sqrt(np.trapz(PL * W ** 2 * KL ** 3 / (2 * math.pi ** 2), np.log(KL), axis=1)); GR = lambda z: float(np.interp(z, ZT, G["DT"]))
TK = np.log10([200, 300, 400, 600, 800, 1200, 1600, 2400, 3200]); TA, Ta, Tb, Tc = [.186, .2, .212, .218, .248, .255, .26, .26, .26], [1.47, 1.52, 1.56, 1.61, 1.87, 2.13, 2.3, 2.53, 2.66], [2.57, 2.25, 2.05, 1.87, 1.59, 1.51, 1.46, 1.44, 1.41], [1.19, 1.27, 1.34, 1.45, 1.58, 1.8, 1.97, 2.24, 2.44]
def halos(z):
    """dn / dlnM (comoving, per Mpc^3) of haloes of 200 times critical, and their bias (Tinker et al. 2008, 2010)"""
    De = 200 * E2(z) / (Om * (1 + z) ** 3); l = math.log10(De); A, a, b, c = (float(np.interp(l, TK, t)) for t in (TA, Ta, Tb, Tc)); al = 10 ** (-(0.75 / math.log10(De / 75)) ** 1.2); A, a, b = A * (1 + z) ** -0.14, a * (1 + z) ** -0.06, b * (1 + z) ** -al; s = S0 * GR(z); f = A * ((s / b) ** -a + 1) * np.exp(-c / s ** 2); n = f * RHM / M * -np.gradient(np.log(s), np.log(M))
    nu = 1.686 / s; y = l; ex = math.exp(-(4 / y) ** 4); AA, aa, BB, bb, CC, cc = 1 + 0.24 * y * ex, 0.44 * y - 0.88, 0.183, 1.5, 0.019 + 0.107 * y + 0.19 * ex, 2.4; return n, 1 - AA * nu ** aa / (nu ** aa + 1.686 ** aa) + BB * nu ** bb + CC * nu ** cc
conc = lambda m, z: 5.71 * (m / (2e12 / h)) ** -0.084 * (1 + z) ** -0.47; mn = lambda x: np.log1p(x) - x / (1 + x); R200 = lambda m, z: (3 * m / (800 * math.pi * RHC * E2(z))) ** (1 / 3)              # physical Mpc
XG = np.linspace(0, 1, 401)[1:]
def unfw(m, z, k):
    """transform of the halo's mass, cut at R200; k comoving"""
    c, R = conc(m, z), R200(m, z); r = XG * R; q = mn(XG * c) / mn(c); kr = k[:, None] * r[None] * (1 + z); d = np.diff(np.r_[0, q]); mid = np.r_[r[0] / 2, 0.5 * (r[1:] + r[:-1])]; return m * (np.sinc(k[:, None] * mid[None] * (1 + z) / math.pi) * d).sum(1)
KH = np.geomspace(0.02, 60, 70)
def ends(Re, Mb, a0):
    """R_end in Mpc: a number, or "e0.008": where the law's pull of the galaxy alone falls to that many a0"""
    if not isinstance(Re, str): return Re
    e = float(Re[1:]); return math.sqrt(GMS * Mb * (1 + e) / a0) / e
def env(z, kind):
    """correlation function round a halo of bias 1 at r (physical Mpc): linear, or HMcode's"""
    rr = np.geomspace(0.02, 12, 160); Pk = PL * GR(z) ** 2 if kind == "lin" else np.exp(np.interp(np.log(KL), np.log(KG), hm(z))); xi = np.array([np.trapz(Pk * KL ** 3 / (2 * math.pi ** 2) * np.sinc(KL * r * (1 + z) / math.pi) * np.exp(-(KL * 0.02) ** 2), np.log(KL)) for r in rr]); return rr, xi
def hm(z): i = np.interp(z, ZT, np.arange(len(ZT))); j = min(int(i), len(ZT) - 2); u = i - j; f = lambda q: (1 - u) * LNP[q, 3, j] + u * LNP[q, 3, j + 1]; return 0.78 * f(int(np.argmin(abs(SG - 0.8)))) + 0.22 * f(int(np.argmin(abs(SG - 0.85))))
def extra(foot, Re, z, k, sur=False):
    """one-halo extra power, comoving Mpc^3"""
    n, bi = halos(z); a0 = A0[foot]; lo, hi = np.interp(math.log10(3e9), LB, LM), np.interp(11.0, LB, LM); I1 = I2 = 0.0; g = np.linspace(lo, hi, 25); w = np.gradient(g) * math.log(10); w[[0, -1]] /= 1.0; dn = np.exp(np.interp(g, LGM, np.log(n))); bh = np.interp(g, LGM, bi); rr, xi = env(z, sur) if sur else (None, None)
    for lm, wi, ni, b_ in zip(g, w, dn, bh):
        m = 10 ** lm; Mb = 10 ** float(np.interp(lm, LM, LB)); R = R200(m, z); r = np.geomspace(1e-3, ends(Re, Mb, a0), 500); x = r * 1e3 / (2.8 * (Mb / 1e10) ** 0.3); b = GMS * Mb * (1 - (1 + x) * np.exp(-x)) / r ** 2; c = GMS * m * (5.41 / 6.41) * mn(np.minimum(r, R) * conc(m, z) / R) / mn(conc(m, z)) / r ** 2
        if sur: q = np.where(rr > R, 4 * math.pi * RHM * (1 + z) ** 3 * b_ * np.maximum(xi, 0) * rr ** 3, 0); en = np.r_[0, np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(np.log(rr)))]; c = c + GMS * np.interp(r, rr, en) / r ** 2
        dM = np.maximum(law(b, a0) - b - c, 0) * r ** 2 / GMS; kr = k[:, None] * r[None] * (1 + z); D = np.where(kr < 1e-3, -kr ** 2 / 3, np.cos(kr) - np.sinc(kr / math.pi)); t = -np.trapz(dM[None] * D, np.log(r), axis=1); I1 = I1 + wi * ni * unfw(m, z, k) * t; I2 = I2 + wi * ni * t ** 2                                     # integral of -dM d(sin kr / kr)
    return 2 * I1 / RHM ** 2, I2 / RHM ** 2
ZN = (0.0, 0.3, 0.6, 1.1); TAB = {}
def table(foot, Re, share, sur=False):
    if (foot, Re, sur) not in TAB: TAB[foot, Re, sur] = [(extra(foot, Re, z, KH, sur), np.exp(np.interp(np.log(KH), np.log(KG), hm(z)))) for z in ZN]
    return np.array([np.log1p(share * (a + b) / q) for (a, b), q in TAB[foot, Re, sur]] + [np.zeros(len(KH))])
def rgrid(T, K, Zg):
    zs = np.array(ZN + (2.2,)); i = np.clip(np.interp(np.log(K), np.log(KH), np.arange(len(KH))), 0, len(KH) - 1.001); j = np.clip(np.interp(Zg, zs, np.arange(len(zs))), 0, len(zs) - 1.001); return np.exp(on(T, i, j))
if __name__ == "__main__":
    P("OVL1, how far does raw cosmic shear let the law reach, for any theory at all? A count of haloes. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n")
    k = np.array([0.2, 0.5, 1, 2, 3, 5.0]); n, bi = halos(0.3); dl = np.gradient(np.log(M)); U = np.array([unfw(m, 0.3, k) for m in M]); one = (dl * n * (U.T / RHM) ** 2).sum(1); two = np.interp(np.log(k), np.log(KL), PL) * GR(0.3) ** 2; t = (one + two) / np.exp(np.interp(np.log(k), np.log(KG), hm(0.3))); check("H1", bool(np.all(abs(t - 1) < 0.35)), "halo model over HMcode without feedback, z 0.3: " + ", ".join(f"k {a:g} {b:.2f}" for a, b in zip(k, t)))
    n0 = halos(0.0)[0]; ok = LGM >= np.interp(10.0, LB, LM); mine = float(np.trapz(n0[ok], np.log(M[ok]))); lg = np.linspace(10, 12.5, 500); q = 10 ** (lg - 10.66); bal = float(np.trapz(math.log(10) * np.exp(-q) * (3.96e-3 * q ** 0.65 + 0.79e-3 * q ** -0.47), lg)); check("H2", 1 / 1.5 < mine / bal < 1.5, f"centrals above 1e10 Msun: {mine:.2e} per Mpc^3; counted galaxies (all, by stars) {bal:.2e}")
    keepL = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in G["ROW"]]); base = fit(ONE); b0 = dict(free=fit(ONE, free=True)["chi2"], wide=fit(ONE, wide=2.0)["chi2"], noIA=fit(ONE, ia=False)["chi2"], large=fit(ONE, keep=keepL)["chi2"]); m0 = fit(ONE, full=True)["model"]
    def grade(job):
        foot, Re, share, sur = job; T = TAB[job]; R = rgrid(T, KK, Z) if Re else ONE; q = fit(R, full=True); d = q["chi2"] - base["chi2"]; med = float(np.median((q["model"] / m0)[KEEP & (G["IS"] == 0)])); sc = max(med, 1.0) ** 2
        if sur: return dict(d=d)
        rob = dict(free=fit(R, free=True)["chi2"] - b0["free"], wide=fit(R, wide=2.0)["chi2"] - b0["wide"], noIA=fit(R, ia=False)["chi2"] - b0["noIA"], large=fit(R, keep=keepL)["chi2"] - b0["large"], half=fit(1 + (R - 1) / 2)["chi2"] - base["chi2"], cov=fit(R, scale=sc)["chi2"] - fit(ONE, scale=sc)["chi2"]); G["Rgrid"] = lambda run, f, seeds=0, K=KK, Zg=Z: rgrid(T, K, Zg) if Re else np.ones_like(K); r = G["planck"]("any", foot)[1]
        return dict(d=d, robust=rob, word=klass(d, list(rob.values())), planck=r, passes=abs(r - 1) <= 0.048, sigma8=q["sigma8"], logT=q["logT"])
    RE = (100, 200, 300, 500, 700, 1000, 3000); JOB = [("canonical", 0, 1.0, False)] + [(f, a, b, c) for f in A0 for b, c in ((1.0, False), (0.25, False), (1.0, "lin"), (1.0, "nl")) for a in RE]
    EE = ("e0.004", "e0.008", "e0.016"); JOB += [(f, a, 1.0, False) for f in A0 for a in EE]
    for f, a, b, c in JOB: TAB[f, a, b, c] = table(f, a if isinstance(a, str) else a / 1e3, b, c) if a else np.zeros((5, len(KH)))
    import multiprocessing as mp
    with mp.get_context("fork").Pool(5) as pool: ANS = pool.map(grade, JOB, chunksize=1)
    A = dict(zip(JOB, ANS)); check("H3", abs(ANS[0]["d"]) < 1e-6, f"R_end 0: d {ANS[0]['d']:+.1e}")
    for f in A0:
        for b, nm in ((1.0, "every such galaxy"), (0.25, "one galaxy in four")):
            P(""); good = []
            for a in RE:
                g = A[f, a, b, False]; T = TAB[f, a, b, False]; RES[f"{f}|{b}|{a}"] = g; g.update({q: A[f, a, 1.0, q]["d"] for q in ("lin", "nl")} if b == 1 else {}); good.append(g["word"] == "CONSISTENT"); P(f"[{f}] law round {nm} out to {a:4d} kpc: extra power at z 0.3, k 0.3 / 1 / 3 / 10: " + " / ".join(f"{100 * math.expm1(np.interp(math.log(q), np.log(KH), T[1])):+.1f}" for q in (0.3, 1, 3, 10)) + f" per cent; d {g['d']:+.1f}; robust " + ", ".join(f"{k} {v:+.1f}" for k, v in g["robust"].items()) + f" -> {g['word']}; Planck {100 * (g['planck'] - 1):+.1f} per cent ({'passes' if g['passes'] else 'FAILS'})" + (f"; beside the rule, with the mean surroundings in c: d {A[f, a, 1.0, 'lin']['d']:+.1f} (linear), {A[f, a, 1.0, 'nl']['d']:+.1f} (HMcode)" if b == 1 else ""))
            far = next((RE[i - 1] if i else 0 for i in range(len(RE)) if not good[i]), RE[-1]); RES[f"{f}|{b}|far"] = far; P(f"[{f}] {nm}: shear is CONSISTENT out to R_end {far} kpc")
    P("\nFourth version, information only: every such galaxy has the law out to where law(b) = e, the web's pull on it")
    for f in A0:
        for a in EE:
            g = A[f, a, 1.0, False]; T = TAB[f, a, 1.0, False]; RES[f"{f}|{a}"] = g; P(f"[{f}] e {a[1:]} a0 (law ends at {1e3 * ends(a, 1e10, A0[f]):.0f} kpc round 1e10, {1e3 * ends(a, 1e11, A0[f]):.0f} kpc round 1e11 Msun): extra power at z 0.3, k 0.3 / 1 / 3 / 10: " + " / ".join(f"{100 * math.expm1(np.interp(math.log(q), np.log(KH), T[1])):+.1f}" for q in (0.3, 1, 3, 10)) + f" per cent; d {g['d']:+.1f}; robust " + ", ".join(f"{k} {v:+.1f}" for k, v in g["robust"].items()) + f" -> {g['word']}; Planck {100 * (g['planck'] - 1):+.1f} per cent ({'passes' if g['passes'] else 'FAILS'})")
    P(f"\nknown answers failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, "ovl1_anytheory.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "ovl1_anytheory.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
