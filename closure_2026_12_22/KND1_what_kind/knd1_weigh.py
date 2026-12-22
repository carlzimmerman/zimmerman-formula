#!/usr/bin/env python3
"""KND1 step 4 (FROZEN_CRITERIA.md part 2): weigh the stars by the motions inside, under the law. python3 -W ignore -B knd1_weigh.py check | real -> knd1_weigh_check.out | knd1_weigh.npz (outside git; used by knd1_real.py). kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from knd1_core import *; from astropy.io import fits
def baryons(Mt, rk, a0):
    """baryons (Msun) inside r (kpc) that give the total pull of Mt under the law"""
    g = G * MS * Mt / (rk * KPC) ** 2; return Mt * g / (g + a0)
def maps(tb=4, lmw=False):
    J = fits.open(os.path.join(REPO_, "_external_data", "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); m = PR["mi"]; j, t = J[1].data[m], J[tb].data[m]; Mt = 10 ** np.array(t["log_Mt_rhalf"], float); r = np.array(t["rhalf_arcsec"], float) / 206265 * np.array(j["DA"], float) * 1e3; lm = PR["mlw"] if lmw else PR["mlm"]; return dict(Mt=Mt, r=r, lm=lm, red=PR["mred"].astype(bool), S=np.log10(np.array(j["Sigma_Re"], float)), z=np.array(j["z"], float), Q=np.array(j["Qual"]), ok=np.isfinite(Mt) & (Mt > 1e8) & (r > 0) & np.isfinite(lm))
def weigh(foot, S0, host, tb=4, lmw=False, keep=lambda d: True, nb=1000, seed=5):
    """W per colour at the hosts' mix. host: dict(red, S, lm, w). Returns {colour: (draws), slope}"""
    d = maps(tb, lmw); k = d["ok"] & keep(d); y = np.log(2 * baryons(d["Mt"], d["r"], A0[foot]) / 10 ** np.where(k, d["lm"], 11.)); rng = np.random.default_rng(seed); o = {}
    for q, c in (("red", True), ("blue", False)):
        g = np.flatnonzero(k & (d["red"] == c)); A = np.c_[np.ones(len(g)), d["S"][g] - S0, d["lm"][g] - 11.1]; Y = y[g]; h = (host["red"] == c) & (host["w"] > 0); H = np.c_[np.ones(h.sum()), host["S"][h] - S0, host["lm"][h] - 11.1]; W, sl, sd = [], [], []
        for b in range(nb + 1):
            i = np.arange(len(g)) if b == 0 else rng.integers(0, len(g), len(g)); B = np.linalg.lstsq(A[i], Y[i], rcond=None)[0]; e = Y[i] - A[i] @ B; cl = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e))); B = np.linalg.lstsq(A[i][cl], Y[i][cl], rcond=None)[0]; s = (Y[i][cl] - A[i][cl] @ B).std(); W.append(np.average(np.exp(.5 * (H @ B)), weights=host["w"][h]) ** 2 * np.exp(s * s / 4)); sl.append(B[1] / LN10); sd.append(s)
        o[q] = dict(W=np.array(W), slope=np.array(sl), n=len(g), scatter=sd[0])
    return o
if __name__ == "__main__" and sys.argv[1] == "check":
    O = []; ok = True
    for f in FEET:                       # stars of known mass and half-light radius, the law's own pull inside
        for M, r in ((1e11, 6.), (5e10, 12.)): b = G * MS * M / 2 / (r * KPC) ** 2; g = b / 2 + np.sqrt(b * b / 4 + A0[f] * b); x = 2 * baryons(g * (r * KPC) ** 2 / G / MS, r, A0[f]) / M; ok &= abs(x - 1) < .01; O.append(f"KA5a [{f}] {M:.0e} Msun, half-light radius {r:.0f} kpc: weighed over true {x:.4f}, pull of the law over Newton's {g / b:.2f}")
    d = maps(); O.append(f"galaxies to weigh, log star mass 10.8 to 11.4: red {(d['ok'] & d['red']).sum()}, blue {(d['ok'] & ~d['red']).sum()}; half-light sphere radius, median {np.median(d['r'][d['ok']]):.1f} kpc"); O.append("KA5a " + ("PASS" if ok else "FAIL")); print("\n".join(O)); open(os.path.join(HERE_, "knd1_weigh_check.out"), "w").write("\n".join(O) + "\n")
