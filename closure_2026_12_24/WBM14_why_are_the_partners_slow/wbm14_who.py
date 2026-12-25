#!/usr/bin/env python3
"""WBM14, before the rules: in what do the partners of the weak pairs differ from all strong pairs, beyond the seven matched properties? NO SPEED IS READ.
Partners: strong pairs (pull above 4 a0) weighted as WBM13's matched reading weighs them, double-looking pairs out (cut p20). Difference of means in spreads of the strong pairs, error from 200 resamplings of the weak pairs' partners' weights (random weight for each pair).
python3 -B wbm14_who.py [CUT]"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBM13_without_the_double_looking_stars"))
from wbm13_known import *
S = np.load(os.path.join(ROOT, "_external_data/wbm11/stars.npz"))


def ecl(ra, de): e = np.radians(23.4393); a, d = np.radians(ra), np.radians(de); return np.degrees(np.arcsin(np.sin(d) * np.cos(e) - np.cos(d) * np.sin(e) * np.sin(a)))


def extra(z, p):
    """features outside the seven; none uses the motion of one star against the other"""
    g = lambda f, n: S["%s|%s%s" % (z, f, n)]; F = FILES[z]; q = lambda k: F["%s_main|%s" % (z, k)]; o = {}; d = q("d_pc"); G = np.stack([g("phot_g_mean_mag", n) for n in "12"]); MG = G - 5 * np.log10(d / 10); b = np.argmin(MG, 0); i = np.arange(len(d)); br = lambda f: np.stack([g(f, "1"), g(f, "2")])
    beta = abs(ecl(g("ra", "1"), g("dec", "1"))); e = np.log(np.sqrt((br("pmra_error") ** 2 + br("pmdec_error") ** 2) / 2)); o["_e"], o["_G"], o["_beta"], o["_b"] = e, G, beta, b
    o["sky: |ecliptic latitude|"] = beta; o["sky: |galactic latitude|"] = abs(q("b_gal")); o["angle apart (ln arcsec)"] = np.log(q("sep_kAU") * 1e3 / d); o["separation (ln kAU)"] = np.log(q("sep_kAU")); o["pull (ln)"] = np.log(p["gN"]); o["mass ratio"] = np.minimum(q("M1_msun"), q("M2_msun")) / np.maximum(q("M1_msun"), q("M2_msun"))
    vt = 4.74047e-3 * d * np.hypot(br("pmra").mean(0), br("pmdec").mean(0)); o["motion across the sky of the pair (ln km/s)"] = np.log(np.maximum(vt, 1)); o["old population (over 80 km/s)"] = (vt > 80).astype(float)
    w = br("parallax_error"); o["parallax clash, errors"] = np.minimum(abs(br("parallax")[0] - br("parallax")[1]) / np.hypot(*w), 5); o["ln parallax error, fainter"] = np.log(w[1 - b, i]); ip = br("ipd_frac_multi_peak"); o["misshapen image, worse (ln 1+%)"] = np.log1p(np.nan_to_num(ip).max(0)); r = br("ruwe"); o["RUWE bright"], o["RUWE faint"] = np.minimum(r[b, i], 1.6), np.minimum(r[1 - b, i], 1.6); o["RUWE over 1.1"] = (r.max(0) > 1.1).astype(float)
    rv = np.isfinite(br("radial_velocity")); o["brighter star has radial speed"] = rv[b, i].astype(float); o["R_chance"] = np.log10(np.maximum(q("R_chance"), 1e-8)); o["evolved? bright star MG below 4"] = (MG.min(0) < 4).astype(float); return o


def excess_error(E):
    """star by star: ln stated error of motion minus what stars of that brightness and ecliptic latitude have (running middle over all lists)"""
    e = np.concatenate([E[z]["_e"].ravel() for z in E]); G = np.concatenate([E[z]["_G"].ravel() for z in E]); b = np.concatenate([np.tile(E[z]["_beta"], 2) for z in E]); X = lambda G, b: np.stack([np.interp(G, k, np.eye(len(k))[j]) for k in (np.array([5, 11, 12, 13, 14, 15, 16, 17, 18, 19.2]),) for j in range(len(k))] + [f(b) for f in (lambda b: np.minimum(b, 30) / 30, lambda b: np.clip(b - 30, 0, 15) / 15, lambda b: np.clip(b - 45, 0, 15) / 15, lambda b: np.maximum(b - 60, 0) / 30)], -1); A = X(G, b); w = np.ones(len(e))
    for _ in range(30): c = np.linalg.lstsq(A * w[:, None], e * w, rcond=None)[0]; w = 1 / np.sqrt(np.maximum(abs(e - A @ c), .01))
    return {z: np.stack([E[z]["_e"][j] - X(E[z]["_G"][j], E[z]["_beta"]) @ c for j in (0, 1)]) for z in E}


if __name__ == "__main__":
    cu = sys.argv[1] if len(sys.argv) > 1 else "p20"; f = "canonical"; P = props(); K = keep(cu); E = {z: extra(z, P[z]) for z in ZA}; X = excess_error(E); T = {}
    for z in ZA:
        o = E[z]; b = o["_b"]; i = np.arange(len(b)); o["error above its brightness, bright star"], o["error above its brightness, faint star"] = np.clip(X[z][b, i], -.6, 1), np.clip(X[z][1 - b, i], -.6, 1); o["either star's error 20 % above"] = (X[z].max(0) > .18).astype(float); p = cut(P[z], K[z]); s = sets(p, z, f); q = {k: v[K[z]] for k, v in o.items() if k[0] != "_"}; q.update({"matched: " + k: p[k] for k in M5.SCALE}); g = np.random.default_rng(1); st, wk = s["b"], s["all"]
        for k, v in q.items():
            u = v[st]; sd = u.std(); B = [np.average(u, weights=s["w3"] * r + 1e-15) - np.average(u, weights=r) for r in g.exponential(size=(200, len(st)))]; T.setdefault(k, []).append(((u @ s["w3"] - u.mean()) / sd, np.std(B) / sd, (v[wk].mean() - u @ s["w3"]) / sd))
        print(z, cu, "weak %d, strong %d, partners worth %.0f" % (len(wk), len(st), s["eff"]))
    print("%-46s" % "difference of means, in spreads" + "".join("%-34s" % ("%s: partners-all, weak-partners" % z) for z in ZA)); [print("%-46s" % k + "".join("%+.3f +- %.3f   %+.3f             " % t for t in v)) for k, v in T.items()]
