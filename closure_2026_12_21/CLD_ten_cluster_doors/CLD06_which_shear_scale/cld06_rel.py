#!/usr/bin/env python3
"""CLD06 step 2 and the data side of step 5: what the three fitted count-rate relations (KiDS, DES, HSC; posteriors read off the KiDS paper's figure by cld06_post.py) give at the SAME count rate and redshift.
    python3 -I cld06_rel.py -> rel.json, rel.out (about a minute)     kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import glob, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from cld06_lib import *
L = []; R = {}; POST = json.load(open(os.path.join(HERE, "post.json"))); NS = ("KiDS", "DES", "HSC"); c = catalogue(); rng = np.random.default_rng(3); ND = 300
def P(s=""): print(s, flush=True); L.append(s)
E = Engine(); E2 = Engine(band=(.46, 3.05), cm="diemer19", base=E); err = lambda i: np.clip((c["crh"][i] - c["crl"][i]) / 2 / c["cr"][i], 0, 1); DR = {n: draws(POST[n], ND, 11 + k) for k, n in enumerate(NS)}; CH25 = dict(A=.93, B=1.50, F=.7, G=-.8, S=.56)
P("CLD06 step 2: the three relations at the same count rate and redshift. kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
P("\nKA2 (replaced, see DEPARTURES D2): the same code against the 25 median masses printed in the DES paper's fit figure gave median +0.001 dex, scatter 0.05; the recalled joint relation misses the catalogue by -0.19 dex and is not used")
P("\nmasses in 1e14 M_sun at one count rate and redshift: (a) plain inverse of the mean relation; (b) mean mass once the scatter and the steep mass function are put in; (c) the mass whose shear equals the mean shear signal, with each paper's own shear bias undone"); R["cells"] = {}
for cr, z in ((.25, .2), (.5, .25), (1., .3), (.5, .5)):
    o = {}
    for n in NS: p = central(POST[n]); lm, ls, me = E.moments(p, np.array([cr]), np.array([z]), np.array([.15]), n); o[n] = [math.exp(E.inverse(p, cr, z) - E.sh) / 1e14, math.exp(lm[0] - E.sh) / 1e14, math.exp(me[0]) / 1e14, float(ls[0])]
    R["cells"][f"{cr}|{z}"] = o; P(f"  count rate {cr}, z {z}: " + "; ".join(f"{n} (a) {o[n][0]:.2f} (b) {o[n][1]:.2f} (c) {o[n][2]:.2f}" for n in NS) + " | lg DES/KiDS, HSC/KiDS: " + ", ".join(f"({q}) {math.log10(o['DES'][k] / o['KiDS'][k]):+.2f}, {math.log10(o['HSC'][k] / o['KiDS'][k]):+.2f}" for k, q in enumerate("abc")))
g = (c["z"] > .1) & (c["ext"] >= 6) & (c["cr"] > .01) & (c["mg"] > 0); sel = {"relay (0.1 < z <= 0.4, 2e14 to 1.2e15, 0.46 to 3.05 Mpc)": (g & (c["z"] <= .4) & (c["M"] > 2e14) & (c["M"] < 1.2e15), E2)}; R["amp"] = {}
def amp(En, i, p, n, w=None): S0 = np.array([np.interp(math.log(m), LM, y) for m, y in zip(c["M"][i], En.row(En.lnS, c["z"][i]))]); return math.log10(np.exp(En.moments(p, c["cr"][i], c["z"][i], err(i), n)[1]).sum() / np.exp(S0).sum())
for lab, (k, En) in sel.items():
    i = rng.choice(np.where(k)[0], 160, replace=False); P(f"\nmean shear signal over the catalogue-mass halo, dex, {lab}: n {k.sum()}, median count rate {np.median(c['cr'][i]):.2f}, z {np.median(c['z'][i]):.2f}")
    for n in NS + ("HSC 2025",): p = CH25 if n == "HSC 2025" else central(POST[n]); m = n[:4].strip() if n != "HSC 2025" else "HSC"; pl = float(np.median(E.inverse(p, c["cr"][i], c["z"][i]) - E.sh - np.log(c["M"][i])) / LN); a = amp(En, i, p, m); d = [amp(En, i, q, m) for q in DR[n]] if n in DR else [a]; R["amp"][n] = [a, float(np.std(d)), float(np.mean(d)), pl]; P(f"  {n:8s} plain inverse MASS {pl:+.3f}; shear SIGNAL {a:+.3f}" + (f" (draws {np.mean(d):+.3f} +- {np.std(d):.3f})" if n in DR else " (central values only)"))
    s0 = {n: np.array([amp(En, i, dict(q, S=.3), n) for q in DR[n]]) for n in ()}
    P("  one step at a time, DES minus KiDS and HSC minus KiDS (signal, dex): " + "; ".join(f"{t} {x['DES'] - x['KiDS']:+.3f}, {x['HSC'] - x['KiDS']:+.3f}" for t, x in (("plain inverse (signal of that mass)", {n: math.log10(np.exp([np.interp(m, LM, y) for m, y in zip(E.inverse(central(POST[n]), c["cr"][i], c["z"][i]) - E.sh, En.row(En.lnS, c["z"][i]))]).sum()) for n in NS}), ("+ scatter and mass function", {n: amp(En, i, central(POST[n]), None) for n in NS}), ("+ each paper's shear bias", {n: amp(En, i, central(POST[n]), n) for n in NS}))))
# ---------------- data side of the DES-calibrated rows, cluster by cluster (cache/des_*.json holds the predictions)
Q = {}; [Q.update(json.load(open(f))) for f in sorted(glob.glob(os.path.join(HERE, "cache", "des_*.json")))]; ids = sorted(Q, key=int); I_ = np.array([int(q) for q in ids]); X = lambda z: np.interp(z, np.linspace(0, 2, 401), np.cumsum(np.r_[0, 1 / np.sqrt(.3 * (1 + np.linspace(.0025, 1.9975, 400)) ** 3 + .7)]) * .005); W = np.maximum(0, 1 - X(c["z"][I_]) / X(.8)) ** 2
R["ids"] = ids; R["W"] = W.tolist(); R["S"] = {}
for n in NS: R["S"][n] = np.exp(E.moments(central(POST[n]), c["cr"][I_], c["z"][I_], err(I_), n)[1]).tolist(); R["S"][n + "|draws"] = [np.round(np.exp(E.moments(q, c["cr"][I_], c["z"][I_], err(I_), n)[1]), 3).tolist() for q in DR[n][:200]]
p2 = dict(central(POST["DES"])); p2["A"] *= 2; R["S"]["DES|A x 2"] = np.exp(E.moments(p2, c["cr"][I_], c["z"][I_], err(I_), "DES")[1]).tolist(); R["S"]["HSC 2025"] = np.exp(E.moments(CH25, c["cr"][I_], c["z"][I_], err(I_), "HSC")[1]).tolist(); R["S"]["catalogue"] = np.exp([np.interp(math.log(m), LM, y) for m, y in zip(c["M"][I_], E.row(E.lnS, c["z"][I_]))]).tolist()
P(f"\nsignals written for {len(ids)} clusters of the DES-calibrated rows ({sum(Q[q]['row'] == 'light' for q in ids)} light, {sum(Q[q]['row'] == 'heavy' for q in ids)} heavy)")
json.dump(R, open(os.path.join(HERE, "rel.json"), "w")); open(os.path.join(HERE, "rel.out"), "w").write("\n".join(L) + "\n")
