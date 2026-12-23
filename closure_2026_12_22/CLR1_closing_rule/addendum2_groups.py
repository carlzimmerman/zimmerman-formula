"""Closing page, addendum 2, after the fact, no vote: groups of galaxies against the clock that is soft where it is held, counted in errors. KWH1's fifth test (OPR7's group gate: 20 groups, two radii each, charge at rest wherever a group can hold it), group by group.
  python3 -W ignore -B addendum2_groups.py -> addendum2_groups.out.   Joined with the count for lone galaxies and pairs in the sky with DESI's crowd speeds (../CXC4_soft_clock_in_the_bullet/cxc4_galaxies.json).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, glob, math, os, json; sys.dont_write_bytecode = True; HR = os.path.dirname(os.path.abspath(__file__))
import numpy as np; sys.path.insert(0, glob.glob(HR + "/../OPR7_*")[0]); import opr7_groups as O
T = O.T; LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); SKY = json.load(open(HR + "/../CXC4_soft_clock_in_the_bullet/cxc4_galaxies.json"))
def each(mu, th, a0, fst):
    """ln(measured over model mass), mean of the two radii of each group; fst: stars over gas"""
    d = []
    for gp in O.GR:
        rr, g, psi = gp["p"]; S = mu / O.MPC * psi / a0; u = g / a0; a = T.u1of(S, th); X = a * a / (1 + a); eS = np.where(u < a, S * np.clip((a - np.maximum(u, X)) / (a - X), 0, 1), 0); f = (rr * O.KPC) ** 2 * a0 * mu / O.MPC * eS / O.G / O.MS; Mk = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(rr * O.KPC))]); e = []
        for p in gp["pts"]: rm = p["r_kpc"]; n = O.G * (p["M_gas"] * (1 + fst) + np.interp(rm, rr, Mk)) * O.MS / (rm * O.KPC) ** 2 / a0; e.append(math.log(p["M_obs"] / (float(O.held(n, np.interp(rm, rr, S), th)) * a0 * (rm * O.KPC) ** 2 / O.G / O.MS)))
        d.append(np.mean(e))
    return np.array(d)
P("20 groups, theta 0.5; the kinder of no stars and stars equal to gas. Errors: the groups' own scatter over the root of 20, with a common error of 0.2 (as for the clusters in TCL1) or 0.3 added in squares. Joined: added in squares to light and lone pairs in the sky with DESI's crowd speeds (t 0.49)")
for f, a0 in O.A0.items():
    lo, hi = O.gate(3.5, .5, a0)[:2]; q = [each(3.5, .5, a0, s).mean() / math.log(10) for s in (0., 1.)]; ok = abs(min(q) - lo) < 2e-3 and abs(max(q) - hi) < 2e-3; P("\n%s: %s KWH1's gate comes back at 3.5 per Mpc: %+.3f to %+.3f dex" % (f, "PASS" if ok else "FAIL", min(q), max(q)))
    for mu in (3.5, 5., 6.3, 8.):
        d = min((each(mu, .5, a0, s) for s in (0., 1.)), key=lambda z: abs(z.mean())); m, e = d.mean(), d.std(ddof=1) / math.sqrt(len(d)); a, b = abs(m) / math.hypot(e, .2), abs(m) / math.hypot(e, .3); g = SKY[f]["DESI's crowds"]["%g" % mu]; P("   %3g per Mpc: the clock pulls %.1f times too hard, in %d of 20 groups; %.1f errors (common error 0.3: %.1f); lone galaxies and pairs %.2f; joined %.2f (%.2f)" % (mu, math.exp(-m), (d < 0).sum(), a, b, g, math.hypot(a, g), math.hypot(b, g)))
P("\nA group that holds less cold dark energy than this clock can carry at rest would escape. Nothing in the equation says how much it holds."); P("CLR1_closing_rule, addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HR + "/addendum2_groups.out", "w").write("\n".join(LG) + "\n")
