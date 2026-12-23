"""CLR1 addendum 2, after the fact, no vote: how much the cluster part of the count leans on the masses at the outer radius. Hydrostatic masses are the ones KWH1 uses. Here the mass is raised by a share d at R500 (and beyond), falling to nothing at 100 kpc on a line in the logarithm of the radius; also lowered.
  python3 -W ignore -B addendum2_outskirts.py
Functions, clusters, planted offsets and errors are KWH1's (kwh1_clusters.py), unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); K_ = UP + "/KWH1_whole_halo_of_the_soft_clock"; sys.argv = ["x"]; sys.path.insert(0, K_); import kwh1_clusters as K; import numpy as np
L = []; P = lambda s="": (print(s, flush=True), L.append(s)); CC = {k: c for k, c in K.load().items() if k in K.NAMES}; R = {}
def tilt(c, d): s = np.clip(np.log(K.X / 100.) / np.log(c["R500"] / 100.), 0, 1); return dict(c, M=c["M"] * (1 + d * s))
P("clusters against the clock that is soft where it is held, in errors as KWH1 counts them (common error 0.2; 0.3 in brackets), if their mass at R500 is off by a share d; theta 0.5")
for f in K.A0:
    J = json.load(open(K_ + "/kwh1_clusters_run_%s_0.5.json" % f))
    for mu in (5., 6.3, 8., 10.):
        w = J["%g" % mu]; ok = np.array(w["ok"], bool); off, sd = np.array(w["off"]), np.array(w["sd"]); g = ok if ok.any() else np.ones(12, bool); off, sd = np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean()); t = []
        for d in (-.1, -.05, 0., .05, .1, .2):
            a = np.array([K.A_of(tilt(CC[k], d), K.A0[f], mu, .5)[0, 0] for k in K.NAMES]); s, s3 = K.count(a, off, sd), K.count(a, off, sd, .3); R["%s|%g|%g" % (f, mu, d)] = (s[0], s3[0])
            if d == 0: assert abs(s[0] - w["C"]) < .01, (s[0], w["C"])
            t.append("%+.0f per cent %.2f (%.2f)" % (100 * d, s[0], s3[0]))
        P("  %s, %g per Mpc: " % (f, mu) + ", ".join(t))
from scipy.stats import norm, chi2; nsig = lambda x: float(norm.isf(chi2.sf(x * x, 5) / 2)); MW = json.load(open(UP + "/SCM1_soft_clock_in_the_milky_way/scm1.json")); KW = json.load(open(K_ + "/kwh1_joint.json")); RO = json.load(open(H + "/addendum2_rotation.json")); WI = json.load(open(H + "/addendum2_window.json"))
P("\nall together at theta 0.5 (light of lone galaxies, clusters, rotation curves, the Bullet's kindest pass, the Milky Way of SCM1), added in squares (plain errors, five numbers), for the same shares; run addendum2_window.py first")
for f in K.A0:
    li = {r[0]: r[2] for r in KW[f]["table"] if r[1] == .5}; low = {}
    for mu in (5., 6.3, 8., 10.):
        r = RO["%s|0.5|%g" % (f, mu)]; ro = min(r["light"], r["kind"]); t = []
        for d in (-.1, 0., .1, .2): x = float(np.sqrt(li[mu] ** 2 + R["%s|%g|%g" % (f, mu, d)][0] ** 2 + ro ** 2 + WI[f]["%g" % mu]["bullet"] ** 2 + MW[f]["S"]["%g|0.5" % mu] ** 2)); low.setdefault(d, []).append((x, mu)); t.append("%+.0f per cent %.2f (%.1f)" % (100 * d, x, nsig(x)))
        P("  %s, %g per Mpc: " % (f, mu) + ", ".join(t))
    P("  %s, the least of these: " % f + ", ".join("%+.0f per cent %.2f (%.1f) at %g" % (100 * d, *(lambda z: (z[0], nsig(z[0]), z[1]))(min(v))) for d, v in low.items()))
json.dump(R, open(H + "/addendum2_outskirts.json", "w"), indent=0); P("CLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_outskirts.out", "w").write("\n".join(L) + "\n")
