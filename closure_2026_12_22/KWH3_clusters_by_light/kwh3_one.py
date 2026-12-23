"""KWH3, after the fact, no vote: the closing page's other candidate, one stiffness everywhere (form B's own clock, theta 0), against both kinds of clusters, and with heavy lone galaxies. Neither a lone pair nor the Bullet is used.
  python3 -W ignore -B kwh3_one.py      -> kwh3_one.out, kwh3_one.json
Gas: KWH1's program at theta 0 (its check: theta 0 is OFC2's clock). Light: the 16 lensing clusters with the published masses out to R500 (AMENDMENT_A1.md). Heavy lone galaxies: OFC2's squared errors along the stiffness, where it has them.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, math
import numpy as np
from multiprocessing import Pool
import kwh3 as K
import kwh1_clusters as K1P
import kwh3_outer as O
import kwh3_sum as SM
MUS = (2., 2.5, 2.9, 3.5, 4.3, 5., 6.1, 7., 8.8)

def gas_one(a):
    f, mu, i, n, core = a; c = dict(O.CC[n]); A = K1P.A_of(c, K.A0[f], mu, 0.)[0]; return A[0], K1P.null(c, K.A0[f], mu, 0., i), A[1]

if __name__ == "__main__":
    P = K.P; P("KWH3, one stiffness everywhere (theta 0), after the fact, no vote. Errors; SHUT would be 5"); D = json.load(open(K.UP + "/OFC2_one_clock_joint_count/ofc2_count.json")); OUT = {}; bad = 0
    with Pool(4) as pool:
        for f in K.FT:
            a = np.array(D[f]["profile"]); P("\n%s (heavy galaxies and OFC2's clusters are known from %.2f to %.2f per Mpc)\n  per Mpc | clusters by gas (OFC2's number), common error 0.3 | by light, common error 0.3 | both kinds of clusters | heavy lone galaxies | all three tests, in squares; plain errors" % (f, a[0, 0], a[-1, 0]))
            for mu in MUS:
                r = pool.map(gas_one, [(f, mu, i, n, 1.) for i, n in enumerate(K1P.NAMES)]); A = np.array([x[0] for x in r]); off, sd, ok = (np.array([x[1][k] for x in r]) for k in (0, 1, 2)); g = ok if ok.any() else np.ones(12, bool); o2, s2 = np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean()); cg, cg3 = K1P.count(A, o2, s2)[0], K1P.count(A, o2, s2, .3)[0]
                rs = pool.map(O.light_one, [((1., None), n, f, 0., mu, 1., 1., False) for n in K.GOOD]); cl, cl3 = K.score(rs)[0], K.score(rs, .3)[0]; inside = a[0, 0] * .999 <= mu <= a[-1, 0] * 1.001; at = lambda c: float(np.exp(np.interp(math.log(mu), np.log(a[:, 0]), np.log(np.maximum(a[:, c], 1e-6))))) if inside else None
                h, o = at(2), at(1); both = math.hypot(cg, cl); x2 = both ** 2 + h if inside else None; OUT["%s|%g" % (f, mu)] = dict(gas=cg, gas3=cg3, light=cl, light3=cl3, clusters=both, clusters3=math.hypot(cg3, cl3), plain2=SM.nsig(both ** 2, 2), plain23=SM.nsig(cg3 ** 2 + cl3 ** 2, 2), heavy=math.sqrt(h) if inside else None, ofc2=math.sqrt(o) if inside else None, x=math.sqrt(x2) if inside else None, plain=SM.nsig(x2, 3) if inside else None, plain3=SM.nsig(cg3 ** 2 + cl3 ** 2 + h, 3) if inside else None, okl=sum(q["ok"] for q in rs), okg=int(ok.sum()))
                q = OUT["%s|%g" % (f, mu)]; P("  %4g | %.2f%s, %.2f | %.2f, %.2f | %.2f (plain %.2f; common error 0.3: %.2f) | %s | %s   [usable planted halos: %d of 12, %d of 16]" % (mu, cg, " (%.2f)" % q["ofc2"] if inside else " (-)", cg3, cl, cl3, both, q["plain2"], q["plain23"], "%.2f" % q["heavy"] if inside else "-", "%.2f; %.2f (common error 0.3: %.2f)" % (q["x"], q["plain"], q["plain3"]) if inside else "-", q["okg"], q["okl"]))
            for k, k3, t in (("plain2", "plain23", "both kinds of clusters alone"), ("plain", "plain3", "clusters and heavy galaxies")):
                least = lambda q: min((OUT["%s|%g" % (f, mu)][q], mu) for mu in MUS if OUT["%s|%g" % (f, mu)][q] is not None); u, v = least(k), least(k3); OUT["%s|least|%s" % (f, k)] = dict(plain=u[0], mu=u[1], plain03=v[0], mu03=v[1]); P("  LEAST, %s: %.2f plain errors at %g per Mpc; common error 0.3: %.2f at %g per Mpc" % (t, u[0], u[1], v[0], v[1]))
    json.dump(OUT, open(K.H + "/kwh3_one.json", "w"), indent=0, default=float); P(K.END); open(K.H + "/kwh3_one.out", "w").write("\n".join(K.LG) + "\n")
