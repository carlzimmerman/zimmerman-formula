"""WFI2, information only, post hoc (written after A3 and after FSK1's lensing number was known): how many star masses must the law be fed for red galaxies of each star mass?
The law's speeds in the simulated red classes (late-halo link .3) against the sky's speed of the same class. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, os, multiprocessing as mp
import wfi2_lib as L, numpy as np, wfi2 as M, wfi2_a3 as A
if __name__ == "__main__":
    os.chdir(L.HERE); M.init("real"); out = []; say = lambda t: (print(t, flush=True), out.append(t))
    with mp.get_context("spawn").Pool(3, A.A2.init) as p: X = dict(zip(L.SM, p.map(A.job, [(s, .3) for s in L.SM])))
    for s in L.SM:
        P = M.SKY[s]; k = M.KP[s]; r = L.table([P], [P["blue"]], M.ones([P]), [0], 0., k); B = np.array([np.log(L.table([P], [P["blue"]], [np.random.default_rng([6, i]).poisson(1., P["N"]).astype(float)], [0], 0., k)["sr"]) for i in range(60)]); e = np.nanstd(B, 0)
        for f in L.FT:
            w = [i for i, z in enumerate(A.L.WORLDS) if z[0] == "LAW" and z[1] == f]; S = np.array([np.log(X[s][1][i][1]) for i in w]); t = []
            for c in np.flatnonzero(k):
                g = np.log(A.NS); inv = lambda v: float(np.exp(np.interp(v, S[:, c], g, left=np.log(1.), right=np.log(9.)))) if np.all(np.diff(S[:, c]) > 0) else np.nan
                t.append(f"{L.RED[c]:.2f}: {inv(np.log(r['sr'][c])):.1f} [{inv(np.log(r['sr'][c]) - e[c]):.1f}, {inv(np.log(r['sr'][c]) + e[c]):.1f}]")
            say(f"{s} {f}, star masses needed by red class (1.0 and 9.0 = off the ends): " + "; ".join(t))
    open("wfi2_red_need.out", "w").write("\n".join(out) + "\n")
