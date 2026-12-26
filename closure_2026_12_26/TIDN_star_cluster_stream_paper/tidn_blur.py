"""TIDN: does it lower the measured strength F if the listed sizes and masses of single clusters are wrong at random? In the stored made-up skies of Newton and the tide (TID1, first program), each cluster is given what is asked of a cluster 0.1 dex larger or smaller, or 0.1 dex heavier or lighter, drawn by lot. The plain slopes do not change by this, since nothing is asked there. Then: how far do two parts of the clusters differ in F by chance? Worked out after the reading; no word rests on it. python3 -B -W ignore tidn_blur.py -> tidn_blur.out, tidn_blur.json
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(H, "..", "TID1_does_the_tide_move_small_star_clusters")]
from tid1_flow import *
OUT, J = [], {}
def say(s): print(s, flush=True); OUT.append(s)
c, m = flowload(); C = c.set_index("id"); A = {t: flowasked(t) for t in ("fore", "sizeup", "sizedown", "massup", "massdown")}; g = np.random.default_rng(11)
def blur(ids, pair):
    q = g.random(len(ids)) < .5; a, b = A[pair[0]].loc[ids], A[pair[1]].loc[ids]; a = a.copy(); a.loc[~q] = b.loc[~q].values; return a
def F(G, E, a, r): return Stack(G, E, a, r).fit()[0][:2]
R = {k: [] for k in ("as listed", "sizes blurred", "masses blurred", "a larger size for all", "a smaller size for all")}
for f in sorted(glob.glob(os.path.join(BIG, "flowmock_tide_[0-9].npz"))):
    z = np.load(f); U = C.loc[z["id"]]; k = (U.distance_50 < 2000).values; ids = U.index[k]; r = (np.nan_to_num(U.radial_velocity_error.values, nan=5.) / U.distance_50.values)[k]; G, E = z["G"][k], z["E"][k]
    R["as listed"].append(F(G, E, A["fore"].loc[ids], r)); R["sizes blurred"].append(np.mean([F(G, E, blur(ids, ("sizeup", "sizedown")), r) for _ in range(6)], 0)); R["masses blurred"].append(np.mean([F(G, E, blur(ids, ("massup", "massdown")), r) for _ in range(6)], 0)); R["a larger size for all"].append(F(G, E, A["sizeup"].loc[ids], r)); R["a smaller size for all"].append(F(G, E, A["sizedown"].loc[ids], r))
# the two splits of the paper, in the same skies: how far do the halves differ by chance?
T_ = table(); cst = lambda U: T_["CST"][U.o.values].astype(float); gap = {}
def halves(lab, z):
    U = C.loc[z["id"]]; k = ((U.age > 8) & (U.distance_50 < 2000)).values; ids = U.index[k]; U = U[k]; r = np.nan_to_num(U.radial_velocity_error.values, nan=5.) / U.distance_50.values; G, E, a = z["G"][k], z["E"][k], A["fore"].loc[ids]; seen, clear = U.seen.values.astype(bool), cst(U) >= 15; f = lambda q: F(G[q], E[q], a[q], r[q])[0]; gap[lab] = [f(seen) - f(~seen), f(clear) - f(~clear)]; say(f"{lab}: F of the clusters read before less F of the others {gap[lab][0]:+.2f}; of those that stand out less the others {gap[lab][1]:+.2f}")
halves("the real sky", np.load(os.path.join(BIG, "flow_read.npz")))
for f in sorted(glob.glob(os.path.join(BIG, "flowmock_tide_[0-9].npz"))): halves(f"Newton and tide {f[-5]}", np.load(f))
J["gap"] = gap; g0 = np.array([v for k, v in gap.items() if k != "the real sky"]); J["gap largest"] = [float(abs(g0[:, 0]).max()), float(abs(g0[:, 1]).max())]; say(f"largest in the made-up skies: {J['gap largest'][0]:.2f} and {J['gap largest'][1]:.2f}")
for k, v in R.items(): v = np.array(v); J[k] = [v[:, 0].mean(), v[:, 1].mean()]; say(f"{k:24s} mean of {len(v)} made-up skies: F {v[:, 0].mean():+.3f}, H {v[:, 1].mean():+.3f}")
open(os.path.join(H, "tidn_blur.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(H, "tidn_blur.json"), "w"), indent=1)
