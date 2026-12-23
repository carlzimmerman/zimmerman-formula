#!/usr/bin/env python3
"""BRK1 step 2: companions of lone galaxies in two simulations, by the companion's star mass and ring, and what braking f times an ordinary halo's would do to them. WFI5's library is used as it is (sky, boxes, star masses matched by number).
 python3 -B brk1_box.py build um|simba | forecast. No sky count is read here: only the number of galaxies by star mass, which sets the simulation's star-mass scale. Information only; adopts nothing."""
import os, sys, pickle; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); X = os.path.join(os.path.dirname(C22), "_external_data", "brk1")
os.environ.setdefault("WFI5_CACHE", X); os.environ.setdefault("WFI5_CAT", os.path.join(os.path.dirname(C22), "_external_data", "wfi10", "ML", "bgs-groups-dr1-v1.0.fits")); sys.path.insert(0, os.path.join(C22, "WFI5_missing_companions"))
import numpy as np; import wfi5_lib as L
CB = np.array([9.5, 10.0, 10.3, 10.6, 10.9, 11.55]); NC = len(CB) - 1; ED, SM = L.ED, L.SM                     # companions' star mass bins; rings 30 60 100 150 250 500, background ring 700 to 1000
def boxpairs(S, lm, s, seed=0, margin=.15, up=0.):
    """as WFI5's simsample, but keeps the pairs: host number, line of sight, ring, companion's star-mass bin, distance in 3-D, peak mass over the host's halo, own satellite?, orphan?"""
    ms = np.random.default_rng([5, seed]).random(len(lm)) < L.MEAS; host = S["host"]; lh = lm[host] + up; use = (lh >= L.MB[0]) & (lh < L.MB[-1]); H, Q = [], []
    for a, P in enumerate(S["P"]):
        k = use[P["I"]]; I, J, R, dv = P["I"][k], P["J"][k], P["R"][k], P["dv"][k]; dm = lm[J] - lh[I]; near = np.zeros(len(host), bool); near[I[(dm > -margin) & ms[J]]] = True; near[I[(dm > 0) & ~ms[J] & (R < 300)]] = True
        rg = L.ringof(R); q = (rg >= 0) & (lm[J] >= L.LC[s]) & (np.abs(dv) < 1500) & ms[J] & ~near[I]; I, J, rg, r3 = I[q], J[q], rg[q], P["r3"][k][q]; u = np.flatnonzero(use & ~near); H.append(np.c_[np.full(len(u), a), u])
        Q.append(dict(a=np.full(len(I), a, "i1"), I=I, c=(np.digitize(lm[J], CB) - 1).astype("i1"), rg=rg.astype("i1"), r3=r3, xi=(S["Mv"][J] / S["Mv"][host[I]]).astype("f4"), own=S["up"][J] == S["id"][host[I]] if "up" in S else S["halo"][J] == S["halo"][host[I]], orph=S["orph"][J], lmj=lm[J].astype("f4")))
    H = np.concatenate(H); return dict(H=H, lm=lh[H[:, 1]], M=S["Mv"][host[H[:, 1]]], Rv=S["Rv"][host[H[:, 1]]], cen=S["cen"][host[H[:, 1]]], cell=S["cell"][host[H[:, 1]]], nh=len(host), **{k: np.concatenate([q[k] for q in Q]) for k in Q[0]})
def W():                                                                 # number of galaxies on the sky by star mass, only that; cached
    def f():
        w = L.world(); return {s: L.number(w, s, L.AREA) for s in SM}
    return L.cached("numbers", f)
if __name__ == "__main__" and sys.argv[1] == "build":
    which = sys.argv[2]; tn = W(); S = L.cached(which[:2] if which.startswith("um") else which, L.um if which.startswith("um") else L.simba)
    if which[2:].isdigit(): w = L.world(); tn = {s: L.number(w, s, float(which[2:])) for s in SM}
    if which == "simba":
        import h5py
        with h5py.File(os.path.join(L.EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r") as h: S["halo"] = h["galaxy_data"]["parent_halo_index"][:]
    out = {}
    for s in SM: lm, lo = L.remap(S["lm"], S["V"], tn[s]); out[s] = boxpairs(S, lm, s); print(which, s, "hosts x lines of sight", len(out[s]["lm"]), "pairs", len(out[s]["I"]), "of them orphans %.2f" % out[s]["orph"].mean(), flush=True)
    if which == "simba":                                                 # there a satellite has no peak mass of its own: take UniverseMachine's typical one at its star mass
        u = L.cached("um", L.um)
        for s in SM: lu, _ = L.remap(u["lm"], u["V"], tn[s]); e = np.arange(9.4, 11.7, .1); y = np.array([np.median(u["Mv"][(lu >= a) & (lu < a + .1)]) for a in e]); p = out[s]; key = p["H"][:, 0] * p["nh"] + p["H"][:, 1]; o = np.argsort(key); k = o[np.searchsorted(key[o], p["a"].astype(int) * p["nh"] + p["I"])]; p["xi"] = (10 ** np.interp(p["lmj"], e + .05, np.log10(y)) / p["M"][k]).astype("f4")
    pickle.dump(out, open(os.path.join(X, f"pairs_{which}.pkl"), "wb"), 4)
