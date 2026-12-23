#!/usr/bin/env python3
"""CNL1 hot gas: eROSITA photons (eRASS1 tiles on disk) round the very hosts whose companions are measured, by number of companions. All tools are LGX1's (imported, not changed); only the list of hosts and the gas temperature are new. prep | empty | twins | hosts | measure. python3 -W ignore -B cnl1_gas.py <step> -> _external_data/cnl1/gas/ (outside git), cnl1_gas.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import os, sys, json; sys.dont_write_bytecode = True; HC_ = os.path.dirname(os.path.abspath(__file__)); ZZ = os.path.dirname(HC_); XG = os.path.join(os.path.dirname(ZZ), "_external_data", "cnl1", "gas"); os.makedirs(XG, exist_ok=True); sys.path.insert(0, os.path.join(ZZ, "LGX1_gas_of_the_loneliest"))
import numpy as np, lgx1_core as LC, lgx1_stage as LS, lgx1_grade as LGR; from concurrent.futures import ProcessPoolExecutor
LC.XL = LS.XL = XG; LG = []; RUNG = ((0, 0), (1, 1), (2, 2), (3, 4), (5, 7), (8, 99)); CAP = 1200
def P(s=""): print(s, flush=True); LG.append(s)
def stage(what):
    D, k = LS.sel(); tq = D["tiles"][D["tile"][k]]; J = [(str(q), D["ra"][k][tq == q], D["dec"][k][tq == q], D["z"][k][tq == q], 7700 + n, what) for n, q in enumerate(np.unique(tq))]; P(f"{what}: hosts near a tile {len(k):,}, tiles {len(J)}")
    with ProcessPoolExecutor(int(os.environ.get("NPROC", "4"))) as ex: R = dict(ex.map(LS.job, J))
    keys = ("C", "T", "NP", "S0", "Cn", "Tn") if what == "hosts" else ("T", "NP", "eC", "eT", "eS0"); idx = np.concatenate([k[tq == j[0]][R[j[0]]["inside"]] for j in J]); O = {a: np.concatenate([R[j[0]][a] for j in J]) for a in keys}; tl = np.concatenate([np.full(R[j[0]]["inside"].sum(), n) for n, j in enumerate(J)]); np.savez(os.path.join(XG, "hosts_counts.npz" if what == "hosts" else "empty.npz"), idx=idx, tl=tl, **O); P(f"hosts inside a map {len(idx):,}")
def rungs(d): H = np.load(os.path.join(XG, "hosts.npz")); return H["klass"][d.i], np.searchsorted([1, 2, 3, 5, 8], H["comp"][d.i], side="right")
def gas(d, g, kT, **k):
    """gas inside 250 kpc in host star masses: LGX1's middle of two zero levels, 2-sigma ends"""
    r = LGR.two(d, g, kT0=kT, Tm=0., **k); return r["f"], r["lo"], r["hi"]
if __name__ == "__main__":
    what = sys.argv[1]
    if what == "prep":
        sys.argv = ["x"]; sys.path.insert(0, HC_); import cnl1_grade as G; import lgx1_sample as LX
        S = G.real("fresh"); n = len(S["lm"]); T = LX.tiles(); tv = LX.unit(np.array([int(q[:3]) for q in T], float), 90. - np.array([int(q[3:]) for q in T], float)); co = LX.unit(S["ra"], S["de"]) @ tv.T; sep = np.degrees(np.arccos(np.clip(co.max(1), -1, 1))); kl = np.where((S["lm"] >= 11.2) & (S["lm"] < 11.7), 2, np.where((S["lm"] >= 10.9) & (S["lm"] < 11.2), 1, 0)); u = (S["w"] > 0) & (kl > 0) & ~((S["N"] == 0) & S["reach"]) & (sep < 2.0); rng = np.random.default_rng(3); keep = np.zeros(n, bool)
        for i in (1, 2):
            for a, b in RUNG: j = np.flatnonzero(u & (kl == i) & (S["N"] >= a) & (S["N"] <= b)); keep[rng.permutation(j)[:CAP]] = True; P(f"class {i}, {a} to {b} companions: {len(j):,} hosts on tiles")
        z0 = np.zeros(keep.sum()); np.savez(os.path.join(XG, "hosts.npz"), tiles=np.array(list(T)), ra=S["ra"][keep], dec=S["de"][keep], z=S["z"][keep], lm=S["lm"][keep], cl=z0.astype(int), comp=S["N"][keep], big=z0, near5=z0 > 1, near7=z0 > 1, S=z0 + 2.3, tile=co.argmax(1)[keep], sep=sep[keep], klass=kl[keep], row=np.flatnonzero(keep))
    if what in ("empty", "hosts"): stage(what)
    if what == "twins":
        d = LC.Data(); kl, rg = rungs(d)
        for i, j, f, kT in ((2, 0, .5, .4), (2, 1, 1.2, .5), (2, 3, 1.5, .8), (2, 4, 2., 1.), (2, 5, 2.5, 1.3), (1, 1, 1.2, .3), (1, 3, 1.5, .5)):
            g = (kl == i) & (rg == j); q = {}
            for x in (0., f):
                R = []
                for v in range(8): e = d.play(v); R.append(gas(e, g, kT, add=LC.plant(e, x, 1., 50 + v, kT0=kT, Tm=0.)))
                q[x] = np.median(np.array(R), 0), np.mean([r[1] <= x <= r[2] for r in R])
            P(f"class {i} rung {j} ({(g & d.good).sum()} hosts), {kT} keV: " + "; ".join(f"planted {x:.1f}, read {m[0]:.2f} [{m[1]:.2f}, {m[2]:.2f}], inside the ends {c:.2f} of 8" for x, (m, c) in q.items()))
    if what == "measure":
        K = json.load(open(os.path.join(HC_, "cnl1_kt.json"))); d = LC.Data(real=True); kl, rg = rungs(d); out = {}
        for i in (2, 1):
            o = out[str(i)] = dict(f=[], lo=[], hi=[], n=[], rows=[])
            for j in range(6):
                g = (kl == i) & (rg == j); kT = float(np.clip(K[str(i)][j], .15, 3.)); n = int((g & d.good).sum())
                if n < 12: a = o["f"][-1], 0., 2 * o["hi"][-1]; r = []
                else: a = gas(d, g, kT); r = [gas(d, g, min(kT * 1.6, 4.)), gas(d, g, kT * .6), gas(d, g, kT, Z=.1), gas(d, g, kT, Z=1.), gas(d, g, kT, beta=.45), gas(d, g, kT, beta=.3), gas(d, g, kT, point_=False)]
                o["f"].append(a[0]); o["lo"].append(a[1]); o["hi"].append(max([a[2]] + [x[2] for x in r[:3]])); o["n"].append(n); o["rows"].append(r); P(f"class {i}, {RUNG[j][0]} to {RUNG[j][1]} companions, {n} hosts, {kT:.2f} keV: gas {a[0]:.2f} [{a[1]:.2f}, {a[2]:.2f}] star masses; hotter, cooler, 0.1 solar, solar, steeper, flatter, no point: " + ", ".join(f"{x[0]:.2f} [{x[1]:.2f}, {x[2]:.2f}]" for x in r))
        json.dump(out, open(os.path.join(HC_, "cnl1_gas.json"), "w"), indent=1)
    open(os.path.join(HC_, f"cnl1_gas_{what}.out"), "w").write("\n".join(LG) + "\n")
