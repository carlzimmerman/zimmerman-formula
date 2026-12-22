#!/usr/bin/env python3
"""RBS1, post hoc: N and X with the companions' measured, steepening number profile in place of the single power law of the frozen criteria. nice -n 10 python3 -W ignore -B rbs1_profile.py -> rbs1_profile.out, .json.
Same hosts, pairs and weights; s from the pairs at 30 to 300 kpc with four floor shares; n(r) from ten rings to 450 kpc, refitted in each of 200 bootstrap draws. e = outside pull in a0. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from rbs1_shape import *
def one(a):
    """N for one draw: s, ring counts -> n(r) -> law"""
    s, n, R, lm, w, single = a; npf = nprof(n, ED, single); il = np.clip(np.searchsorted(.5 * (LMs[1:] + LMs[:-1]), lm), 0, 3); o = []
    for f in ("canonical", "alt"):
        for e in (0., .008, .016):
            sl = []
            for x in NN[::3]:
                v = np.zeros(len(R))
                for t in range(4): q = il == t; v[q] = np.interp(np.log(R[q]), np.log(SX), slos(a_law(x * 10 ** LMs[t], e, A0[f]), npf, 0.)) / Vh(LMs[t], "canonical")
                sl.append(np.sqrt(np.average(v ** 2, weights=w)))
            o.append(float(np.exp(np.interp(np.log(s), np.log(sl), np.log(NN[::3])))))
    return o + [npf[0], npf[1], npf[2]]
if __name__ == "__main__":
    c, p = load(), table(); pool = Pool(5); RES = {}; P("RBS1 post hoc: N and X with the measured number profile of the companions. Sets no word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Square brackets 2.5 to 97.5 per cent")
    for nm, a in (("lone hosts, 10.9 to 11.3", {}), ("only brightest within 1 Mpc", dict(lone=False))):
        S = sample(c, p, R=(30., 450.), **a); S["rg"] = ED; rng = np.random.default_rng(11); nb = 200; M = draws(S, nb, rng); CW = np.array([cellw(S, m) for m in M]); nh = np.bincount(S["i"], minlength=len(S["ok"])); rk = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); N = {}
        for q, sel in (("red", S["red"][S["i"]]), ("blue", ~S["red"][S["i"]])):
            i, R, dv, r = S["i"][sel], S["R"][sel], S["dv"][sel], rk[sel]; w = CW[:, i] / nh[i]; w = w * (len(i) / w.sum(1, keepdims=True)); lm = S["lm"][i]; V = Vh(lm, "canonical"); k = R < 300; s, _ = fit(dv[k] / V[k], V[k], 2000., w[:, k], np.clip(np.searchsorted(RG, R[k], side="right") - 1, 0, 3), 4); n = np.zeros((nb + 1, 10))
            for t in range(10): u = r == t; _, f = fit(dv[u] / V[u], V[u], 2000., w[:, u], np.zeros(u.sum(), int), 1); n[:, t] = w[:, u].sum(1) * (1 - f[:, 0])
            for single in (False, True) if a == {} else (False,): N[(q, single)] = np.array(pool.map(one, [(s[b], n[b], R[k], lm[k], w[0, k], single) for b in range(nb + 1)], chunksize=5))
        for single in (False, True) if a == {} else (False,):
            for j, (f, e) in enumerate((f, e) for f in ("canonical", "alt") for e in (0., .008, .016)): r, b = N[("red", single)][:, j], N[("blue", single)][:, j]; x = r / b; g = lambda v: f"{v[0]:.2f} [{np.percentile(v[1:], 2.5):.2f}, {np.percentile(v[1:], 97.5):.2f}]"; RES[f"{nm}|{'single' if single else 'measured'}|{f}|{e}"] = [ci(r), ci(b), ci(x), word(x)]; P(f"{nm}; {'single power law' if single else 'measured profile'}; [{f}] outside pull {e:.3f} a0: N red {g(r)}, N blue {g(b)}, X {g(x)}; the frozen line would read {word(x)}")
        P(f"   n(r) slopes: red {N[('red', False)][0, 6]:.2f} to {N[('red', False)][0, 7]:.2f}, blue {N[('blue', False)][0, 6]:.2f} to {N[('blue', False)][0, 7]:.2f}")
    open(os.path.join(HERE, "rbs1_profile.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, "rbs1_profile.json"), "w"), indent=0)
