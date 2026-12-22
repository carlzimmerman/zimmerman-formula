"""WGH1 step 5 (section 6): MGP1's score with the weight measured. python3 -B wgh1_score.py prepare | <alpha> <total error> <name> -> wgh1_score_<name>.out. prepare: DESI/simulation ratios and forecasts, published draw (0) and draws 1 to 12 of mgp1_a2.py, before alpha is known."""
from wgh1_core import *; from mgp1_lib import desi, widths, truepairs, run, project, word; from concurrent.futures import ProcessPoolExecutor; T8 = 3.8; MS = (None, 0, .5, .76, .95, 2, 3.5); FR = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": dict(back=True)}; DR = {"main": {}, "z < 0.10": dict(zmax=.10), "third 0.6 dex": dict(third=.6), "|dv| < 1500": dict(W=1500.), "DESI redshifts only": dict(desi=True)}; SD = range(int(os.environ.get("WGH1_DRAWS", 13)))
def fc(a):
    f, nm, mu, al = a; T = truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(FR[nm]); b = o.pop("back", False); T = run(T, T8, dt=.004, back=True) if b else T; q = run(T, T8, mu=mu, foot=f, dt=.004, **o); return [widths(project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in SD]
def da(nm):
    o = DR[nm]; D = desi(**o); out = []
    for k in SD: S = sim(seed=max(k, 1), **{x: y for x, y in o.items() if x != "desi"}); a, _ = widths(D, nb=500 if k == 0 else 300, seed=1 if k == 0 else 100 * k + 1); b, _ = widths(S, weights(S, D), nb=500 if k == 0 else 300, seed=2 if k == 0 else 100 * k + 2); out.append([np.log(a[0] / b[0]), np.hypot(np.log(a[1:]).std(0), np.log(b[1:]).std(0))])
    return np.array(out)
def score(x, e, lp, a, s): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        J = [(f, n, m, 1.) for f in FT for n in FR for m in MS]
        with ProcessPoolExecutor(8) as ex: d = ex.map(da, list(DR)); p = list(ex.map(fc, J)); d = np.array(list(d))
        np.savez(OUTD + "/score.npz", D=d, p=np.array(p).reshape(2, len(FR), len(MS), len(SD), 4)); o = json.load(open(os.path.join(REPO, "closure_2026_12_22", "MGP1_many_galaxy_pairs", "corrected_a2", "mgp1_grade.json")))["data"]; print("published draw equal to MGP1's:", all(np.allclose(d[i, 0], [o[n]["lnD"], o[n]["e"]]) for i, n in enumerate(DR))); sys.exit()
    al, er, nm = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]; z = np.load(OUTD + "/score.npz"); D, p = z["D"], np.log(z["p"]); lp = p - p[:, :, :1]; L = []; J = [(f, "main", m, al) for f in FT for m in MS]
    with ProcessPoolExecutor(8) as ex: q = np.log(np.array(list(ex.map(fc, J))).reshape(2, len(MS), len(SD), 4)); 
    q = q - q[:, :1]; a, s = .5 * math.log(al), .5 * er / al; L.append(f"{nm}: alpha {al:.3f} +- {er:.3f}, ln A {a:+.3f} +- {s:.3f} in speed (MGP1 assumed 0 +- 0.12)"); out = {}
    N = [score(D[0, k, 0], D[0, k, 1], np.zeros(4), a, s) for k in SD]; L.append(f"no slow fall, main row: published draw {N[0]:.2f}, mean of the others {np.mean(N[1:]):.2f} -> {word(max(N[0], np.mean(N[1:])))}")
    for i, f in enumerate(FT):
        for t, m in enumerate(MS[1:], 1):
            v = np.array([[score(D[r, k, 0], D[r, k, 1], lp[i, 0, t, k], a, s) for r in range(len(DR))] + [score(D[0, k, 0], D[0, k, 1], lp[i, r, t, k], a, s) for r in range(1, len(FR))] + [score(D[0, k, 0], D[0, k, 1], q[i, t, k], a, s)] for k in SD]); w = v.min(1); n = list(DR) + list(FR)[1:] + ["halos times alpha"]; out[f"{f}|{m}"] = dict(pub=float(w[0]), mean=float(w[1:].mean()), row=n[v[0].argmin()], main=float(v[0, 0])); L.append(f"{f} mu_K {m}: main {v[0,0]:.2f}; weakest row, published draw {w[0]:.2f} ({n[v[0].argmin()]}), other draws {w[1:].mean():.2f} +- {w[1:].std():.2f}, 5 or more in {(w[1:] >= 5).sum()} of {len(SD) - 1} -> {word(min(w[0], w[1:].mean()))}")
    print("\n".join(L)); open(f"{HERE}/wgh1_score_{nm}.out", "w").write("\n".join(L) + "\n"); json.dump(out, open(f"{HERE}/wgh1_score_{nm}.json", "w"), indent=0)
