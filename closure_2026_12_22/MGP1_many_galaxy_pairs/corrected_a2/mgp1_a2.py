"""MGP1 addendum A2, after the fact: does a word near the line hold when the random draws change? New draws of the simulated sky (which galaxies are unmeasured, the redshift error), of the bootstrap and of the replay's directions; the real pairs stay. 3.8 Gyr, every voting row. May only add a mark, never harden a word. python3 -B mgp1_a2.py <first seed> <last seed>"""
from mgp1_lib import *; import json; from concurrent.futures import ProcessPoolExecutor
ROWS = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": dict(back=True)}; DATA = {"main": {}, "z < 0.10": dict(zmax=.10), "third 0.6 dex": dict(third=.6), "|dv| < 1500": dict(W=1500.), "DESI redshifts only": dict(desi=True)}; T8 = 3.8; MS = {"canonical": (0, .5, .95, 2), "alt": (0, .5, .76, 2)}; A, B = int(sys.argv[1]), int(sys.argv[2]); SD = range(A, B + 1)
def fc(a):
    f, nm, mu = a; T = truepairs(); o = dict(ROWS[nm]); b = o.pop("back", False); T = run(T, T8, dt=.004, back=True) if b else T; q = run(T, T8, mu=mu, foot=f, dt=.004, **o); return [widths(project(q, seed=4 + k))[0][0].tolist() for k in SD]
def da(nm):
    o = DATA[nm]; D = desi(**o); out = []
    for k in SD: S = sim(seed=k, **{x: y for x, y in o.items() if x != "desi"}); a, _ = widths(D, nb=300, seed=100 * k + 1); b, _ = widths(S, weights(S, D), nb=300, seed=100 * k + 2); out.append((np.log(a[0] / b[0]), np.hypot(np.log(a[1:]).std(0), np.log(b[1:]).std(0))))
    return out
if __name__ == "__main__":
    jobs = [(f, n, m) for f in FT for n in ROWS for m in (None,) + MS[f]]; L = []; out = {}
    with ProcessPoolExecutor(8) as ex: h = ex.map(da, list(DATA)); R = dict(zip(jobs, map(np.array, ex.map(fc, jobs)))); D = dict(zip(DATA, h))
    n = len(SD); ln = np.array([D["main"][i][0] for i in range(n)]); L.append(f"seeds {A} to {B}; D main per ring, mean " + " ".join(f"{x:.3f}" for x in np.exp(ln.mean(0))) + ", scatter " + " ".join(f"{x:.3f}" for x in ln.std(0))); z = np.array([[grade(*D[q][i], np.zeros(4))[0] for q in DATA] for i in range(n)]); L.append(f"no slow fall: main {z[:,0].mean():.2f} +- {z[:,0].std():.2f}, weakest {z.min(1).mean():.2f}")
    for f in FT:
        for m in MS[f]:
            p = {k: np.log(R[f, k, m] / R[f, k, None]) for k in ROWS}; v = np.array([[grade(*D[q][i], p["main"][i])[0] for q in DATA] + [grade(*D["main"][i], p[k][i])[0] for k in list(ROWS)[1:]] for i in range(n)]); w = v.min(1); nm = list(DATA) + list(ROWS)[1:]; pick = [nm[j] for j in v.argmin(1)]; out[f"{f}|{m}"] = w.tolist()
            L.append(f"{f} mu_K {m}: main {v[:,0].mean():.2f} +- {v[:,0].std():.2f}; weakest row {w.mean():.2f} +- {w.std():.2f} (lowest {w.min():.2f}, highest {w.max():.2f}), 5 or more in {(w >= 5).sum()} of {n}; weakest row is " + ", ".join(f"{x} {pick.count(x)}" for x in sorted(set(pick))))
    print("\n".join(L)); open(HERE + "/mgp1_a2.out", "w").write("\n".join(L) + "\n"); json.dump(out, open(HERE + "/mgp1_a2.json", "w"), indent=0)
