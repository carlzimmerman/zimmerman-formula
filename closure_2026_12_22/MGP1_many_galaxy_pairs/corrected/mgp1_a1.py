"""MGP1 addendum A1, point 5: does FRAGILE stay? 3.8 Gyr, corrected masses, the three inner rings only, every voting row (data rows with the main forecast, forecast rows with the main data). python3 -B mgp1_a1.py"""
from mgp1_lib import *; import json; from concurrent.futures import ProcessPoolExecutor
ROWS = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": dict(back=True)}; DR = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"); T8 = 3.8; MS = (0, .5, .76, .95, 2)
def one(a):
    f, nm, mu = a; T = truepairs(); o = dict(ROWS[nm]); b = o.pop("back", False); T = run(T, T8, dt=.004, back=True) if b else T; return widths(project(run(T, T8, mu=mu, foot=f, dt=.004, **o)))[0][0].tolist()
if __name__ == "__main__":
    jobs = [(f, n, m) for f in FT for n in ROWS for m in (None,) + MS]; d = json.load(open(HERE + "/mgp1_grade.json"))["data"]; L = []; k = slice(0, 3)
    with ProcessPoolExecutor(6) as ex: R = dict(zip(jobs, map(np.array, ex.map(one, jobs))))
    for f in FT:
        for m in MS:
            p = {n: np.log(R[f, n, m] / R[f, n, None]) for n in ROWS}; g = lambda q, x: grade(np.array(d[q]["lnD"])[k], np.array(d[q]["e"])[k], x[k])[0]; v = {q: g(q, p["main"]) for q in DR}; v.update({n: g("main", p[n]) for n in list(ROWS)[1:]}); w = min(v, key=v.get); L.append(f"{f} mu_K {m}: " + ", ".join(f"{a} {b:.2f}" for a, b in v.items()) + f"; weakest {w} {v[w]:.2f}: " + ("FRAGILE" if v[w] < 3 else "holds without the widest ring"))
    print("\n".join(L)); open(HERE + "/mgp1_a1.out", "w").write("\n".join(L) + "\n")
