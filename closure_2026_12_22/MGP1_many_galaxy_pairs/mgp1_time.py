"""MGP1, correction after the blind report: the time from redshift 0.5 to the median pair (z 0.098) is about 3.8 Gyr, not 4.2. Forecast and grade again with 3.8, forecast rows and data rows as frozen. python3 -B mgp1_time.py <canonical|alt>."""
from mgp1_lib import *; import json; from scipy.integrate import trapezoid; from concurrent.futures import ProcessPoolExecutor
t = np.linspace(.098, .5, 20001); LB = {h: float(trapezoid(1 / ((1 + t) * h / 977.792 * np.sqrt(om * (1 + t) ** 3 + 1 - om)), t)) for h, om in ((70., .3), (67.4, .3153))}; T8 = 3.8; foot = sys.argv[1]; ROWS = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": dict(back=True)}
def one(a):
    nm, mu = a; T = truepairs(); o = dict(ROWS[nm]); b = o.pop("back", False); T = run(T, T8, dt=.004, back=True) if b else T; return widths(project(run(T, T8, mu=mu, foot=foot, dt=.004, **o)))[0][0].tolist()
if __name__ == "__main__":
    jobs = [(n, m) for n in ROWS for m in (None,) + MU]
    with ProcessPoolExecutor(4) as ex: R = dict(zip(jobs, map(np.array, ex.map(one, jobs))))
    D = json.load(open(HERE + "/mgp1_grade.json")); d = D["data"]; L = [f"{foot}: redshift 0.5 to 0.098 is {LB[70.]:.2f} Gyr (H0 70) or {LB[67.4]:.2f} Gyr (H0 67.4); used {T8}"]; out = {}
    for m in MU:
        p = {n: np.log(R[(n, m)] / R[(n, None)]) for n in ROWS}; g = lambda k, q, r=slice(None): grade(np.array(d[k]["lnD"])[r], np.array(d[k]["e"])[r], q[r])[0]; v = {k: g(k, p["main"]) for k in ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only")}; v.update({n: g("main", p[n]) for n in list(ROWS)[1:]}); k = min(v, key=v.get); old = D[f"{foot}|{m}"]; r3 = slice(0, 3); out[str(m)] = dict(main=v["main"], S=v[k], row=k)
        L.append(f"{foot} mu_K {m:5}: p " + " ".join(f"{x:.2f}" for x in np.exp(p["main"])) + f"; main {v['main']:.2f}, weakest {k} {v[k]:.2f} -> {word(v[k])} (4.2 Gyr: {old['main']:.2f}, {old['S']:.2f} {old['word']}); three inner rings main {g('main', p['main'], r3):.2f}, weakest data row {min(g(x, p['main'], r3) for x in list(v)[:5]):.2f}")
    json.dump(out, open(f"{HERE}/mgp1_time_{foot}.json", "w"), indent=0); print("\n".join(L)); open(f"{HERE}/mgp1_time_{foot}.out", "w").write("\n".join(L) + "\n")
