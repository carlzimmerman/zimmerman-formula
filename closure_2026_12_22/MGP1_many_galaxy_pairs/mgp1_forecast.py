"""MGP1 section 5: p, the speeds with the clock's push over those without, for one footing. Simulated pairs only. python3 -B mgp1_forecast.py <canonical|alt>; MGP1_MUTATE=1 turns the push round"""
from mgp1_lib import *; import json; from concurrent.futures import ProcessPoolExecutor
ROWS = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": dict(back=True), "held 1": dict(held=1.), "since z 0.25": dict(ton=TS - 2.05)}; MUT = bool(os.environ.get("MGP1_MUTATE")); SG = -1. if MUT else 1.; foot = sys.argv[1]
def one(a):
    nm, mu = a; T = truepairs()
    if nm == "always": b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; B = (b1, b2, m6(b1, foot), m6(b2, foot)); d = np.sqrt((T["r"] ** 2).sum(1)); q = T if mu is None else dict(T, v=T["v"] * np.sqrt(pull(d, T, True, mu, foot, None, B, SG) / pull(d, T, False, mu, foot, None, B))[:, None])
    else: o = dict(ROWS[nm]); b = o.pop("back", False); T = run(T, TS, dt=.004, back=True) if b else T; q = run(T, TS, mu=mu, foot=foot, sign=SG, dt=.004, **o)
    p = project(q); return widths(p)[0][0].tolist(), np.histogram(p["R"], RG)[0].tolist()
if __name__ == "__main__":
    rows = ["main"] if MUT else list(ROWS) + ["always"]; jobs = [(n, m) for n in rows for m in (None,) + MU]; L, out = [], {}
    with ProcessPoolExecutor(4) as ex: R = dict(zip(jobs, ex.map(one, jobs)))
    for n in rows:
        b, nb = map(np.array, R[(n, None)])
        for m in MU: s, c = map(np.array, R[(n, m)]); out[f"{n}|{m}"] = (s / b).tolist(); L.append(f"p {foot:9s} {n:14s} mu_K {m:5}: " + " ".join(f"{x:.3f}" for x in s / b) + "   pairs left " + " ".join(f"{x:.2f}" for x in c / nb))
    suf = "_MUTATE" if MUT else ""; json.dump(out, open(f"{HERE}/mgp1_forecast{suf}_{foot}.json", "w"), indent=0); open(f"{HERE}/mgp1_forecast{suf}_{foot}.out", "w").write("\n".join(L) + "\n"); print("\n".join(L))
