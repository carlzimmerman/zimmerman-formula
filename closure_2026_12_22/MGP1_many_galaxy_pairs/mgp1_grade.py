"""MGP1 sections 4, 6 and 7 (f), (g): the real pairs. python3 -B mgp1_grade.py -> mgp1_grade.out, mgp1_grade.json"""
from mgp1_lib import *; import json; from concurrent.futures import ProcessPoolExecutor
DATA = {"main": {}, "z < 0.10": dict(zmax=.10), "third 0.6 dex": dict(third=.6), "|dv| < 1500": dict(W=1500.), "DESI redshifts only": dict(desi=True)}; EXTRA = ("red pairs", "mixed or blue", "light half", "heavy half"); NB = 500
def cut(T, k): return {a: (b[k] if isinstance(b, np.ndarray) else b) for a, b in T.items()}
def one(nm):
    o = DATA.get(nm, {}); D = desi(**o); S = sim(**{k: v for k, v in o.items() if k != "desi"}); t = lambda T: np.log10(10 ** T["l1"] + 10 ** T["l2"])
    if nm in EXTRA: m = np.median(t(D)); f = {"red pairs": lambda T: T["red"] == 2, "mixed or blue": lambda T: T["red"] < 2, "light half": lambda T: t(T) < m, "heavy half": lambda T: t(T) >= m}[nm]; D, S = cut(D, f(D)), cut(S, f(S))
    a, fa = widths(D, nb=NB, seed=1); b, fb = widths(S, weights(S, D), nb=NB, seed=2); return nm, dict(n=np.histogram(D["R"], RG)[0].tolist(), ns=np.histogram(S["R"], RG)[0].tolist(), sD=a[0].tolist(), eD=a[1:].std(0).tolist(), sS=b[0].tolist(), eS=b[1:].std(0).tolist(), fD=fa[0].tolist(), fS=fb[0].tolist(), lnD=np.log(a[0] / b[0]).tolist(), e=np.hypot(np.log(a[1:]).std(0), np.log(b[1:]).std(0)).tolist())
if __name__ == "__main__":
    with ProcessPoolExecutor(5) as ex: R = dict(ex.map(one, list(DATA) + list(EXTRA)))
    L = []; r_ = lambda x, n=2: " ".join(f"{y:.{n}f}" for y in x)
    for n, q in R.items(): L.append(f"{n:20s} pairs {q['n']} (simulated {q['ns']}); s DESI {r_(q['sD'],0)} +- {r_(q['eD'],0)}, simulated {r_(q['sS'],0)} +- {r_(q['eS'],0)}; floor {r_(q['fD'])} / {r_(q['fS'])}; D {r_(np.exp(q['lnD']),3)} +- {r_(q['e'],3)}")
    out = dict(data=R)
    for f in FT:
        P = json.load(open(f"{HERE}/mgp1_forecast_{f}.json")); g = lambda d, p, sA=.12: grade(np.array(R[d]["lnD"]), np.array(R[d]["e"]), np.log(np.array(p)), sA); one4 = [1.] * 4; z, A = g("main", one4); ok = word(z) == "ALLOWED"; L.append(f"{f} no push: main S {z:.2f}, ln A {A:+.2f} -> {word(z)}; rows " + ", ".join(f"{d} {g(d, one4)[0]:.2f}" for d in DATA)); W = {}
        for m in MU:
            v = {d: g(d, P[f"main|{m}"]) for d in DATA}; v.update({n: g("main", P[f"{n}|{m}"]) for n in ("held 3", "lag 0.5 Gyr", "back first")}); k = min(v, key=lambda x: v[x][0]); W[m] = v[k][0]; e = {"held 1": g("main", P[f"held 1|{m}"])[0], "A free to 0.24": g("main", P[f"main|{m}"], .24)[0], "since z 0.25": g("main", P[f"since z 0.25|{m}"])[0], "always soft": g("main", P[f"always|{m}"])[0]}; e.update({d: g(d, P[f"main|{m}"])[0] for d in EXTRA})
            L.append(f"{f} mu_K {m:5}: main {v['main'][0]:.2f} (ln A {v['main'][1]:+.2f}); weakest {k} {W[m]:.2f} -> {word(W[m])} | " + ", ".join(f"{a} {b[0]:.2f}" for a, b in v.items()) + " | no vote: " + ", ".join(f"{a} {b:.2f}" for a, b in e.items())); out[f"{f}|{m}"] = dict(S=W[m], row=k, main=v["main"][0], word=word(W[m]))
        n = 0
        for m in MU:
            if W[m] >= 5: n += 1
            else: break
        w = "NOT EVALUABLE" if not ok else "CANNOT TELL" if n == 0 else "NO ROOM" if MU[n - 1] >= 3.5 else f"FLOOR {MU[n-1]:g}"; c = .95 if f == "canonical" else .76; L.append(f"WORD {f}: {w}; STRAINED or worse at mu_K {[m for m in MU if W[m] >= 3]}; CTS1's window ({c}): {word(W[c]) if ok else 'NOT EVALUABLE'} {W[c]:.2f}"); out["WORD " + f] = w
        q = os.path.join(HERE, f"mgp1_forecast_MUTATE_{f}.json")
        if os.path.exists(q): p = json.load(open(q)); x = g("main", p["main|0"])[0]; y = out[f"{f}|0"]["main"]; L.append(f"(g) MUTATE {f}: push turned round, S at mu_K 0 main {x:.2f} against {y:.2f}: " + ("changed by more than 2" if abs(x - y) > 2 else "NOT CHANGED BY 2"))
    X = desi(shift=6000.); L.append(f"(f) every second galaxy moved by 6000 km/s: {len(X['R'])} chance pairs left of {sum(R['main']['n'])}" + ("" if len(X["R"]) < 40 else f"; floor shares {r_(widths(X)[1][0])}"))
    json.dump(out, open(HERE + "/mgp1_grade.json", "w"), indent=0); open(HERE + "/mgp1_grade.out", "w").write("\n".join(L) + "\n"); print("\n".join(L))
