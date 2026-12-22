"""MGP1 section 7 (e): made-up DESI samples of the real counts, drawn from the simulated widths and floors. No real speed is read. python3 -B mgp1_power.py"""
from mgp1_lib import *; import json; from concurrent.futures import ProcessPoolExecutor
N = np.array([218, 386, 512, 477]); S = sim(); s0, f0 = widths(S, nb=100); sS = np.log(s0[1:]).std(0); s0, f0 = s0[0], f0[0]; rg = np.digitize(S["R"], RG[1:-1]); P = {f: json.load(open(f"{HERE}/mgp1_forecast_{f}.json")) for f in FT}; L = []; NT = 100
def fake(p, k):
    rng = np.random.default_rng(k); i = np.concatenate([rng.choice(np.flatnonzero(rg == r), N[r]) for r in range(NRG)]); V = scale(S["l1"][i], S["l2"][i]) / V0; q = rg[i]; g = rng.normal(0, 1, len(i)) * s0[q] * p[q] * V; g = np.where(np.abs(g) < 1000, g, 0); X = dict(R=S["R"][i], l1=S["l1"][i], l2=S["l2"][i], dv=np.where(rng.random(len(i)) < f0[q], rng.uniform(-1e3, 1e3, len(i)), g), W=1000.); a, _ = widths(X, nb=40, seed=k); return np.log(a[0] / s0), np.hypot(np.log(a[1:]).std(0), sS)
def job(a): return fake(np.array(a[0]), a[1])
if __name__ == "__main__":
    WD = [(1., 1., 1., 1.)] + [tuple(P[f][f"main|{mm}"]) for f, m in (("canonical", .95), ("alt", .76)) for mm in (0, m)]
    with ProcessPoolExecutor(7) as ex: Z = list(ex.map(job, [(w, k + (1000 if j else 0)) for j, w in enumerate(WD) for k in range(NT)], chunksize=10))
    FK = {w: Z[j * NT:(j + 1) * NT] for j, w in enumerate(WD)}; base = FK[WD[0]]; L.append("typical error of ln D per ring " + " ".join(f"{x:.3f}" for x in np.mean([b[1] for b in base], 0)))
    for f in FT:
        a = np.mean([grade(*b, np.zeros(4))[0] < 3 for b in base]); L.append(f"{f}: world without push reads ALLOWED against no push in {a*100:.0f} of 100")
        for m in MU:
            q = np.log(P[f][f"main|{m}"]); g = np.array([grade(*b, q)[0] for b in base]); w = np.array([min(grade(*b, np.log(P[f][f"{n}|{m}"]))[0] for n in ("main", "held 3", "lag 0.5 Gyr", "back first")) for b in base]); L.append(f"{f}: in a world without push, mu_K {m:5} scores S {np.median(g):.2f} main, {np.median(w):.2f} weakest forecast row; RULED OUT (weakest) in {np.mean(w>=5)*100:.0f}, ALLOWED in {np.mean(w<3)*100:.0f} of 100")
        m = .95 if f == "canonical" else .76
        for mm in (0, m): t = FK[tuple(P[f][f"main|{mm}"])]; g0 = np.array([grade(*b, np.zeros(4))[0] for b in t]); g1 = np.array([grade(*b, np.log(P[f][f"main|{mm}"]))[0] for b in t]); L.append(f"{f}: in a world with mu_K {mm}: no push reads ALLOWED in {np.mean(g0<3)*100:.0f} (S {np.median(g0):.2f}), the true push in {np.mean(g1<3)*100:.0f} of 100")
    print("\n".join(L)); open(HERE + "/mgp1_power.out", "w").write("\n".join(L) + "\n")
