"""TNG1B: the checks of section 4, (a) to (c), before any speed of a TNG or EAGLE satellite is read. No TNG or EAGLE file is opened here.
  python3 -W ignore -B tng1b_checks.py      -> tng1b_checks.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_core import *
import json
LG, BAD, OUT = [], [], {}
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(not ok)
U = um()
for c in "PAF":
    k = cls(U, c); b, o = bins(U, k), U["lost"][k]; g = lambda w: f3(np.sqrt(np.bincount(b[w], U["u2"][k][w], 4) / np.bincount(b[w], minlength=4)))
    P(f"UM class {c}: others {np.bincount(b[~o], minlength=4).tolist()}, s {g(~o)}; lost {np.bincount(b[o], minlength=4).tolist()}, s {g(o)}")
P("\n(a) Simba, known answers of LHL1: class P 1.56, class A 0.65")
for inner in (2500, 500):
    S = simba(inner)
    for c, want in (("P", 1.56), ("A", .65)):
        r = solve(S, U, c); OUT[f"simba|{inner}|{c}"] = [r["t"], r["err"]]
        P(f"  shape from M200 and M{inner}, class {c}: t {r['t']:.2f} +- {r['err']:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}), common factor {math.exp(r['K']):.3f}, chi-square {r['chi2']:.1f}, n {r['N'].astype(int).tolist()}, s {f3(np.exp(r['y']))}")
        ck(abs(r["t"] - want) <= (.05 if inner == 2500 else .15), f"(a) class {c}, M{inner}: {r['t']:.2f} against {want} (line {.05 if inner == 2500 else .15}, my choice)")
def cut(U, T0, seed, scramble=False, half=None):
    """27 overlapping rooms of TNG300's size cut from UM, lost galaxies thinned by q and moved to t = T0; read against the whole of UM. half: rooms from one half of UM, read against the other half"""
    L = 205. / .6774 * UH / UB; rng = np.random.default_rng(seed); live = ~U["lost"] | (rng.random(len(U["d"])) < qnum("main", U["d"])); u2 = U["u2"] * np.where(U["lost"], (1 + T0 * factor(U)) ** 2, 1.); R = {c: [] for c in "PAF"}
    pick = [np.array([i % 3, i // 3 % 3, i // 9]) / 3. for i in range(27)] if half is None else [0, 1]
    for a in pick:
        if half is None: X = (U["P"] - a) % 1.; k = live & (X < L).all(1); PS = X[k] / L; ref = U; w = None
        else: sd = (U["P"][:, half] >= .5).astype(int); k = live & (sd == a); PS = U["P"][k].copy(); PS[:, half] = (PS[:, half] * 2) % 1.; w = (sd != a).astype(float)
        S = {n: U[n][k] for n in ("d", "x", "ls", "lh", "lM")}; S.update(P=PS, u2=u2[k])
        for c in R:
            if scramble: q = np.flatnonzero(cls(S, c)); S["u2"] = S["u2"].copy(); S["u2"][q] = S["u2"][rng.permutation(q)]
            y, _, e, _ = gas_side(S, c); R[c].append(best(y, um_ln(um_side(U, c, "main", w=w).sum(2), TGRID), e, .05, TGRID)[0])
    return R
P("\n(b) t planted in rooms of TNG300's size cut from UM (27 overlapping rooms, three draws of which lost ones exist)")
for T0 in (.6, 0., 1.):
    D = [cut(U, T0, s) for s in (1, 2, 3)]
    for c in "PAF":
        v = np.array([d[c] for d in D]); OUT[f"plant|{T0}|{c}"] = [v.mean(), v.std(1, ddof=1).mean()]; P(f"  planted {T0:.1f}, class {c}: back {v.mean():.3f}, scatter between rooms {v.std(1, ddof=1).mean():.3f}")
for c in "PA": ck(abs(OUT[f"plant|0.6|{c}"][0] - .6) <= .10, f"(b) class {c}: planted 0.6 comes back as {OUT[f'plant|0.6|{c}'][0]:.3f}")
v = {c: [] for c in "PAF"}
for h in range(3):
    for s in range(1, 5):
        d = cut(U, .6, s, half=h); [v[c].extend(d[c]) for c in v]
for c in "PAF": P(f"  beside, honest scatter: half of UM read against the OTHER half (24 readings, 3 cuts), planted 0.6, class {c}: back {np.mean(v[c]):.3f}, scatter {np.std(v[c], ddof=1):.3f}"); OUT[f"half|{c}"] = [np.mean(v[c]), np.std(v[c], ddof=1)]
P("\n(c) sabotage: t = 1 planted, speeds dealt out anew over the bins of a class")
D = [cut(U, 1., s, scramble=True) for s in (1, 2, 3)]
for c in "PAF":
    w = np.mean([d[c] for d in D]); OUT[f"sabotage|{c}"] = w; P(f"  class {c}: back {w:.3f}")
for c in "PA": ck(abs(OUT[f"sabotage|{c}"] - 1) > .25, f"(c) class {c}: the scrambled sky does not give 1 back ({OUT[f'sabotage|{c}']:.3f})")
P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL"); P("TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
json.dump(OUT, open(BIG + "/checks.json", "w"), indent=0, default=float); open(HERE + "/tng1b_checks.out", "w").write("\n".join(LG) + "\n")
