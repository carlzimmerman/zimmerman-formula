"""WFI4, post hoc 2: are the box's lone blue galaxies really on their own? Share of hosts and of companions that belong to someone else's halo, and the forecasts for blue galaxies that are the centre of their halo. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from wfi4_after import *
def box2(z):
    den, share, seed = z; o = BASE; B, _ = simpairs(den, o, seed); r = np.random.default_rng(1000 + seed); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; out = {}; inf = {}
    for m in (LINK, 0., None):
        col = [[colour(T, P, m, share[i], r) for T, P in zip(B, PS[i])] for i in range(3)]
        for nm, S_ in (("blue", col), ("blue centres", [[c & T["cen"] for c, T in zip(q, B)] for q in col]), ("red", [[~c for c in q] for q in col]), ("red centres", [[~c & T["cen"] for c, T in zip(q, B)] for q in col])):
            out[f"{nm} {m}"] = side([[(P, S_[i][a], None, None) for a, P in enumerate(q)] for i, q in enumerate(PS)], 27); u = [(P["ok"] & c & (P["ib"] < 2), T, P) for i, q in enumerate(PS) for P, c, T in zip(q, S_[i], B)]; pr = [(k[P["I"]], T["same"][P["k"]]) for k, T, P in u]; inf[f"{nm} {m}"] = np.array([np.mean([1 - T["cen"][k].mean() for k, T, P in u]), np.mean([s[k].mean() for k, s in pr])])
            if m == LINK and nm.startswith("blue"):
                for ft in L.FT:
                    for N in (.6, 1., 1.15, 1.6, 2.): bw = [[lawmode(T, P, ft, N, o, "law") for T, P in zip(B, PS[i])] for i in range(3)]; out[f"{nm} law {ft} {N}"] = side([[(P, S_[i][a], *bw[i][a]) for a, P in enumerate(q)] for i, q in enumerate(PS)], 27)
    return out, inf
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); S, den, share = skyside("fresh", BASE)
    with mp.get_context("spawn").Pool(3) as p: R = p.map(box2, [(den, share, s) for s in (1, 2, 3)], 1)
    B = pool_draws([r[0] for r in R]); I = {k: np.mean([r[1][k] for r in R], 0) for k in R[0][1]}
    for m in (LINK, 0., None):
        for c in ("blue", "red"): g = lambda k: np.exp(2 * mean(S[c], B[f"{k} {m}"], BC)[0]); say(f"colour by {'own star formation' if m is None else f'link {m}'}, {c}, two lighter classes: {100 * I[f'{c} {m}'][0]:.0f} per cent of the box's lone hosts are inside a bigger halo; {100 * I[f'{c} {m}'][1]:.0f} per cent of companions counted belong to the host; pull on the sky over the box, all {g(c):.2f}, centres only {g(c + ' centres'):.2f}")
        q = ratio(S, {f"blue {m}": B[f"blue centres {m}"], f"red {m}": B[f"red centres {m}"]}, m); say(f"   blue over red, centres only in the box: {X(*q[:2])}")
    for ft in L.FT:
        for nm in ("blue", "blue centres"): w = [2 * np.array(mean(S["blue"], B[f"{nm} law {ft} {N}"], BC)[:2]) for N in (.6, 1., 1.15, 1.6, 2.)]; say(f"law on {ft}, {nm}: pull on the sky over the law's for 0.6 / 1 / 1.15 / 1.6 / 2 star masses: " + " / ".join(f"{np.exp(a):.2f} ({a / np.hypot(b, SYS):+.1f})" for a, b in w))
    open(os.path.join(HERE, "wfi4_after2.out"), "w").write("\n".join(out) + "\n")
