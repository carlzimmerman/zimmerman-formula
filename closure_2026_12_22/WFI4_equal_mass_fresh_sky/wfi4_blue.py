"""WFI4, post hoc 3: the law on plain stars and the halos against BLUE galaxies alone, on three skies (fresh, old, DESI's own galaxies at our shells and at WFI2's), the box's hosts being centres of their halos; how strong a link of colour to halo mass the halos need. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from wfi4_after import *
MS = (0., .42, .7, .9, .97); NB_ = (.6, .8, 1., 1.15, 1.6, 2., 3.)
def box3(z):
    den, share, seed, o = z; B, _ = simpairs(den, o, seed); r = np.random.default_rng(1000 + seed); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; out = {}; cen = [T["cen"] for T in B]; put = lambda nm, S_, bw=None: out.__setitem__(nm, side([[(P, S_[i][a], *(bw[i][a] if bw else (None, None))) for a, P in enumerate(q)] for i, q in enumerate(PS)], 27))
    for m in MS:
        col = [[colour(T, P, m, share[i], r) for T, P in zip(B, PS[i])] for i in range(3)]; b = [[c & k for c, k in zip(q, cen)] for q in col]; put(f"blue {m}", b); put(f"red {m}", [[~c & k for c, k in zip(q, cen)] for q in col]); f = lambda S_: np.log10(np.concatenate([(T["Mv"])[P["ok"] & c & (P["ib"] < 2)] for q, w in zip(PS, S_) for P, c, T in zip(q, w, B)]).mean()); out[f"mass {m}"] = dict(y=np.array([f(b) - f([[~c & k for c, k in zip(q, cen)] for q in col])]))
        if m == .42:
            for ft in L.FT:
                for N in NB_: put(f"law {ft} {N}", b, [[lawmode(T, P, ft, N, o, "law") for T, P in zip(B, PS[i])] for i in range(3)])
    return out
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); a8 = (dict(near=(.02, .09), mid=(.09, .15), far=(.15, .20)), dict(near=9.5, mid=10., far=10.3)); d = dict(got=1., meas=.80, drop=True, verr=15., col=0.); J = [("fresh sky", "fresh", {}), ("old sky", "old", {}), ("DESI's own galaxies, our shells", "desi", d), ("DESI's own galaxies, WFI2's shells", "desi", dict(d, shells=a8))]
    if len(sys.argv) > 1: J = [J[int(i)] for i in sys.argv[1]]
    with mp.get_context("spawn").Pool(3) as p:
        for t, nm, x in J:
            o = dict(BASE, **x); S, den, share = skyside(nm, o); B = pool_draws(p.map(box3, [(den, share, s, o) for s in (1, 2, 3)], 1)); say(f"== {t}: companions of blue hosts, two lighter classes {S['blue']['pairs'][np.isin(np.arange(9) % 3, BC)].sum():.0f}")
            for ft in L.FT:
                c = [2 * np.array(mean(S["blue"], B[f"law {ft} {N}"], BC)[:2]) for N in NB_]; e = np.hypot(c[3][1], SYS); y = np.array([q[0] for q in c]); g = lambda lv: float(np.exp(np.interp(-lv, -y, np.log(NB_)))); chi = mean(S["blue"], B[f"law {ft} 1.15"], BC); say(f"law on {ft}: star masses needed {g(0):.2f} [{g(e):.2f}, {g(-e):.2f}]; pull on the sky over the law's at 1 / 1.15 / 2: " + " / ".join(f"{np.exp(c[i][0]):.2f} ({c[i][0] / e:+.1f})" for i in (2, 3, 5)) + f"; scatter at 1.15 {chi[2]:.1f} for {chi[3]}")
            for m in MS: a, b = 2 * np.array(mean(S["blue"], B[f"blue {m}"], BC)[:2]), 2 * np.array(mean(S["red"], B[f"red {m}"], BC)[:2]); say(f"halos, link {m}: blue halos {B[f'mass {m}']['y'][0]:+.2f} dex against red; pull on the sky over the box's, blue {X(*a)} ({a[0] / np.hypot(a[1], SYS):+.1f}), red {X(*b)} ({b[0] / np.hypot(b[1], SYS):+.1f})")
    open(os.path.join(HERE, f"wfi4_blue{sys.argv[1] if len(sys.argv) > 1 else ''}.out"), "w").write("\n".join(out) + "\n")
