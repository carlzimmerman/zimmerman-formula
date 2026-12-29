"""WPD2: how strong can the pull between the widest pairs be if hidden stars are left wholly free? WBM33's 772 pairs, all with about 0.06 a0.
A hidden star does two things and no more: it adds mass (pull x m, m >= 1) and it gives the pair a kick of any size in any direction. Orbits may have any mix of shapes.
Every pull g (Newton 1) then allows all mixtures, with weights >= 0 that nobody tells, of made-up motions with pull m >= g. So a larger g allows less: lnL falls with g, and the data give a CEILING, never a floor.
argv: tab SIZE K2 | test KIND SEED0 [STRETCH] | read
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "closure_2026_12_28" / "WBM33_the_widest_pairs"))
from wbm33_lib import np, W, P, sample, draw, kC, y_of, SHAPES, EDGE, NA, K2
OUT2 = REPO / "_external_data" / "wpd2"; OUT2.mkdir(exist_ok=True); D = sample(); N = len(D["s"]); NC = (len(EDGE) - 1) * NA; R = 60
MS = np.r_[np.arange(.70, 1.701, .05), 1.85, 2.0, 2.4, 3.0]          # pull, in units of what the stars we see give under Newton
ML = (1., 1.1, 1.25, 1.5, 2., 3.)                                     # the same for the two laws, on top of their own boost
AL = (0., .4, 1., 1.6, 3.)                                           # stretch of the orbits: 0 even, 1 thermal
KK = (0, .15, .3, .45, .6, .8, 1., 1.3, 1.7, 2.3, 3.2)               # kicks, in units of the pair's circular speed
for x in AL + (.7,): SHAPES["a%d" % round(10 * x)] = lambda a, x=x: 0 * a + x
CUT = 8.                                                            # line of the ceiling, from made-up skies (addendum A1; 2.71 at first)
LAWS = ("newton", "can", "alt")


def motions(law, i, m, al, kick, rng, size="main", k2=K2, scat=.05, orb=None):
    """made-up motions of pairs i with pull x m, orbits of stretch al and a kick; and whether the finder keeps them (as in WBM33's moved)"""
    n = len(i); Mt = D["M"][i] * (1 + scat * rng.standard_normal(n)) * m; st = D["s"][i] * (1 + D["eps"][i] * rng.standard_normal(n))
    rM = np.sqrt(P.G * Mt * P.MSUN / W.A0["can" if law == "newton" else law]) / P.KAU; r2, t2 = orb if orb else draw(law, st, rM, rng, "a%d" % round(10 * al), size, 64)
    vc = np.sqrt(P.G * Mt * P.MSUN / (st * P.KAU)) / 1e3; s = rng.choice((-1, 1), (2, n)); v = (np.sqrt(r2) * vc * s[0])[:, None] * D["u"][i] + (np.sqrt(t2) * vc * s[1])[:, None] * D["uo"][i]
    ph = rng.uniform(0, 2 * np.pi, n); v = v + (kick * D["vc"][i])[:, None] * np.stack([np.cos(ph), np.sin(ph)], 1)
    z1, z2 = rng.standard_normal((2, n)); L = D["L"]; kd = D["kd"][i]; v = v + np.sqrt(k2) * kd[:, None] * np.stack([L[0][i] * z1, L[1][i] * z1 + L[2][i] * z2], 1)
    mu = (v + D["pers"][i]) / kd[:, None]; dm = np.hypot(*mu.T); sg = np.sqrt(D["ca"][i] * mu[:, 0] ** 2 + D["cd"][i] * mu[:, 1] ** 2) / dm; return v, dm < D["fin"][i] + 2 * sg


def cells(v, i, k2=K2, scale=1.):
    y, u, w = y_of(D, v, kC(), i, k2); u = u * scale; return np.where(u < EDGE[-1], np.clip(np.digitize(u, EDGE) - 1, 0, NC // NA - 1) * NA + w, -1)


def tables(size="main", k2=K2):
    f = OUT2 / ("tab_%s_%.2f.npz" % (size, k2))
    if not f.exists():
        i = np.repeat(np.arange(N), R); T, Q = {}, {}
        for l in LAWS:
            t, q = [], []
            for a in AL:
                for k in (KK if a in (.4, 1.6) else (0,)):
                    sd = [7, int(10 * a), int(100 * k)]; orb = draw("newton", D["s"][i], np.sqrt(P.G * D["M"][i] * P.MSUN / W.A0["can"]) / P.KAU, np.random.default_rng(sd + [1]), "a%d" % round(10 * a), size, 64) if l == "newton" else None     # Newton's orbits do not know the pull: drawn once
                    for m in (MS if l == "newton" else ML):
                        v, ok = motions(l, i, m, a, k, np.random.default_rng(sd), size, k2, orb=orb)     # same random numbers for every m
                        c = cells(v, i, k2); c = c[ok & (c >= 0)]; t.append(np.bincount(c, minlength=NC) / len(c)); q.append((m, a, k))
            T[l] = np.array(t); Q[l] = np.array(q)
        rng = np.random.default_rng(3); lim = np.repeat(D["fin"] * D["kd"], R); rr, ph = 1.6 * lim * np.sqrt(rng.random(len(i))), rng.uniform(0, 2 * np.pi, len(i)); v = np.stack([rr * np.cos(ph), rr * np.sin(ph)], 1)
        mu = (v + D["pers"][i]) / D["kd"][i][:, None]; c = cells(v, i, k2); c = c[(np.hypot(*mu.T) < D["fin"][i]) & (c >= 0)]
        np.savez(f, qn=Q["newton"], strangers=np.bincount(c, minlength=NC) / len(c), **T)
    return dict(np.load(f))


def lnl(n, H, it=1500):
    """largest lnL of counts n over all mixtures of the rows of H (EM; weights >= 0, sum 1)"""
    H = np.maximum(H, 1e-7); w = np.full(len(H), 1 / len(H)); q = n > 0; Hq = H[:, q]; nq = n[q]; tot = n.sum(); old = -9e9
    for j in range(it):
        w = w * (Hq @ (nq / (w @ Hq))) / tot
        if j % 50 == 49:
            L = float((nq * np.log(w @ Hq)).sum())
            if L - old < 1e-3: break
            old = L
    return float((nq * np.log(w @ Hq)).sum()), w


def ceiling(n, T, full=False):
    """profile over g: 2 dlnL against the best; ceiling where it reaches CUT; and the two laws with hidden stars as free"""
    m = T["qn"][:, 0]; S = T["strangers"][None]; gs = MS[MS <= 1.701]; L, ws = [], {}
    for g in gs: l, w = lnl(n, np.r_[T["newton"][m >= g - 1e-6], S]); L.append(l); ws[round(float(g), 2)] = w
    L = np.minimum.accumulate(np.array(L)); d = 2 * (L[0] - L); c = float(np.interp(CUT, d + 1e-6 * np.arange(len(d)), gs)) if d[-1] > CUT else 9.
    law = {f: 2 * (L[0] - lnl(n, np.r_[T[f], S])[0]) for f in LAWS[1:]}; return (c, law, d, gs, ws) if full else (c, law)


def sky(law, hid, seed, shape=1.):
    """a made-up list: hid = none | some (1 in 7 with a kick of 0.2 to 3 and up to 0.6 more mass) | many (1 in 3)"""
    rng = np.random.default_rng([99, seed]); sh = dict(none=0., some=.14, many=.33)[hid]; todo = np.arange(N); C = np.zeros(NC)
    for _ in range(60):
        if not len(todo): break
        k = len(todo); h = rng.random(k) < sh; m = np.where(h, rng.uniform(1.05, 1.6, k), 1.); kick = np.where(h, np.exp(rng.uniform(np.log(.2), np.log(3), k)), 0.)
        v, ok = motions(law, todo, m, shape, kick, rng); c = cells(v, todo); ok &= c >= 0; C += np.bincount(c[ok], minlength=NC); todo = todo[~ok]
    return C


ROWS = (("main", "main", K2, 1.), ("sizes steep", "steep", K2, 1.), ("sizes flat", "flat", K2, 1.), ("sizes short", "short", K2, 1.), ("sizes far", "far", K2, 1.), ("errors squared x 1.00", "main", 1., 1.), ("errors squared x 1.34", "main", 1.34, 1.),
        ("true masses 3 % lower", "main", K2, .97), ("true masses 3 % higher", "main", K2, 1.03), ("true masses 6 % lower", "main", K2, .94), ("true masses 6 % higher", "main", K2, 1.06))


def read():
    v = np.load(REPO / "_external_data" / "wbm33" / "locked_motion.npz")["dv"]; i = np.arange(N); res = {}
    for tag, sz, k2, sc in ROWS:
        T = tables(sz, k2); c = cells(v, i, k2, 1 / np.sqrt(sc)); n = np.bincount(c[c >= 0], minlength=NC).astype(float); C, law, d, gs, ws = ceiling(n, T, True); res[tag] = dict(ceiling=C, can=law["can"], alt=law["alt"], profile=np.round(d, 2).tolist())
        print("%-24s pairs %d | ceiling on the pull (95 %%) %.3f | the law with hidden stars free misfits by %.1f / %.1f in 2dlnL, %.1f / %.1f errors" % (tag, n.sum(), C, law["can"], law["alt"], max(law["can"], 0) ** .5, max(law["alt"], 0) ** .5), flush=True)
        if tag == "main":
            print("   2dlnL against pull:", " ".join("%.2f:%.1f" % x for x in zip(gs, d))); w = ws[1.]; q = T["qn"][T["qn"][:, 0] >= .999999]
            print("   one best mixture at Newton's pull: share with a kick %.2f, with pull over 1.1 %.2f, strangers %.3f" % (w[:-1][q[:, 2] > 0].sum(), w[:-1][q[:, 0] > 1.1].sum(), w[-1]))
    json.dump(res, open(HERE / "read.json", "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "tab": T = tables(a[1], float(a[2])); print("tables", a[1:], T["newton"].shape, T["can"].shape)
    if a[0] == "test":
        T = tables(); law, hid = a[1].split("-"); sh = float(a[3]) if len(a) > 3 else 1.; o = [ceiling(sky(law, hid, int(a[2]) + j, sh), T) for j in range(40)]; c = np.array([x[0] for x in o]); can, alt = [np.array([x[1][f] for x in o]) for f in LAWS[1:]]; f3 = lambda x, r: np.round(np.quantile(x, [.1, .5, .9]), r)
        print("%-12s stretch %.1f, 40 skies: ceiling on the pull, 10/50/90 per cent" % (a[1], sh), f3(c, 2), "| misfit 2dlnL canonical", f3(can, 1), "alt", f3(alt, 1), "| over 4: %.2f / %.2f, over 9: %.2f / %.2f" % ((can > 4).mean(), (alt > 4).mean(), (can > 9).mean(), (alt > 9).mean())); np.save(OUT2 / ("test_%s_%s_%s.npy" % (a[1], a[2], sh)), np.stack([c, can, alt]))
    if a[0] == "read": read()
