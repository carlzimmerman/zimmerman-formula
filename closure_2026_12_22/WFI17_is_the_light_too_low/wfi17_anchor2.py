"""WFI17 part 5, POST HOC (after wfi17_anchor_real.out was seen): (1) sources over random stay 1.1 to 1.3 out to 2 Mpc, so most of that is coverage (random points near holes, clusters near none), not members: count members against the rings beyond 1.4 Mpc instead. (2) A1689 and A1835 against lensing by others. (3) the clusters' own near and far source bins: the faults s and d with the mass left free.
python3 -W ignore -B wfi17_anchor2.py -> wfi17_anchor2.out, .json"""
from wfi17_anchor import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []; rng = np.random.default_rng(4); J = {}
def P_(s=""): print(s, flush=True); OUT.append(s)
S = [An(n) for n in ("kids", "new")]; NMS = {"kids": "KiDS-Legacy", "new": "DECADE"}
def ratio2(s, k, rings=slice(0, NA), bins=None, T=None, Su=None, tab=False, drop=False):
    O, R = s.O[k], s.R[k]; cn = O[..., 2].sum(0) / np.maximum(R[..., 2].sum(0) / NRA, 1e-30); far = O[..., 6:, 2].sum((0, 2)) / np.maximum(R[..., 6:, 2].sum((0, 2)) / NRA, 1e-30); f = np.maximum(cn / np.maximum(far[:, None], 1e-9), 1.) if not drop else np.ones_like(cn); w = O[..., 2]; B = s.B[k][:, :, None]; T, Su = (s.T[k] if T is None else T)[:, None], (s.Su[k] if Su is None else Su)[:, None]; F = T * B / np.maximum(1 - Su * B, .2) * (1 + s.m)[None, :, None]; y = O[..., 0] / np.maximum(w, 1e-30) * f[None] - R[..., 0] / np.maximum(R[..., 2], 1e-30); u = w.copy()
    if bins is not None: u[:, [b for b in range(s.nb) if b not in bins]] = 0
    if tab: return (u * F * y)[..., rings], (u * F * F)[..., rings], f, (O[..., 4] * F * F)[..., rings]
    return (u * F * y)[..., rings].sum((1, 2)), (u * F * F)[..., rings].sum((1, 2)), f
fm = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x))
for src, lab in ((0, "clusters with members' speeds"), (1, "eRASS1 clusters")):
    P_(f"== {lab}, members counted against the outer rings")
    for tag, kw in (("main", {}), ("300 kpc to 1 Mpc", dict(rings=slice(0, 5))), ("beyond 1 Mpc", dict(rings=slice(5, NA))), ("far source bins only", dict(b="far")), ("near source bins only", dict(b="near"))):
        a = []
        for s in S:
            k = np.flatnonzero((s.F["src"] == src) & (s.fr > .5)); q = dict(kw); h = {"kids": 4, "new": 2}[s.nm]; b = q.pop("b", None); q["bins"] = None if b is None else range(h, s.nb) if b == "far" else range(h); n, d, f = ratio2(s, k, **q); a.append((n.sum() / d.sum(), boot(n, d, rng)))
            if tag == "main": P_(f"   {NMS[s.nm]}: sources over the outer rings, by bin, first four rings: " + " | ".join(fm(f[b, :4]) for b in range(s.nb)))
        a = np.array(a); w = a[:, 1] ** -2.; J[f"{src}|{tag}"] = (float((w * a[:, 0]).sum() / w.sum()), float(w.sum() ** -.5)); P_(f"  [{tag}] KiDS {a[0, 0]:.3f} +- {a[0, 1]:.3f}; DECADE {a[1, 0]:.3f} +- {a[1, 1]:.3f}; joined {J[f'{src}|{tag}'][0]:.3f} +- {J[f'{src}|{tag}'][1]:.3f}")
s = S[0]; P_("== A1689 and A1835 on KiDS over the forecast of the masses others found by lensing (own error: shapes only)")
for nm, M in (("A1689", {"speeds, c 3.9": (12.31e14, None), "LoCuSS (Okabe & Smith 2016) M200 15.7e14, c 3.8": (10.98e14 / .7, None), "the same mass, c 8 (strong lensing finds 7 to 10)": (10.98e14 / .7, 8.), "CCCP (Hoekstra et al. 2015) M500 17.3e14, c 3.7": (m200(17.3e14, .184), None)}), ("A1835", {"speeds, c 3.9": (12.02e14, None), "LoCuSS M200 14.4e14, c 3.8": (10.09e14 / .7, None), "CCCP M500 11.4e14, c 3.8": (m200(11.4e14, .253), None)})):
    k = np.flatnonzero((s.F["src"] == 0) & (s.F["nm"] == nm))
    for l, (m, c) in M.items(): T, Su = [np.array([nfw(m, s.z[k][0], MA, c)[i]]) for i in (0, 1)]; n, d, f, e = ratio2(s, k, T=T, Su=Su, tab=True, drop=True); P_(f"  {nm}, {l} (M200 {m / 1e14:.1f}e14): {n.sum() / d.sum():.2f} +- {math.sqrt(e.sum()) / d.sum():.2f}; beyond 700 kpc {n[..., 4:].sum() / d[..., 4:].sum():.2f} +- {math.sqrt(e[..., 4:].sum()) / d[..., 4:].sum():.2f}")
P_("== eRASS1, what the forecast hangs on (members counted against the outer rings)")
for tag, cf, kw, mm in (("as above", None, {}, 0), ("c200 lower by a quarter", .75, {}, 0), ("c200 higher by a quarter", 1.25, {}, 0), ("far source bins, beyond 1 Mpc", None, dict(b="far", rings=slice(5, NA)), 0), ("far source bins, beyond 1 Mpc, c200 lower by a quarter", .75, dict(b="far", rings=slice(5, NA)), 0), ("the heavier half (M200 above 3e14)", None, {}, 3e14), ("the lighter half", None, {}, -3e14)):
    a = []
    for s in S:
        k = np.flatnonzero((s.F["src"] == 1) & (s.fr > .5) & ((s.M > mm) if mm >= 0 else (s.M < -mm))); q = dict(kw); h = {"kids": 4, "new": 2}[s.nm]; q["bins"] = range(h, s.nb) if q.pop("b", None) else None
        if cf: q["T"], q["Su"] = [np.array([nfw(m, z, MA, cf * c200(m))[i] for m, z in zip(s.M[k], s.z[k])]) for i in (0, 1)]
        n, d, f = ratio2(s, k, **q); a.append((n.sum() / d.sum(), boot(n, d, rng)))
    a = np.array(a); w = a[:, 1] ** -2.; J[f"forecast|{tag}"] = (float((w * a[:, 0]).sum() / w.sum()), float(w.sum() ** -.5)); P_(f"  {tag}: KiDS {a[0, 0]:.3f} +- {a[0, 1]:.3f}; DECADE {a[1, 0]:.3f} +- {a[1, 1]:.3f}; joined {J[f'forecast|{tag}'][0]:.3f} +- {J[f'forecast|{tag}'][1]:.3f}")
P_("== the faults from the clusters' own source bins, mass free (all clusters, members counted against the outer rings)")
for s in S:
    k = np.flatnonzero(s.fr > .5); zz, NZ, _ = nzof(s.nm); bt = np.array([betas(zz, a) for a in NZ]); z = s.z[k]; g = np.array([[np.interp(z, ZG, bt[b, i]) for i in range(len(SG))] for b in range(s.nb)]) / np.maximum(np.array([np.interp(z, ZG, bt[b, 25]) for b in range(s.nb)]), 1e-9)[:, None]; zm = np.array([float((zz * a).sum() / a.sum()) for a in NZ])
    for lab, r in (("300 kpc to 2 Mpc", slice(0, NA)), ("beyond 1 Mpc", slice(5, NA))):
        n, d, f, e = ratio2(s, k, rings=r, tab=True); n, d, e = n.sum(2), d.sum(2), e.sum(2); zb = np.digitize(z, [.1, .15, .2, .25]); o = []
        for m in (1, 2):
            X = np.linspace(-.24, .24, 97) if m == 1 else np.linspace(-.6, .9, 151)
            def chi(x, wt):
                gg = np.array([np.interp(x, SG, g[b, :, i]) for b in range(s.nb) for i in range(len(k))]).reshape(s.nb, -1).T if m == 1 else (1 - x * .5 / zm)[None] * np.ones((len(k), 1)); c = 0.
                for q in range(5): i = zb == q; N_, D1, D2, E = [(wt[i, None] * t[i]).sum(0) for t in (n, d * gg, d * gg * gg, e)]; ok = E > 0; y, G_1, v = N_[ok] / np.maximum(d[i][:, ok].T @ wt[i], 1e-30), D1[ok] / np.maximum(d[i][:, ok].T @ wt[i], 1e-30), E[ok] / np.maximum(d[i][:, ok].T @ wt[i], 1e-30) ** 2; T = (y * G_1 / v).sum() / (G_1 ** 2 / v).sum(); c += ((y - T * G_1) ** 2 / v).sum()
                return c
            best_ = lambda wt: X[int(np.argmin([chi(x, wt) for x in X]))]; x0 = best_(np.ones(len(k))); bs = [best_(np.bincount(rng.integers(0, len(k), len(k)), minlength=len(k)).astype(float)) for _ in range(60)]; o.append(f"{'s' if m == 1 else 'd'} {x0:+.3f} +- {np.std(bs):.3f} (chi-square {chi(x0, np.ones(len(k))):.1f}, without {chi(0., np.ones(len(k))):.1f})"); J[f"fault|{s.nm}|{lab}|{m}"] = (float(x0), float(np.std(bs)))
        P_(f"  {NMS[s.nm]}, {lab}, {len(k)} clusters: " + "; ".join(o))
json.dump(J, open(os.path.join(HERE, "wfi17_anchor2.json"), "w"), indent=0); open(os.path.join(HERE, "wfi17_anchor2.out"), "w").write("\n".join(OUT) + "\n")
