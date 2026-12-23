"""WFI17 parts 2 and 3: does the light fall short near the lens only (members, hiding, sources pointing at it)? And is anything special to the lone lenses (thin or full source counts, survey edges, old or new redshifts)?
python3 -W ignore -B wfi17_near.py <checks|real> -> wfi17_near_<mode>.out, .json"""
from wfi17_bins import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P_(s=""): print(s, flush=True); OUT.append(s)
def rings(s, wt=None):
    """per cell and ring: signal over WFI7's simulated one, its error"""
    o = []
    for ce in s.cells: w = np.ones(len(ce["k"])) if wt is None else wt[ce["k"]]; S = s.S[ce["c"]]; den = np.maximum(w @ ce["den"], 1e-30); Y = (w @ ce["num"]) / den - (w @ ce["rn"]) / np.maximum(w @ ce["rd"], 1e-30); o.append((ce["c"], s.mid, Y / S, np.sqrt(((w[:, None] * ce["crs"]) ** 2).sum(0)) / den / S, ((w @ ce["rn"]) / np.maximum(w @ ce["rd"], 1e-30)) / S, (w @ ce["crs"]) / den / S))
    return o
def nearfit(L, r=slice(0, NR)):
    """a_c (1 - A 100 kpc / R), linear in a_c and a_c A summed: solved on a grid of A. -> mean a_inf, error, A, error of A, chi-square with and without A, mean a without A"""
    c = np.concatenate([[q[0]] * len(q[1][r]) for q in L]); x = np.concatenate([100 / q[1][r] for q in L]); y, e = [np.concatenate([q[i][r] for q in L]) for i in (2, 3)]; w = 1 / e ** 2
    def sol(A): g = 1 - A * x; a = np.array([(w * g * y)[c == k].sum() / (w * g * g)[c == k].sum() for k in range(3)]); v = np.array([1 / (w * g * g)[c == k].sum() for k in range(3)]); return a, v, float((w * (y - a[c] * g) ** 2).sum())
    X = np.linspace(-1.2, 1.2, 241); q = np.array([sol(A)[2] for A in X]); i = int(np.clip(q.argmin(), 1, 239)); p = np.polyfit(X[i - 1:i + 2], q[i - 1:i + 2], 2); A = float(-p[1] / (2 * p[0])); eA = float(max(p[0], 1e-9) ** -.5); a, v, c1 = sol(A); a0, v0, c0 = sol(0.); hi = sol(A + eA)[0].mean() - a.mean(); return dict(ai=float(a.mean()), e=float(math.hypot(v.sum() ** .5 / 3, hi)), A=A, eA=eA, c1=c1, c0=c0, a0=float(a0.mean()), e0=float(v0.sum() ** .5 / 3), n=len(y) - 3, ac=a.tolist(), slope=float(hi / eA))
def marks(s):
    """per lone lens: full source counts (0.3 to 1 Mpc, against others at its redshift), all cells of 0.1 degree within 0.2 degrees seen, redshift by DESI"""
    if s.nm == "kids":
        H = np.load(os.path.join(BL, "sky_hosts.npz")); L = np.load(os.path.join(BL, "lens.npz")); i = L["i"]; k = H["lone"][i]; ra, de, fl = [H[n][i][k] for n in ("ra", "de", "flag")]; K = np.load(os.path.join(EXT, "fsk1", "sky.npz")); M = K["FRESH"] | K["OLD"]; a, b = np.floor((ra - 120) / .1).astype(int), np.floor((de + 7) / .1).astype(int); get = lambda p, q: M[np.clip(p, 0, M.shape[0] - 1), np.clip(q, 0, M.shape[1] - 1)]
    else: L = np.load(os.path.join(STORE, "lens_new.npz")); ra, de, fl = L["ra"], L["de"], L["fl"]; H = np.load(os.path.join(EXT, "wfi17", "H.npy")); M = H > 40; a, b = (ra % 360 / .1).astype(int), ((de + 90) / .1).astype(int); get = lambda p, q: M[p % 3600, np.clip(q, 0, M.shape[1] - 1)]
    inn = np.all([get(a + i, b + j) for i in (-2, -1, 0, 1, 2) for j in (-2, -1, 0, 1, 2)], 0); n = np.zeros(s.n)
    for ce in s.cells: n[ce["k"]] += ce["den"][:, IN:].sum(1)
    zq = np.clip(((s.z - .05) / .01).astype(int), 0, 25); med = np.array([np.median(n[(zq == q) & (n > 0)]) if ((zq == q) & (n > 0)).sum() > 20 else 1. for q in range(26)]); return dict(full=n > med[zq], inside=inn, desi=fl == 0)
def mean_a(s, w, plant=None): A = s.amps(wt=w, plant=plant); f = fit([s], [A], 0); return f["f0"], f["e"]
if __name__ == "__main__":
    mode = sys.argv[1]; S = [Survey("kids"), Survey("new")]; rng = np.random.default_rng(23); fm = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); NMS = {"kids": "KiDS", "new": "DECADE"}; R = [rings(s) for s in S]; J = {}
    if mode == "checks":
        bad = 0; TR = np.array([.7, .65, .6])
        for A in (.4, 0., -.3):
            L0 = [(c, m, TR[c] * (1 - A * 100 / m), e) for r in R for c, m, y, e, *_ in r]; f = nearfit(L0); z = []
            for _ in range(60): q = nearfit([(c, m, y + rng.normal(size=len(y)) * e, e) for c, m, y, e in L0]); z.append(((q["A"] - A) / q["eA"], (q["ai"] - .65) / q["e"]))
            z = np.array(z); ok = abs(f["A"] - A) < .02 and abs(f["ai"] / .65 - 1) < .02 and (np.abs(z.mean(0)) < .5).all() and (z.std(0) < 1.5).all(); bad += not ok; P_(f"{'PASS' if ok else 'FAIL'} planted A = {A}, 0.650: without noise A {f['A']:+.3f}, {f['ai']:.3f} (read without the term {f['a0']:.3f}); 60 times with noise A {z[:, 0].mean():+.2f} +- {z[:, 0].std():.2f}, light {z[:, 1].mean():+.2f} +- {z[:, 1].std():.2f} errors off; error of A {f['eA']:.3f}, of light {f['e']:.3f}")
        for s in S:
            M = marks(s); m = M["full"].astype(float)
            def pl(s_, ce, Si, lo=.8): w = PW[ce["k"]]; g = np.where(m[ce["k"]] > 0, 1., lo)[:, None]; return .65 * Si * ((w[:, None] * g * ce["den"]).sum(0) / np.maximum((w[:, None] * ce["den"]).sum(0), 1e-30))
            r = []
            for h in (1, 0): PW = (m == h).astype(float); r.append(mean_a(s, PW, pl)[0])
            ok = abs(r[1] / r[0] - .8) < .01; bad += not ok; P_(f"{'PASS' if ok else 'FAIL'} {NMS[s.nm]}: a loss of 20 per cent planted in the thin half comes back as {r[1] / r[0]:.3f}")
        P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "real":
        assert "ALL PASS" in open(os.path.join(HERE, "wfi17_near_checks.out")).read()
        for lab, L in (("KiDS", R[0]), ("DECADE", R[1]), ("both", R[0] + R[1])):
            by = [[(lambda w: (np.average([q[i][k] for q in L], weights=w), sum(w) ** -.5))([1 / q[3][k] ** 2 for q in L]) for k in range(NR)] for i in (2, 4, 5)]; P_(f"{lab}: over the simulated signal by ring ({fm(L[0][1], 0)} kpc): {' '.join(f'{a:.2f}+-{b:.2f}' for a, b in by[0])}"); P_(f"   random points, same units: {' '.join(f'{a:+.3f}' for a, b in by[1])}; cross {' '.join(f'{a:+.2f}' for a, b in by[2])} (chi-square {sum((a / b) ** 2 for a, b in by[2]):.1f} for {NR})")
            f = nearfit(L); J[f"near|{lab}"] = f; P_(f"   1 - A (100 kpc / R): A {f['A']:+.3f} +- {f['eA']:.3f}; light far out {f['ai']:.3f} +- {f['e']:.3f} (by class {fm(f['ac'])}), without the term {f['a0']:.3f} +- {f['e0']:.3f}; chi-square {f['c1']:.1f} against {f['c0']:.1f} for {f['n']}; beyond 120 kpc only {nearfit(L, slice(3, NR))['a0']:.3f}, 300 kpc to 1 Mpc {nearfit(L, slice(IN, NR))['a0']:.3f}, 60 to 300 kpc {nearfit(L, slice(0, IN))['a0']:.3f}")
        r12 = [nearfit([(c, m, y, e) for q in R for c, m, y, e, *_ in q], x) for x in (slice(3, NR), slice(3, IN), slice(IN, NR))]; J["beyond"] = [(x["a0"], x["e0"]) for x in r12]; P_("both, 120 kpc to 1 Mpc, 120 to 300 kpc, 300 kpc to 1 Mpc: " + "; ".join(f"{x['a0']:.3f} +- {x['e0']:.3f}" for x in r12))
        for key, lab in (("full", "source counts above the middle against below"), ("inside", "no edge or hole within 0.2 degrees against one"), ("desi", "redshift by DESI against older ones")):
            T = []
            for s in S:
                m = marks(s)[key]
                try: a, b = mean_a(s, m.astype(float)), mean_a(s, (~m).astype(float))
                except Exception as ex: P_(f"{lab}, {NMS[s.nm]}: too few on one side ({m.sum()}, {(~m).sum()})"); continue
                r = b[0] / a[0]; e = abs(r) * math.hypot(a[1] / a[0], b[1] / b[0]); T.append((r, e)); P_(f"{lab}, {NMS[s.nm]}: {a[0]:.3f} +- {a[1]:.3f} ({m.sum():,}) against {b[0]:.3f} +- {b[1]:.3f} ({(~m).sum():,}); second over first {r:.2f} +- {e:.2f}")
            T = np.array(T); w = T[:, 1] ** -2.; J[f"split|{key}"] = (float((w * T[:, 0]).sum() / w.sum()), float(w.sum() ** -.5)); P_(f"   joined {J[f'split|{key}'][0]:.2f} +- {J[f'split|{key}'][1]:.2f}")
        json.dump(J, open(os.path.join(HERE, "wfi17_near_real.json"), "w"), indent=0)
    open(os.path.join(HERE, f"wfi17_near_{mode}.out"), "w").write("\n".join(OUT) + "\n")
