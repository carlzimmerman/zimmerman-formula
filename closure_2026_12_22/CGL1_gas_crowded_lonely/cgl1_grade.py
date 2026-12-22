#!/usr/bin/env python3
"""CGL1 step 2 (6b871b065d, ADDENDUM_A1): hot-gas pressure of crowded and lonely red galaxies against the gas the law needs. python3 -B cgl1_grade.py controls | python3 -B cgl1_grade.py -> cgl1_controls.out | cgl1.out, cgl1.json. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import json; from cgl1_lib import *; from scipy.stats import chi2 as C2
CONLY = "controls" in sys.argv; L, RES = [], {}
def P(s=""): print(s, flush=True); L.append(s)
R = os.path.join(REPO, "_external_data", "rgx1"); Q, F, S = np.load(os.path.join(R, "lens.npz")), np.load(os.path.join(R, "flags.npz")), np.load(os.path.join(W_, "rings.npz")); u = S["use"]; z, mid, ur, de, ra = (Q[k][u] for k in ("z", "mid", "ur", "dec", "ra")); lam, hx, m1 = F["lam"][u], F["hx"][u], F["m1"][u]; patch = np.load(os.path.join(REPO, "_external_data", "gap1", "gap1_sums_filled.npz"))["patch"][u]; HM = (mid >= 10.9) & (mid < 11.3); red = ur > 2.2; NP = 40
qt = np.full(len(u), -1.)                                      # RGX1's quarters: rank of crowding among red lenses inside redshift slices of 0.05
for a in np.arange(.1, .5, .05): k = HM & (z >= a) & (z < a + .05); r = np.sort(lam[k & red]); qt[k] = np.minimum(np.floor(4 * np.searchsorted(r, lam[k]) / len(r)), 3)
def matched(a, b): q = np.floor((mid - 9) / .05).astype(int); ha, hb = (np.bincount(q[s], minlength=60).astype(float) for s in (a, b)); h = np.minimum(ha, hb); return tuple(np.where(x > 0, h / np.maximum(x, 1), 0.)[q] for x in (ha, hb))
NEED = {("crowded", "canonical"): (6.05, 3.72, 8.61), ("crowded", "alt"): (5.03, 2.99, 7.47), ("lonely", "canonical"): (1.75, .81, 2.99), ("lonely", "alt"): (1.40, .54, 2.48)}; GRP = {"crowded": (HM & (qt == 3), .89), "lonely": (HM & (qt >= 0) & (qt < 2), 0.)}
class Stack:
    def __init__(s, sel, col=0, mp="clean", null=False, flat=False, extra=None):
        w = np.ones(len(u)) if flat else matched(sel & red, sel & ~red)[col]; e = S["e_" + mp]; d = (e[:, 0] - np.nanmean(e[:, 1:], 1)) if null else S["y_" + mp] - np.nanmean(e, 1); ok = sel & (red if col == 0 else ~red) & S["ok_" + mp] & np.isfinite(d).all(1) & (w > 0)
        if extra is not None: ok &= extra
        s.k = np.flatnonzero(ok); w = w[s.k]; s.w = w; a = np.array([np.bincount(patch[s.k], w * d[s.k, i], NP) for i in range(NB)]).T; b = np.bincount(patch[s.k], w, NP); s.d = a.sum(0) / b.sum(); j = (a.sum(0) - a) / (b.sum() - b)[:, None]; j = j[b > 0]; n = len(j); s.J = j; s.C = (n - 1) / n * (j - j.mean(0)).T @ (j - j.mean(0)); s.e = np.sqrt(np.diag(s.C)); s.n, s.np = len(s.k), n
    def T(s, foot, fc, edge, **kw): return template(z[s.k], mid[s.k], s.w, foot, fc, edge, **kw)
    def fit(s, foot, fc, edge, const, **kw): return fit(s.d, s.C, s.T(foot, fc, edge, **kw), const, s.np)
def grade(st, g, foot, fc, sh=400., en=700., **kw):
    n, lo, hi = NEED[g, foot]; a, b, c = st.fit(foot, fc, sh, False, **kw), st.fit(foot, fc, en, True, **kw), st.fit(foot, fc, en, False, **kw); return ("SHORT" if a["hi"] < lo else "SHORT UNLESS IT STOPS EARLY" if c["hi"] < lo else "ENOUGH PRESSURE" if b["lo"] > lo and b["hi"] >= n else "CANNOT TELL"), a, b          # ADDENDUM A1
t3 = lambda a: f"{a['f']:.2f} [{a['lo']:.2f}, {a['hi']:.2f}]{'*' if a['edge'] else ''}"; y8 = lambda s: f"{np.round(s.d * 1e8, 1)} +- {np.round(s.e * 1e8, 1)}"
if CONLY:
    ok = {}; v = [(lambda q: np.trapz(4 * np.pi * RG ** 3 * q[0] / .52, np.log(RG)) * KPC ** 3 / (np.trapz(4 * np.pi * RG ** 4 * q[3] * q[2] * KPC ** 4, np.log(RG)) / 3) - 1)(gas(f, 10 ** 11.1, fc, A0[t], ed)) for f in (.5, 6.) for fc in (0, .89) for t in A0 for ed in (250., 400., 700., 1000.)]; ok["KA1"] = max(map(abs, v)) <= .01; P(f"KA1 pressure integral against a third of weight times radius: worst {max(map(abs, v)):.4f}: {ok['KA1']}")
    rng = np.random.default_rng(3); m = openmap("clean"); i = rng.choice(len(u), 200, replace=False); sg = 1.6 / 2.35482; ex, got = [], []
    for k in i: D = DA(z[k]); a = rings(m, S["era"][k, 0], S["ede"][k, 0], D)[0]; b = rings(m, S["era"][k, 0], S["ede"][k, 0], D, add=lambda r: 1e-5 * np.exp(-r ** 2 / 2 / sg ** 2))[0]; got.append(b - a); th = XE / D * 180 / np.pi * 60; q = np.exp(-th ** 2 / 2 / sg ** 2); ex.append(1e-5 * 2 * sg ** 2 * (q[:-1] - q[1:]) / (th[1:] ** 2 - th[:-1] ** 2))
    v = np.mean(got, 0) / np.mean(ex, 0) - 1; ok["KA2"] = bool(np.max(np.abs(v[:3])) <= .03); P(f"KA2 planted beam-sized source, rings 1 to 3 (the fourth holds {np.mean(ex, 0)[3] / np.mean(ex, 0)[0]:.0e} of the first): {np.round(v[:3], 4)}: {ok['KA2']}")
    K = RP * 0; zt = .25; K = np.exp(-(RP / DA(zt) * 180 / np.pi * 60) ** 2 / 2 / .5 ** 2); a = ringmat(zt) @ K; s2 = .25 + sg ** 2 + .25 / 12; th = XE / DA(zt) * 180 / np.pi * 60; q = np.exp(-th ** 2 / 2 / s2); b = .25 / s2 * 2 * s2 * (q[:-1] - q[1:]) / (th[1:] ** 2 - th[:-1] ** 2); P(f"     model smoothing against the closed form, rings 1 to 3: {np.round((a / b - 1)[:3], 4)}"); ok["KA2"] &= bool(np.max(np.abs((a / b - 1)[:3])) <= .03); pn = []
    for g, (sel, fc) in GRP.items(): x = Stack(sel, null=True); pn.append(float(C2.sf(x.d @ np.linalg.inv(x.C) @ x.d * (NP - NB - 2) / (NP - 1), NB))); P(f"KA3 empty places as {g} lenses: {y8(x)}e-8, p {pn[-1]:.2f}")
    ok["KA3"] = min(pn) > .01; d = S["y_clean"] - np.nanmean(S["e_clean"], 1); h = hx & np.isfinite(d).all(1); v = d[h, 0]; ok["KA4"] = bool(v.mean() > 5 * v.std() / np.sqrt(h.sum())); P(f"KA4 X-ray hosts (n {h.sum()}): signal over error in the inner ring {v.mean() / (v.std() / np.sqrt(h.sum())):.1f}: {ok['KA4']}")
    for foot in A0:
        for g, (sel, fc) in GRP.items():
            x = Stack(sel, null=True); e = Stack(sel); d0 = x.d.copy(); n, lo, hi = NEED[g, foot]; T7, T4 = e.T(foot, fc, 700.), e.T(foot, fc, 400.); iv = lambda T, f: np.array([np.interp(f, FF, T[:, k]) for k in range(NB)]); x.d = d0 + iv(T7, n); w, a, b = grade(x, g, foot, fc); x.d = d0 + iv(T4, .5); w2, a2, b2 = grade(x, g, foot, fc); P(f"[{foot}] twin E, {g}: needed {n} to 700 kpc planted: C, 700 kpc {t3(b)} -> {w}; twin S, 0.5 to 400 kpc planted: U, 400 kpc {t3(a2)} (line {lo}) -> {w2}")
            if g == "crowded": ok[f"twins {foot}"] = w == "ENOUGH PRESSURE" and w2[:5] == "SHORT"
            else: RES[f"lonely S bites {foot}"] = w2[:5] == "SHORT"
            for ed, c_ in ((400., False), (700., False), (700., True)): f0 = fit(iv(e.T(foot, fc, ed), n), e.C, e.T(foot, fc, ed), c_); P(f"      expected, f = {n}, edge {ed:.0f}, {'C' if c_ else 'U'}: 2-sigma range [{f0['lo']:.2f}, {f0['hi']:.2f}]")
    P(f"checks {ok}; lonely half can read SHORT: {RES}"); json.dump({k: bool(v) for k, v in {**ok}.items()}, open(os.path.join(HERE, "cgl1_checks.json"), "w")); open(os.path.join(HERE, "cgl1_controls.out"), "w").write("\n".join(L) + "\n"); sys.exit(0 if all(ok.values()) else 1)
CH = json.load(open(os.path.join(HERE, "cgl1_checks.json"))); GOOD = all(CH.values()); RES["checks"] = CH; ST = {g: Stack(sel) for g, (sel, fc) in GRP.items()}
P("rings 0-250, 250-500, 500-1000, 1000-2000 kpc, dust-cleaned map, lens minus empty sky, 1e-8")
for c, nm in ((0, "red"), (1, "blue")):
    for q in range(4): x = Stack(HM & (qt == q), c); P(f"  {nm} quarter {q + 1} (n {x.n:,}): {y8(x)}; standard map {y8(Stack(HM & (qt == q), c, 'standard'))}")
for g in GRP: P(f"  red {g} (n {ST[g].n:,}): {y8(ST[g])}; inner ring less the outermost {(ST[g].d[0] - ST[g].d[3]) * 1e8:.1f} +- {np.sqrt(ST[g].C[0, 0] + ST[g].C[3, 3] - 2 * ST[g].C[0, 3]) * 1e8:.1f}")
half = {"north": de > -15, "south": de <= -15}
for foot in A0:
    P(f"\n[{foot}]"); RES[foot] = {}
    for g, (sel, fc) in GRP.items():
        w, a, b = grade(ST[g], g, foot, fc); w = w if GOOD else "NOT EVALUABLE"; n, lo, hi = NEED[g, foot]; P(f"  {g}: gas needed {n} [{lo}, {hi}] star masses inside 250 kpc; seen at most (U, 400 kpc) {t3(a)}, chi2 {a['chi2']:.1f}/3; centred on the galaxy (C, 700 kpc) {t3(b)}, chi2 {b['chi2']:.1f}/2 -> {w}")
        P("     by edge, U / C: " + "; ".join(f"{ed:.0f} kpc {t3(ST[g].fit(foot, fc, ed, False))} / {t3(ST[g].fit(foot, fc, ed, True))}" for ed in (250., 400., 700., 1000.))); st = {}
        for nm, kw, gk in (("standard map", dict(mp="standard"), {}), ("beta 0.43", {}, dict(beta=.43)), ("beta 0.50", {}, dict(beta=.5)), ("edges 300 and 400", {}, dict(sh=300., en=400.)), ("edges 400 and 1000", {}, dict(en=1000.)), ("no X-ray hosts", dict(extra=~(hx | m1)), {}), ("no mass weights", dict(flat=True), {}), ("beam 1.5", {}, dict(fw=1.5)), ("beam 1.7", {}, dict(fw=1.7)), ("z below 0.3", dict(extra=z < .3), {}), ("north", dict(extra=half["north"]), {}), ("south", dict(extra=half["south"]), {})):
            x = Stack(sel, **kw) if kw else ST[g]; w1, a1, b1 = grade(x, g, foot, fc, **gk); st[nm] = w1; P(f"       {nm}: U {t3(a1)}, C {t3(b1)} -> {w1}")
        RES[foot][g] = dict(word=w, U400=a, C700=b, stress=st, fragile=[k for k, v in st.items() if v != w]); P(f"     FRAGILE: {RES[foot][g]['fragile'] or 'no'}")
    fs = {}
    for g, (sel, fc) in GRP.items(): x = ST[g]; T = x.T(foot, fc, 700.); fs[g] = [fit(d, x.C, T, True, x.np)["f"] for d in [x.d, *x.J]]
    a, b = np.array(fs["crowded"]), np.array(fs["lonely"]); D = a - b; e = float(np.sqrt((len(D) - 2) / (len(D) - 1) * np.sum((D[1:] - D[1:].mean()) ** 2))); nd = NEED["crowded", foot][0] - NEED["lonely", foot][0]; ne = np.hypot((NEED["crowded", foot][2] - NEED["crowded", foot][1]) / 4, (NEED["lonely", foot][2] - NEED["lonely", foot][1]) / 4); W = "NO DIFFERENCE SEEN" if D[0] < 2 * e else "CROWDED HOLD MORE" if D[0] > 3 * e else "BETWEEN"; W += ", KEEPS PACE WITH THE NEED" if W[0] == "C" and abs(D[0] - nd) < 2 * np.hypot(e, ne) else ""; RES[foot]["contrast"] = [W, float(D[0]), e]; P(f"  contrast, crowded less lonely (C, 700 kpc): {D[0]:.2f} +- {e:.2f} star masses, needed {nd:.2f} +- {ne:.2f} -> {W}")
rng = np.random.default_rng(9); sv = qt.copy(); k = np.flatnonzero(HM & (qt >= 0)); cell = red[k] * 10 ** 6 + np.floor(mid[k] / .1).astype(int) * 1000 + np.floor(z[k] / .05).astype(int); o = np.argsort(cell, kind="stable"); v = []
for _ in range(200): qt[k[o]] = sv[k][np.lexsort((rng.random(len(k)), cell))]; v.append((Stack(HM & (qt == 3)).d - Stack(HM & (qt >= 0) & (qt < 2)).d) * 1e8)
qt = sv; v = np.array(v); P(f"\ncrowded less lonely per ring {np.round((ST['crowded'].d - ST['lonely'].d) * 1e8, 1)}e-8; shuffled crowding: mean {np.round(v.mean(0), 1)}, spread {np.round(v.std(0), 1)}")
json.dump(RES, open(os.path.join(HERE, "cgl1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cgl1.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")
