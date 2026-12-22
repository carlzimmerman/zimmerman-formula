#!/usr/bin/env python3
"""CGL2 step 2 (criteria ab824b6115, ADDENDUM_A1): X-ray photons at crowded and lonely red galaxies against the gas the law needs. python3 -B cgl2_grade.py controls -> cgl2_controls.out; python3 -B cgl2_grade.py -> cgl2.out, cgl2.json. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
from cgl2_lib import *; from scipy.stats import poisson
CONLY = "controls" in sys.argv; L = []
def P(s=""): print(s, flush=True); L.append(s)
D = np.load(os.path.join(W2, "counts.npz")); R_ = os.path.join(REPO, "_external_data", "rgx1"); Q, F = np.load(os.path.join(R_, "lens.npz")), np.load(os.path.join(R_, "flags.npz")); u = D["use"]; z, mid, ur, de = (Q[k][u] for k in ("z", "mid", "ur", "dec")); lam, hx, m1 = (F[k][u] for k in ("lam", "hx", "m1")); C, E, om, eC, eE = (D[k].astype(float) for k in ("C", "E", "om", "eC", "eE")); NP = 40; patch = np.load(os.path.join(REPO, "_external_data", "gap1", "gap1_sums_filled.npz"))["patch"][u]; HMA = (Q["mid"] >= 10.9) & (Q["mid"] < 11.3); redA = Q["ur"] > 2.2; q_ = np.full(len(HMA), -1.)
for a in np.arange(.1, .5, .05): k = HMA & (Q["z"] >= a) & (Q["z"] < a + .05); r = np.sort(F["lam"][k & redA]); q_[k] = np.minimum(np.floor(4 * np.searchsorted(r, F["lam"][k]) / len(r)), 3)      # quarters from the whole sample, as CGL1
qt, HM, red = q_[u], HMA[u], redA[u]
def matched(a, b): q = np.floor((mid - 9) / .05).astype(int); ha, hb = (np.bincount(q[s], minlength=60).astype(float) for s in (a, b)); h = np.minimum(ha, hb); return tuple(np.where(x > 0, h / np.maximum(x, 1), 0.)[q] for x in (ha, hb))
NEED = {("crowded", "canonical"): (6.05, 3.72, 8.61), ("crowded", "alt"): (5.03, 2.99, 7.47), ("lonely", "canonical"): (1.75, .81, 2.99), ("lonely", "alt"): (1.40, .54, 2.48)}; GRP = {"crowded": (HM & (qt == 3), .89), "lonely": (HM & (qt >= 0) & (qt < 2), 0.)}
EV = np.arange(20)
def excess(ring=0, places=EV, counts=None, zero="empty", clean=True, bright=False):
    """counts less background at every galaxy; the background from its empty places, or from its own 1 to 2 Mpc ring"""
    c = C[:, ring] if counts is None else counts; e = E[:, ring]; ok = e > 5
    if zero == "ring": b = C[:, 3] / np.maximum(E[:, 3] * om[:, 3], 1e-9) * e * om[:, ring]; far = poisson.sf(c - 1, np.maximum(b, 1e-3)) <= 1e-6; return c - b, b, ok & (E[:, 3] > 5) & (far if bright else ~far)
    n, t = eC[:, places, ring], eE[:, places, ring]
    if clean: m = np.where(t > 5, t * (n.sum(1) / np.maximum(t.sum(1), 1))[:, None], 1e9); g = poisson.sf(n - 1, m) > 1e-6; n, t = n * g, t * g
    b = e * n.sum(1) / np.maximum(t.sum(1), 1e-9)
    if clean: far = poisson.sf(c - 1, np.maximum(b, 1e-3)) <= 1e-6; ok = ok & (far if bright else ~far)
    return c - b, b, ok & (t.sum(1) > 5)
class Group:
    def __init__(s, g, col=0, flat=False, extra=None, sel=None, **kw):
        s.sel, s.fc = (GRP[g] if sel is None else (sel, 0.)); w = np.ones(len(u)) if flat else matched(s.sel & red, s.sel & ~red)[col]; x, b, ok = excess(**kw); ok = ok & s.sel & (red if col == 0 else ~red) & (w > 0) & (extra if extra is not None else True); s.k = np.flatnonzero(ok); s.w = w[s.k]; s.x = x[s.k]; s.b = b[s.k]; s.e = E[s.k, kw.get("ring", 0)]; s.om = om[s.k, kw.get("ring", 0)]; s.p = patch[s.k]; s.n = len(s.k); s.c = s.x + s.b; s.br = None
        if kw.get("clean", True) and not kw.get("bright", False): s.br = Group(g, col, flat, extra, sel, **{**kw, "bright": True}); s.phi = s.br.w.sum() / (s.br.w.sum() + s.w.sum())
    def T(s, foot, **kw): return want(table(foot, s.fc, **kw), mid[s.k], z[s.k], s.w * s.e)[1]
    def per(s, v): return np.bincount(s.p, v, NP)
def jk(num, den): a = (num.sum() - num) / (den.sum() - den); a = a[den > 0]; n = len(a); return num.sum() / den.sum(), float(np.sqrt((n - 1) * np.mean((a - a.mean()) ** 2)))
def fgas(s, foot, minus=None, scale=1., **kw):
    """best f and its 2-sigma ends from the excess; minus = a second group whose excess per area and second is the zero"""
    Tt = table(foot, s.fc, **kw); y, W = want(Tt, mid[s.k], z[s.k], s.w * s.e); ref = y[list(FN[1:]).index(3)] * s.w * s.e; num, den = s.per(s.w * s.x), s.per(ref)
    if minus is not None: a, b = minus.per(minus.w * minus.x), minus.per(minus.w * minus.e * minus.om); c = s.per(s.w * s.e * s.om); v = lambda i: (num.sum() - num[i] - (a.sum() - a[i]) / (b.sum() - b[i]) * (c.sum() - c[i])) / (den.sum() - den[i]); J = np.array([v(i) for i in range(NP) if den[i] > 0]); r = (num.sum() - a.sum() / b.sum() * c.sum()) / den.sum(); er = float(np.sqrt((len(J) - 1) * np.mean((J - J.mean()) ** 2)))
    else: r, er = jk(num, den)
    d = den.sum(); W = W * scale; o = dict(f=solve(r * d, W), lo=solve((r - 2 * er) * d, W), hi=solve((r + 2 * er) * d, W), s=r / er)
    if s.br is not None and s.br.n:                                                                     # ADDENDUM A1.2: the bright places on their own, all their light given to gas
        b = s.br; Wb = want(Tt, mid[b.k], z[b.k], b.w * b.e)[1] * scale; X = np.sum(b.w * b.x); q = 2 * np.sqrt(np.sum(b.w ** 2 * b.c)); fb, ub = solve(X, Wb), solve(X + q, Wb); o.update(rest=o["f"], bright=fb, phi=s.phi, f=(1 - s.phi) * o["f"] + s.phi * fb, hi=(1 - s.phi) * o["hi"] + s.phi * ub, lo=(1 - s.phi) * o["lo"])
    return o
t3 = lambda a: f"{a['f']:.2f} [{a['lo']:.2f}, {a['hi']:.2f}]"
def grade(g, foot, s, other=None, **kw):
    """the word, and the fits behind it"""
    n, lo, hi = NEED[g, foot]; f = {}
    for nm, k in (("Z0.3", dict(Z=.3)), ("Z0.1", dict(Z=.1)), ("700", dict(edge=700.))):
        k = {**kw, **k} if nm != "Z0.3" else {"Z": .3, **kw}; f[nm] = fgas(s, foot, **k); f[nm]["U"] = f[nm]["hi"]
        if other is not None: f[nm]["B"] = fgas(s, foot, minus=other, **k); f[nm]["U"] = max(f[nm]["hi"], f[nm]["B"]["hi"])
    a = f["Z0.3"]; w = "SHORT" if a["U"] < lo and f["Z0.1"]["U"] < lo else "SHORT UNLESS METAL-POOR" if a["U"] < lo else "ROOM, NOT PROOF" + (", only if it stops early" if f["700"]["U"] < lo else "") if a["lo"] > lo and a["U"] >= n else "SHORT UNLESS IT STOPS EARLY" if f["700"]["U"] < lo else "CANNOT TELL"; return w, f
def light(s):
    """mean 0.5 to 2 keV light inside the circle (erg/s), 0.25 keV and 0.3 solar"""
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "HGR1_hot_gas_red_blue")); import hgr1_lib as H1; zz = z[s.k]; q = np.array([float(eps(np.array([.25]), .3, v)[0]) / (4 * np.pi * (DA(v) * (1 + v) * CM) ** 2 * (1 + v)) for v in ZN]) / H1.lam(.25, .3); a, e = jk(s.per(s.w * s.x), s.per(s.w * s.e * np.exp(np.interp(np.log(zz), np.log(ZN), np.log(q))))); return a, e
if CONLY:
    ok = {}; sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "HGR1_hot_gas_red_blue")); import hgr1_lib as H1; M = 10 ** 11.1
    e2, kT = gas_em(.91, M, 0., "canonical", 250., .37); mine = np.trapz(4 * np.pi * RG ** 3 * e2, np.log(RG)) * CM ** 3 * H1.lam(.25, .3); r, s_ = H1.shape(.37, 10., 250.); w_ = 4 * np.pi * (r * H1.KPC) ** 2; n0 = .91 * M * H1.MSUN / (1.4 * H1.MP * H1.trap(w_ * s_, r * H1.KPC)); his = 1.2 * n0 ** 2 * H1.trap(w_ * s_ ** 2, r * H1.KPC) * H1.lam(.25, .3); one = float(e2 @ seen(.3, 1400., False)) * 4 * np.pi * (DA(.3) * 1.3 * CM) ** 2 * 1.3 / (np.trapz(4 * np.pi * RG ** 3 * e2, np.log(RG)) * CM ** 3); ok["KA1"] = abs(mine / his - 1) < .05 and abs(one - 1) < .05; P(f"KA1 light of 0.91 star masses, 0.25 keV: this code {mine:.3e}, HGR1 {his:.3e}; projection keeps {one:.4f} of the light: {ok['KA1']}")
    from astropy.io import fits; K = fits.getdata(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"), 1)[D["ks"]]; kz = np.array(K["BEST_Z"], float); Lx = np.array(K["L500_0520"], float); T = np.array(K["KT"], float); T = np.where(np.isfinite(T) & (T > .5) & (T < 15), T, 3.); kC, kE, th = D["kC"].astype(float), D["kE"], D["kth"]; b = kC[:, 2] / np.maximum(kE[:, 2] * (th[:, 2] ** 2 - th[:, 1] ** 2), 1e-9) * kE[:, 0] * th[:, 0] ** 2; x = kC[:, 0] - b; unit_ = 1e42 if np.nanmedian(Lx) < 1e10 else 1.; pr = np.array([l * unit_ / H1.lam(t, .3) * float(eps(np.array([t]), .3, min(max(v, ZG[0]), ZG[-1]))[0]) / (4 * np.pi * (DA(v) * (1 + v) * CM) ** 2 * (1 + v)) for l, t, v in zip(Lx, T, kz)]) * kE[:, 0]; g = np.isfinite(pr) & (pr > 20) & (kE[:, 2] > 5); q = x[g] / pr[g]; ok["KA2"] = bool(.85 < np.median(q) < 1.25); P(f"KA2 known clusters (n {g.sum()}): counts seen over expected from the catalogue's light, median {np.median(q):.3f}, 16 to 84 % {np.percentile(q, 16):.2f} to {np.percentile(q, 84):.2f}, summed {x[g].sum() / pr[g].sum():.3f}: {ok['KA2']}")
    sys.argv = ["x"]; import cgl2_stage as SG; import logging, warnings; logging.disable(50); warnings.simplefilter("ignore"); rat = []; rng = np.random.default_rng(4); ea, ed = D["ea"][:, 0], D["ed"][:, 0]; bt, sp = SG.near(ea, ed)
    for t in rng.choice(np.unique(bt[(sp < 1.2) & HM]), 4, replace=False):
        tr, X, wc = SG.tile(SG.TILES[t]); i = rng.choice(np.flatnonzero((bt == t) & (sp < 1.2)), 50, replace=False); th_ = np.degrees(SG.RK[1:] / DA(z[i])[:, None]); c, e = SG.read(tr, X, wc, ea[i], ed[i], th_); px, py = wc.all_world2pix(ea[i], ed[i], 0)
        for a, b_, h, ee in zip(px, py, th_[:, 0] * 900, e[:, 0]): y0, x0, H = int(round(b_)), int(round(a)), int(h) + 2; v = X[y0 - H:y0 + H + 1, x0 - H:x0 + H + 1]; yy, xx = np.mgrid[y0 - H:y0 + H + 1, x0 - H:x0 + H + 1]; m = np.hypot(xx - a, yy - b_) < h; rat.append(ee / v[m].mean())
    ok["KA4"] = abs(np.mean(rat) - 1) < .01; P(f"KA4 sampled exposure over the full pixel mean, inner circle, 200 places: {np.mean(rat):.4f} +- {np.std(rat):.4f} each: {ok['KA4']}")
    c0, rest = eC[:, 0, 0], EV[1:]; keep = eE[:, 0, 0] > 5; Es = E.copy(); E[:, 0] = eE[:, 0, 0]; v = {}
    for g in GRP: s = Group(g, counts=c0, places=rest, extra=keep); a, e = jk(s.per(s.w * s.x), s.per(s.w * s.b)); v[g] = a / e; P(f"KA3 empty places as {g} galaxies (n {s.n:,}): excess {a * 100:.2f} +- {e * 100:.2f} % of the background")
    ok["KA3"] = max(abs(x) for x in v.values()) < 2; pl = {}
    for foot in A0:                                                                                      # DEPARTURES D2: every one of the 20 empty places plays the galaxy in turn
        for nm in ("R", "S"):
            got = {g: [] for g in GRP}; mu = {}; gen = np.random.default_rng(11)
            for g, (sel, fc) in GRP.items(): y = want(table(foot, fc), mid, z, np.ones(len(u)))[0]; f = NEED[g, foot][0] if nm == "R" else 1.; k = np.flatnonzero(sel); lf = np.log(FN[1:]); a = np.clip(np.searchsorted(lf, np.log(f)) - 1, 0, len(lf) - 2); t = (np.log(f) - lf[a]) / (lf[a + 1] - lf[a]); mu[g] = k, np.exp((1 - t) * np.log(y[a][k]) + t * np.log(y[a + 1][k]))
            for v_ in EV:
                E[:, 0] = eE[:, v_, 0]; c = eC[:, v_, 0].copy(); kp = E[:, 0] > 5
                for g in GRP: c[mu[g][0]] += gen.poisson(mu[g][1] * E[mu[g][0], 0])
                gs = {g: Group(g, counts=c, places=np.delete(EV, v_), extra=kp) for g in GRP}
                for g in GRP: w, f = grade(g, foot, gs[g], gs["lonely"] if g == "crowded" else None); got[g].append((w, f["Z0.3"]["f"], f["Z0.3"]["U"], f["Z0.1"]["U"], f["700"]["U"]))
            for g in GRP:
                W_ = [x[0] for x in got[g]]; m = np.median([x[1:] for x in got[g]], 0); right = sum((x[:4] == "ROOM") if nm == "R" else x[:5] == "SHORT" for x in W_); P(f"[{foot}] twin {nm}, {g}, {NEED[g, foot][0] if nm == 'R' else 1.} planted at 20 sets of empty places: median f {m[0]:.2f}, U {m[1]:.2f}, at 0.1 solar {m[2]:.2f}, edge 700 {m[3]:.2f} (line {NEED[g, foot][1]}); right word {right} of 20; words { {x: W_.count(x) for x in sorted(set(W_))} }")
                if g == "crowded": ok[f"twin {nm} {foot}"] = right >= 16
    E[:] = Es; x, b, good = excess(clean=False); s2 = np.flatnonzero(hx.astype(bool) & good); v = x[s2].sum() / np.sqrt(np.sum(C[s2, 0])); ok["KA5"] = bool(v > 5); P(f"KA5 X-ray hosts (n {len(s2)}): {v:.1f} sigma: {ok['KA5']}"); P(f"checks {ok}"); json.dump({k: bool(v) for k, v in ok.items()}, open(os.path.join(HERE, "cgl2_checks.json"), "w")); open(os.path.join(HERE, "cgl2_controls.out"), "w").write("\n".join(L) + "\n"); sys.exit(0 if all(ok.values()) else 1)
CH = json.load(open(os.path.join(HERE, "cgl2_checks.json"))); GOOD = all(CH.values()); RES = dict(checks=CH); ST = {g: Group(g) for g in GRP}
P("counts less empty sky, per galaxy and 135 s, rings 0-250, 250-500, 500-1000, 1000-2000 kpc; mean 0.5 to 2 keV light inside 250 kpc, all sources, 1e40 erg/s")
for c, nm in ((0, "red"), (1, "blue")):
    for lab, sel in [(f"quarter {q + 1}", HM & (qt == q)) for q in range(4)] + [(g, GRP[g][0]) for g in GRP]:
        o = []
        for k in range(4): s = Group(None, c, sel=sel, ring=k); o.append(jk(s.per(s.w * s.x), s.per(s.w * s.e / 135)))
        s = Group(None, c, sel=sel); a, e = light(s); P(f"  {nm} {lab} (n {s.n:,}): " + ", ".join(f"{x:.4f} +- {y:.4f}" for x, y in o) + f"; light {a / 1e40:.1f} +- {e / 1e40:.1f}; background in the circle {np.average(s.b / s.e * 135, weights=s.w * s.e):.3f}")
def rows():
    yield from (("1 solar", {}, dict(Z=1.)), ("beta 0.30", {}, dict(beta=.3)), ("beta 0.43", {}, dict(beta=.43)), ("0.15 keV", {}, dict(Tfix=.15)), ("0.25 keV", {}, dict(Tfix=.25)), ("no absorption", {}, dict(nh=0.)), ("absorption 6e20", {}, dict(nh=6e20)), ("area x 0.9", {}, dict(scale=.9)), ("area of the cluster catalogue, x 1.17", {}, dict(scale=1.17)), ("no beam", {}, dict(psf=False)), ("no X-ray hosts", dict(extra=~(hx.astype(bool) | m1.astype(bool))), {}), ("no mass weights", dict(flat=True), {}), ("one part, as first frozen", dict(clean=False), {}), ("z below 0.2", dict(extra=z < .2), {}), ("z above 0.2", dict(extra=z >= .2), {}), ("north", dict(extra=de > -15), {}), ("south", dict(extra=de <= -15), {}), ("empties, first half", dict(places=EV[:10]), {}), ("empties, second half", dict(places=EV[10:]), {}), ("zero from own ring", dict(zero="ring"), {}))
for foot in A0:
    P(f"\n[{foot}]"); RES[foot] = {}
    for g in GRP:
        oth = ST["lonely"] if g == "crowded" else None; w, f = grade(g, foot, ST[g], oth); w = w if GOOD else "NOT EVALUABLE"; n, lo, hi = NEED[g, foot]; P(f"  {g}: needed {n} [{lo}, {hi}] star masses inside 250 kpc -> {w}")
        for nm in f: P(f"     {nm}: {t3(f[nm])}, {f[nm]['s']:.1f} sigma of light" + (f"; zero from the lonely ones {t3(f[nm]['B'])}" if "B" in f[nm] else "") + (f"; rest {f[nm]['rest']:.2f}, bright {f[nm]['bright']:.1f} in {100 * f[nm]['phi']:.2f} % of the weight" if "phi" in f[nm] else "") + f"; U {f[nm]['U']:.2f}")
        P("     darker gas, U: " + "; ".join(f"{nm} {max([fgas(ST[g], foot, **k)['hi']] + ([fgas(ST[g], foot, minus=oth, **k)['hi']] if oth else [])):.2f}" for nm, k in (("spread evenly, 0.3 solar", dict(beta=0.)), ("spread evenly, 0.1 solar", dict(beta=0., Z=.1)), ("no metals, measured shape", dict(Z=0.)), ("no metals, spread evenly", dict(beta=0., Z=0.)))) + f"; edge 400 kpc {max([fgas(ST[g], foot, edge=400.)['hi']] + ([fgas(ST[g], foot, minus=oth, edge=400.)['hi']] if oth else [])):.2f}"); st = {}
        for nm, kw, gk in rows():
            s = Group(g, **kw) if kw else ST[g]; o2 = (Group("lonely", **kw) if kw else ST["lonely"]) if g == "crowded" else None; w1, f1 = grade(g, foot, s, o2, **gk); st[nm] = w1; P(f"       {nm}: {t3(f1['Z0.3'])}, U {f1['Z0.3']['U']:.2f}; 0.1 solar U {f1['Z0.1']['U']:.2f}; edge 700 U {f1['700']['U']:.2f} -> {w1}")
        cl = lambda x: x[:5]; RES[foot][g] = dict(word=w, fits=f, stress=st, fragile=[k for k, v in st.items() if (cl(v) == "SHORT") != (cl(w) == "SHORT")]); P(f"     FRAGILE: {RES[foot][g]['fragile'] or 'no'}")
    a, b = (fgas(ST[g], foot) for g in GRP); ea, eb = (a["hi"] - a["lo"]) / 4, (b["hi"] - b["lo"]) / 4; dD, e = a["f"] - b["f"], np.hypot(ea, eb); nd = NEED["crowded", foot][0] - NEED["lonely", foot][0]; ne = np.hypot(*[(NEED[g, foot][2] - NEED[g, foot][1]) / 4 for g in GRP]); W = ("CROWDED SHINE MORE" if dD > 3 * e else "NO CLEAR DIFFERENCE") + (", GROWS TOO LITTLE" if (nd - dD) > 2 * np.hypot(e, ne) else ", KEEPS PACE" if abs(nd - dD) <= 2 * np.hypot(e, ne) else ""); RES[foot]["contrast"] = [W, dD, e]; P(f"  contrast in gas, crowded less lonely: {dD:.2f} +- {e:.2f}, needed {nd:.2f} +- {ne:.2f} -> {W}")
json.dump(RES, open(os.path.join(HERE, "cgl2.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cgl2.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")
