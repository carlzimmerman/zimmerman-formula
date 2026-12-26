"""NCZ1 (FROZEN_CRITERIA.md): do the companions of big neighbours make the trend of companions' speed with the host's gas share? python3 -W ignore -B ncz1.py power WORLD FIRST LAST | powersum | checks | word | row N | rows
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ncz1_lib import *; import cgs1 as CG, cgs1_models as CM; CG.sample = sample; LG = []; OUT = os.environ.get("NCZ1_OUT", HERE); LINE = lambda: json.load(open(os.path.join(HERE, "ncz1_line.json"))); K0 = 2.; TURN = .5
def P(s=""): print(s, flush=True); LG.append(s)
def save(n, d=None): P(END); open(os.path.join(d or OUT, n + ".out"), "w").write("\n".join(LG) + "\n")
class Sky(CG.Sky):
    """CGS1's sky, its fit and its errors, with the zones of the big neighbours"""
    def __init__(s, zone=None, small2=.5, blank=None, **o):
        super().__init__(**o); s.B = bigs(s.H, s.u, small=small2); s.X = places(s.H, s.Q); s.zo = {**dict(k=K0), **(zone or {})}
        if blank is not None: s.B = add_blank(s, blank)
        s.m1, s.m2 = (zones(s.inv, s.X, s.dv, s.B, side=q, **s.zo) for q in (1, -1))
    def three(s, w=None, dv=None, **kw): g = lambda sub: s.b(dv=dv, w=w, sub=sub, **kw); return np.array([g(np.ones(len(s.i), bool)), g(~s.m1), g(~s.m2)])
    def pull(s, n=100, seed=1, **kw):
        """hosts, and cubes of 40 Mpc, drawn again; all three slopes from the same draw. The larger of the two scatters of each combination is its error"""
        rg = np.random.default_rng(seed); nh = len(s.u); p = xyz(s.H["ra"], s.H["dec"])[s.u] * (s.H["cz"][s.u] / 70)[:, None]; cu = np.unique(np.floor(p / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); nc = cu.max() + 1; return [np.array([s.three(w=np.bincount(rg.integers(0, k, k), minlength=k)[g][s.inv] + 1e-9, **kw) for _ in range(n)]) for g, k in ((np.arange(nh), nh), (cu, nc))]
def add_blank(s, lm):
    """galaxies with a redshift but no listed star mass, 300 kpc to 2.5 Mpc from the host, counted as neighbours of star mass 10^lm"""
    N = neighbours(); b = np.flatnonzero(~np.isfinite(N["lm"])); hs = s.u; H = s.H; u = xyz(H["ra"], H["dec"])[hs]; D = H["Dm"][hs]; q = cKDTree(N["u"][b]).query_ball_point(u, 2 * np.sin(np.minimum(.75 / D, .6) / 2), workers=4); h = np.repeat(np.arange(len(hs)), [len(a) for a in q]); j = b[np.concatenate([np.array(a, int) for a in q])]; dv = (N["cz"][j] - H["czu"][hs][h]) / (1 + H["czu"][hs][h] / C); ra, de = np.radians(H["ra"][hs][h]), np.radians(H["dec"][hs][h]); e = np.stack([-np.sin(ra), np.cos(ra), 0 * ra], 1); X = flat(u[h], e, np.cross(u[h], e), D[h] * 1e3, N["u"][j]); k = (abs(dv) < 1500) & (np.hypot(*X.T) > 300) & (j != H["own"][hs][h]); r, sg = halo(np.full(k.sum(), lm)); A = dict(h=h[k], j=j[k], dv=dv[k], X=X[k], r=r, sg=sg, lm=np.full(k.sum(), lm)); return {c: np.concatenate([s.B[c], A[c]]) for c in s.B}
GAP = .075      # CGS1's slope (-0.059) below the law's as it should read (+0.016)
def step(b, L0, L1): return (b[..., 1] - L1) - (b[..., 0] - L0)      # what taking the zones out does to the slope, the reading's own shift taken off
def lines(true0, true1): J = LINE(); return J["all"][0] * true0 + J["all"][1], J["out%.1f" % K0][0] * true1 + J["out%.1f" % K0][1]
def verdict(st, es, z):
    """st: the step, es its error; z: errors by which the slope outside the zones misses the law"""
    T, e = st / GAP, es / GAP; return "THE NEIGHBOURS MAKE IT" if st > 2.5 * es and abs(z) <= 2 else "THE NEIGHBOURS DO NOT MAKE IT" if T + 2 * e < .5 and z < -2 else "CANNOT TELL"
# ---------------------------------------------------------------- made-up speeds on the real places
WORLD = dict(law=("law", 0), halos=("lensing", 0), some=("law", .5), near=("law", 1), max=("law", 9))
def made(s, w, rg):
    """own companions by the model; 17 per cent strangers; in worlds some and near the companions inside the zones of gas-poor hosts belong to the neighbour the more often the poorer the host"""
    mod, q = WORLD[w]; i0, inv, H = s.u, s.inv, s.H; a, d = (z[i0] for z in H["dens"]); ms = H["ms"][i0] + .0144 * a + .12 * rg.normal(size=len(i0)); mg = H["mg"][i0] + H["eg"][i0] ** 2 * d + H["eg"][i0] * rg.normal(size=len(i0)); S = sigma(v2(mod, ms, mg, **(dict(ft="canonical") if mod == "law" else {})), inv, s.R, s.K) * 10 ** (.10 * rg.normal(size=len(i0)))[inv]; n = len(S); bg = rg.random(n) < .17; v = np.where(bg, rg.uniform(-s.W, s.W, n), rg.normal(size=n) * np.sqrt(S * S + EV ** 2))
    if q: vb, sb = s.own; p = (s.x < 0).astype(float) if q == 9 else np.clip(.25 - 1.2 * q * s.x, 0, 1); nb = np.isfinite(vb) & (rg.random(n) < p); t = vb + np.hypot(sb, EV) * rg.normal(size=n); s.nn = nb.mean(); v = np.where(nb, t, v)
    return np.where(abs(v) < s.W, v, rg.uniform(-s.W, s.W, n))
if __name__ == "__main__" and sys.argv[1] == "power":
    w, a, b = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); s = Sky(); s.own = owner(s.inv, s.X, s.dv, s.B); R = []; print("in zones %.3f, turned %.3f" % (s.m1.mean(), s.m2.mean()))
    for n in range(a, b): s.nn = 0; r = s.three(dv=made(s, w, np.random.default_rng(100 * n + 7))); R.append([*r, s.nn])
    json.dump(R, open(os.path.join(ST, "power_%s_%d.json" % (w, a)), "w")); R = np.array(R); print(w, "slopes all / outside zones / outside turned zones %s, sky to sky %s; companions of neighbours %.3f; outside zones less all: scatter %.4f; less turned: %.4f" % (R[:, :3].mean(0).round(3), R[:, :3].std(0).round(3), R[:, 3].mean(), (R[:, 1] - R[:, 0]).std(), (R[:, 1] - R[:, 2]).std()))
if __name__ == "__main__" and sys.argv[1] == "powersum":
    s = Sky(); P("made-up speeds on the real places of the %d companions round %d hosts; zones of %.0f halo radii hold %.3f of them, the turned zones %.3f" % (len(s.i), len(s.u), K0, s.m1.mean(), s.m2.mean())); t0 = CM.lsq(CM.logsig(s.H, s.Q, "law", s.K, ft="canonical"), s.x, s.mb); EM, EL, ES = .019, .014, .010
    P("the law's own slope here %+.3f. For the words every sky is set to the slope on record, -0.063 less than the law's; errors as on the real sky: slope outside the zones %.3f, forecast %.3f, step %.3f" % (t0, EM, EL, ES))
    for w, lab in (("law", "the law, no companions of neighbours"), ("halos", "halos by star mass, no companions of neighbours"), ("some", "the law, neighbours' companions in the zones, somewhat more round gas-poor hosts"), ("near", "the same, much more round gas-poor hosts"), ("max", "the law, every companion in a zone of a gas-poor host is the neighbour's")):
        R = np.concatenate([np.array(json.load(open(f))) for f in sorted(glob.glob(os.path.join(ST, "power_%s_*.json" % w)))]); st = R[:, 1] - R[:, 0]; tu = R[:, 2] - R[:, 0]; g = [verdict(q, ES, (-.063 + q) / math.hypot(EM, EL)) for q in st]; P("  %-82s %2d skies: slope %+.3f, outside zones %+.3f, outside turned zones %+.3f; step %+.4f, sky to sky %.4f (turned %+.4f); neighbours' companions %.3f of all; words: %s" % (lab, len(R), *R[:, :3].mean(0), st.mean(), st.std(), tu.mean(), R[:, 3].mean(), "-" if w == "law" else ", ".join("%s %d" % (x, g.count(x)) for x in sorted(set(g)))))
    save("ncz1_power", HERE)
# ---------------------------------------------------------------- the reading
def floor_ring(s): return np.digitize(s.R, RINGS)
def inzone(s): d = np.hypot(*s.B["X"].T) < K0 * s.B["r"]; v = abs(s.B["dv"]) < np.maximum(500, 3 * s.B["sg"]); h = np.zeros(len(s.u), bool); h[s.B["h"][d & v]] = True; return h[s.inv]
def groupsky(s): N = neighbours(); t = cKDTree(N["u"][N["src"] == 0]); u = xyz(s.H["ra"], s.H["dec"])[s.u]; return np.array([len(q) for q in t.query_ball_point(u, math.radians(.7))])[s.inv] >= 8
ROWS = [("as ruled", {}, {}), ("zones of 1.5 halo radii", dict(zone=dict(k=1.5)), {}), ("zones of 2.5 halo radii", dict(zone=dict(k=2.5)), {}), ("zones narrow in speed, 300 km/s or 2 spreads", dict(zone=dict(vmin=300., vk=2.)), {}), ("zones wide in speed, 1,000 km/s", dict(zone=dict(vmin=1000.)), {}), ("smaller neighbours too, to 1 dex below", dict(small2=1.), {}), ("only neighbours heavier than the host", dict(small2=0.), {}), ("galaxies without a listed mass count as 10^10.2", dict(blank=10.2), {}), ("step against the turned zones", {}, dict(turned=1)), ("hosts inside a zone out altogether", {}, dict(host=1)), ("lone out to 300 kpc", dict(iso=300.), {}), ("lone out to 700 kpc", dict(iso=700.), {}), ("beyond 1.5 arcmin", dict(beam=90.), {}), ("beyond 4 arcmin", dict(beam=240.), {}), ("window 700 km/s", dict(W=700.), {}), ("one floor share per ring", {}, dict(ce=floor_ring)), ("one weight per host", {}, dict(w=1)), ("FASHI alone", dict(src=0), {})]
SHOWN = [("lone out to 1,000 kpc", dict(iso=1000.), {}), ("only where the DESI group list is full", {}, dict(sky=groupsky))]
def one(n, nb=60):
    name, o, k = (ROWS + SHOWN)[n]; s = Sky(**o); k = dict(k); kw = {}
    if "host" in k: s.m1 = s.m1 | inzone(s); s.m2 = s.m1.copy()
    base = np.ones(len(s.i), bool) if "sky" not in k else k["sky"](s)
    if "ce" in k: kw["ce"] = k["ce"](s)
    w0 = 1 / np.bincount(s.inv)[s.inv] if "w" in k else np.ones(len(s.i)); f = lambda w: np.array([s.b(w=w, sub=base & q, **kw) for q in (np.ones(len(base), bool), ~s.m1, ~s.m2)]); b = f(w0); rg = np.random.default_rng(1); nh = len(s.u); p = xyz(s.H["ra"], s.H["dec"])[s.u] * (s.H["cz"][s.u] / 70)[:, None]; cu = np.unique(np.floor(p / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); D = [np.array([f(w0 * np.bincount(rg.integers(0, m, m), minlength=m)[g][s.inv] + 1e-9) for _ in range(nb if n else 150)]) for g, m in ((np.arange(nh), nh), (cu, cu.max() + 1))]
    F0, F1 = (CG.forecasts(s, None if n == 0 else CACHE["F"], base & q) for q in (np.ones(len(base), bool), ~s.m1)); r = dict(name=name, b=b.tolist(), n=[int((base & q).sum()) for q in (np.ones(len(base), bool), ~s.m1, ~s.m2)], hosts=[nh, len(np.unique(s.i[base & ~s.m1]))], F={}); alt = 2 if "turned" in k else 0; ES = max(np.std(d[:, 1] - d[:, alt]) for d in D); r["e"] = [max(np.std(d[:, c]) for d in D) for c in range(3)]; r["es"] = float(ES)
    for ft in FT:
        L0, L1 = lines(F0[ft]["law"][0], F1[ft]["law"][0]); st = float(step(b, L0, L1)) if not alt else float(b[1] - b[2]); z = (b[1] - L1) / math.hypot(r["e"][1], F1[ft]["law"][2]); J = LINE()["out%.1f" % K0]; r["F"][ft] = dict(L0=L0, L1=L1, step=st, z=float(z), word=verdict(st, ES, z), miss={m: float((b[1] - J[0] * F1[ft][m][0] - J[1]) / math.hypot(r["e"][1], F1[ft][m][2])) for m in F1[ft]})
    if n == 0:
        r["F_all"] = F0; q = np.digitize(s.H["x"][s.i], (-.15, .15)); r["thirds"] = [[int((q == c).sum()), float(s.m1[q == c].mean()), float(s.m2[q == c].mean()), float(math.sqrt((s.m1 ^ s.m2)[q == c].sum()) / (q == c).sum())] for c in range(3)]; v, g = owner(s.inv, s.X, s.dv, s.B); k_ = np.isfinite(v); v2_, _ = owner(s.inv, -s.X, -s.dv, s.B); k2 = np.isfinite(v2_); r["along"] = [float(np.mean(s.dv[k_] * np.sign(v[k_]))), float(np.std(s.dv[k_]) / k_.sum() ** .5), float(np.mean(-s.dv[k2] * np.sign(v2_[k2]))), float(np.std(s.dv[k2]) / k2.sum() ** .5)]
    return r
CACHE = {}
def ok():
    import subprocess; q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "ncz1.py", "ncz1_lib.py", "ncz1_lpg.py", "ncz1_line.json")
def tell(r):
    for ft in FT: f = r["F"][ft]; P("%-9s %-48s n %5d, %5d | slope %+.3f +- %.3f, outside zones %+.3f +- %.3f, turned %+.3f | step %+.4f +- %.4f (%.0f +- %.0f per cent of the trend) | law %+.1f, lensing %+.1f, moster %+.1f, behroozi %+.1f, calm %+.1f | %s" % (ft, r["name"], r["n"][0], r["n"][1], r["b"][0], r["e"][0], r["b"][1], r["e"][1], r["b"][2], f["step"], r["es"], 100 * f["step"] / GAP, 100 * r["es"] / GAP, f["z"], *[f["miss"][m] for m in ("lensing", "moster", "behroozi", "calm0")], f["word"]))
if __name__ == "__main__" and sys.argv[1] == "checks":
    s = Sky(); R = []; q = s.three(); d = s.three(dv=s.dv * 10 ** (-.06 * s.x)) - q; P("1 sabotage, real speeds times 10^(-0.06 x): the three slopes move by %s; each within 0.015 of -0.06: %s" % (" ".join("%+.3f" % v for v in d), bool((abs(d + .06) < .015).all()))); R.append((abs(d + .06) < .015).all()); rg = np.random.default_rng(3); xh = s.H["x"][s.u]; mh = np.digitize(s.H["mb"][s.u], MB); o = []
    for _ in range(40):
        y = xh.copy()
        for c in np.unique(mh): k = np.flatnonzero(mh == c); y[k] = xh[rg.permutation(k)]
        x = y[s.inv]; H2 = dict(s.H, x=s.H["x"].copy()); H2["x"][s.u] = y; ce = cells(H2, s.Q); o.append([s.b(x=x, ce=ce, sub=q_) - CM.lsq(np.log10(s.s0[q_]), x[q_], s.mb[q_]) for q_ in (np.ones(len(x), bool), ~s.m1)])
    o = np.array(o); m = o.mean(0); R.append((abs(m) < .006).all()); P("2 shuffled gas shares: mean slope %+.4f all, %+.4f outside zones (scatter %.4f, %.4f), within 0.006: %s" % (*m, *o.std(0), R[-1])); P("ALL PASSED" if all(R) else "FAILED: no word"); save("ncz1_checks", HERE)
if __name__ == "__main__" and sys.argv[1] == "word":
    assert ok(), "rules and programs must be committed first"; r = one(0); json.dump(r, open(os.path.join(OUT, "ncz1_word.json"), "w")); tell(r); P("share of companions in zones less turned zones, by gas share (poor, middle, rich): %s" % "; ".join("%d companions %.3f - %.3f = %+.3f +- %.3f" % (t[0], t[1], t[2], t[1] - t[2], t[3]) for t in r["thirds"])); P("mean speed towards the neighbour's own: in zones %+.0f +- %.0f km/s, in turned zones %+.0f +- %.0f" % tuple(r["along"])); save("ncz1_word")
if __name__ == "__main__" and sys.argv[1] == "row":
    assert ok(); CACHE["F"] = json.load(open(os.path.join(OUT, "ncz1_word.json")))["F_all"]
    for n in map(int, sys.argv[2:]): r = one(n); json.dump(r, open(os.path.join(OUT, "row_%d.json" % n), "w")); tell(r)
if __name__ == "__main__" and sys.argv[1] == "rows":
    r0 = json.load(open(os.path.join(OUT, "ncz1_word.json"))); c = {ft: 0 for ft in FT}
    for n in range(len(ROWS + SHOWN)):
        r = r0 if n == 0 else json.load(open(os.path.join(OUT, "row_%d.json" % n))); P("counted" if 0 < n < len(ROWS) else "main" if n == 0 else "shown"); tell(r)
        for ft in FT: c[ft] += 0 < n < len(ROWS) and r["F"][ft]["word"] != r0["F"][ft]["word"]
    P("; ".join("%s: %s, %d of %d counted rows change the word: %s" % (ft, r0["F"][ft]["word"], c[ft], len(ROWS) - 1, "FRAGILE" if c[ft] else "not fragile") for ft in FT)); save("ncz1_rows")
