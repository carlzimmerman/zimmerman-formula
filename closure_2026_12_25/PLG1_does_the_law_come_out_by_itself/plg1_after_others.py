"""PLG1, after the reading, no vote: do the 83 other measured curves really fit neither picture, or do a few discs make it so?
    python3 -B -W ignore plg1_after_others.py            (PLG1_LIGHT=_both in front: three times the light)
Same discs, same star scale and same halos as plg1_after.py gap. There every point counts in a least-squares fit. Here each disc counts once, by its mean miss in log pull, and the sample by its middle disc, which a few wild discs cannot move.
A disc whose mean pull is below the pull of its own ordinary matter fits no picture at all: its speed, tilt, distance or star mass is wrong. That cut takes away slow discs only, so two cuts beside it treat slow and fast discs alike, and two choose by the tilt that the galaxy's image shows (plg1_after_tilts.csv), with no look at speed.
Light weighs a halo with its hot gas; the disc's own matter is taken off already (plg1.py, heavy), so 0.9 to 1 of what is left is cold and pulls in the disc. HEQ1 takes 5.41/6.41.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import sys; sys.argv = [sys.argv[0], "none"]; sys.dont_write_bytecode = True
import plg1 as p; from plg1 import *
OUT.clear(); GA = np.arange(-11.6, -9.0, .01); law1 = lambda gb, la: np.log10((gb + np.sqrt(gb * gb + 4 * 10 ** la * AU * gb)) / 2); T = {}
k = LMS > 9.3; L_ = np.mean([np.polyfit(LMS[k & q] - 10.4, LMD[k & q], 1) for q in (RAD, ~RAD)], 0); h = weigh(STD); lM = lambda x: h["A"] + h["B"] * (np.polyval(L_, x - 10.4) - 10.4)
z = dict(np.load(os.path.join(E_, "eqp1_rings.npz"))); i = z["id"].astype(int); F = []
TI = {int(l.split(",")[0]): (float(l.split(",")[6]), float(l.split(",")[7]), l.split(",")[2]) for l in open(os.path.join(H, "plg1_after_tilts.csv")).read().split("\n")[1:] if l}; assert len(TI) > 150, 'run plg1_after_tilts.py first'      # tilt used in the speeds, tilt by the image
for j in np.flatnonzero(z["kind"] == 1):
    q = (i == j) & (z["V"] > 0) & (z["st"] + z["gs"] > 1)
    if q.sum() >= 3 and EF[0] + .284 <= z["ms"][j] <= EF[-1] + .284: F.append(dict(tilt=TI.get(int(j), (np.nan, np.nan, "")), x=float(z["ms"][j]), mb=float(np.log10(10 ** z["ms"][j] + 10 ** z["mg"][j])), r=z["r"][q], lg=np.log10(z["V"][q] ** 2 / z["r"][q]), vb=(z["st"] + z["gs"])[q]))
FD = {}      # SPARC: 1 = distance by the Hubble flow (constant 73), anything else = measured another way
for l in open(os.path.join(TOP, "real_research", "data", "SPARC_Lelli2016c.mrt")):
    v = l.split()
    if len(v) >= 18 and v[0] not in FD:
        try: FD[v[0]] = int(v[4])
        except ValueError: pass
R = [dict(fd=FD[Q.n.values[q][0]], x=float(Q.x.values[q][0]) + .284, r=Q.r.values[q], lg=QG[q], vb=Q.vb.values[q]) for q in (Q.n.values == n for n in np.unique(Q.n.values))]
whole = p.halo
def part(sh):
    """plg1.py's halo with only a share of it pulling; the squeeze is reckoned from the part that pulls"""
    def f(lm, r, vb, dc, squeeze): v = sh * whole(lm, r, vb, dc, False); return v * (.45 + .38 * (FB * vb / v + 1.16) ** .53) if squeeze else v
    return f
cold_ = lambda q, sh: np.mean([np.log10((q["vb"] + part(sh)(lM(q["x"]), q["r"], q["vb"], 0., s)) / q["r"]) for s in (False, True)], 0)
def far(q): f = (75 if q["tilt"][2] == "Apertif" else 70) / 67.4; return dict(q, x=q["x"] + 2 * math.log10(f), mb=q["mb"] + 2 * math.log10(f), r=q["r"] * f, vb=q["vb"] * f, lg=q["lg"] - math.log10(f))      # the catalogues' distances rest on a Hubble constant of 75 (Apertif) or 70 (WALLABY); here on 67.4, as both footings do
F2 = [far(q) for q in F if q["tilt"][1] >= 40]
def far_(q, f): return dict(q, x=q["x"] + 2 * math.log10(f), r=q["r"] * f, vb=q["vb"] * f, lg=q["lg"] - math.log10(f))
R2 = [far_(q, 73 / 67.4 if q["fd"] == 1 else 1.) for q in R]
for q in R + F + F2 + R2: q["gb"] = q["vb"] / q["r"]; q["cold"], q["nine"], q["dark"] = cold_(q, 1.), cold_(q, .9), cold_(q, FB / (1 + FB)); q["bare"] = float(np.mean(q["lg"] - np.log10(q["gb"])))
class Set:
    """a sample: per disc the mean measured pull, the mean pull with halos of light, and the law's mean pull for every a0 on the grid"""
    def __init__(s, t): s.t = t; s.n = len(t); s.y, s.c, s.nine, s.dark = (np.array([q[k_].mean() for q in t]) for k_ in ("lg", "cold", "nine", "dark")); s.g = np.array([law1(q["gb"][:, None], GA[None]).mean(0) for q in t])
    def mid(s, v, u=None): u = np.arange(s.n) if u is None else u; return float(np.interp(0, -np.median(v[u][:, None] - s.g[u], 0), GA))      # the a0 that puts the middle disc right
    def ls(s, key="lg", lg=None):
        y, gb = np.concatenate([q[key] for q in s.t] if lg is None else lg), np.concatenate([q["gb"] for q in s.t]); f = ((y[:, None] - law1(gb[:, None], GA[None])) ** 2).mean(0); return float(GA[f.argmin()])
rng = np.random.default_rng(1225); SP, OT = Set(R), Set(F); OK_ = Set([q for q in F if q["bare"] > 0]); IM = Set([q for q in F if q["tilt"][1] >= 40]); FA, S2 = Set(F2), Set(R2); a = int(np.argmin(abs(GA - np.log10(1.16e-10)))); got = []      # planted: the law with 1.16e-10, 0.15 dex from disc to disc, eight discs 0.7 dex too slow
for _ in range(40): s = rng.normal(0, .15, OT.n); s[rng.choice(OT.n, 8, False)] -= .7; got.append((OT.mid(OT.g[:, a] + s), OT.ls(lg=[law1(q["gb"], GA[a]) + u for q, u in zip(F, s)])))
got = np.mean(got, 0); ok = abs(got[0] - GA[a]) < .1 and got[1] < got[0] - .05; P(f"{'PASS' if ok else 'FAIL'} planted: speeds made by the law with 1.16e-10 and eight of the 83 discs far too slow read {10 ** got[0] / 1e-10:.2f}e-10 by the middle disc, {10 ** got[1] / 1e-10:.2f}e-10 by least squares"); assert ok
P(f"{(np.array([q['bare'] for q in R]) <= 0).sum()} of SPARC's {SP.n} and {OT.n - OK_.n} of the {OT.n} other discs turn slower than their own ordinary matter alone would have them (by {', '.join(f'{-v:.2f}' for v in sorted(q['bare'] for q in F) if v <= 0)} dex in pull)"); T["below ordinary matter"] = [0, OT.n - OK_.n]
_t = np.array([q["tilt"][:2] for q in F]); _b = np.array([q["bare"] for q in F]); _s = _b <= 0; _g = np.isfinite(_t[:, 1]); from scipy.stats import spearmanr; _r = spearmanr((_t[:, 0] - _t[:, 1])[_g], _b[_g]); T["tilts"] = dict(with_image=int(_g.sum()), eight_used=_t[_s, 0].tolist(), eight_image=_t[_s, 1].tolist(), middle_used_less_image=[float(np.median((_t[:, 0] - _t[:, 1])[_g & _s])), float(np.median((_t[:, 0] - _t[:, 1])[_g & ~_s]))], rank=[float(_r[0]), float(_r[1])])
P(f"their tilt, used in the speed and by the image: {', '.join(f'{v[0]:.0f} and {v[1]:.0f}' for v in _t[_s])} degrees; used less image, middle disc: {np.median((_t[:, 0] - _t[:, 1])[_g & _s]):+.0f} for the eight, {np.median((_t[:, 0] - _t[:, 1])[_g & ~_s]):+.0f} for the rest; over all {_g.sum()} discs with an image, slow goes with a tilt set too high: rank correlation {_r[0]:.2f}, chance {_r[1]:.0e}")
P("mean miss of a disc in log pull, measured less forecast. Middle disc +- error from drawing discs again | mean of discs | scatter from disc to disc | discs more than 0.3 dex too slow, too fast"); LAST = lambda u: Set([dict(q, **{k_: q[k_][-1:] for k_ in ("r", "lg", "vb", "gb", "cold", "nine", "dark")}) for q in u])      # the last point of each curve alone, where the wide samples are read
SV = lambda n: Set([q for q in F2 if q["tilt"][2] == n])
SETS = (("SPARC", SP), ("-- same, Hubble 67.4 ", S2), ("--- its last points", LAST(R2)), ("--- the 63, last points", LAST(F2)), ("--- Apertif alone", SV("Apertif")), ("--- WALLABY alone", SV("WALLABY")), ("other measured curves", OT), ("- without those eight", OK_), ("- image tilted by 40 up", IM), ("-- same, Hubble 67.4", FA))
for n, s in SETS:
    T[n] = {}; dr = rng.integers(0, s.n, (400, s.n))
    for w, f in (("law, canonical", np.array([np.interp(np.log10(A0["canonical"]), GA, v) for v in s.g])), ("law, alt", np.array([np.interp(np.log10(A0["alt"]), GA, v) for v in s.g])), ("halos weighed by light", s.c)):
        d = s.y - f; e = np.median(d[dr], 1).std(), d[dr].mean(1).std(); T[n][w] = dict(middle=[float(np.median(d)), float(e[0])], mean=[float(d.mean()), float(e[1])], scatter=float(d.std()), slow=int((d < -.3).sum()), fast=int((d > .3).sum())); P(f"  {n:22s} {s.n:3d} {w:23s} {np.median(d):+.3f} +- {e[0]:.3f} | {d.mean():+.3f} +- {e[1]:.3f} | {d.std():.3f} | {int((d < -.3).sum())}, {int((d > .3).sum())}")
P("a0 in 1e-10 m/s^2: by the middle disc (error in dex from drawing discs again), and by least squares over all points | the same places with halos weighed by light | the middle disc's log a0, light less measured")
for n, s in SETS:
    dr = rng.integers(0, s.n, (200, s.n)); m, c = s.mid(s.y), s.mid(s.c); b = np.array([(s.mid(s.y, u), s.mid(s.c, u)) for u in dr]); e, g = b[:, 0].std(), (b[:, 1] - b[:, 0]).std(); l1, l2 = s.ls(), s.ls("cold"); T[n]["a0"] = dict(middle=[10 ** m, float(e)], ls=10 ** l1, light=[10 ** c, 10 ** l2], apart=[c - m, float(g)]); T[n]["a0"]["light, 0.9 and 5.41/6.41 of its pull"] = [10 ** s.mid(s.nine), 10 ** s.mid(s.dark)]; P(f"  {n:22s} {s.n:3d} | {10 ** m / 1e-10:.2f} ({e:.3f}), {10 ** l1 / 1e-10:.2f} | {10 ** c / 1e-10:.2f}, {10 ** l2 / 1e-10:.2f} | {c - m:+.2f} +- {g:.2f} | if 0.9 or 5.41/6.41 of the halo pulls in the disc: {10 ** s.mid(s.nine) / 1e-10:.2f}, {10 ** s.mid(s.dark) / 1e-10:.2f}")
w = []
for sh in (1., .9, FB / (1 + FB)): p.halo = part(sh); w.append(10 ** float(one(h, STD, four=False)["a"].mean()))
p.halo = whole; m = 10 ** read(LV, own(), ALL, (RAD, ~RAD)); T["wide samples"] = dict(n=int(len(S)), a0=m, light=w); P(f"  {'the wide samples':22s} {len(S)} | {m / 1e-10:.2f} (chance and shared errors on the page) | {w[0] / 1e-10:.2f} | {math.log10(w[0] / m):+.2f} | if 0.9 or 5.41/6.41 of the halo pulls in the disc: {w[1] / 1e-10:.2f}, {w[2] / 1e-10:.2f}")
q_ = math.log10(70 / 67.4); keep = p.B, p.LMS, p.LMD, p.S; p.B, p.LMS, p.LMD, p.S = B * 10 ** q_, LMS + 2 * q_, LMD + 2 * q_, S.assign(lmhi=S.lmhi + 2 * q_, lmg=S.lmg + 2 * q_, h=S.h * 10 ** q_); m2, w2 = 10 ** read(LV, p.own(), ALL, (RAD, ~RAD)), []      # the same discs moved from their Hubble constant of 70 to 67.4; the weight of a halo at given star mass as before
for sh in (1., .9, FB / (1 + FB)): p.halo = part(sh); w2.append(10 ** float(one(h, STD, four=False)["a"].mean()))
p.halo = whole; p.B, p.LMS, p.LMD, p.S = keep; T["wide samples, Hubble 67.4"] = dict(a0=m2, light=w2); P(f"  {'-- same, Hubble 67.4':22s} {len(S)} | {m2 / 1e-10:.2f} | {w2[0] / 1e-10:.2f} | {math.log10(w2[0] / m2):+.2f} | if 0.9 or 5.41/6.41 of the halo pulls in the disc: {w2[1] / 1e-10:.2f}, {w2[2] / 1e-10:.2f}")
E2 = np.array([((q["lg"][:, None] - law1(q["gb"][:, None], GA[None])) ** 2).sum(0) for q in R]); np_ = np.array([len(q["lg"]) for q in R]); dr = rng.integers(0, len(R), (300, len(R))); o = []      # SPARC's points in least squares, as in L4, with a share of the halo pulling
for sh, k_ in ((1., "cold"), (.9, "nine"), (FB / (1 + FB), "dark")):
    e2 = np.array([((q["lg"] - q[k_]) ** 2).sum() for q in R]); f = lambda u: math.sqrt(e2[u].sum() / np_[u].sum()) - math.sqrt(E2[u].sum(0).min() / np_[u].sum()); u0 = np.arange(len(R)); o.append(dict(share=sh, a0=10 ** SP.ls(k_), miss=math.sqrt(e2.sum() / np_.sum()), less=[f(u0), float(np.std([f(u) for u in dr]))]))
T["SPARC, least squares"] = o; P(f"SPARC's {np_.sum()} points in least squares: the law with a0 fitted misses by {math.sqrt(E2.sum(0).min() / np_.sum()):.3f} dex; halos of light, if all, 0.9 or 5.41/6.41 of them pulls: a0 " + ", ".join(f"{v['a0'] / 1e-10:.2f}" for v in o) + ", miss " + ", ".join(f"{v['miss']:.3f}" for v in o) + ", less the law's " + ", ".join(f"{v['less'][0]:+.3f} +- {v['less'][1]:.3f}" for v in o))
P("climb of log a0 per factor ten in ordinary mass, last point of each of the other curves, three groups, middle disc of each: measured | halos weighed by light | apart, by chance")
X, y, c, gb, bare = np.array([q["mb"] for q in F]), *(np.array([f(q) for q in F]) for f in (lambda q: q["lg"][-1], lambda q: q["cold"][-1], lambda q: q["gb"][-1], lambda q: q["bare"])); M = law1(gb[:, None], GA[None]); d = OT.y - np.array([np.interp(-10., GA, v) for v in OT.g]); w = 1.4826 * np.median(abs(d - np.median(d)))
def cl(u, v): g = np.digitize(X[u], np.quantile(X[u], [1 / 3, 2 / 3])); return np.polyfit([np.median(X[u[g == j]]) for j in range(3)], [np.interp(0, -np.median(v[u[g == j]][:, None] - M[u[g == j]], 0), GA) for j in range(3)], 1)[0]
for n, K in (("all", X > 0), ("without those eight", bare > 0), ("image tilted by 40 degrees or more", _t[:, 1] >= 40), ("image tilted by 50 degrees or more", _t[:, 1] >= 50), ("within 3 robust scatters, slow or fast", abs(d - np.median(d)) < 3 * w), ("within 2 robust scatters, slow or fast", abs(d - np.median(d)) < 2 * w)):
    u = np.flatnonzero(K); b = np.array([(cl(q, y), cl(q, c)) for q in (rng.choice(u, len(u)) for _ in range(200))]); m, f = cl(u, y), cl(u, c); out = d[~K] - np.median(d); T["climb, " + n] = dict(n=len(u), slow_out=int((out < 0).sum()), fast_out=int((out > 0).sum()), measured=[m, float(b[:, 0].std())], light=f, apart=[f - m, float((b[:, 1] - b[:, 0]).std())])
    P(f"  {n:40s} {len(u)} discs (left out {int((out < 0).sum())} slow, {int((out > 0).sum())} fast) | {m:+.2f} +- {b[:, 0].std():.2f} | {f:+.2f} | {f - m:+.2f} +- {(b[:, 1] - b[:, 0]).std():.2f}")
save("plg1_after_others", T)
