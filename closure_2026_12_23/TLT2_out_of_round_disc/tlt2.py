"""TLT2: how much of AGC 114905's miss can be a disc that is not round? FROZEN_CRITERIA.md (f5374afb21).
  python3 -W ignore -B tlt2.py | MUTATE   -> tlt2.out / .json, tlt2_MUTATE.out (the round disc must not meet the line; exit 1)
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, numpy as np; from statistics import NormalDist
HERE = os.path.dirname(os.path.abspath(__file__)); D = math.pi / 180; rng = np.random.default_rng(114905); MUT = "MUTATE" in sys.argv; LG = []; bad = 0; ND = NormalDist()
def P(s=""): print(s, flush=True); LG.append(s)
def ok(c, s):
    global bad; bad += not c; P(("PASS " if c else "FAIL ") + s)
CARD = json.load(open(HERE + "/../FTC1_final_theory_card/ftc1_card.json"))["gates"]["G10c"]; OFF = dict(canonical=-.719, alt=-.758); LINE = -.10
REST = {f: math.sqrt(CARD[f]["half2"][1] ** 2 - (2 / math.tan(CARD[f]["half2"][2] * D) * CARD[f]["half2"][3] * D / math.log(10)) ** 2) for f in OFF}
def outline(i, e, c, p):
    """axis ratio on the sky and its angle from the line of nodes, of the ellipsoid 1 : 1-e : c"""
    b2 = (1 - e) ** 2; X = np.cos(p) ** 2 + b2 * np.sin(p) ** 2; Y = (np.sin(p) ** 2 + b2 * np.cos(p) ** 2) * np.cos(i) ** 2 + c * c * np.sin(i) ** 2; Z = (1 - b2) * np.sin(p) * np.cos(p) * np.cos(i)
    r = np.sqrt((X - Y) ** 2 / 4 + Z * Z); m = (X + Y) / 2; return np.sqrt((m - r) / (m + r)), .5 * np.arctan2(2 * Z, X - Y)
F = np.arange(48) * 2 * math.pi / 48
def speeds(i, e, p):
    """line-of-sight speeds round the sky, true speed 1"""
    i, e, p = (np.atleast_1d(x)[:, None] for x in (i, e, p)); t = np.arctan2(np.sin(F) / np.cos(i), np.cos(F)); u = 2 * (t - p); return np.sin(i) * (-e * np.sin(u) * np.sin(t) + (1 - e * np.cos(u)) * np.cos(t))
IG, AG = np.arange(2., 82, 1), np.arange(-40., 41, 2.); 
def temp(i, a): x = F[None] - np.atleast_1d(a)[:, None] * D; return np.cos(np.arctan2(np.sin(x) / math.cos(i * D), np.cos(x)))
TF = temp(31., AG); TA = np.concatenate([temp(i, AG) for i in IG]); NF, NA = (TF ** 2).sum(1), (TA ** 2).sum(1)
def ring(v):
    """the team's reading: speed and axis at tilt 31, and the tilt if it is left free"""
    C = v @ TF.T; k = np.argmax(np.sign(C) * C * C / NF, 1); V = C[np.arange(len(v)), k] / NF[k] / math.sin(31 * D); C = v @ TA.T; j = np.argmax(np.sign(C) * C * C / NA, 1); return V, AG[k], IG[j // len(AG)]
g = lambda x, m, s: np.exp(-.5 * ((x - m) / s) ** 2)
SRC = dict(GAS=(lambda e: g(e, .017, .02) + g(-e, .017, .02), .2, .1), STARS=(lambda e: g(e, .10, .05), .35, .08), RONG=(lambda e: g(e, .14, .07), .45, .1), KADO=(lambda e: g(e, .25, .10), .35, .08), ROUND=(lambda e: g(e, 0., .002), .02, .01))
def post(src, q=.856, sq=.02, ax=3.5, sa=6.4, kin=33.5, sk=5., beta=0., n=3000000, keep=150000):
    pr, c0, sc = SRC[src]; i = rng.uniform(1, 75, n) * D; e = rng.uniform(0, .5 if src != "ROUND" else .01, n); c = np.clip(rng.normal(c0, sc, n), .01, .95); p = rng.uniform(0, math.pi, n); b, a = outline(i, e, c, p); w = g(b, q, sq) * pr(e) * np.sin(i) * ((np.cos(i) ** 2 + c * c * np.sin(i) ** 2) ** .5) ** beta * (c < 1 - e)
    k = np.flatnonzero(w > w.max() * 1e-7); k = rng.choice(k, min(keep, len(k)), replace=False); i, e, p, a, w = i[k], e[k], p[k], a[k], w[k]; V, pa, ik = (np.concatenate(x) for x in zip(*[ring(speeds(i[s:s + 5000], e[s:s + 5000], p[s:s + 5000])) for s in range(0, len(k), 5000)]))
    d = (a / D - pa + 90) % 180 - 90; w = w * (g(d, ax, sa) if sa else 1) * (g(ik, kin, sk) if sk else 1); w /= w.sum(); s = np.argsort(i); cw = np.cumsum(w[s]); I = i / D; out = dict(tilt=[float(I[s][np.searchsorted(cw, x)]) for x in (.023, .16, .5, .84, .977)], p15=float(w[I <= 15].sum()), p104=float(w[I <= 10.4].sum()), neff=float(1 / (w ** 2).sum()))
    for f in OFF: x = OFF[f] - 2 * np.log10(V); t = np.array([ND.cdf((y - LINE) / REST[f]) for y in x[::1]]) if len(x) < 2000 else .5 * (1 + np.vectorize(math.erf)((x - LINE) / REST[f] / math.sqrt(2))); pp = float((w * t).sum()); out[f] = dict(p=pp, z=-ND.inv_cdf(min(max(pp, 1e-12), 1 - 1e-12)), mean=float((w * x).sum()), sd=float(np.sqrt((w * x * x).sum() - (w * x).sum() ** 2)), e=float((w * t * e).sum() / pp), i=float((w * t * I).sum() / pp))
    return out
word = lambda z: "MEETS THE LINE" if z <= 2 else "STRAINED" if z < 3 else "FAILS"
def show(n, o): P("  %-44s tilt %4.1f (%4.1f to %4.1f; 2.3 per cent below %4.1f) | " % (n, o["tilt"][2], o["tilt"][1], o["tilt"][3], o["tilt"][0]) + " | ".join("%s offset %+.2f +- %.2f, chance to reach the line %.2g, %.2f errors: %s" % (f, o[f]["mean"], math.hypot(o[f]["sd"], REST[f]), o[f]["p"], o[f]["z"], word(o[f]["z"])) for f in OFF)); return o
if __name__ == "__main__":
    P("== known answers =="); r = post("ROUND", sa=0, sk=0); ok(abs(r["tilt"][2] - 31) < 1.2 and all(abs(r[f]["z"] - CARD[f]["z"][1]) < .3 for f in OFF), "(a) a thin round disc: tilt %.1f (%.1f to %.1f), %.2f / %.2f errors; the card has %.2f / %.2f" % (r["tilt"][2], r["tilt"][1], r["tilt"][3], r["canonical"]["z"], r["alt"]["z"], CARD["canonical"]["z"][1], CARD["alt"]["z"][1]))
    if MUT: w = word(r["canonical"]["z"]); P("the round disc on canonical: %s; MEETS THE LINE is refused: exit %d" % (w, w != "MEETS THE LINE")); open(HERE + "/tlt2_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(w != "MEETS THE LINE"))
    m = 0
    for i, e, c, p in ((15, .11, .2, 0), (40, .2, .35, 50), (25, .3, .4, 80)): u = rng.normal(size=(3, 400000)); u *= rng.random(400000) ** (1 / 3) / np.sqrt((u ** 2).sum(0)); x, y, z = u[0], u[1] * (1 - e), u[2] * c; X = x * math.cos(p * D) - y * math.sin(p * D); Y = (x * math.sin(p * D) + y * math.cos(p * D)) * math.cos(i * D) - z * math.sin(i * D); l = np.linalg.eigvalsh(np.cov(X, Y)); m = max(m, abs(math.sqrt(l[0] / l[1]) / float(outline(i * D, e, c, p * D)[0]) - 1))
    ok(m < .005, "(b) the outline formula against 400,000 points in three ellipsoids: off by at most %.4f" % m)
    def orbit(v0, e=.1, h=1e-3):
        s = np.array([1 + e / 2, 0., 0., v0 * (1 + e / 2)]); f = lambda s: np.array([s[2], s[3] / s[0] ** 2, s[3] ** 2 / s[0] ** 3 - 1 / s[0], e * math.sin(2 * s[1])]); R = []
        while s[1] < 2 * math.pi: k1 = f(s); k2 = f(s + h / 2 * k1); k3 = f(s + h / 2 * k2); k4 = f(s + h * k3); s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); R.append(s)
        return np.array(R)
    vs = min(np.linspace(.86, .94, 81), key=lambda v: abs(orbit(v, h=4e-3)[-1][2]) + abs(orbit(v, h=4e-3)[-1][0] - 1.05)); O = orbit(vs); O = O / 1; R0 = (O[:, 0].max() + O[:, 0].min()) / 2; dv = np.abs(O[:, 3] / O[:, 0] - (1 - .1 * np.cos(2 * O[:, 1]))).max(), np.abs(O[:, 2] + .1 * np.sin(2 * O[:, 1])).max()
    ok(max(dv) < .01, "(c) a closed loop integrated in the field, e = 0.1: long over short %.3f (wanted 1.10), speeds along and across off by at most %.4f and %.4f" % (O[:, 0].max() / O[:, 0].min(), *dv))
    e = min(np.linspace(0, .3, 3001), key=lambda e: abs(outline(15 * D, e, .2, 0.)[0] - .857)); V, a, ik = ring(speeds(15 * D, e, 0.)); P("(d) an elongated disc (e = %.3f) planted at 15 degrees that looks like 31: its motions alone give a tilt of %.0f degrees; the team's speed is %.3f of the true one" % (e, ik[0], V[0]))
    P("\n== AGC 114905 =="); OUT = {"round": r}; P("  offset with a round disc at 31 degrees -0.719 / -0.758; other errors %.3f; the line is -0.10" % REST["canonical"])
    for s, n in (("GAS", "GAS: as round as nearby gas discs"), ("STARS", "STARS: as dwarf galaxies' stars")): OUT[s] = show(n, post(s))
    for f in OFF: a, b = word(OUT["GAS"][f]["z"]), word(OUT["STARS"][f]["z"]); OUT["word|" + f] = a if a == b else "HANGS ON HOW ROUND THE GAS DISC IS"; P("  WORD %s: %s (gas %s, stars of dwarfs %s)" % (f, OUT["word|" + f], a, b))
    for s in ("GAS", "STARS"): P("  %s: where it does reach the line the tilt is %.1f degrees and the disc %.2f out of round (canonical); chance of a tilt of 15 degrees or less %.2g, of 10.4 or less %.2g (what ordinary halos need)" % (s, OUT[s]["canonical"]["i"], OUT[s]["canonical"]["e"], OUT[s]["p15"], OUT[s]["p104"]))
    P("\n== beside, no vote ==")
    for s in ("GAS", "STARS"):
        for n, k in (("no weight from the motions' tilt", dict(sk=0)), ("no weight from the axes", dict(sa=0)), ("more face-on discs", dict(beta=1.11)), ("outline 0.84, axis 72 (15 off)", dict(q=.84, ax=15.)), ("outline error 0.03", dict(sq=.03))): OUT[s + "|" + n] = show(s + ", " + n, post(s, **k, n=1500000, keep=60000))
    for s, n in (("RONG", "cluster ultra-diffuse galaxies, 0.14"), ("KADO", "field dwarfs as printed, 0.25")): OUT[s] = show(n, post(s, n=1500000, keep=60000))
    P("\n%s\nTLT2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled" % ("ALL PASS" if not bad else "%d FAIL" % bad)); open(HERE + "/tlt2.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/tlt2.json", "w"), indent=0); sys.exit(bad > 0)
