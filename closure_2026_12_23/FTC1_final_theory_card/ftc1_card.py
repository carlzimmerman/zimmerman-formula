#!/usr/bin/env python3
"""FTC1: form B on all 17 gates with the measuring teams' own errors counted (FROZEN_CRITERIA.md, commit 333c563302). Ordinary halos beside it, no vote.
  python3 -B ftc1_card.py             writes ftc1_card.out and ftc1_card.json; exit 1 if a known answer is missed or the sabotage passes
  python3 -B ftc1_card.py --mutate    form B's bending of light is cut to a third everywhere: G11a must lose its word; writes ftc1_card_MUTATE.out only, exit 1 when it is caught
Needs lens_*.json from ftc1_lens_models.py. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import glob, json, math, os, re, sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize
from scipy.stats import chi2 as CHI2
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); MUT = "--mutate" in sys.argv; FT = ("canonical", "alt"); LINE3 = 0.0027
OUT, RES, CHECK = [], {"gates": {}, "beside": {}}, []
def P(s=""): print(s, flush=True); OUT.append(s)
def check(name, ok, text=""): CHECK.append((name, bool(ok))); P(f"  {'PASS' if ok else 'FAIL'}  {name}{': ' + text if text else ''}")
AW, PE, ST, FE, NM = "PASSES AS WRITTEN", "PASSES WITH THE ERRORS COUNTED [FRAGILE]", "STRAINED", "FAILS EVEN SO", "NO MEASUREMENT CAN MOVE IT"
def by_errors(z): return PE if z <= 2 else ST if z < 3 else FE

# ---------------------------------------------------------------- how teams that disagree are averaged (Paule and Mandel)
def pm(x, s, f=1.0, big=None):
    """mean, its error, and the scatter between teams that makes them agree; f scales that scatter"""
    x, s = np.asarray(x, float), np.asarray(s, float); n = len(x)
    def q(t): w = 1 / (s ** 2 + t ** 2); m = (w @ x) / w.sum(); return float(w @ (x - m) ** 2) - (n - 1)
    t = (0.0 if n < 2 or q(0) <= 0 else brentq(q, 0, 100 * (np.ptp(x) + s.max()))) if big is None else big
    w = 1 / (s ** 2 + (f * t) ** 2); return float((w @ x) / w.sum()), float(w.sum() ** -0.5), float(t)
def gap(v, lo, hi): return max(lo - v, v - hi, 0.0)
def smallest(test, top=1.0):
    """smallest factor on the counted errors at which the pass stands (steps of 0.01)"""
    if not test(top): return None
    k = [f for f in np.arange(0, top + 1e-9, 0.01) if test(float(f))]; j = top
    for f in sorted(k, reverse=True):
        if f < j - 0.0101: break
        j = f
    return round(float(j), 2)
def put(gate, foot, word, weak=None, f=None, **k): RES["gates"].setdefault(gate, {})[foot] = dict(word=word, weak=weak, f_need=f, **k)

P("FTC1: the 17 gates with the measuring teams' errors counted. Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
P("official card: canonical 9 pass, 4 fail, 4 not decided; alt 9, 5, 3\n")
for g in ("G1", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G14"): [put(g, f, AW) for f in FT]
for g in ("G0b", "G2"): [put(g, f, NM) for f in FT]

# ---------------------------------------------------------------- G15 (and what it says of G2)
P("== G15, wide pairs of stars, speed over Newton's =="); OURS = dict(canonical=(1.1375, .0629), alt=(1.1575, .0572)); LAW = dict(canonical=1.1614, alt=1.1917); G2B = dict(canonical=(1.1614, 1.1814), alt=(1.1917, 1.2267))
OTH = dict(Devine=(1.0129, .0093), Bayraktar=(1.054, .075), Eckert=(math.sqrt(.99), .055 / 2 / math.sqrt(.99)), Prodromov=(1.05, .05))
def one_set(x, s, f=1.0): x, s = np.array(x), np.array(s); return float(x.mean()), float(np.sqrt((s ** 2).mean() + (f * x.std()) ** 2))
def g15(foot, f=1.0, drop=None):
    q = {"ours": OURS[foot], **OTH}; q.pop(drop, None); x, s = zip(*q.values()); t = pm(x, s)[2]; return pm(x, s, f, t), one_set(x, s, f)
for f in FT:
    (m, e, t), (m2, e2) = g15(f); z, z2 = abs(m - 1) / e, abs(m2 - 1) / e2; w = by_errors(max(z, z2)); tell = min(LAW[f] - 1, 9) / max(e, e2); fn = smallest(lambda k: max(abs(g15(f, k)[0][0] - 1) / g15(f, k)[0][1], abs(g15(f, k)[1][0] - 1) / g15(f, k)[1][1]) <= 2)
    put("G15", f, w, tell < 2, fn, mean=[m, e, t], one=[m2, e2], z=[z, z2], tell=tell, needed=abs(m - 1) / 2, counted=e)
    P(f"  {f:9s} five independent: {m:.3f} +- {e:.3f} (scatter added {t:.3f}), {z:.2f} errors from form B; one set of stars read five ways: {m2:.3f} +- {e2:.3f}, {z2:.2f} errors; the unscreened law {LAW[f]} is {(LAW[f] - m) / e:.1f} and {(LAW[f] - m2) / e2:.1f} errors away -> {w}{' [WEAK]' if tell < 2 else ''}; smallest factor {fn}")
    P("            leaving out " + "; ".join(f"{d}: {abs(g15(f, 1, d)[0][0] - 1) / g15(f, 1, d)[0][1]:.2f} / {abs(g15(f, 1, d)[1][0] - 1) / g15(f, 1, d)[1][1]:.2f}" for d in ("ours", *OTH)))
    lo, hi = G2B[f]; RES["beside"][f"G2|{f}"] = dict(band=[lo, hi], z=[gap(m, lo, 9) / e, gap(m2, lo, 9) / e2]); P(f"            G2 asks for a forecast of {lo} to {hi}: its lower end is {(lo - m) / e:.1f} errors (five independent) or {(lo - m2) / e2:.1f} (one set) above what is measured")
check("G15 known answer, ours alone from Newton's 1", abs((OURS["canonical"][0] - 1) / OURS["canonical"][1] - 2.19) < .01 and abs((OURS["alt"][0] - 1) / OURS["alt"][1] - 2.75) < .01)

# ---------------------------------------------------------------- G12
P("\n== G12, the Milky Way's speeds, km/s ==")
def table(p):
    r = [x.split() for x in open(os.path.join(REPO, "real_research/data", p)) if x[0] not in "#R\n"]; a = np.array([[float(y) for y in x[:4]] for x in r]); return a[:, 0], a[:, 1], 0.5 * (a[:, 2] + a[:, 3])
def at(p, r): R, V, S = table(p); return float(np.interp(r, R, V)), float(np.interp(r, R, S))
E, O = "mw_rc_eilers2019_table1.tsv", "mw_rc_ou2024_table1.tsv"; ei, ou = lambda r: at(E, r), lambda r: at(O, r)
MW = {"Sun": dict(Monari=(230.8, 1.1, 3.0), Khoperskov=(236.8, 2.1, 0), Eilers=(*ei(8.122), .035 * ei(8.122)[0]), Ou=(*ou(8.178), .03 * ou(8.178)[0])),
      "20": dict(Monari=(217.9, 2.8, 3.0), Dillamore=(214.9, 3.5, 0), Eilers=(*ei(20.), .035 * ei(20.)[0]), Ou=(*ou(20.), .03 * ou(20.)[0])), "50": dict(Brooks=(169.5, 3.0, 0), DESI=(197., 6., 0))}
BAND = {"Sun": dict(canonical=(217.6, 234.7), alt=(222.9, 240.0), halo=(228.7, 251.2)), "20": dict(canonical=(193.9, 204.8), alt=(200.9, 212.0), halo=(198.6, 219.1)), "50": dict(canonical=(176.1, 184.5), alt=(183.8, 192.4), halo=(169.7, 192.6))}
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KPC = 3.0857e19; DR4 = ("Monari", "Khoperskov", "Dillamore", "Brooks")
def newton(foot, r):                                                         # ordinary matter alone: form B's own band middle taken back through the law g^2 / (a0 + g) = gN
    R = dict(Sun=8.122)[r] * KPC if r == "Sun" else float(r) * KPC; v = 1e3 * np.mean(BAND[r][foot]); g = v * v / R; return math.sqrt(g * g / (A0[foot] + g) * R) / 1e3
def g12(who, f=1.0, only=None, drop=None, swap=None):
    o = {}
    for r, d in MW.items():
        d = {k: v for k, v in d.items() if (only is None or k in only) and k != drop}
        if swap and r == "50" and "Brooks" in d: d["Brooks"] = swap
        if not d: o[r] = None; continue
        x = [v[0] for v in d.values()]; s0 = [math.hypot(v[1], v[2]) for v in d.values()]; t = pm(x, s0)[2]; m, e, _ = pm(x, [math.hypot(v[1], f * v[2]) for v in d.values()], f, t); o[r] = (m, e, t, gap(m, *BAND[r][who]) / e)
    return o
worst = lambda o: max(v[3] for v in o.values() if v)
for r, d in MW.items(): P(f"  {r + (' kpc' if r != 'Sun' else ''):7s} " + "; ".join(f"{k} {v[0]:.1f} +- {v[1]:.1f}" + (f" (and {v[2]:.1f})" if v[2] else "") for k, v in d.items()))
for f in (*FT, "halo"):
    o = g12(f); z = worst(o); w = by_errors(z); txt = "; ".join(f"{r}: mean {v[0]:.1f} +- {v[1]:.1f} (scatter added {v[2]:.1f}), band {BAND[r][f][0]} to {BAND[r][f][1]}, {v[3]:.2f} errors" for r, v in o.items())
    if f == "halo": RES["beside"]["halo|G12"] = dict(word=w, z={r: v[3] for r, v in o.items()}); P(f"  ordinary halos (predicted before the data) {txt} -> {w}"); continue
    tell = max(abs(newton(f, r) - np.clip(v[0], *BAND[r][f])) / v[1] for r, v in o.items()); fn = smallest(lambda k: worst(g12(f, k)) <= 2); need = {r: gap(v[0], *BAND[r][f]) / 2 for r, v in o.items()}
    put("G12", f, w, bool(tell < 2), fn, rows={r: v for r, v in o.items()}, z=z, tell=tell, needed=need["20"], counted=o["20"][1]); P(f"  {f:9s} {txt} -> {w}; ordinary matter alone would be {newton(f, '20'):.0f} at 20 kpc, {tell:.0f} errors away; smallest factor {fn}")
    d2 = [MW["20"][k] for k in ("Monari", "Dillamore")]; m2, e2, _ = pm([v[0] for v in d2], [math.hypot(v[1], v[2]) for v in d2]); late = gap(m2, *BAND["20"][f]) / math.hypot(e2, 7.0)
    b = dict(late=late, dr4=worst(g12(f, only=DR4)), cited=worst(g12(f, swap=(182., 3., 7.))), **{f"without {k}": worst(g12(f, drop=k)) for k in ("Monari", "Khoperskov", "Dillamore", "Eilers", "Ou", "Brooks", "DESI")}); RES["beside"][f"G12|{f}"] = b
    P(f"            added after the numbers were seen, no vote: at 20 kpc the two DR4 teams alone with the 7 km/s that KTG1 measured for this kind of balance, common to both: {late:.2f}")
    P(f"            beside, largest distance in errors: Gaia DR4 teams alone {b['dr4']:.2f}; Brooks redone with the star counts it cites (182 +- 7) {b['cited']:.2f}; " + "; ".join(f"{k} {v:.2f}" for k, v in b.items() if k.startswith("without")))
z0 = lambda v, s, b: gap(v, *b) / s
check("G12 known answers, errors as printed", abs(z0(217.9, 2.8, BAND["20"]["canonical"]) - 4.7) < .06 and abs(z0(214.9, 3.5, BAND["20"]["canonical"]) - 2.9) < .06 and abs(z0(169.5, 3.0, BAND["50"]["alt"]) - 4.7) < .1)

# ---------------------------------------------------------------- G13a
P("\n== G13a, shear round the outskirts of heavy clusters over form B, dex =="); ETA = 1.15; SYS = (.059, ETA * .032, ETA * .020); BIAS = ETA * .017; HV = {.672: (.101, .034), .686: (.127, .042)}; HALO = {.672: .069 - .095, .686: .086 - .107}
def heavy(h, f=1.0, d=0.0): v, s = HV[h]; e = math.sqrt(s * s + f * f * sum(x * x for x in SYS)); return v + d + f * BIAS, e, abs(v + d + f * BIAS) / e
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21/CLD_ten_cluster_doors")); import cld_combine as CC
_terms = CC.CJ.terms
def joint17(model, h, f=1.0, foot="canonical"):
    CC.CJ.terms = lambda *a, **k: _terms(*a, **{**k, "half": f, "shalf": f}); o = CC.run(model, foot, h, on=(), gal=False); CC.CJ.terms = _terms; return o["chi2"], o["p"]
J17 = {m: [joint17(m, h) for h in HV] for m in ("formb", "lcdm")}; hv = {h: heavy(h) for h in HV}; z = max(v[2] for v in hv.values()); pj = min(p for _, p in J17["formb"]); w = by_errors(z) if pj >= .05 else ST if pj >= LINE3 else FE
fn = max(smallest(lambda k: max(heavy(h, k)[2] for h in HV) <= 2), smallest(lambda k: min(joint17("formb", h, k)[1] for h in HV) >= .05)); dl = [math.log10((1 + 5.41 * k) / 6.41) for k in (1.25, .75)]; t1, t2 = min(abs(x) for x in dl) / max(v[1] for v in hv.values()), math.sqrt(7.9)
for f in FT: put("G13a", f, w, bool(max(t1, t2) < 2), fn, z=[v[2] for v in hv.values()], p17=[p for _, p in J17["formb"]], needed=max(abs(v[0]) for v in hv.values()) / 2, counted=max(v[1] for v in hv.values()), tell=[t1, t2])
P("  heavy third, gas put right: " + "; ".join(f"h {h}: {v[0]:+.3f} +- {v[1]:.3f}, {v[2]:.2f} errors (errors as printed {heavy(h, 0)[2]:.2f})" for h, v in hv.items()))
P("  17 cluster rows together, form B: " + "; ".join(f"h {h}: chi-square {c:.1f}, p {p:.2f}" for h, (c, p) in zip(HV, J17["formb"])) + f" -> {w}; smallest factor {fn}")
P(f"  a cold share 25 per cent off: the heavy third could tell by {t1:.1f} errors, the 17 rows by {t2:.1f} (JCF1's own power line); both footings agree to 0.001, so one word for both")
hz = {h: heavy(h, 1, HALO[h])[2] for h in HV}; pl = min(p for _, p in J17["lcdm"]); RES["beside"]["halo|G13a"] = dict(word=by_errors(max(hz.values())) if pl >= .05 else ST, z=list(hz.values()), p17=[p for _, p in J17["lcdm"]]); P("  ordinary halos: heavy third " + " / ".join(f"{v:.2f}" for v in hz.values()) + " errors; 17 rows p " + " / ".join(f"{p:.2f}" for _, p in J17["lcdm"]) + f" -> {RES['beside']['halo|G13a']['word']}")
check("G13a known answers, 17 rows corrected 22.7 / 20.2 and 25.5 / 23.3", all(abs(a[0] - b) < .06 for a, b in zip(J17["formb"] + J17["lcdm"], (22.69, 20.17, 25.47, 23.33))), " ".join(f"{a[0]:.2f}" for a in J17["formb"] + J17["lcdm"]))

# ---------------------------------------------------------------- G16
P("\n== G16, orbits of pulsars =="); PJ = json.load(open(os.path.join(REPO, "closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2_pulsars.json")))
def g16(lst, foot, f=1.0):
    o = []
    for k, v in PJ.items():
        a, b, _ = k.split("|")
        if (a, b) != (lst, foot): continue
        r = next(x for x in v["rows"] if x[0] == "no outliers"); l, e = v["line"]["exact field"]; lh, eh = v["line"]["halo M117"]; dof = r[5] - 1; c = r[1] / (1 + (l / e) ** 2 / dof) / dof      # chi-square per degree of freedom at the best point of the line
        k_ = math.sqrt(1 + f * f * (c - 1)) / math.sqrt(c); o.append((min(abs(l), abs(1 - l)) / e / k_, abs(lh) / eh / k_, abs(1 - lh) / eh / k_, max(v["S_halo"]) / math.sqrt(1 + f * f * (c - 1)), c))
    return np.median(np.array(o), axis=0), np.array(o)
LST = ("Moran2024", "Donlon2024")
for f in FT:
    q = {l: g16(l, f) for l in LST}; z = max(v[0][0] for v in q.values()); w = by_errors(z); tell = max(v[0][3] for v in q.values()); fn = smallest(lambda k: max(g16(l, f, k)[0][0] for l in LST) <= 2); zh = max(v[0][1] for v in q.values()); hh = max(v[0][2] for v in q.values())
    put("G16", f, w, bool(tell < 2), fn, z={l: float(v[0][0]) for l, v in q.items()}, toward_halo={l: float(v[0][1]) for l, v in q.items()}, halo={l: float(v[0][2]) for l, v in q.items()}, tell=float(tell), needed=None, counted=float(max(v[0][4] for v in q.values())))
    P(f"  {f:9s} " + "; ".join(f"{l}: middle {v[0][0]:.2f} errors from form B's nearest reading (rows {', '.join(f'{x:.1f}' for x in v[1][:, 0])}), errors enlarged {math.sqrt(v[0][4]):.2f} times" for l, v in q.items()) + f" -> {w}{' [WEAK]' if tell < 2 else ''}; ordinary halos differ from form B by {tell:.1f} errors; smallest factor {fn}")
    P("            on the other line, towards an ordinary halo: form B " + " and ".join(f"{v[0][1]:.2f}" for v in q.values()) + " errors off, the halo itself " + " and ".join(f"{v[0][2]:.2f}" for v in q.values())); RES["beside"][f"halo|G16|{f}"] = dict(word=by_errors(hh), z=float(hh), formB_same_line=float(zh))

# ---------------------------------------------------------------- G10c
P("\n== G10c, gas-rich ultra-diffuse galaxies, offset from the law, dex (line -0.10) =="); LN = -0.10; CI = lambda lo, hi: (hi - lo) / 2 / 1.96
CLS = dict(canonical=((-.3472, CI(-.4666, -.2454)), (-.627, CI(-.758, -.516)), (-.170, CI(-.264, -.076))), alt=((-.3861, CI(-.5049, -.2836)), (-.666, CI(-.797, -.554)), (-.209, CI(-.303, -.114)))); AGC = dict(canonical=-.7190, alt=-.7577); SA = .11904; TILT = ((25, 4), (31, 2), (32, 3), (35.7, 5.7), (37.7, 4.2)); DL = math.log10(81 / 76)
def agc(foot, f=1.0):
    i, ei, t = pm(*zip(*TILT)); i, ei, _ = pm(*zip(*TILT), f, t); r = math.radians(i); m = AGC[foot] + 2 * math.log10(math.sin(math.radians(31)) / math.sin(r)); return m, math.sqrt(SA ** 2 + (2 / math.tan(r) * math.radians(ei) / math.log(10)) ** 2 + (f * DL) ** 2), i, ei, t
for f in FT:
    x, s = zip(*CLS[f]); m, e, t = pm(x, s); a = agc(f); z1, z2 = max(LN - m, 0) / e, max(LN - a[0], 0) / a[1]; w = by_errors(max(z1, z2)); m1, e1 = one_set(x, s)
    put("G10c", f, w, None, None, z=[z1, z2], half1=[m, e, t], half2=list(a), needed=[(LN - m) / 2, (LN - a[0]) / 2], counted=[e, a[1]])
    P(f"  {f:9s} the class: mean {m:.3f} +- {e:.3f} (scatter between readings {t:.3f}), {z1:.2f} errors below the line, {by_errors(z1)}" + f" (read as one sample: {m1:.3f} +- {e1:.3f}, {max(LN - m1, 0) / e1:.2f}); AGC 114905: tilt {a[2]:.1f} +- {a[3]:.1f} degrees, offset {a[0]:.3f} +- {a[1]:.3f}, {z2:.2f} errors below, {by_errors(z2)} -> {w}; it would need an error of {(LN - a[0]) / 2:.3f}")
P("  ordinary halos miss the class by the same amount (LCU1: -0.60 to -0.68 where form B has -0.65 / -0.69); no number for AGC 114905 on record"); RES["beside"]["halo|G10c"] = dict(word=FE + " (the class, as form B; AGC 114905 not scored)")
check("G10c known answers, upper ends", abs(AGC["canonical"] + 2 * SA + .4810) < 2e-3 and abs(AGC["alt"] + 2 * SA + .5196) < 2e-3)

# ---------------------------------------------------------------- G11a
P("\n== G11a, light bent by lone galaxies (KiDS) =="); LENS = {}
for p in sorted(glob.glob(os.path.join(HERE, "lens_*_*_*.json"))):
    j = json.load(open(p)); LENS.setdefault((j["arm"], j["foot"]), {}).update({k: np.array(v) for k, v in j["m"].items()}); R, D, C = np.array(j["R"]), np.array(j["d"]), np.array(j["C"])
if MUT: [d.update({k: v / 3 for k, v in d.items()}) for (a, _), d in LENS.items() if a == "B"]
ix = lambda lo, hi: np.array([b * 15 + i for b in range(4) for i in np.where((R >= lo) & (R <= hi))[0]]); INN, ALL = ix(.08, .30), ix(.08, 9); GR = dict(G100=(.08, .13), G200=(.15, .25), G300=(.28, .45), G1M=(.5, 1.1), G3M=(1.3, 2.7)); FAR = np.tile(R > .30, 4); GRID, GRIDL = (-.2, 0., .2, .4, .6), (-.4, -.2, 0., .2); nm = lambda x: f"{x:g}"; LENS["L", "alt"] = LENS["L", "canonical"]      # ordinary halos have no a0: one run for both footings
class Model:
    """light for a shift a of the red and b of the blue lenses' star masses (dex, from the published ones): splines through the 5 x 5 computed shifts.
    add=True: red part + blue part from the single shifts alone, which is exact inside 0.3 Mpc and not beyond 1 Mpc (DEPARTURES.md, D1). Ordinary halos want lower star masses, so their grid is 4 x 4 from -0.4 to +0.2"""
    def __init__(s, arm, foot, k=1.0, add=False):
        d = LENS[arm, foot]; s.g = g = GRIDL if arm == "L" else GRID; s.add = add
        if s.add: s.o = k * d["0:0"]; s.r = CubicSpline(g, [k * d[f"{nm(x)}:0"] for x in g]); s.b = CubicSpline(g, [k * d[f"0:{nm(x)}"] for x in g])
        else: s.r = CubicSpline(g, k * np.array([[d[f"{nm(x)}:{nm(y)}"] for y in g] for x in g]))
    def __call__(s, a, b): return s.r(a) + s.b(b) - s.o if s.add else CubicSpline(s.g, s.r(a))(b)
def amp(m, i, d): w = np.linalg.solve(C[np.ix_(i, i)], m[i]); n = m[i] @ w; return float(w @ d[i] / n), float(n ** -.5)
def fit(M, i, d=None, pri=(.20, .14), far=0.0, etm=None):
    """star-mass shift of all lenses t0 and red minus blue t1 with their priors (in units of the priors), and a factor on the points beyond 0.3 Mpc"""
    d = D if d is None else d; Ci = np.linalg.inv(C[np.ix_(i, i)])
    def par(t): return (etm[0][0] + etm[0][1] * t[0], etm[1][0] + etm[1][1] * t[1]) if etm else (pri[0] * t[0] + pri[1] * t[1] / 2, pri[0] * t[0] - pri[1] * t[1] / 2)
    def mod(t): return M(*par(t)) * (1 + far * t[2] * FAR if far else 1)
    def cost(t): r = d[i] - mod(t)[i]; return float(r @ Ci @ r + np.dot(t, t))
    n = 3 if far else 2; best = min((minimize(cost, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-5, maxiter=4000)) for x0 in (np.zeros(n), np.r_[1.5, 0.5, np.zeros(n - 2)])), key=lambda o: o.fun)
    t = best.x; m = mod(t); g = {k: amp(m, ix(*v), d) for k, v in GR.items() if len(np.intersect1d(ix(*v), i)) == len(ix(*v))}; z = max(abs(a - 1) / e for a, e in g.values()); return dict(chi2=best.fun, data=best.fun - float(t @ t), p=float(CHI2.sf(best.fun, len(i))), z=float(z), groups=g, shift=par(t), t=t.tolist(), far=float(1 + far * t[2]) if far else 1.0)
def word11(o): return PE if o["p"] >= .01 and o["z"] <= 2 else FE if o["p"] < LINE3 or o["z"] >= 3 else ST
def show(o, n): return f"chi-square {o['chi2']:.1f} for {n} (data {o['data']:.1f}), p {o['p']:.2g}, red masses {o['shift'][0]:+.2f}, blue {o['shift'][1]:+.2f} dex, groups " + ", ".join(f"{a:.2f}+-{e:.2f}" for a, e in o["groups"].values()) + (f", far factor {o['far']:.2f}" if o["far"] != 1 else "")
c2 = lambda m, i: float((D - m)[i] @ np.linalg.solve(C[np.ix_(i, i)], (D - m)[i])); ETM = dict(canonical=((.391, .052), (.38, .22)), alt=((.375, .051), (.35, .22)))
if not MUT: check("G11a known answers, 199.11 / 195.83 (48 points, stored masses) and 64.4 / 52.5 (16 points, published masses)", all(abs(c2(LENS["B", f]["stored"], ALL) - a) < .02 and abs(c2(LENS["B", f]["0:0"], INN) - b) < .06 for f, a, b in (("canonical", 199.11, 64.4), ("alt", 195.83, 52.5))), " ".join(f"{c2(LENS['B', f]['stored'], ALL):.2f} {c2(LENS['B', f]['0:0'], INN):.2f}" for f in FT))
off = lambda i, add, pts: max(float(np.max(np.abs(Model("B", f, add=add)(a, b)[i] / LENS["B", f][f"{nm(a)}:{nm(b)}"][i] - 1))) for f, a, b in pts if f"{nm(a)}:{nm(b)}" in LENS["B", f]); MIX = [(f, a, b) for f in FT for a, b in ((.2, .2), (.4, .2))]; NEW = [(f, a, b) for f in FT for a, b in ((.3, .1), (.1, .3))]
q = off(INN, True, MIX); check("G11a a mixed shift is the two single ones added (0.5 per cent), the 16 points that vote", q < .005, f"largest difference {100 * q:.3f} per cent"); P(f"        the same for all 48 points: {100 * off(ALL, True, MIX):.1f} per cent, so the 48-point rows use the full 5 x 5 grid (DEPARTURES.md, D1)")
q = [(Model("B", f)(a, b) - LENS["B", f][f"{nm(a)}:{nm(b)}"])[ALL] for f, a, b in NEW if f"{nm(a)}:{nm(b)}" in LENS["B", f]]; q1 = max(float(np.max(np.abs(x) / np.sqrt(np.diag(C)[ALL]))) for x in q); q2 = max(float(x @ np.linalg.solve(C[np.ix_(ALL, ALL)], x)) for x in q); check("G11a the 5 x 5 grid gives two shifts computed apart (0.15 of a measurement error at every point, 0.1 in chi-square; DEPARTURES.md, D2)", q1 < .15 and q2 < .1, f"{q1:.3f} of an error, chi-square {q2:.3f}")
for f in FT:
    M = Model("B", f); o = fit(M, INN); w = word11(o); far = fit(M, ALL, far=.30); ew, ewa = fit(M, INN, etm=ETM[f]), fit(M, ALL, far=.30, etm=ETM[f]); L = Model("law", f) if ("law", f) in LENS else None
    tell = math.sqrt(fit(L, INN, d=M(0, 0))["chi2"]) if L else float("nan"); fn = smallest(lambda k: word11(fit(M, INN, pri=(max(.20 * k, 1e-6), max(.14 * k, 1e-6)))) == PE) if w == PE else None
    rng = np.random.default_rng(20261223); Lc = np.linalg.cholesky(C); own = [word11(fit(M, INN, d=k * M(0, 0) + Lc @ rng.standard_normal(60))) == PE for k in (1, 2) for _ in range(200)]; a, b = np.mean(own[:200]), np.mean(own[200:]); weak = bool(tell < 2 or b > .10)
    only = w == PE and word11(far) != PE; put("G11a", f, w + (" [ONLY WHERE THE TEAM TRUSTS IT]" if only else ""), weak, fn, inside=o, all48=far, etm=ew, etm48=ewa, tell=tell, planted=[float(a), float(1 - b)], needed=o["shift"], counted=[.20, .14])
    P(f"  {f:9s} inside 0.3 Mpc: {show(o, 16)} -> {w}{' [WEAK]' if weak else ''}{' [ONLY WHERE THE TEAM TRUSTS IT]' if only else ''}; smallest factor {fn}"); P(f"            beside, all 48 points with 30 per cent for the far ones: {show(far, 48)} -> {word11(far)}")
    P(f"            beside, star masses as ETM1 weighed them: inside {show(ew, 16)} -> {word11(ew)}; all 48 {show(ewa, 48)} -> {word11(ewa)}"); P(f"            the law with no cold part differs from form B by {tell:.1f} errors; planted: form B's own light passes {100 * a:.0f} per cent, twice its light fails {100 * (1 - b):.0f} per cent")
    if ("B", f) in LENS and not MUT:
        T = Model("B", f, 1 / 3); s = fit(T, INN); check(f"sabotage [{f}]: form B's light cut to a third does not pass", word11(s) != PE, f"p {s['p']:.1g}, red {s['shift'][0]:+.2f}, blue {s['shift'][1]:+.2f}")
    for arm, t in (("law", "the law with no cold part"), ("L", "ordinary halos, recipe fixed in advance, not fitted")):
        if (arm, f) in LENS: q, qa = fit(Model(arm, f), INN), fit(Model(arm, f), ALL, far=.30); RES["beside"][f"{arm}|G11a|{f}"] = dict(word=word11(q), inside=q, all48=qa); P(f"            {t}: inside {show(q, 16)} -> {word11(q)}; all 48 {show(qa, 48)} -> {word11(qa)}")

# ---------------------------------------------------------------- the card
P("\n== The card =="); ORDER = "G0b G1 G2 G3 G4 G5 G6 G7 G8 G9 G10c G11a G12 G13a G14 G15 G16".split(); OFF = dict(canonical=dict(G0b="FAILS", G2="FAILS", G10c="FAILS", G11a="FAILS", G12="NOT DECIDED", G13a="NOT DECIDED", G15="NOT DECIDED", G16="NOT DECIDED"), alt=dict(G0b="FAILS", G2="FAILS", G10c="FAILS", G11a="FAILS", G12="FAILS", G13a="NOT DECIDED", G15="NOT DECIDED", G16="NOT DECIDED"))
def lab(g, f): r = RES["gates"][g][f]; s = r["word"] if r["word"] != NM else f"{NM} ({OFF[f][g]})"; return s + (" [WEAK]" if r["weak"] and PE in r["word"] else "") + (" [thin]" if r["f_need"] and r["f_need"] > .5 else "")
for g in ORDER: P(f"  {g:5s} canonical: {OFF['canonical'].get(g, 'PASSES'):11s} -> {lab(g, 'canonical'):78s} alt: {OFF['alt'].get(g, 'PASSES'):11s} -> {lab(g, 'alt')}")
for f in FT:
    k = [RES["gates"][g][f] for g in ORDER]; a, b, wk = sum(x["word"] == AW for x in k), sum(PE in x["word"] for x in k), sum(bool(x["weak"]) for x in k if PE in x["word"]); RES[f"count|{f}"] = dict(as_written=a, with_errors=b, weak=wk, left=[g for g in ORDER if RES["gates"][g][f]["word"] != AW and PE not in RES["gates"][g][f]["word"]]); P(f"  {f}: {a} as written + {b} with the errors counted ({wk} of them weak) = {a + b} of 17; left: {', '.join(RES[f'count|{f}']['left'])}")
bad = [n for n, ok in CHECK if not ok]; P(f"\nchecks: {len(CHECK) - len(bad)} of {len(CHECK)} pass" + (f"; FAILED: {bad}" if bad else ""))
if MUT:
    caught = all(PE not in RES["gates"]["G11a"][f]["word"] for f in FT); P("MUTATION " + ("CAUGHT" if caught else "NOT CAUGHT")); open(os.path.join(HERE, "ftc1_card_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if caught else 0)
json.dump(RES, open(os.path.join(HERE, "ftc1_card.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ftc1_card.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
