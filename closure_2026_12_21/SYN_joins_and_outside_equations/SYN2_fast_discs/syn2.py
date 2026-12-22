#!/usr/bin/env python3
"""SYN2 (../FROZEN_CRITERIA.md 99b687b7d8, CANDIDATES.md b25f9a092d): do discs with a law speed above 240 km/s keep the law? D = log10(g_obs / g_law), log pull.
python3 -B syn2.py [--mutate] -> syn2.out / .json / JOINT_TABLE.tsv, or syn2_MUTATE.out. Adopts nothing. kappa = 1/2 FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import i0, i1, k0, k1
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.normpath(os.path.join(HERE, "..", "..", "..")); DATA = os.path.join(REPO, "real_research", "data")
MUT = "--mutate" in sys.argv; OUT = []
def P(s=""): print(s); OUT.append(s)
FD = os.path.join(REPO, "closure_2026_12_21", "FLP1_flip_shape_galaxies_clusters"); s = open(os.path.join(FD, "flp1.py")).read()
F = {"__file__": os.path.join(FD, "flp1.py"), "__name__": "flp1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('RES = dict(lane="FLP1"')], "flp1.py", "exec"), F)
G, MS, KPC, A0 = F["G"], F["MS"], F["KPC"], F["A0"]
glaw = lambda gN, a0: gN / 2 + np.sqrt(gN * gN / 4 + a0 * gN)
vlaw = lambda M, a0: (G * M * MS * a0) ** .25 / 1e3
def freeman(M, r, Rd): y = r / (2 * Rd); return 2 * G * M * MS / (Rd * KPC) * y * y * (i0(y) * k0(y) - i1(y) * k1(y)) / (r * KPC)
point = lambda M, r: G * M * MS / (r * KPC) ** 2
def rd(p):
    L = [l.rstrip("\n").split("\t") for l in open(p) if l.strip() and l[0] != "#"]; return [dict(zip(L[0], q)) for q in L[1:]]
# ---- the samples: each entry has stars, gas, radius, speed, and a function gN(star factor, geometry)
og = rd(os.path.join(DATA, "ogle2019_super_spirals.tsv")); sim = {q["name"]: q for q in rd(os.path.join(DATA, "simard2011_ogle_bulge_disc.tsv"))}; dt21 = {q["name"]: q for q in rd(os.path.join(HERE, "diteodoro2021_table1.tsv"))}
h = rd(os.path.join(DATA, "diteodoro2023_massive_spirals.tsv")); cur = {}
for q in rd(os.path.join(DATA, "diteodoro2023_hi_rotation_curves.tsv")): cur.setdefault(q["name"], []).append((float(q["R_kpc"]), float(q["V_kms"]), float(q["dV_kms"])))
cur = {n: np.array(sorted(v)) for n, v in cur.items()}; oth = rd(os.path.join(HERE, "other_fast_spirals.tsv"))
short = lambda n: n.split()[-1]
def sample(star=1.0, geom="primary", ogle_v=False, bt_ml=False, half=False, hot=False, hv=None, corr=0.0):
    """list of dict(name, set, M, r, gN, gobs)"""
    o = []; f = star * (.5 / .6 if half else 1)
    for q in h:
        n = q["name"]; r, V, e = cur[n][-1]; Ms = 10 ** float(q["logMs_W1"]) * f; Mg = 10 ** float(q["logMgas"]); add = 3.08e11 * (r / 601) ** (3 - 3 * .44) if hot and n == "UGC12591" else 0
        g = freeman(Ms + Mg, r, 8.0) if geom == "disc8" else point(Ms + Mg, r); o.append(dict(name=n, set="H", M=Ms + Mg, r=r, gN=g + point(add, r), V=V * 10 ** (-corr), e=e))
    for q in og:
        k = short(q["name"])
        if k not in dt21: continue
        b = float(sim[q["name"]]["BT_r"]); Ms = 10 ** float(q["logMstars"]) * f * ((.5 + .2 * b) / .6 if bt_ml else 1); Mg = 10 ** float(q["logMgas"]); r = float(q["r_kpc"]); V, e = (float(q["vmax"]), float(q["dvmax"])) if ogle_v else (float(dt21[k]["Vflat"]), float(dt21[k]["dVflat"]))
        g = point(Ms + Mg, r) if geom == "point" else point(b * Ms, r) + freeman((1 - b) * Ms + Mg, r, float(q["Rd_kpc"])); o.append(dict(name=k, set="A", M=Ms + Mg, r=r, gN=g, V=V, e=e))
    q = oth[0]; Ms = float(q["Mstar"]) * f; Mg = 1.33 * float(q["MHI"]); add = 3e10 * (43 / 90) ** 1.5 if hot else 0; g = freeman(Ms + Mg, 43.0, 8.0) if geom == "disc8" else point(Ms + Mg, 43.0); o.append(dict(name="NGC1961", set="N", M=Ms + Mg, r=43.0, gN=g + point(add, 43.0), V=float(q["v"]), e=40.0))
    return [dict(q, gobs=(q["V"] * 1e3) ** 2 / (q["r"] * KPC)) for q in o]
def sparc(star=1.0, half=False):
    """M is what FLP1 uses: g_bar r^2 / G at the last kept point. The star factor is FLP1's own; 'half' leaves SPARC alone (its discs are at 0.5 already)."""
    return [dict(name=n, set="S", M=d["gb"][-1] * (d["r"][-1] * KPC) ** 2 / G / MS, r=float(d["r"][-1]), gN=float(d["gb"][-1]), gobs=float(d["gb"][-1] * d["D"][-1]), V=0, e=0) for n, d in F["sparc"](star).items()]
def grade(L, a0):
    for q in L: q["v"] = vlaw(q["M"], a0); q["D"] = math.log10(q["gobs"] / glaw(q["gN"], a0))
    return L
def fast(a0, **k):
    sp = sparc(k.get("star", 1.0)); L = grade([q for q in sp if q["name"] != "UGC02885" or True] + [q for q in sample(**k) if q["name"] != "UGC02885"], a0); return [q for q in L if q["v"] > 240]
GR = {ft: json.load(open(os.path.join(FD, "flp1_a1.json")))["footings"][ft] for ft in A0}
def word(D, v, gm, ge, extra=0.0):
    n, n2 = len(D), int((np.array(v) > 270).sum()); m = float(np.mean(D)); e = math.hypot(float(np.std(D, ddof=1)) / math.sqrt(n), extra) if n > 1 else float("nan")
    if n < 8 or n2 < 4: w = "NOT EVALUABLE"
    elif m > 3 * e: w = "DISCS LEAVE IT TOO"
    elif abs(m) <= 2 * e and gm - m > 3 * math.hypot(e, ge): w = "DISCS KEEP THE LAW"
    else: w = "UNDECIDED"
    return dict(n=n, n270=n2, mean=m, err=e, median=float(np.median(D)), below_groups=(gm - m) / math.hypot(e, ge), word=w)
def show(t, w): P(f"  {t:<46s} n {w['n']:2d} ({w['n270']:2d} above 270)  D {w['mean']:+.3f} +- {w['err']:.3f}  median {w['median']:+.3f}  {w['mean'] / w['err']:+.1f} sigma from 0, {w['below_groups']:.1f} below the groups  {w['word']}")
W = lambda L, ft, extra=0.0: word([q["D"] for q in L], [q["v"] for q in L], *GR[ft]["brackets"]["s 0.75"], extra)
if MUT:
    bad = 0
    for ft, a0 in A0.items():
        L = fast(a0); m = float(np.mean([q["D"] for q in L])); base = W(L, ft)["word"]
        for q in L: q["D"] -= m
        w = W(L, ft); P(f"[{ft}] MUTATE, all fast-disc speeds x {10 ** (-m / 2):.3f}: {base} -> {w['word']} (D {w['mean']:+.3f} +- {w['err']:.3f})"); bad += w["word"] == "DISCS KEEP THE LAW" and base != w["word"]
    P(f"twin {'bites on both footings' if bad == 2 else 'DOES NOT BITE'}; exit 1"); open(os.path.join(HERE, "syn2_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad == 2 else 2)
# ---- controls
ok = True
def ka(n, c, t): 
    global ok; ok &= bool(c); P(f"{n} {'PASS' if c else 'FAIL'}: {t}")
for ft, a0 in A0.items():
    L = [q for q in grade(sparc(), a0) if math.sqrt(a0 / q["gN"]) >= 1 and 200 <= q["v"] < 240]; m = float(np.median([q["D"] for q in L])); t = dict(canonical=.017, alt=-.012)[ft]; ka("KA1", abs(m - t) < .001, f"[{ft}] SPARC 200 to 240 km/s median {m:+.3f} (n {len(L)}); FLP1 {t:+.3f}")
    b = GR[ft]["brackets"]["s 0.75"][0]; ka("KA2", abs(b - dict(canonical=.322, alt=.294)[ft]) < .001, f"[{ft}] groups {b:+.3f}")
gN = np.geomspace(1e-14, 1e-7, 50); g = glaw(gN, 1e-10); ka("KA3", np.max(abs(g * g / (1e-10 + g) / gN - 1)) < 1e-12, "the law solves its own equation"); ka("KA4", abs(freeman(1e11, 400., 8.) / point(1e11, 400.) - 1) < .01, f"Freeman disc at 50 R_d over point mass {freeman(1e11, 400., 8.) / point(1e11, 400.):.4f}")
a0 = A0["canonical"]; c41 = np.mean([.5 * math.log10((float(q["vflat"]) * 1e3) ** 2 / (cur[q["name"]][-1][0] * KPC) / glaw(point(10 ** float(q["logMs_W1"]) + 10 ** float(q["logMgas"]), cur[q["name"]][-1][0]), a0)) for q in h]); c40 = np.mean([.5 * math.log10((float(q["vmax"]) * 1e3) ** 2 / (float(q["r_kpc"]) * KPC) / glaw(freeman(10 ** float(q["logMstars"]) + 10 ** float(q["logMgas"]), float(q["r_kpc"]), float(q["Rd_kpc"])), a0)) for q in og]); ka("KA5", abs(c41 - .048) < .03 and abs(c40 - .107) < .03, f"log speed: Di Teodoro+2023 {c41:+.3f} (CFG41 +0.048), Ogle+2019 {c40:+.3f} (CFG40 +0.107)")
RES = dict(lane="SYN2", note="Not blind. Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.", footings={}); T = []
exec(compile(open(os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")).read().split("def Mlaw")[0].split("HERE = ")[0] + f"REPO = {REPO!r}; DATA = {DATA!r}\n" + "G, MS, PC" + open(os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")).read().split("def Mlaw")[0].split("G, MS, PC", 1)[1], "qx18.py", "exec"), (E := {"__name__": "q"}))
for ft, a0 in A0.items():
    P(f"\n[{ft}]"); L = fast(a0); w = W(L, ft); R = RES["footings"][ft] = dict(main=w, galaxies=L); show("WORD", w); D = np.array([q["D"] for q in L]); v = np.array([q["v"] for q in L])
    hi, lo = W(fast(a0, star=10 ** .1), ft), W(fast(a0, star=10 ** -.1), ft); fixed = lambda st: float(np.mean([q["D"] for q in grade(sparc(st) + sample(star=st), a0) if q["name"] in {p["name"] for p in L} and not (q["name"] == "UGC02885" and q["set"] == "H")])); sh = (fixed(10 ** -.1) - fixed(10 ** .1)) / 2; cs = math.hypot(sh, .03)
    V = R["variants"] = {}
    def var(t, LL, extra=0.0): V[t] = W(LL, ft, extra); show(t, V[t])
    var("stars +0.1 dex (membership re-cut)", fast(a0, star=10 ** .1)); var("stars -0.1 dex (membership re-cut)", fast(a0, star=10 ** -.1)); P(f"  same galaxies, stars +0.1 / -0.1 dex: D {fixed(10 ** .1):+.3f} / {fixed(10 ** -.1):+.3f}; stars that put D at 0: x {10 ** (.1 * w['mean'] / sh):.2f}")
    R["common"] = cs; var(f"common errors added ({cs:.3f})", L, cs); var("set H minus 0.152 (CFG41's selection term)", [dict(q, D=q["D"] - .152 * (q["set"] == "H")) for q in L]); var("the same, common errors added", [dict(q, D=q["D"] - .152 * (q["set"] == "H")) for q in L], math.hypot(cs, .06 * np.mean([q["set"] == "H" for q in L])))
    for k in "SHAN": P(f"    set {k}: " + "; ".join(f"{q['name']} {q['v']:.0f} {q['D']:+.2f} ({q['r']:.0f} kpc)" for q in sorted(L, key=lambda q: -q["v"]) if q["set"] == k)); LL = [q for q in L if q["set"] == k]; R.setdefault("sets", {})[k] = (len(LL), float(np.mean([q["D"] for q in LL])) if LL else None, float(np.std([q["D"] for q in LL], ddof=1) / math.sqrt(len(LL))) if len(LL) > 1 else None); P(f"    set {k}: mean {R['sets'][k]}")
    for k in "SHA": var(f"without set {k}", [q for q in L if q["set"] != k])
    var("without UGC 12591 and NGC 1961", [q for q in L if q["name"] not in ("UGC12591", "NGC1961")]); var("without the two fastest (J1105, J1515)", [q for q in L if q["name"][:5] not in ("J1105", "J1515")]); var("all point mass", fast(a0, geom="point")); var("sets H, N as discs, R_d 8 kpc", fast(a0, geom="disc8")); var("Ogle's slit maxima in set A", fast(a0, ogle_v=True)); var("set A at 0.5 + 0.2 x bulge share", fast(a0, bt_ml=True)); var("0.5 for sets H, A, N", fast(a0, half=True)); var("hot gas inside the radius", fast(a0, hot=True)); var("law speed above 270 only", [q for q in L if q["v"] > 270])
    j = [W([q for q in L if q is not p], ft) for p in L]; R["loo"] = sorted({q["word"] for q in j}); P(f"  leaving out any one: mean {min(q['mean'] for q in j):+.3f} to {max(q['mean'] for q in j):+.3f}, words {R['loo']}")
    x = np.log10(v); b, a = np.polyfit(x, D, 1); r = np.random.default_rng(1); bs = [np.polyfit(x[i], D[i], 1)[0] for i in r.integers(0, len(x), (4000, len(x)))]; R["slope"] = (float(b), float(np.std(bs))); P(f"  trend of D with log law speed: {b:+.2f} +- {np.std(bs):.2f} (law speeds {v.min():.0f} to {v.max():.0f}, none from {v.max():.0f} to {min(q['v'] for q in GR[ft]['per'].values()):.0f})")
    allq = grade(sparc() + [q for q in sample() if q["name"] != "UGC02885"], a0); P("  all discs by law speed: " + "; ".join(f"{l}-{u} {np.mean(z):+.3f} +- {np.std(z, ddof=1) / math.sqrt(len(z)):.3f} (n {len(z)}; without set H {np.mean(z2):+.3f}, n {len(z2)})" for l, u in ((150, 200), (200, 240), (240, 270), (270, 400)) for z, z2 in [([q["D"] for q in allq if l <= q["v"] < u], [q["D"] for q in allq if l <= q["v"] < u and q["set"] != "H"])] if len(z) > 1 and z2))
    # hot gas
    kT = {"UGC12591": .86, "NGC1961": .63}; P("  D against gas temperature, radius known: " + "; ".join(f"{n} {t} keV {q['D']:+.2f}" for n, t in kT.items() for q in L if q["name"] == n)); X = []
    for q in oth[1:]: M = float(q["Mstar"]) + 1.33 * float(q["MHI"]) + float(q["MH2"]) * 1.33; X.append((q["name"], float(q["kT"]), vlaw(M, a0), 2 * math.log10(float(q["v"]) / vlaw(M, a0))))
    R["hot_no_radius"] = X; P("  no radius published, upper value 2 log(v / law speed): " + "; ".join(f"{n} {t} keV, {u:.0f} km/s, below {d:+.2f}" for n, t, u, d in X)); no = [(k, 2 * math.log10(float(q["Vflat"]) / vlaw(1.15 * 10 ** float(q["logMs"]), a0))) for k, q in dt21.items() if k not in {short(p["name"]) for p in og}]; wi = [2 * math.log10(float(dt21[k]["Vflat"]) / vlaw(1.15 * 10 ** float(dt21[k]["logMs"]), a0)) for k in dt21 if k in {short(p["name"]) for p in og}]; P(f"  Di Teodoro+2021, same radius-free number (gas 15 % of stars): the {len(no)} without a radius {np.mean([d for _, d in no]):+.3f}, the {len(wi)} with one {np.mean(wi):+.3f}")
    # point by point, HI
    pp = [(q["name"], rr, math.log10((vv * 1e3) ** 2 / (rr * KPC) / glaw(freeman(q["M"], rr, 8.0), a0))) for q in L if q["set"] == "H" for rr, vv, _ in cur[q["name"]]]; P("  along the HI curves of the fast set H (disc of 8 kpc), galaxy means: " + "; ".join(f"{l}-{u} kpc {np.mean(z):+.2f} +- {np.std(z, ddof=1) / math.sqrt(len(z)):.2f} (n {len(z)})" for l, u in ((10, 20), (20, 35), (35, 50), (50, 100)) for z in [[np.mean([d for n, rr, d in pp if n == m and l <= rr < u]) for m in {n for n, rr, _ in pp if l <= rr < u}]] if len(z) > 1))
    # ellipticals and the joint table
    EL = []
    for g in E["GAL"]: rr = 8 * g["Re"]; M = g["Mstar"](rr, g["uk"]); EL.append(dict(name=g["name"], set="E", v=vlaw(g["uk"] * g["LK"], a0), r=rr, D=math.log10(point(g["Mobs"](rr), rr) / glaw(point(M, rr), a0)), D4=math.log10(point(g["Mobs"](rr / 2), rr / 2) / glaw(point(g["Mstar"](rr / 2, g["uk"]), rr / 2), a0))))
    l, u = max(200, min(q["v"] for q in EL)), max(q["v"] for q in EL); de = [q["D"] for q in EL if q["v"] >= l]; d4 = [q["D4"] for q in EL if q["v"] >= l]; se = lambda z: np.std(z, ddof=1) / math.sqrt(len(z))
    for lab, dd in (("raw", [q["D"] for q in allq if l <= q["v"] <= u]), ("set H minus 0.152", [q["D"] - .152 * (q["set"] == "H") for q in allq if l <= q["v"] <= u])): P(f"  same law speeds, {l:.0f} to {u:.0f} km/s, {lab}: discs {np.mean(dd):+.3f} +- {se(dd):.3f} (n {len(dd)}); ellipticals at 8 R_e {np.mean(de):+.3f} +- {se(de):.3f}, at 4 R_e {np.mean(d4):+.3f} +- {se(d4):.3f} (n {len(de)}); apart {(np.mean(de) - np.mean(dd)) / math.hypot(se(de), se(dd)):.1f} / {(np.mean(d4) - np.mean(dd)) / math.hypot(se(d4), se(dd)):.1f} sigma"); R.setdefault("same_speed", {})[lab] = (float(np.mean(dd)), float(se(dd)), float(np.mean(de)), float(se(de)), len(dd), len(de))
    P("  ellipticals: " + "; ".join(f"{q['name']} {q['v']:.0f} {q['D']:+.2f} ({q['r']:.0f} kpc)" for q in EL)); nm = dict(S="disc, SPARC", H="disc, HI, speed-selected", A="disc, super spiral", N="disc, NGC 1961", E="X-ray elliptical, 8 R_e")
    T += [(ft, nm[q["set"]], q["name"], f"{q['v']:.3f}", f"{q['D']:+.4f}", f"{q['r']:.1f}") for q in sorted(allq, key=lambda q: q["v"]) + EL] + [(ft, "group, R2500", n, f"{q['v']:.1f}", f"{q['in']['E']:+.4f}", "R2500") for n, q in GR[ft]["per"].items()]
    # Eddington bias of a cut on noisy mass
    m = np.linspace(9.5, 12.8, 3301)
    def edd(sig, ms): phi = 10 ** (.65 * (m - ms)) * np.exp(-10 ** (m - ms)); z = np.array([np.sum(phi * np.exp(-.5 * ((q0 - m) / sig) ** 2) * m) / np.sum(phi * np.exp(-.5 * ((q0 - m) / sig) ** 2)) - q0 for q0 in [math.log10(q["M"]) for q in L if q["set"] == "A"]]); return float(np.mean(z))
    P("  cut on noisy baryon mass, set A: mass overestimated by " + "; ".join(f"{-edd(sg, ms):.2f} dex (noise {sg}, knee {ms})" for sg in (.1, .2) for ms in (10.66, 11.0)) + f"; D is then too low by about {sh / .1:.2f} times that")
P(f"\ncontrols {'all pass' if ok else 'FAILED'}. Not blind. Adopts nothing. kappa = 1/2 FITTED; footings never pooled.")
json.dump(RES, open(os.path.join(HERE, "syn2.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "syn2.out"), "w").write("\n".join(OUT) + "\n")
open(os.path.join(HERE, "JOINT_TABLE.tsv"), "w").write("# SYN2: D = log10(g_obs / g_law) at the last measured radius (ellipticals 8 R_e, groups R2500) against law speed (G M_b a0)^(1/4). Raw, no selection correction (set 'disc, HI, speed-selected': subtract about 0.152). kappa = 1/2 FITTED; never pool the footings.\nfooting\tclass\tname\tlaw_speed_kms\tD_dex\tr_kpc\n" + "\n".join("\t".join(q) for q in T) + "\n"); sys.exit(0 if ok else 2)
