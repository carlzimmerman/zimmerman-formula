"""CLR1 addendum 2, after the fact, no vote: the clock that is soft where it is held, setting by setting, against everything at once. First without any lone pair: light of lone galaxies, galaxy clusters, rotation curves and the Bullet. Then with lone pairs, in three simulated skies.
  python3 -W ignore -B addendum2_window.py
Theta 0.5, 0.8, 0.95 are KWH1's list; theta 0.4, 0.25, 0.1 fill the ground towards form B's own clock (theta 0), see addendum2_between.py.
Light alone and clusters: KWH1's joint table (kwh1_joint.json), below theta 0.5 _external_data/clr1_between. Clusters three ways: as KWH1 counts them (core too light, or cold mass left outside the clock's edge; common error 0.2), the same with a common error of 0.3, and by the core only (addendum2_core_only.json, common error 0.2). Rotation curves: addendum2_rotation.json, the kinder of its two ways. Light with lone pairs in three skies: CXC4's cxc4_galaxies.json (theta 0.5 only). 7 per Mpc: addendum2_seven.json and addendum2_rotation_seven.json.
The Bullet: the least misfit of all readings at that stiffness, of the first program and of the blind one (CXC4B), at the setting's own theta or at theta 0.5 (theta hardly moves a halo's edge), turned into errors, four ways: over starts up to 300 kpc off; over every start (both four numbers); over every start with the gas asked to lie where it is seen (../CXC4_soft_clock_in_the_bullet/AMENDMENT_A1.md, eight numbers; blind readings only from the side, where the gas lies on the line by symmetry); and over every start with the start speed counted in (AMENDMENT_A6.md there, cxc4_start.json): misfit + (missing speed / 1,000 km/s) squared, five numbers.
Joined: added in squares; "plain errors" = the same sum read as a chi-square with one number for each data set, so the count of data sets is paid for. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, glob, math; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); BIG = os.path.dirname(UP) + "/_external_data/cxc4"; BT = os.path.dirname(UP) + "/_external_data/clr1_between"
from scipy.stats import norm, chi2
GAS = ((.1991, .0648), (.1882, .0473)); EG = .05
def place(q):
    """squared errors of the four numbers that say where the gas peaks lie: towards the other galaxy and across the line, kinder mirror image (cxc4_wide.py, amendment A1)"""
    x, g = q["gal"], q["gas"]; d = [x[1][k] - x[0][k] for k in (0, 1)]; n = math.hypot(*d); e = [v / n for v in d]; h = [-e[1], e[0]]; dot = lambda a, b: a[0] * b[0] + a[1] * b[1]; u = [[g[i][k] - x[i][k] for k in (0, 1)] for i in (0, 1)]; pp = ((dot(u[0], e), dot(u[0], h)), (-dot(u[1], e), dot(u[1], h)))
    return min(sum(((a - A) / EG) ** 2 + ((s * c - C) / EG) ** 2 for (a, c), (A, C) in zip(pp, GAS)) for s in (1, -1))
L = []; P = lambda s="": (print(s), L.append(s)); T = json.load(open(UP + "/CXC4_soft_clock_in_the_bullet/cxc4_galaxies.json")); KW = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_joint.json")); CO = json.load(open(H + "/addendum2_core_only.json")); RO = json.load(open(H + "/addendum2_rotation.json"))
W = {(f, r[1], r[0]): (r[2], r[5], r[6], CO["%s|%g" % (f, r[1])]["%g" % r[0]]["C"]) for f in KW for r in KW[f]["table"]}      # light alone; clusters 0.2, 0.3, core only
MU = (2., 3.5, 5., 6.3, 7., 8., 10., 16.); TH = (.95, .8, .5, .4, .25, .1); FT = ("canonical", "alt")
for th in (.4, .25, .1):
    li, cl = json.load(open(BT + "/light_%g.json" % th)), json.load(open(BT + "/clusters_%g.json" % th))
    for f in FT:
        for mu in MU:
            if mu != 7: r = cl["%s|%g" % (f, mu)]; W[f, th, mu] = (li[f]["%g" % mu], *r[:3])
for k, v in json.load(open(H + "/addendum2_seven.json")).items(): f, th, _ = k.split("|"); W[f, float(th), 7.] = (v["light"], *v["clusters"][:3])
RO.update(json.load(open(H + "/addendum2_rotation_seven.json")))
def nsig(c, k): p = chi2.logsf(c, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
err = lambda c: nsig(c, 4); hyp = lambda *a: math.sqrt(sum(x * x for x in a)); B = {}
for p in glob.glob(BIG + "/cases/*.json") + glob.glob(BIG + "/wide/cases/*.json"):
    o = json.load(open(p)); s = o["set"]
    if s["kind"] != "soft" or s["dx"] != 1 or s["m"] != .015 or s["fgas"] != .17 or s["ml"] != 1: continue
    for r in o["reads"]:
        z = r["score"]["main"]
        if z: B.setdefault((s["foot"], s["th"], s["mu"]), []).append((z["c"], z["word"], "from the side" if s.get("view") == "side" else "from above", 1000 * s["b"], r["near"], r["v"], "first program", z["c"] + place(r)))
for fn in ("runs.jsonl", "runs_side.jsonl"):
    p = UP + "/CXC4B_blind_soft_clock/" + fn
    for r in ([json.loads(q) for q in open(p)] if os.path.exists(p) else []):
        if not r.get("scene") or r["mode"] != "soft" or not r["counts"] or (r["gas"], r["lens"], r["res"], r["dx"], r["mg"]) != (.17, 1., 1., .032, 1.5): continue
        m = r["read"]["map50"]
        if m["word"] in ("SHUT", "CANNOT TELL", "WINDOW"): B.setdefault((r["ft"], r["th"], float(r["mu"])), []).append((m["chi2"], m["word"], "from the side" if r.get("side") else "from above", r["b"], 1000 * r["smin"], r["speed"], "blind program", m["chi2"] + sum(((x / 1000 - A) / EG) ** 2 + (C / EG) ** 2 for x, (A, C) in zip(m["s"], GAS)) if r.get("side") else 9e9))
ST = {}
for r in json.load(open(UP + "/CXC4_soft_clock_in_the_bullet/cxc4_start.json")):
    if r["kind"] == "soft": ST.setdefault((r["foot"], r["th"], r["mu"]), []).append(r)
NM = ("clusters as KWH1 counts them", "the same, common error 0.3", "clusters by the core only")
WAY = ("starts up to 300 kpc off, misfit only", "every pass, misfit only", "every pass, with the gas where it is seen", "every pass, with the start speed")
P("how many errors speak against each setting of the clock that is soft where it is held. SHUT is 5\ncolumns: light of lone galaxies | clusters as KWH1 counts them (common error 0.3 in brackets), by the core only | rotation curves | these together, the three ways of counting clusters | the Bullet in errors, four ways: " + "; ".join(WAY) + " | all together, the second way (the three ways of counting clusters) | the same, the third way | the same, the fourth way")
TAB = []; KEEP = {}
for f in FT:
    P("\n" + f + ", without any lone pair"); best = KEEP[f] = []; low = {}
    for th in TH:
        for mu in MU:
            if (f, th, mu) not in W: continue
            li, c, c3, co = W[f, th, mu]; r = RO["%s|%g|%g" % (f, th, mu)]; ro = min(r["light"], r["kind"]); v = sorted({*B.get((f, th, mu), []), *B.get((f, .5, mu), [])}); near = [x for x in v if x[3] <= 300]; s = [min(ST.get((f, a, mu), []), key=lambda z: z["with_start"], default=None) for a in (th, .5)]; s = [z["with_start"] for z in s if z]
            q0 = [hyp(li, x, ro) for x in (c, c3, co)]; e = (err(near[0][0]) if near else 99., err(v[0][0]), nsig(min(x[7] for x in v), 8), nsig(min(s), 5)) if v else None; z = dict(th=th, mu=mu, q0=q0, e=e, tot=[[hyp(x, y) for x in q0] for y in e or (0., 0., 0., 0.)], v=v[0] if v else None); best.append(z); a, g_, b = z["tot"][1:]
            P(f"  theta {th:g}, {mu:4g} per Mpc: {li:.2f} | {c:.2f} ({c3:.2f}), {co:.2f} | {ro:.2f} | {q0[0]:.2f} ({q0[1]:.2f}), {q0[2]:.2f} | " + (f"{e[0]:.1f}, {e[1]:.1f}, {e[2]:.1f}, {e[3]:.1f} | {a[0]:.2f} ({a[1]:.2f}), {a[2]:.2f} | {g_[0]:.2f} ({g_[1]:.2f}), {g_[2]:.2f} | {b[0]:.2f} ({b[1]:.2f}), {b[2]:.2f}" if v else "not run"))
    for n, lab in enumerate(NM):
        w = [b for b in best if b["q0"][n] < 5]; P(f"  under 5 without the Bullet, {lab}: " + ("; ".join(f"theta {b['th']:g} at {b['mu']:g}: {b['q0'][n]:.1f}, the Bullet " + (f"{b['v'][0]:.0f} {b['v'][1]}" if b["e"] else "NOT RUN") for b in w) or "none"))
    P(f"  LEAST of all settings, and what it is in plain errors")
    for n, lab in enumerate(NM): z = min(best, key=lambda b: b["q0"][n]); x = z["q0"][n]; P(f"    without the Bullet; {lab}: {x:.2f} = {nsig(x * x, 3):.1f} plain errors at theta {z['th']:g}, {z['mu']:g} per Mpc")
    for k, way in enumerate(WAY):
        for n, lab in enumerate(NM): z = min((b for b in best if b["e"]), key=lambda b: b["tot"][k][n]); x = z["tot"][k][n]; P(f"    with the Bullet, {way}; {lab}: {x:.2f} = {nsig(x * x, 4):.1f} plain errors at theta {z['th']:g}, {z['mu']:g} per Mpc")
    P("    where the Bullet was not run (2 and 16 per Mpc), without it: " + ", ".join("%.2f at %g" % min((b["q0"][n], b["mu"]) for b in best if not b["e"]) for n in range(3)))
    P(f"{f}, the Bullet's kindest reading at each setting")
    for (g, th, mu), v in sorted(B.items()):
        if g != f: continue
        for lab, u in (("every pass", sorted(v)), ("starts up to 300 kpc off", sorted(x for x in v if x[3] <= 300))):
            if u: a, w, view, b, near, sp, who, wg = u[0]; P(f"  theta {th:g}, {mu:4g} per Mpc, {lab}: {len(u)} readings, {sum(x[1] == 'SHUT' for x in u)} SHUT; least misfit {a:.1f} = {err(a):.1f} errors, {w} ({view}, {b:.0f} kpc off at the start, passes at {near:.0f} kpc, {sp:.0f} km/s, {who}); with the gas where it is seen {min(x[7] for x in u):.1f}")
    P(f"{f}, with lone pairs, theta 0.5: light and pairs | with clusters as KWH1 counts them (0.3), by the core only | with the Bullet as well")
    for sky, g in T[f].items():
        for k in sorted(g, key=float):
            mu = float(k); v = B.get((f, .5, mu))
            if not v or (f, .5, mu) not in W: continue
            li, c, c3, co = W[f, .5, mu]; e = err(min(v)[0]); x = [hyp(g[k], y) for y in (c, c3, co)]; y = [hyp(z, e) for z in x]; low.setdefault(sky, []).append((*x, *y, mu)); P(f"  {sky}, {mu:4g} per Mpc: {g[k]:.2f} | {x[0]:.2f} ({x[1]:.2f}), {x[2]:.2f} | {y[0]:.2f} ({y[1]:.2f}), {y[2]:.2f}")
    for sky, v in low.items(): m = [min(v, key=lambda z: z[i]) for i in range(6)]; P(f"  LEAST, {sky}: with clusters " + ", ".join(f"{m[i][i]:.2f} at {m[i][6]:g}" for i in range(3)) + "; with the Bullet as well " + ", ".join(f"{m[i][i]:.2f} at {m[i][6]:g}" for i in range(3, 6)))
P("\nthe table of the page: at each stiffness the kindest theta of each column. Clusters as KWH1 counts them. X (plain errors)\n| per Mpc | light, clusters, rotation curves | the Bullet, kindest pass | all together | with the gas where it is seen | with the start speed |\n|---|---|---|---|---|---|")
for mu in MU:
    a = [[b for b in KEEP[f] if b["mu"] == mu] for f in FT]
    if not all(a): continue
    w = lambda g: " / ".join(g(x) for x in a); m = lambda k, n: (lambda x: "%.1f (%.1f)" % (x, nsig(x * x, n)))(k); q = w(lambda x: m(min(b["q0"][0] for b in x), 3)); ran = all(x[0]["e"] for x in a)
    P(f"| {mu:g} | {q} | " + (" | ".join([w(lambda x: "%.1f" % min(b["e"][1] for b in x))] + [w(lambda x: m(min(b["tot"][k][0] for b in x), 4)) for k in (1, 2, 3)]) if ran else "not run | - | - | -") + " |")
KEY = dict(near300=0, all=1, gas=2, start=3)
json.dump({f: {"%g" % mu: dict(rest=min(b["q0"][0] for b in g), **({"bullet": min(b["e"][1] for b in g), **{k: min(b["tot"][i][0] for b in g) for k, i in KEY.items()}} if g[0]["e"] else dict(bullet=None))) for mu in MU for g in [[b for b in KEEP[f] if b["mu"] == mu]] if g} for f in FT}, open(H + "/addendum2_window.json", "w"), indent=0)
json.dump({f: [dict(th=b["th"], mu=b["mu"], rest=b["q0"], bullet=b["e"]) for b in KEEP[f]] for f in FT}, open(H + "/addendum2_window_all.json", "w"), indent=0)      # every setting: the rest three ways of counting clusters, the Bullet four ways, in errors
P("\nCLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_window.out", "w").write("\n".join(L) + "\n")
