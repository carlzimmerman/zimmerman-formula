"""Independent recount of the closing page's table without lone pairs. python3 recount.py  (rerun at any time; prints what it used).
Written from the raw files before opening addendum2_window, addendum2_own_clock or cxc4_start.
review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, glob, os, math, sys
import numpy as np
from scipy.stats import chi2 as C2, norm
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(H)); EX = os.path.join(os.path.dirname(UP), "_external_data")
J = lambda p: json.load(open(p)); FT = ("canonical", "alt"); KW = UP + "/KWH1_whole_halo_of_the_soft_clock"; CL = UP + "/CLR1_closing_rule"; BT = EX + "/clr1_between"
G = 4.300917e-6; A0 = dict(canonical=2888.307771, alt=3490.54384)          # kpc (km/s)^2 / Msun ; (km/s)^2/kpc
MUS = (2., 3.5, 5., 6.3, 7., 8., 10., 16.); THS = (.95, .8, .5, .4, .25, .1)
def err(x, k):                                                           # chi-square with k numbers -> two-sided normal errors
    p = C2.sf(x, k); return float(norm.isf(p / 2)) if p > 1e-300 else math.sqrt(x)
OUT = []
def P(s=""): print(s); OUT.append(s)
P(__doc__.split("\n")[0])
# ---------------------------------------------------------------- a) light, from the per-row chi-squares
R = J(KW + "/kwh1_light_real.json"); light = {}; fixed = {}
for f in FT:
    best = {r: min([v[f]["ORD"]["chi2"]] + [w["chi2"] for w in v[f]["W"].values()]) for r, v in R["rows"].items()}
    for k in R["rows"]["main"][f]["W"]:
        m, t = map(float, k.split("|")); s = {r: math.sqrt(max(v[f]["W"][k]["chi2"] - best[r], 0)) for r, v in R["rows"].items()}
        light[f, t, m] = min(s.values()); o = {r: math.sqrt(max(v[f]["W"][k]["chi2"] - v[f]["ORD"]["chi2"], 0)) for r, v in R["rows"].items()}
        fixed[f, t, m] = (s["main"], float(np.median(list(s.values()))), max(s.values()), min(o.values()), min(s, key=s.get))
for t in (.4, .25, .1):
    d = J(BT + "/light_%g.json" % t)
    for f in FT:
        for m, v in d[f].items(): light[f, t, float(m)] = v
S7 = J(CL + "/addendum2_seven.json")
for k, v in S7.items():
    f, t, m = k.split("|"); light[f, float(t), float(m)] = v["light"]
# ---------------------------------------------------------------- b) clusters: (error 0.2, error 0.3, core only 0.2, core only 0.3)
clus = {}; jo = J(KW + "/kwh1_joint.json"); co = J(CL + "/addendum2_core_only.json")
for f in FT:
    for r in jo[f]["table"]:
        q = co["%s|%g" % (f, r[1])]["%g" % r[0]]; clus[f, r[1], r[0]] = (r[5], r[6], q["C"], q["C3"])
        raw = J(KW + "/kwh1_clusters_run_%s_%g.json" % (f, r[1]))["%g" % r[0]]; assert abs(raw["C"] - r[5]) < 1e-9 and abs(raw["C3"] - r[6]) < 1e-6
for t in (.4, .25, .1):
    for k, v in J(BT + "/clusters_%g.json" % t).items(): f, m = k.split("|"); clus[f, t, float(m)] = tuple(v[:4])
for k, v in S7.items(): f, t, m = k.split("|"); clus[f, float(t), float(m)] = tuple(v["clusters"])
# ---------------------------------------------------------------- c) rotation curves (their files; my own recomputation is rotation_own.py)
rot = {}
for n in ("", "_seven"):
    for k, v in J(CL + "/addendum2_rotation%s.json" % n).items(): f, t, m = k.split("|"); rot[f, float(t), float(m)] = min(v["light"], v["kind"])
# ---------------------------------------------------------------- d, e) the Bullet
def fall(M, Mg, b, D=10., times=1., d1=2.):
    """relative speed, km/s, after a fall from rest at D Mpc to hypot(2, b): Newton with all matter (M, 1e14 Msun) and the law's extra pull of twice the gas as one point"""
    a = math.hypot(d1, b); y = 2 * G * M * times * 1e14 / 1e3 * (1 / a - 1 / D); r = np.geomspace(a, D, 4001) * 1e3; gn = G * 2 * Mg * 1e14 / r ** 2
    out = []
    for f in FT: ex = np.sqrt(gn ** 2 / 4 + gn * A0[f]) - gn / 2; out.append(math.sqrt(y + 2 * np.trapz(ex, r)))
    return dict(zip(FT, out))
runs = []; HM = {}
ob = J(UP + "/CXC2_bullet_scene/cases/clock_n1_R0.5_b300_v4740_m1.5.json")
LOC = {}
for R_ in (.35, .5, .7, 1., 1.5): LOC[R_] = sum(J(UP + "/CXC2_bullet_scene/cases/clock_n1_R%g_b300_v4740_m1.5.json" % R_)["M"])          # cold mass; gas is 0.17 of it
def halo_mass(s):
    if s["kind"] != "soft": return LOC[s["R"]] * 1.17, LOC[s["R"]] * .17
    n = "halo_mu%g_th%g_%s_%%d_g0.17_m1.npz" % (s["mu"], s["th"], s["foot"])
    if n not in HM:
        for d in ("/cxc4/", "/cxc4/wide/"):
            if os.path.exists(EX + d + n % 0): z = [np.load(EX + d + n % i) for i in (0, 1)]; HM[n] = sum(float(q["Mc"] + q["Mg"]) for q in z), sum(float(q["Mg"]) for q in z); break
    return HM[n]
nf = [0, 0]
for i, d in enumerate(("/cxc4/cases/", "/cxc4/wide/cases/")):
    for p in sorted(glob.glob(EX + d + "*.json")):
        try: o = J(p)
        except Exception as e: P("unreadable (being written?): " + os.path.basename(p)); continue
        s = o["set"]
        if s["kind"] == "twin" or s["dx"] != 1 or s["fgas"] != .17 or s["ml"] != 1 or s["m"] != .015: continue
        nf[i] += 1; M, Mg = halo_mass(s); vf0 = math.sqrt(2 * G * M * 1e14 / 1e3 / math.hypot(2, s["b"]))
        for r in o["reads"]:
            c = r["score"]["main"]
            if not r["scene"] or not c or min(r["s"]) < .1 or not 2565 <= r["v"] <= 4977: continue
            runs.append(dict(prog="first", kind=s["kind"], ft=s.get("foot"), th=s.get("th"), mu=s.get("mu"), R=s.get("R"), b=s["b"], view=s.get("view", "above"), v=r["v"], c=c["c"], mass=c["mass"], v0=r["vf"] * vf0, M=M, Mg=Mg, near=r["near"]))
nb = 0; PR = {8.77: .35, 6.09: .5}
for n in ("runs", "runs_side"):
    for l in open(UP + "/CXC4B_blind_soft_clock/%s.jsonl" % n):
        r = json.loads(l)
        if (r["gas"], r["lens"], r["res"], r["dx"], r["mg"]) != (.17, 1., 1., .032, 1.5) or not r["counts"]: continue
        m = r["read"]["map50"]
        if m["word"].startswith("NO"): continue
        nb += 1; M = sum(h["Mc"] + h["Mg"] for h in r["halo"]); Mg = sum(h["Mg"] for h in r["halo"]); soft = r["mode"] == "soft"
        runs.append(dict(prog="blind", kind="soft" if soft else "local", ft=r["ft"] if soft else None, th=r["th"] if soft else None, mu=r["mu"] if soft else None, R=None if soft else PR[r["mu"]], b=r["b"] / 1000, view="side" if r.get("side") else "above", v=r["speed"], c=m["chi2"], mass=m["mass"], v0=r["v0"], M=M, Mg=Mg, near=1000 * r["smin"]))
P(f"Bullet: {nf[0]} + {nf[1]} case files of the first program, {nb} counting runs of the blind one, {len(runs)} counting readings")
SP = 1000.
def with_start(r, f, **k): v = fall(r["M"], r["Mg"], r["b"], **k)[f]; mis = math.sqrt(max(r["v0"] ** 2 - v ** 2, 0)); return r["c"] + (mis / SP) ** 2, v, mis
def bul(sel, f, **k):
    q = [r for r in runs if sel(r)]
    if not q: return None
    a = min(q, key=lambda r: r["c"]); z = min(q, key=lambda r: with_start(r, f, **k)[0]); return a, z, with_start(z, f, **k)
def say(r): return f"{r['prog']} {r['b']*1000:.0f} kpc {r['view']} {r['v']:.0f} km/s, passed {r['near']:.0f}"
P("\nBullet by setting: kindest misfit = errors (4 numbers) | kindest with the start speed: total = errors (5 numbers), start, most a fall gives, missing 10 Mpc out")
B = {}
for f in FT:
    P(f)
    for t in THS:
        for m in MUS:
            b = bul(lambda r: r["kind"] == "soft" and r["ft"] == f and r["th"] == t and r["mu"] == m, f)
            if not b: continue
            a, z, (tot, v, mis) = b; B[f, t, m] = err(a["c"], 4), err(tot, 5)
            P(f"  theta {t:g} mu {m:g}: {a['c']:.1f} = {B[f,t,m][0]:.2f} ({say(a)}) | {tot:.1f} = {B[f,t,m][1]:.2f} ({say(z)}; {z['v0']:.0f}, {v:.0f}, {mis:.0f})")
P("form B's own clock, by halo size (fall counted with each footing's a0)"); BL = {}
for R_ in LOC:
    for f in FT:
        b = bul(lambda r: r["kind"] == "local" and r["R"] == R_, f)
        if not b: continue
        a, z, (tot, v, mis) = b; BL[f, R_] = err(a["c"], 4), err(tot, 5)
        P(f"  R {R_:g} {f}: {a['c']:.1f} = {BL[f,R_][0]:.2f} ({say(a)}) | {tot:.1f} = {BL[f,R_][1]:.2f} ({say(z)}; {z['v0']:.0f}, {v:.0f}, {mis:.0f})")
# ---------------------------------------------------------------- f) together
P("\nAll together. L light, C clusters (as KWH1; error 0.3; core only), R rotation, B Bullet, S Bullet with start.\nEach pair: X (root of squares) / plain errors (one number per test). LCR = no Bullet.")
TAB = {}
for f in FT:
    P(f"\n{f}\n theta   mu |    L    C0.2 C0.3 core |    R |     B     S | LCR C0.2     C0.3       core      | +B C0.2      C0.3       core      | +S C0.2      C0.3       core")
    for t in THS:
        for m in MUS:
            k = (f, t, m)
            if k not in light: continue
            L, c, r = light[k], clus[k], rot.get(k, 0.); b = B.get(k); line = f"  {t:4g} {m:4g} | {L:5.2f} {c[0]:5.2f} {c[1]:5.2f} {c[2]:5.2f} | {r:4.2f} | " + (f"{b[0]:5.2f} {b[1]:5.2f}" if b else "   --    --")
            for j in range(3):
                q = L * L + r * r
                line += " |" if j == 0 else ""
                for i in (0, 1, 2):
                    z = q + c[i] ** 2 + (0 if j == 0 else (b[j - 1] ** 2 if b else 0)); n = 3 if j == 0 else 4
                    if j and not b: line += "     --    "; continue
                    TAB[k + (j, i)] = math.sqrt(z), err(z, n); line += f" {math.sqrt(z):4.2f}/{err(z, n):4.2f} "
            P(line)
P("\nLeast value over all settings (X / plain errors)")
NJ = ("without the Bullet", "with the Bullet", "with the Bullet and the start"); NI = ("clusters 0.2", "clusters 0.3", "core only")
for f in FT:
    for j in range(3):
        for i in range(3):
            q = {k: v for k, v in TAB.items() if k[0] == f and k[3:] == (j, i)}; k = min(q, key=lambda x: q[x][1]); P(f"  {f:9s} {NJ[j]:30s} {NI[i]:13s} {q[k][0]:.2f} / {q[k][1]:.2f}  at theta {k[1]:g}, mu {k[2]:g}")
# ---------------------------------------------------------------- the attack: other fair ways of counting
P("\nATTACK 1. Three independent numbers but one or two were tuned (mu, theta): best place read with fewer degrees of freedom, clusters 0.2 / core only")
for f in FT:
    for i in (0, 2):
        q = {k: v[0] ** 2 for k, v in TAB.items() if k[0] == f and k[3:] == (1, i)}; k = min(q, key=q.get); P(f"  {f}, {NI[i]}: sum {q[k]:.1f} at {k[1:3]}: with 4 numbers {err(q[k],4):.2f}, 3 {err(q[k],3):.2f}, 2 {err(q[k],2):.2f}, 1 {math.sqrt(q[k]):.2f}")
P("ATTACK 2. Light in other ways (root of chi-square difference): weakest row | main row | middle row | strongest row | weakest row, ordinary halos as the only reference")
for f in FT:
    for t, m in ((.5, 3.5), (.5, 5), (.5, 6.3), (.5, 8), (.5, 10), (.8, 8), (.8, 10)): x = fixed[f, t, m]; P(f"  {f} theta {t:g} mu {m:g}: {light[f,t,m]:.2f} ({x[4]}) | {x[0]:.2f} | {x[1]:.2f} | {x[2]:.2f} | {x[3]:.2f}")
P("ATTACK 3. Start speed: other bounds for the fall and other spreads. Errors with the start at theta 0.5 (core only total, plain errors in brackets)")
CASES = [("as frozen", {}), ("10 Mpc, 2 x the mass", dict(times=2.)), ("10 Mpc, 3 x the mass", dict(times=3.)), ("from 20 Mpc", dict(D=20.)), ("from 5 Mpc", dict(D=5.)), ("20 Mpc and 3 x", dict(D=20., times=3.))]
for sp in (1000., 500., 324., 2000.):
    SP = sp
    for nm, kw in CASES if sp == 1000 else CASES[:1] + CASES[2:3]:
        s = f"  spread {sp:.0f}, {nm}:"
        for f in FT:
            for m in (7., 8., 10.):
                b = bul(lambda r: r["kind"] == "soft" and r["ft"] == f and r["th"] == .5 and r["mu"] == m, f, **kw)
                if not b: continue
                e = err(b[2][0], 5); k = (f, .5, m); z = [light[k] ** 2 + clus[k][i] ** 2 + rot[k] ** 2 + e * e for i in (0, 2)]; s += f" {f[:3]} {m:g}: {e:.2f} (all {err(z[0],4):.2f}, core {err(z[1],4):.2f}; fall {b[2][1]:.0f});"
        P(s)
SP = 1000.
P("ATTACK 4. The Bullet kindest by program and view, theta 0.5")
for f in FT:
    for m in (5., 6.3, 7., 8., 10.):
        s = f"  {f} mu {m:g}:"
        for pr in ("first", "blind"):
            for vw in ("above", "side"):
                for lo, hi in ((0, 350), (350, 700)):
                    q = [r for r in runs if r["kind"] == "soft" and r["ft"] == f and r["th"] == .5 and r["mu"] == m and r["prog"] == pr and r["view"] == vw and lo <= r["b"] * 1000 < hi]
                    if q: a = min(q, key=lambda r: r["c"]); s += f" {pr} {vw} {'to 300' if hi == 350 else '450-600'} {a['c']:.1f} ({len(q)});"
        P(s)
P("ATTACK 5. Which test carries the sum, at the best places (share of the squares, per cent: light, clusters, rotation, Bullet)")
for f in FT:
    for i in (0, 2):
        q = {k: v[1] for k, v in TAB.items() if k[0] == f and k[3:] == (1, i)}; k = min(q, key=q.get)[:3]; w = np.array([light[k], clus[k][i], rot[k], B[k][0]]) ** 2; P(f"  {f} {NI[i]} at {k[1:]}: " + " ".join("%.0f" % x for x in 100 * w / w.sum()) + f"; largest single {math.sqrt(w.max()):.2f} errors")
P("ATTACK 6. Leave one out at every setting: least plain errors with the Bullet, 3 numbers")
for f in FT:
    for i in (0, 1, 2):
        s = f"  {f} {NI[i]}:"
        for no, nm in enumerate(("light", "clusters", "rotation", "Bullet")):
            g = {}
            for k in B if no < 3 else light:
                if k[0] != f: continue
                w = [light[k] ** 2, clus[k][i] ** 2, rot[k] ** 2, B[k][0] ** 2 if k in B else 0]; w[no] = 0; g[k] = err(sum(w), 3)
            k = min(g, key=g.get); s += f" no {nm} {g[k]:.2f} at {k[1:]};"
        P(s)
# ---------------------------------------------------------------- borrowed readings and choices of counting
P("\nBORROWED. Where a theta has few or no Bullet runs of its own it may also use those of theta 0.5 at the same stiffness (the lane's rule: the halo's size hardly hangs on theta). Least values, X / plain errors")
BO = {}
for (f, t, m) in light:
    q = [B[k] for k in ((f, t, m), (f, .5, m)) if k in B]
    if q: BO[f, t, m] = min(x[0] for x in q), min(x[1] for x in q)
for f in FT:
    for j in (0, 1):
        for i in range(3):
            g = {k: light[k] ** 2 + rot.get(k, 0) ** 2 + clus[k][i] ** 2 + v[j] ** 2 for k, v in BO.items() if k[0] == f}; k = min(g, key=g.get); P(f"  {f:9s} {NJ[1 + j]:30s} {NI[i]:13s} {math.sqrt(g[k]):.2f} / {err(g[k], 4):.2f}  at theta {k[1]:g}, mu {k[2]:g}   (read with 2 numbers, theta and mu having been chosen: {err(g[k], 2):.2f})")
P("\nTHE GAP AT 7 PER MPC. What the sum would be if the Bullet gave 0, 1 or 2 errors there (plain errors, clusters 0.2 / core only)")
for f in FT:
    for t in (.5, .4, .8):
        k = (f, t, 7.); w = [light[k] ** 2 + rot.get(k, 0) ** 2 + clus[k][i] ** 2 for i in (0, 2)]; P(f"  {f} theta {t:g}: " + "; ".join(f"{e:g}: {err(w[0]+e*e,4):.2f} / {err(w[1]+e*e,4):.2f}" for e in (0, 1, 2)) + ("   Bullet read by now: %.2f, with the start %.2f" % BO[k] if k in BO else "   Bullet: no reading yet"))
P("\nCHOICES at theta 0.5, 8 per Mpc: every mix of light (weakest row; weakest row against ordinary halos alone; main row) x clusters (0.2; 0.3; core; core 0.3) x Bullet (misfit; with the start; with the start and 3 x the mass outside)")
for f in FT:
    k = (f, .5, 8.); b3 = bul(lambda r: r["kind"] == "soft" and r["ft"] == f and r["th"] == .5 and r["mu"] == 8, f, times=3.); E = (B[k][0], B[k][1], err(b3[2][0], 5)); x = fixed[k]
    for nl, l in (("weakest row", light[k]), ("against ordinary halos", x[3]), ("main row", x[0])):
        P(f"  {f}, light {nl} {l:.2f}: " + " | ".join(", ".join(f"{err(l*l + c*c + rot[k]**2 + e*e, 4):.2f}" for c in clus[k]) for e in E))
P("\nHOW LONG THE FALL TAKES: from rest at D Mpc to 2 Mpc, Gyr, halves of 8 per Mpc, canonical (mass as run; 3 x); the universe is about 10 Gyr old at the Bullet")
M8, Mg8 = halo_mass(dict(kind="soft", mu=8., th=.5, foot="canonical"))
for D_ in (5., 10., 20.):
    s = f"  {D_:g} Mpc:"
    for tm in (1., 3.):
        x = D_ - (D_ - 2) * np.linspace(1e-3, 1, 300) ** 2; v = np.array([fall(M8, Mg8, 0., D=D_, times=tm, d1=z)["canonical"] for z in x]); s += f" {(np.trapz(1 / v, -x) + 2 * (D_ - x[0]) / v[0]) * 977.8:.0f}"
    P(s)
P(f"  mass as run {M8:.2f}e14, gas {Mg8:.2f}e14 Msun; Newton alone gives {math.sqrt(2*G*M8*1e14/1e3*(1/math.hypot(2,.3)-.1)):.0f} km/s")
P("\nWHERE THE GAS LIES (amendment A1's four extra numbers, 199 and 188 kpc along the line, 65 and 47 to the same side, errors 50; first program only). Misfit of 4 / with the gas, 8 numbers, in errors; then all together with it, clusters 0.2 / core (4 numbers)")
def gas(r):
    x, g = np.array(r["gal"]), np.array(r["gas"]); e = (x[1] - x[0]) / np.linalg.norm(x[1] - x[0]); n = np.array([-e[1], e[0]]); al = ((g[0] - x[0]) @ e, (x[1] - g[1]) @ e); pe = ((g[0] - x[0]) @ n, (g[1] - x[1]) @ n)
    return sum(((a - o) / .05) ** 2 for a, o in zip(al, (.199, .188))) + min(sum(((s_ * a - o) / .05) ** 2 for a, o in zip(pe, (.065, .047))) for s_ in (1, -1)), al, pe
GA_ = {}
for d in ("/cxc4/cases/", "/cxc4/wide/cases/"):
    for p in sorted(glob.glob(EX + d + "*.json")):
        try: o = J(p)
        except Exception: continue
        s = o["set"]
        if s["kind"] == "twin": s = dict(s, foot="control", th=0, mu=0)
        if s["kind"] == "local" or s["dx"] != 1 or s["fgas"] != .17 or s["ml"] != 1 or (s["m"] != .015 and s["kind"] != "twin"): continue
        for r in o["reads"]:
            c = r["score"]["main"]
            if c and min(r["s"]) >= .1 and 2565 <= r["v"] <= 4977: x, al, pe = gas(r); GA_.setdefault((s["foot"], s["th"], s["mu"]), []).append((c["c"] + x, c["c"], s["b"] * 1000, s.get("view", "above"), r["v"], al, pe))
for k in sorted(GA_, key=str):
    if k[0] != "control" and (k[1] != .5 or k[2] < 6.3): continue
    a = min(GA_[k]); b = min(GA_[k], key=lambda z: z[1]); s = f"  {k[0]} mu {k[2]:g}: kindest by 4 numbers {b[1]:.1f}, with the gas {b[0]:.1f} = {err(b[0],8):.2f} ({b[2]:.0f} kpc {b[3]}, gas along {b[5][0]*1000:.0f} {b[5][1]*1000:.0f}, aside {b[6][0]*1000:.0f} {b[6][1]*1000:.0f}); kindest by 8: {a[0]:.1f} = {err(a[0],8):.2f} ({a[2]:.0f} kpc {a[3]} {a[4]:.0f} km/s)"
    if k in light: e = err(a[0], 8); s += "; all together " + " / ".join(f"{err(light[k]**2 + rot[k]**2 + clus[k][i]**2 + e*e, 4):.2f}" for i in (0, 2))
    P(s)
# ---------------------------------------------------------------- candidate 1
P("\nCANDIDATE 1, form B's own clock: clusters and heavy galaxies from OFC2's profile along the stiffness, the Bullet at the same halo size (CXC2 added, scored here), errors")
def score(o):
    k = o["maps"]["50"]["k"]; s_ = o["s"]
    if min(s_) < .1: return None
    dk = (k[0] - k[2], k[1] - k[3]); cm = min(sum(max(0, ob_ - d / u) ** 2 / e ** 2 for (ob_, e), d in zip(((.31, .085), (.18, .078)), dk)) for u in (18.3, 31.)); return cm + sum((a / b / .195) ** 2 for a, b in zip(o["maps"]["50"]["d"], s_))
CX = {}
for p in glob.glob(UP + "/CXC2_bullet_scene/cases/clock_n1_R*_m1.5.json"):
    o = J(p)
    if o.get("scene") and score(o) is not None and 2565 <= o["v"] <= 4977: CX.setdefault(o["set"]["R"], []).append(score(o))
OF = J(UP + "/OFC2_one_clock_joint_count/ofc2_count.json"); MU1 = {.35: 8.77, .5: 6.09, .7: None, 1.: None, 1.5: None}
for f in FT:
    pr = np.array(OF[f]["profile"]); it = lambda m, c: float(np.exp(np.interp(math.log(m), np.log(pr[:, 0]), np.log(np.maximum(pr[:, c], 1e-6)))))
    for R_ in LOC:
        m = MU1[R_] or 6.09 * .4975 / R_        # the edge of an n = 1 halo is pi / stiffness times one number near 1; checked on the two known sizes
        z = min([r["c"] for r in runs if r["kind"] == "local" and r["R"] == R_] + CX.get(R_, []))
        if not pr[0, 0] <= m <= pr[-1, 0]: P(f"  {f} R {R_:g} = {m:.1f} per Mpc: outside OFC2's list; Bullet {z:.1f} = {err(z,4):.2f}"); continue
        c, h, e = it(m, 1), it(m, 2), err(z, 4); P(f"  {f} R {R_:g} = {m:.1f} per Mpc: clusters {math.sqrt(c):.2f}, heavy galaxies {math.sqrt(h):.2f}, Bullet {z:.1f} = {e:.2f}, all three X {math.sqrt(c+h+e*e):.2f} / plain {err(c+h+e*e,3):.2f}")
    q = pr[:, 1] + pr[:, 2]; i = int(np.argmin(q)); P(f"  {f}: clusters and heavy galaxies alone, least X {math.sqrt(q[i]):.2f} / plain {err(q[i],2):.2f} at {pr[i,0]:.2f} per Mpc")
json.dump({"|".join(map(str, k)): v for k, v in TAB.items()}, open(H + "/recount.json", "w"), indent=0)
P("review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/recount.out", "w").write("\n".join(OUT) + "\n")
