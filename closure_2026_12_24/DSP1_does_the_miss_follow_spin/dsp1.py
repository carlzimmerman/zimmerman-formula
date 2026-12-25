"""DSP1: at one ordinary mass, does the law's miss go with a disc's SPIN or with its gas share, and with which run in radius?
miss = level of its survey + mass + mass^2 + cx * (gas share) + cj * log10(spin of stars and gas per mass, worked out from their layout and the LAW's speeds, never the measured ones)
Front-runner: calm charge turns, b^2 (its speed over the circular speed, squared) goes with spin squared and grows as radius squared to the disc's edge. Then cj is clearly below 0 and cx beside it goes to 0.
python3 -W ignore -B dsp1.py plan seed M | rules | run      plan and rules never set a measured speed beside the law
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, glob, subprocess; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"))
import numpy as np, gsh1 as A
P_, L10, A0 = A.P, np.log10, A.P.A0; LN = math.log(10); EXT = os.path.join(A.B.REPO, "_external_data"); OUT = []
SM, SG, SZ, SL = np.array([.10, .15, .15]), np.array([.05, .05, .05]), np.array([.04, .08, .08]), .04      # listed errors by survey (SPARC, Apertif, WALLABY), dex: star mass, gas mass, star size; and the size of the gas layout
OWN, WARP, WIG = .045, .03, .014               # own level of a disc (ULM1's even scatter), slow warp by the last ring, wiggle per ring
US = (.35, .5, .7, .85, 1.)                    # places in the disc, in last radii
def P(s=""): print(s, flush=True); OUT.append(s)
def get():
    D = dict(np.load(os.path.join(EXT, "rgo1_rings.npz"))); Z = np.load(os.path.join(EXT, "dsp1_layout.npz")); D["id"], D["src"] = D["id"].astype(int), D["src"].astype(int); D.update(ga=Z["a"], gw=Z["w"], gg=Z["g"], fb=Z["fb"]); return D
RING = ("id", "r", "V", "eV", "st", "gs", "sti", "shc", "sha")
def sub(D, k):
    n = np.cumsum(k) - 1; q = k[D["id"]]; return {a: (n[D["id"][q]] if a == "id" else v[q] if a in RING else v[k]) for a, v in D.items()}
def speed(b, r, B, a0):
    """log speed with charge turning at sqrt(B) of the circular speed (front_runner.py): g - a0 h/(a0 + h) = gN, h = g (1 - B)"""
    gN = b / r; q = 1 - np.clip(B, 0, .9); bb = a0 - a0 * q - gN * q; g = (-bb + np.sqrt(bb * bb + 4 * q * a0 * gN)) / (2 * q); return .5 * L10(g * r)
law = lambda b, r, a0: L10(P_.law(b, r, a0))
XS = np.linspace(.1, 8, 40); WS = XS * np.exp(-XS); WS = WS / WS.sum()
def gaspull(D, x):
    """gas pull v^2 last/M at x last radii, straight between the stored places, from 0 at the centre"""
    n = D["gg"].shape[1]; G = np.c_[np.zeros(len(x)), D["gg"]]; t = np.clip(x / 4. * n, 0, n - 1e-9); j = t.astype(int); f = t - j; i = np.arange(len(x))[:, None]; return G[i, j] * (1 - f) + G[i, j + 1] * f
def spin(D, a0):
    """log10 of spin per ordinary mass, kpc km/s: stars an exponential disc (a bulge has none), gas as laid out, both turning at the law's speed; and the stars' and the gas's own"""
    Ms, Mg, Rd, L, gz = 10 ** D["ms"], 10 ** D["mg"], D["Rd"][:, None], D["last"][:, None], D.get("gz", np.ones(len(D["ms"])))[:, None]; f = lambda X: np.maximum(P_.exp_v2(X, Ms[:, None], Rd) + Mg[:, None] / (L * gz) * gaspull(D, X / L / gz), 1.); X, Y = Rd * XS, D["ga"] * L * gz
    js = (WS * X * P_.law(f(X), X, a0)).sum(1) * (1 - D["fb"]); jg = (D["gw"] * Y * P_.law(f(Y), Y, a0)).sum(1); return L10((Ms * js + Mg * jg) / (Ms + Mg)), L10(js), L10(jg)
def traits(D, a0):
    m = L10(10 ** D["ms"] + 10 ** D["mg"]); x = D["mg"] - D["ms"] - A.mid(np.clip(m, 8.5, 11.5)); return m, x, spin(D, a0)[0]
def misses(D, a0, foot, shift=False, drop=False):
    """per disc: miss at the last ring, inside (rings from one disc length to half the last radius, middle one), and at five places"""
    i, r, V = D["id"], D["r"], D["V"]; y = L10(np.maximum(V, 1.)) - law(np.maximum(D["st"] + D["gs"], 1.), r, a0) - (D["shc" if foot == "canonical" else "sha"] if shift else 0.); c = np.searchsorted(i, np.arange(len(D["ms"]) + 1)); E, I, U = [], [], []
    for j in range(len(D["ms"])):
        a, b = c[j], c[j + 1] - (1 if drop and c[j + 1] - c[j] > 3 else 0); R, Y = r[a:b], y[a:b]; k = (R >= D["Rd"][j]) & (R <= .5 * R[-1]); E.append(Y[-1]); I.append(np.median(Y[k]) if k.any() else np.nan); u = np.array(US) * R[-1]; w = np.interp(u, R, Y); w[(u < .9 * R[0]) | (u < .8 * D["Rd"][j])] = np.nan; U.append(w)
    return np.array(E), np.array(I), np.array(U)
def design(m, x, s, src, both=True):
    c = [1. * (src == k) for k in range(3) if (src == k).sum() >= 4]; return np.stack(c + [m - 10.3, (m - 10.3) ** 2, x] + ([s] if both else []), 1)
def robust(X, y, w0=None):
    """straight fit; far discs count less"""
    w0 = np.ones(len(y)) if w0 is None else w0; w = w0.copy()
    for _ in range(12): p = np.linalg.lstsq(X * w[:, None] ** .5, y * w ** .5, rcond=None)[0]; r = y - X @ p; s = 1.4826 * np.median(abs(r[w0 > 0])); w = w0 * np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
    return p, r, s
def read(D, a0, foot, full=False, **kw):
    """cx alone, cx beside spin, cj: at the edge, inside, edge less inside; cj and cx beside each other at the five places. s = log spin less its mass line, so only what lies beside mass matters"""
    m, x, s = traits(D, a0); E, I, U = misses(D, a0, foot, **kw); o = {}
    for lab, y in [("edge", E), ("inside", I), ("diff", E - I)] + [(f"u{u}", U[:, k]) for k, u in enumerate(US)]:
        k = np.isfinite(y) & (abs(y) < .6); src = D["src"][k]; 
        o[lab] = (robust(design(m[k], x[k], s[k], src, False), y[k])[0][-1], *robust(design(m[k], x[k], s[k], src), y[k])[0][-2:])
        if lab == "edge": j = np.searchsorted(D["id"], np.arange(len(m)), "right") - 1; p = L10(np.maximum(D["st"] + D["gs"], 1.)[j] / D["r"][j] / a0)[k] + 1.2; o["beside pull"] = (robust(np.c_[p, p * p, design(m[k], x[k], s[k], src, False)], y[k])[0][-1], *robust(np.c_[p, p * p, design(m[k], x[k], s[k], src)], y[k])[0][-2:])
    return (o, dict(m=m, x=x, s=s, E=E, I=I, U=U)) if full else o
RUN = dict(SPIN=1, SPINFLAT=0, SPINSTEEP=2); TR = ("LAW", "FULL", "CURVE", "GAS", "SPIN", "SPINFLAT", "SPINSTEEP", "MOSTER", "BEHROOZI"); BAD = ("LAW", "GAS", "SPIN")      # BAD: also with star sizes twice as wrong in the fresh discs
SIZE = dict(SPIN=.055, SPINFLAT=.055, SPINSTEEP=.055, GAS=.055)  # b^2 at the last ring of a disc with the usual spin; set so that made-up skies show the -0.055 of gas share at the edge that was known before
def usual(D, a0):
    """spin over the usual spin of its mass and survey; and the same as gas share alone would tell it"""
    m, x, s = traits(D, a0); X = design(m, x, s, D["src"], False); p, r, _ = robust(X, s); rel = r + p[-1] * x; return rel - np.median(rel), p[-1] * x - np.median(p[-1] * x), p[-1]
def fake(D, truth, rng, a0, foot, U_=None, bad=1.):
    """speeds under one truth, then every listed error; masses, sizes, distances and layouts handed on are the wrong ones"""
    N = len(D["ms"]); i, k, r = D["id"], D["src"], D["r"]; n = lambda: rng.normal(size=N); b = np.maximum(D["st"] + D["gs"], 1.); u = r / D["last"][i]; base = law(b, r, a0)
    if truth in ("MOSTER", "BEHROOZI"): v = A.D.fore(dict(r=r, Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(D["st"], 1.), gs=D["gs"]), truth.lower(), a0, dm=(.2 * n())[i], dc=(.11 * n())[i])
    elif truth == "FULL": v = base + D["shc" if foot == "canonical" else "sha"]
    elif truth == "CURVE": p = L10(b / r / a0); v = base + rng.uniform(-.3, .3) * np.clip(-1. - p, 0, None) + rng.uniform(-.1, .1) * p
    elif truth in RUN: v = speed(b, r, SIZE[truth] * (10 ** (2 * U_[0]))[i] * np.minimum(u, 1) ** (2 * RUN[truth]), a0)
    elif truth == "GAS": v = speed(b, r, SIZE[truth] * (10 ** (2 * U_[1]))[i] * np.minimum(u, 1) ** 2, a0)
    else: v = base
    im = np.clip(D["inc"] + D["ei"] * n(), 15, 88); t = np.clip((u - .25) / .75, 0, 1); own = 0. if truth in ("MOSTER", "BEHROOZI") else OWN
    v = v + (own * n())[i] + L10(np.sin(np.radians(D["inc"])) / np.sin(np.radians(im)))[i] + (WARP * n())[i] * t + WIG * rng.normal(size=len(r)); blur = np.abs(.15 * n())[i] * np.exp(-r / np.maximum(D["beam"][i], 1e-3)); v = 10 ** v * (1 - np.minimum(blur, .6)); v = np.maximum(v + rng.normal(size=len(v)) * np.minimum(D["eV"], .15 * v), 5.)
    z, s, g, d = n() * SZ[k] * np.where(k > 0, bad, 1.), n() * SM[k], n() * SG[k], L10(np.clip(1 + D["eD"] * n(), .5, 2)); e = lambda R, Rd: P_.exp_v2(R, 1., Rd); shape = np.where(k[i] > 0, e(r, (D["Rd"] * 10 ** z)[i]) / e(r, D["Rd"][i]), 1.)      # SPARC's star pull is measured light and does not hang on the listed disc length
    return dict(D, V=v, st=D["st"] * 10 ** (s + d)[i] * shape, gs=D["gs"] * 10 ** (g + d)[i], ms=D["ms"] + s + 2 * d, mg=D["mg"] + g + 2 * d, r=r * 10 ** d[i], Rd=D["Rd"] * 10 ** (d + z), last=D["last"] * 10 ** d, beam=D["beam"] * 10 ** d, gz=10 ** (SL * n()))
def sets(D):
    m = L10(10 ** D["ms"] + 10 ** D["mg"]); ok = (D["inc"] >= 30) & (D["inter"] == 0) & (m >= 9); s = D["src"]; new = D["new"] == 1
    return {"ALL": ok, "SPARC": ok & (s == 0), "Apertif and WALLABY": ok & (s > 0), "OLD": ok & ~new, "NEW": ok & new, "above 10^9.5": ok & (m >= 9.5), "tilt 45 to 75": ok & (D["inc"] >= 45) & (D["inc"] <= 75), "no bulge": ok & (D["fb"] < .02), "distance error under 0.15 or fresh": ok & ((D["eD"] < .15) | (s > 0))}
VIEWS = ("edge", "inside", "diff", "beside pull") + tuple(f"u{u}" for u in US)
def plan(seed, M):
    D = get(); S = sets(D); rng = np.random.default_rng(seed); R = {}; base = sub(D, S["ALL"]); base.pop("V"); al = {q: k[S["ALL"]] for q, k in S.items()}
    for foot in A0:
        a0 = A0[foot]; U_ = usual(base, a0)
        for t in TR + tuple(q + "|bad sizes" for q in BAD):
            for _ in range(M):
                F = fake(base, t.split("|")[0], rng, a0, foot, U_, 2. if "|" in t else 1.)
                for q in S:
                    if foot == "alt" and q not in ("ALL", "SPARC", "Apertif and WALLABY", "NEW"): continue
                    o = read(sub(F, al[q]), a0, foot); [R.setdefault(f"{t.replace('|', ', ')}|{foot}|{q}|{v}", []).append([float(a) for a in o[v]]) for v in VIEWS]
    json.dump(R, open(os.path.join(EXT, f"dsp1_plan_{seed}.json"), "w"))
def pooled():
    R = {}
    for f in sorted(glob.glob(os.path.join(EXT, "dsp1_plan_*.json"))):
        for k, v in json.load(open(f)).items(): R.setdefault(k, []).extend(v)
    return {k: np.array(v) for k, v in R.items()}
def lines(R, foot, q, v, boot=0.):
    """for cj: below `none` fewer than 1 sky in 100 of the kindest truth without spin; between lo and hi 95 per cent of skies with a turning charge. boot: error of the real reading, used where it is larger than the skies' own"""
    f = foot if f"LAW|{foot}|{q}|{v}" in R else "canonical"; g = lambda t, c=2: (lambda a: (a.mean(), max(a.std(), boot)))(R[f"{t}|{f}|{q}|{v}"][:, c]); no = [g(t) for t in ("LAW", "FULL", "GAS", "LAW, bad sizes", "GAS, bad sizes") + (("CURVE",) if v == "beside pull" else ())]; sp = [g(t) for t in ("SPIN", "SPINFLAT", "SPINSTEEP", "SPIN, bad sizes")]; h = [g(t) for t in ("MOSTER", "BEHROOZI")]
    if v in ("diff", "inside"): sp = [g("SPIN"), g("SPIN, bad sizes")]
    return dict(none=min(m - 2.33 * s for m, s in no), hi=max(m + 1.96 * s for m, s in sp), lo=min(m - 1.96 * s for m, s in sp), hlo=min(m - 1.96 * s for m, s in h), hhi=max(m + 1.96 * s for m, s in h))
def word(c, l): return ("FOLLOWS SPIN" if c >= l["lo"] else "STEEPER THAN A TURNING CHARGE") if c <= l["none"] and c <= l["hi"] else "SPIN HAS A PART" if c <= l["none"] else "CANNOT TELL" if c <= l["hi"] else "DOES NOT FOLLOW SPIN"
def right(R, foot, q, v, l):
    f = foot if f"LAW|{foot}|{q}|{v}" in R else "canonical"; g = lambda t, w: np.mean([word(c, l) == w for c in R[f"{t}|{f}|{q}|{v}"][:, 2]]); return g("SPIN", "FOLLOWS SPIN"), g("GAS", "DOES NOT FOLLOW SPIN")
def runs(R, foot, prof):
    """which run in radius: the five cj against each made-up run, one free strength from 0 to 3, all errors and their links from the skies"""
    f = lambda t: R_[t]; keys = [f"u{u}" for u in US]; R_ = {t: np.stack([R[f"{t}|{foot}|ALL|{v}"][:, 2] for v in keys], 1) for t in ("LAW", *RUN)}; C = np.linalg.inv(np.cov(f("SPIN").T)); b0 = f("LAW").mean(0); o = {}
    for t in RUN: T = f(t).mean(0) - b0; A_ = np.clip(T @ C @ (prof - b0) / (T @ C @ T), 0, 3); d = prof - b0 - A_ * T; o[t] = (float(d @ C @ d), float(A_))
    d = prof - b0; o["none"] = (float(d @ C @ d), 0.); return o
def rules():
    R = pooled(); D = get(); S = sets(D); P("made-up skies per truth and footing: %d" % len(R["LAW|canonical|ALL|edge"]))
    for foot in A0:
        for q in S:
            if f"LAW|{foot}|{q}|edge" not in R: continue
            for v in ("edge", "diff", "beside pull", "inside") if q == "ALL" else ("edge",):
                l = lines(R, foot, q, v); a, b = right(R, foot, q, v, l); P(f"{foot}, {q} ({int(S[q].sum())} discs), {v}: no spin above {l['none']:+.3f}; turning charge {l['lo']:+.3f} to {l['hi']:+.3f}; ordinary halos {l['hlo']:+.3f} to {l['hhi']:+.3f}; spin true told FOLLOWS SPIN {a:.0%}, gas true told DOES NOT FOLLOW SPIN {b:.0%}{'' if min(a, b) >= .75 else ' (too weak: no vote)'}")
                if q == "ALL": P("      gas alone / gas beside spin / spin: " + "; ".join(f"{t} " + " / ".join(f"{a:+.3f}" for a in R[f"{t}|{foot}|{q}|{v}"].mean(0)) + f" (+- {R[f'{t}|{foot}|{q}|{v}'][:, 2].std():.3f})" for t in TR + tuple(b + ", bad sizes" for b in BAD)))
        P(f"{foot}: run in radius told right among solid, flat, steep: " + ", ".join(f"{t} {np.mean([min(RUN, key=lambda w: o[w][0]) == t for o in [runs(R, foot, np.array([R[f'{t}|{foot}|ALL|u{u}'][j, 2] for u in US])) for j in range(len(R[f'{t}|{foot}|ALL|edge']))]]):.0%}" for t in RUN))
        P(f"{foot}: profile of cj at {US} last radii: " + "; ".join(f"{t} " + " ".join(f"{R[f'{t}|{foot}|ALL|u{u}'][:, 2].mean():+.3f}" for u in US) for t in ("LAW", "GAS", *RUN, "MOSTER", "BEHROOZI")))
WAYS = {"law's full field equation": dict(shift=True), "last ring out": dict(drop=True), "stars 0.15 dex heavier": dict(stars=.15), "stars 0.15 dex lighter": dict(stars=-.15), "gas 0.15 dex heavier": dict(gas=.15), "star discs from images": dict(img=True)}
def way(D, stars=0., gas=0., img=False, **kw):
    D = dict(D, st=D["st"] * 10 ** stars, gs=D["gs"] * 10 ** gas, ms=D["ms"] + stars, mg=D["mg"] + gas); return (D if not img else (lambda D: dict(D, st=D["sti"], Rd=D["Rdi"]))(sub(D, np.isfinite(D["Rdi"])))), kw
def boot(T, D, v, n=400, seed=9):
    """error by drawing the discs again"""
    y = {"edge": T["E"], "inside": T["I"], "diff": T["E"] - T["I"]}.get(v); y = T["U"][:, [f"u{u}" for u in US].index(v)] if y is None else y; k = np.isfinite(y) & (abs(y) < .6); X0, X1 = (design(T["m"][k], T["x"][k], T["s"][k], D["src"][k], b) for b in (False, True)); y = y[k]; rng = np.random.default_rng(seed); o = []
    for _ in range(n): w = np.bincount(rng.integers(0, len(y), len(y)), minlength=len(y)).astype(float); o.append((robust(X0, y, w)[0][-1], *robust(X1, y, w)[0][-2:]))
    return np.std(o, 0)
def run():
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "dsp1.py", "dsp1_store.py", "dsp1_rules.out")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    D, R, J = get(), pooled(), {}; S = sets(D); f3 = lambda c, e: " / ".join(f"{a:+.3f} +- {b:.3f}" for a, b in zip(c, e))
    for foot in A0:
        a0 = A0[foot]; J[foot] = {}; P(f"== {foot}: slope on gas share alone / on gas share beside spin / on spin beside gas share, dex of speed per factor ten"); full = {}
        for q, k in S.items():
            G = sub(D, k); o, T = read(G, a0, foot, True); full[q] = (o, T, G)
            for v in ("edge", "diff", "inside") if q in ("ALL", "SPARC", "Apertif and WALLABY", "NEW") else ("edge",):
                e = boot(T, G, v); has = f"LAW|canonical|{q}|{v}" in R; l = lines(R, foot, q, v, e[2]); w = word(o[v][2], l); vote = min(right(R, foot, q, v, l)) >= .75 and v != "inside"; J[foot][f"{q}|{v}"] = dict(c=[float(a) for a in o[v]], e=[float(a) for a in e], n=int(k.sum()), word=w, vote=bool(vote), **l); P(f"   {q:36s} {v:7s} {int(k.sum()):3d} discs  {f3(o[v], e)}   no spin above {l['none']:+.3f}, turning {l['lo']:+.3f} to {l['hi']:+.3f}, halos {l['hlo']:+.3f} to {l['hhi']:+.3f} -> {w}{'' if vote else ' (no vote)'}")
        o, T, G = full["ALL"]; l = lines(R, foot, "ALL", "beside pull"); c = o["beside pull"]; J[foot]["ALL|beside pull"] = dict(c=[float(a) for a in c], word=word(c[2], l), vote=bool(min(right(R, foot, "ALL", "beside pull", l)) >= .75), **l); P(f"   {'ALL, beside a free curve in pull':44s} {' / '.join(f'{a:+.3f}' for a in c)}   no spin above {l['none']:+.3f}, turning {l['lo']:+.3f} to {l['hi']:+.3f} -> {word(c[2], l)}{'' if J[foot]['ALL|beside pull']['vote'] else ' (no vote)'}")
        for lab, kw in WAYS.items():
            G2, kr = way(G, **kw); o2, T2 = read(G2, a0, foot, True, **kr); e = boot(T2, G2, "edge"); l = lines(R, foot, "ALL", "edge", e[2]); w = word(o2["edge"][2], l); vote = min(right(R, foot, "ALL", "edge", l)) >= .75; J[foot][f"way|{lab}"] = dict(c=[float(a) for a in o2["edge"]], e=[float(a) for a in e], n=len(T2["m"]), word=w, vote=bool(vote)); P(f"   ALL, {lab:39s} {len(T2['m']):3d} discs  {f3(o2['edge'], e)} -> {w}{'' if vote else ' (no vote)'}")
        prof = np.array([o[f"u{u}"][2] for u in US]); gas = [o[f"u{u}"][0] for u in US]; z = runs(R, foot, prof); J[foot]["profile"] = dict(spin=prof.tolist(), gas=[float(a) for a in gas], runs=z); P(f"   spin slope at {US} last radii: " + " ".join(f"{a:+.3f}" for a in prof) + "; gas share alone: " + " ".join(f"{a:+.3f}" for a in gas)); P("   run in radius, misfit (strength): " + ", ".join(f"{t} {a:.1f} ({b:.2f})" for t, (a, b) in z.items()))
    main_ = [J[f]["ALL|edge"]["word"] for f in A0]; tr = [J[f]["ALL|edge"] for f in A0]
    if any(t["c"][0] + 2 * t["e"][0] > 0 for t in tr): w = "NO TREND TO EXPLAIN"
    elif main_[0] != main_[1]: w = " / ".join(main_)
    else: w = {"FOLLOWS SPIN": "SPIN CARRIES IT", "STEEPER THAN A TURNING CHARGE": "SPIN CARRIES IT", "DOES NOT FOLLOW SPIN": "SPIN DOES NOT CARRY IT", "SPIN HAS A PART": "SPIN HAS A PART", "CANNOT TELL": "CANNOT TELL"}[main_[0]]
    bad = [f"{f}: {k}" for f, m in zip(A0, main_) for k, v in J[f].items() if isinstance(v, dict) and v.get("vote") and v["word"] != m and v["word"] != "CANNOT TELL"]; P(f"LANE WORD: {w}{', FRAGILE (' + '; '.join(bad) + ')' if bad else ', no voting row changes it'}"); J["word"], J["fragile"] = w, bad; json.dump(J, open(os.path.join(HERE, "dsp1.json"), "w"), indent=1)
END = "DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "plan": plan(int(a[1]), int(a[2]))
    if a[0] in ("rules", "run"): {"rules": rules, "run": run}[a[0]](); P(END); open(os.path.join(HERE, "dsp1_rules.out" if a[0] == "rules" else "dsp1.out"), "w").write("\n".join(OUT) + "\n")
