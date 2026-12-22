#!/usr/bin/env python3
"""DSC1: from small discs to giants, does the law beat halos that are set up fairly? Rules: FROZEN_CRITERIA.md
  python3 -B dsc1.py check                 known answers and made-up ladders only
  python3 -B dsc1.py run canonical|alt     the frozen run for one footing (refuses unless the rules are committed)
  python3 -B dsc1.py variants canonical|alt 1-4|5-8|9-11
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, csv; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds"))
import apf1 as P, apf1_after as Q, numpy as np
DATA = P.DATA; LG = Q.LG; quiet = lambda *a: 0; H = 0.70; PRI = dict(s=0.10, g=0.04, D=0.02, dm=0.10, dc=0.05); RUNG = 0.05; FAIR = ("count", "moster", "behroozi", "lensing"); SHOWN = ("moster_turned", "behroozi_turned"); OWN = np.arange(0, 0.2001, 0.004)
def counts():
    """halo counts dn/dlnM (CFG556), written out once so that others can repeat this"""
    f = os.path.join(HERE, "halo_counts.csv")
    if not os.path.exists(f):
        import io, contextlib; src = os.path.join(REPO, "campaign_fresh_gravity", "CFG556_halo_model_matter_power", "cfg556_halo_model.py"); s = open(src).read(); C = {"__file__": src, "__name__": "lib"}
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index("# ------------------------------------------------------------------ NFW, r_ta")], src, "exec"), C)
        open(f, "w").write("log10_M200,dn_dlnM\n" + "\n".join(f"{a:.4f},{b:.6e}" for a, b in zip(np.asarray(C["LM"]), np.asarray(C["NDLNM"]))) + "\n")
    q = np.array([[float(v) for v in r] for r in list(csv.reader(open(f)))[1:]]); return q[:, 0], q[:, 1]
def averaged(rel, sc):
    """mean log halo mass at given star mass: relation, its scatter in star mass, halo counts"""
    lm, n = counts(); ln = np.interp(LG, lm, np.log(np.maximum(n, 1e-300))); X = np.linspace(5.5, 12.2, 336); W = np.exp(ln[None, :] - 0.5 * ((X[:, None] - rel[None, :]) / sc) ** 2); return X, (W @ LG) / W.sum(1)
MAN = [[float(v) for v in l.split("\t")[1:4]] for l in open(os.path.join(DATA, "mandelbaum2016_lbg_halo_mass.tsv")) if l.startswith("blue")]
TAB = {"moster_turned": (Q.SH["moster"], LG), "behroozi_turned": (Q.SH["behroozi"], LG), "moster": averaged(Q.SH["moster"], 0.15), "behroozi": averaged(Q.SH["behroozi"], 0.218)}
_x, _y = np.array([q[0] for q in MAN]), np.array([q[2] for q in MAN]) + 0.05; _k = TAB["moster"][0] < _x[0]; TAB["lensing"] = (np.concatenate([TAB["moster"][0][_k], _x]), np.concatenate([TAB["moster"][1][_k], _y]))
CONC = "dutton"
def fore(T, model, a0, s=0.0, g=0.0, D=0.0, dm=0.0, dc=0.0):
    if model in ("law", "count"): return Q.plain(T, "law" if model == "law" else "halo", a0, s, g, D, dm, dc)
    ms, mg, rr = 10 ** (s + 2 * D), 10 ** (g + 2 * D), 10 ** D; b = np.maximum(T["st"] * ms / rr + T["gs"] * mg / rr, 1.0); r = T["r"] * rr; M = 10 ** (np.interp(np.log10(T["Ms"] * ms), *TAB[model]) + dm); c = Q.CC[CONC](M) * 10 ** dc; Rv = (3 * M / (800 * math.pi * P.RHOC)) ** (1 / 3); return 0.5 * np.log10(b + P.G * P.X5 / (1 + P.X5) * M * P.mn(np.minimum(r, Rv) * c / Rv) / P.mn(c) / r)
def fit(T, model, a0, one=False):
    """the forecast as it stands: shared scales within their priors, own scatter on each rung; -2 ln L, rung means"""
    y = np.log10(T["V"]) - fore(T, model, a0); h = 0.02; d = lambda k: (fore(T, model, a0, **{k: h}) - fore(T, model, a0, **{k: -h})) / (2 * h); keys = ["s", "g", "D"] + ([] if model == "law" else ["dm", "dc"]); D = {k: d(k) for k in keys}
    v = np.maximum(T["eV"], 3.3) / T["V"] / P.LN; inc = T["einc"] * math.pi / 180 / np.tan(np.radians(np.clip(T["inc"], 20, 85))) / P.LN; e2 = v ** 2 + inc ** 2 + (D["s"] * T["es"]) ** 2 + (D["g"] * T["eg"]) ** 2 + (D["D"] * T["eD"]) ** 2; R = sorted(set(T["rung"])); G = [np.ones(len(y), bool)] if one else [T["rung"] == q for q in R]
    Z = np.stack([D[k] * PRI[k] for k in keys] + [D["s"] * RUNG * (T["rung"] == q) for q in R], 1); q = np.zeros(Z.shape[1]); own = np.full(len(G), 0.04)
    for _ in range(12):
        w = e2.copy()
        for j, k in enumerate(G): w[k] += own[j] ** 2
        q = np.linalg.solve((Z.T / w) @ Z + np.eye(len(q)), (Z.T / w) @ y); r = y - Z @ q; new = np.array([OWN[int(np.argmin((r[k] ** 2 / (e2[k][None, :] + OWN[:, None] ** 2) + np.log(e2[k][None, :] + OWN[:, None] ** 2)).sum(1)))] for k in G])
        if np.allclose(new, own): break
        own = new
    w = e2.copy()
    for j, k in enumerate(G): w[k] += own[j] ** 2
    r = y - Z @ q; o = dict(m2=float((r * r / w + np.log(w)).sum() + q @ q), own=dict(zip(R, [float(own[0])] * len(R) if one else own.tolist())), pulls=dict(zip(keys + ["s_" + str(k) for k in R], q.round(2).tolist())), rung={}, y=y, e=np.sqrt(w))
    for k in R: j = T["rung"] == k; u = 1 / w[j] / (1 / w[j]).sum(); A, c = float(u @ y[j]), math.sqrt(1 / (1 / w[j]).sum()); sh = math.sqrt(float(((u @ Z[j]) ** 2).sum())); z = A / math.hypot(c, sh); o["rung"][str(k)] = dict(n=int(j.sum()), A=A, chance=c, shared=sh, z=z, word="HOLDS" if abs(z) <= 2 else "BREAKS" if abs(z) > 3 else "STRAINED")
    return o
def fake(rng, T, model, a0, own):
    """the ladder with this model true; what is seen carries the errors"""
    N = len(T["r"]); n = lambda s: rng.normal(size=N) * s; R = sorted(set(T["rung"])); sh = {k: rng.normal() * v for k, v in PRI.items()}; off = {q: rng.normal() * RUNG for q in R}; T0 = {k: np.array(v, copy=True) for k, v in T.items()}; f = 10 ** np.array([off[q] for q in T["rung"]]); T0["Ms"] = T["Ms"] * f; T0["st"] = T["st"] * f; kw = {k: sh[k] for k in ("s", "g", "D")}
    if model != "law": kw.update(dm=sh["dm"], dc=sh["dc"])
    V = 10 ** (fore(T0, model, a0, **kw) + rng.normal(size=N) * np.array([own[q] for q in T["rung"]])); es, eg, d = n(T["es"]), n(T["eg"]), n(T["eD"]); O = {k: np.array(v, copy=True) for k, v in T.items()}; O["Ms"] = T["Ms"] * 10 ** (es + 2 * d); O["Mg"] = T["Mg"] * 10 ** (eg + 2 * d); O["st"] = T["st"] * 10 ** (es + d); O["gs"] = T["gs"] * 10 ** (eg + d); O["r"] = T["r"] * 10 ** d
    eV = np.maximum(3.3, T["eV"] / T["V"] * V); O["inc"] = np.clip(T["inc"] + n(T["einc"]), 25, 88); O["V"] = np.maximum(V + n(1.0) * eV, 10) * np.sin(np.radians(T["inc"])) / np.sin(np.radians(O["inc"])); O["eV"] = eV; return O
def apertif(dist):
    """APF1's own reading of the fresh galaxies, kept in a small file outside the repository: the atlas is large and is read once"""
    d = os.path.join(REPO, "_external_data", "dsc1_cache"); f = os.path.join(d, f"apertif_{dist:.4f}.json"); os.makedirs(d, exist_ok=True)
    if not os.path.exists(f): T = P.fresh(say=quiet, dist=dist); json.dump({k: v.tolist() for k, v in T.items()}, open(f + ".part", "w")); os.replace(f + ".part", f)
    return {k: np.array(v) for k, v in json.load(open(f)).items()}
def rungs(pc="clean", giants=True, picked=False, star=1.0, sp=True, dist=1.0):
    """all rungs in one table"""
    L = []; keep = ("n", "r", "V", "eV", "st", "gs", "Ms", "Mg", "inc", "einc", "eD")
    if sp: T = P.sparc(); T = {k: T[k] for k in keep}; N = len(T["n"]); L.append(dict(T, rung=np.full(N, "S"), es=np.full(N, 0.10), eg=np.full(N, 0.05)))
    T = apertif(dist); T["Mg"] = T["Mg"] * dist ** 2; io = np.degrees(np.arccos(np.sqrt(np.clip((T["ba"] ** 2 - 0.04) / 0.96, 0, 1)))); k = np.ones(len(io), bool) if pc == "all" else (abs(io - T["inc"]) < 10) & ((T["inc"] >= 50) & (T["inc"] <= 75) | (pc == "wide")); T = {q: T[q][k] for q in keep}; N = len(T["n"]); L.append(dict(T, rung=np.full(N, "P"), es=np.full(N, 0.15), eg=np.full(N, 0.05)))
    rd = lambda p: (lambda l: [dict(zip(l[0], q)) for q in l[1:]])([x.rstrip("\n").split("\t") for x in open(p) if x.strip() and x[0] != "#"]); G2 = []; row = lambda n, r, V, e, st, gs, Ms, Mg, i, eD: G2.append(dict(n=n, r=r, V=V, eV=e, st=st, gs=gs, Ms=Ms, Mg=Mg, inc=i, einc=4.0, eD=eD)); X = lambda r, M, Rd: float(P.exp_v2(np.array([r]), M, Rd)[0])
    if giants:
        sim = {q["name"]: q for q in rd(os.path.join(DATA, "simard2011_ogle_bulge_disc.tsv"))}; d21 = {q["name"]: q for q in rd(os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN2_fast_discs", "diteodoro2021_table1.tsv"))}
        for q in rd(os.path.join(DATA, "ogle2019_super_spirals.tsv")):
            k = q["name"].split()[-1]
            if k not in d21 or not 40 <= float(d21[k]["i_deg"]) <= 80: continue
            b = float(sim[q["name"]]["BT_r"]); Ms = 10 ** float(d21[k]["logMs"]) * (0.5 + 0.2 * b) / 0.6; Mg = 10 ** float(q["logMgas"]); r, Rd = float(q["r_kpc"]), float(q["Rd_kpc"]); row(k, r, float(d21[k]["Vflat"]), float(d21[k]["dVflat"]), P.G * b * Ms / r + X(r, (1 - b) * Ms, Rd), X(r, Mg, Rd), Ms, Mg, float(d21[k]["i_deg"]), 0.01)
    na = len(G2)
    if picked:
        cur = {}
        for q in rd(os.path.join(DATA, "diteodoro2023_hi_rotation_curves.tsv")): cur.setdefault(q["name"], []).append((float(q["R_kpc"]), float(q["V_kms"]), float(q["dV_kms"])))
        for q in rd(os.path.join(DATA, "diteodoro2023_massive_spirals.tsv")):
            if q["flag_uncertain"] == "1" or q["name"] == "UGC02885": continue
            r, V, e = max(cur[q["name"]]); Ms = 10 ** float(q["logMs_W1"]) * 0.58 / 0.6; Mg = 10 ** float(q["logMgas"]); row(q["name"], r, V, e, P.G * Ms / r, P.G * Mg / r, Ms, Mg, 60.0, float(q["dD"]) / float(q["D_Mpc"]) / P.LN); G2[-1]["einc"] = 0.0
    if G2: T = {k: np.array([g[k] for g in G2]) for k in keep}; N = len(G2); L.append(dict(T, rung=np.array(["A"] * na + ["H"] * (N - na)), es=np.full(N, 0.15), eg=np.full(N, 0.20)))
    T = {k: np.concatenate([np.asarray(l[k]) for l in L]) for k in L[0]}; T["Ms"] = T["Ms"] * star; T["st"] = T["st"] * star; return T
def grade(T, ft, rng, M=40, say=print, one=False, models=FAIR + SHOWN):
    a = P.A0[ft]; F = {k: fit(T, k, a, one) for k in ("law",) + tuple(models)}; o = {}
    for k, f in F.items(): o[k] = {q: f[q] for q in ("m2", "own", "pulls", "rung")}; say(f"  [{ft}] {k:16s} " + "; ".join(f"{q} ({v['n']}) {v['A']:+.3f} +- {v['chance']:.3f} +- {v['shared']:.3f} {v['word']}, own {f['own'][q]:.3f}" for q, v in f["rung"].items()) + " | scales " + " ".join(f"{q} {v:+.1f}" for q, v in f["pulls"].items()))
    law = [fake(rng, T, "law", a, F["law"]["own"]) for _ in range(M)]; lf = [fit(t, "law", a, one)["m2"] for t in law]
    for k in models:
        G = F[k]["m2"] - F["law"]["m2"]
        if k in SHOWN: o[k]["G"] = G; say(f"  [{ft}] law ahead of {k:16s} by {G:+7.1f} (printed only)"); continue
        gl = np.percentile([fit(t, k, a, one)["m2"] - l for t, l in zip(law, lf)], [2.5, 97.5]); gh = np.percentile([fit(t, k, a, one)["m2"] - fit(t, "law", a, one)["m2"] for t in (fake(rng, T, k, a, F[k]["own"]) for _ in range(M))], [2.5, 97.5]); w = "LAW NEARER" if G > 10 and G > gh[1] else "HALO NEARER" if G < -10 and G < gl[0] else "CANNOT TELL"; o[k].update(G=G, if_law=gl.tolist(), if_halo=gh.tolist(), word=w); say(f"  [{ft}] law ahead of {k:16s} by {G:+7.1f} (law true {gl[0]:+.0f} to {gl[1]:+.0f}, this halo true {gh[0]:+.0f} to {gh[1]:+.0f}): {w}")
    ws = [o[k]["word"] for k in models if k in FAIR]; o["word"] = "LAW LEADS" if all(w == "LAW NEARER" for w in ws) else "HALOS LEAD" if "HALO NEARER" in ws else "DISCS CANNOT TELL"; say(f"  LANE WORD [{ft}]: {o['word']}"); return o
def ok(): import subprocess; q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
VAR = {1: ("all APF1 galaxies on rung P", dict(pc="all"), {}), 2: ("no giants", dict(giants=False), {}), 3: ("with the speed-picked giants", dict(picked=True), {}), 4: ("stars x0.8", dict(star=0.8), {}), 5: ("stars x1.25", dict(star=1.25), {}), 6: ("one own scatter", {}, dict(one=True)), 7: ("without the five farthest", {}, {}), 8: ("without SPARC", dict(sp=False), {}), 9: ("Duffy's concentrations", {}, {}), 10: ("rung P at tilt 40 to 80", dict(pc="wide"), {}), 11: ("Apertif distances for H0 = 67.4", dict(dist=75 / 67.4), {})}
if __name__ == "__main__":
    say = P.Out(); c = sys.argv[1]
    if c == "cache": apertif(1.0); apertif(75 / 67.4); print("kept")
    elif c == "check":
        say("DSC1 checks: no real speed is compared with a forecast here"); say("mean log halo mass at log star mass 9, 10, 10.5, 11, 11.3, 11.6: " + "; ".join(f"{k} " + " ".join(f"{np.interp(x, *TAB[k]):.2f}" for x in (9, 10, 10.5, 11, 11.3, 11.6)) for k in ("moster_turned", "moster", "behroozi_turned", "behroozi", "lensing")))
        T = rungs(); rng = np.random.default_rng(5); say(f"rungs: " + ", ".join(f"{q} {int((T['rung'] == q).sum())}" for q in "SPA")); own = dict(S=0.04, P=0.03, A=0.05); R = {}
        for t in ("law", "lensing", "moster"): F = fake(rng, T, t, P.A0["canonical"], own); say(f"made-up ladder, truth {t}:"); R[t] = grade(F, "canonical", rng, 24, say, models=FAIR)
        save(R, say, "dsc1_check")
    elif not ok(): print("the rules are not committed: nothing is run")
    elif c == "run": ft = sys.argv[2]; say(f"DSC1 frozen run [{ft}]"); save(grade(rungs(), ft, np.random.default_rng(1201), 40, say), say, f"dsc1_{ft}")
    elif c == "variants":
        ft = sys.argv[2]; lo, hi = map(int, sys.argv[3].split("-")); R = {}
        for j in range(lo, hi + 1):
            lab, kr, kg = VAR[j]; CONC = "duffy" if j == 9 else "dutton"; T = rungs(**kr)
            if j == 7:
                F = {k: fit(T, k, P.A0[ft]) for k in ("law",) + FAIR}; bad = set().union(*[set(np.argsort(-abs(f["y"] - np.median(f["y"])) / f["e"])[:5].tolist()) for f in F.values()]); k = np.array([i not in bad for i in range(len(T["n"]))]); T = {q: v[k] for q, v in T.items()}
            l = []; o = R[f"v{j}"] = grade(T, ft, np.random.default_rng(1300 + j), 24, l.append, models=FAIR, **kg); say(f"  [{ft}] v{j:<3d}{lab:34s} {len(T['n']):4d}: {o['word']:18s} " + "; ".join(f"{k} {o[k]['G']:+.0f} {o[k]['word'][:4]}" for k in FAIR) + " | law " + " ".join(f"{q} {v['A']:+.3f} {v['word']}" for q, v in o["law"]["rung"].items()))
        save(R, say, f"dsc1_variants_{ft}_{sys.argv[3]}")
