"""EQP1: rings of different discs compared at EQUAL ORDINARY PULL. Does the gas-share trend go away (then the law fails at weak pull and gas is a bystander) or stay?
Every disc has its own free level (tilt and most of the distance error drop out). miss = level + f(pull) + mass term + c x w;  f = one free curve for all discs; x = gas share at equal mass; w = how far the pull has fallen, or the place in the disc.
python3 -W ignore -B eqp1.py store | sigma | plan seed M | rules | run
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess, glob; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "ULM1_law_as_upper_limit")); import numpy as np, ulm1 as U
from scipy.interpolate import BSpline
from scipy.optimize import minimize
A, L10, A0 = U.A, np.log10, U.A0; OUT = []; STORE = os.path.join(A.B.REPO, "_external_data", "eqp1_rings.npz"); SIG = os.path.join(HERE, "eqp1_sigma.json")
def P(s=""): print(s, flush=True); OUT.append(s)
SMe, SGe = np.array([.10, .15]), np.array([.05, .05]); KN = np.r_[[-2.] * 4, -1.35, -1., -.6, -.1, [.6] * 4]; NF = len(KN) - 4; STEP = .2; LO, HI = -2., .6
def store():
    G = U.load(); g = [dict(q, kind=j) for j, K in enumerate("SF") for q in G[K]]; n = [len(q["r"]) for q in g]; c = lambda k: np.concatenate([q[k] for q in g]); one = lambda f: np.array([f(q) for q in g], float)
    np.savez(STORE, id=np.repeat(np.arange(len(g)), n), r=c("r"), V=c("V"), eV=c("eV"), st=c("st"), gs=c("gs"), ms=one(lambda q: L10(q["Ms"])), mg=one(lambda q: L10(q["Mg"])), Rd=one(lambda q: q["Rd"]), inc=one(lambda q: q["inc"]), ei=one(lambda q: q["ei"]), eD=one(lambda q: q["eD"]), kind=one(lambda q: q["kind"]), last=one(lambda q: q["r"][-1])); print(len(g), "discs", sum(n), "rings")
def get(): return dict(np.load(STORE))
def table(D, a0, V=None, es=0., eg=0., dd=0., rmin=1., keep=None, drop=False):
    """averages per disc and per step of 0.2 dex in ordinary pull, padded to (discs, steps); es, eg, dd = shifts of star mass, gas mass, distance per disc in dex"""
    N = len(D["ms"]); f = lambda q: np.broadcast_to(np.asarray(q, float), (N,)); es, eg, dd = f(es), f(eg), f(dd); i = D["id"].astype(int); r = D["r"] * 10 ** dd[i]; b = np.maximum(D["st"] * 10 ** (es + dd)[i] + D["gs"] * 10 ** (eg + dd)[i], 1.); p = L10(b / r / a0); law = lambda b, r: L10(A.P.law(b, r, a0)); V = D["V"] if V is None else V
    y = L10(V) - law(b, r); h = .05; S = (law(np.maximum(D["st"] * 10 ** (es + dd + h)[i] + D["gs"] * 10 ** (eg + dd)[i], 1.), r) - law(b, r)) / h; H = (law(np.maximum(D["st"] * 10 ** (es + dd)[i] + D["gs"] * 10 ** (eg + dd + h)[i], 1.), r) - law(b, r)) / h; T = (law(b * 10 ** h, r * 10 ** h) - law(b, r)) / h
    ms, mg = D["ms"] + es + 2 * dd, D["mg"] + eg + 2 * dd; m = L10(10 ** ms + 10 ** mg); x = mg - ms - A.mid(np.clip(m, 8.5, 11.5)); ok = (D["r"] >= rmin * D["Rd"][i]) & (p > LO) & (p < HI) & (b > 1) & (V > 0)
    if keep is not None: ok &= keep[i]
    if drop: ok &= D["r"] < D["last"][i] * .999
    e = np.minimum(D["eV"], .15 * V) / V / math.log(10); t = D["r"] / D["last"][i]; key = i[ok] * 100 + np.floor((p[ok] - LO) / STEP).astype(int); u, inv = np.unique(key, return_inverse=True); cnt = np.bincount(inv).astype(float); av = lambda a: np.bincount(inv, a[ok]) / cnt; di = u // 100; pos = np.zeros(len(u), int)
    for k in range(1, len(u)): pos[k] = pos[k - 1] + 1 if di[k] == di[k - 1] else 0
    K = 14; Z = {}; mk = np.zeros((N, K), bool); mk[di, pos] = True; good = mk.sum(1) >= 2
    for q, a in dict(y=y, p=p, S=S, H=H, T=T, t=t, e2=e * e).items(): z = np.zeros((N, K)); z[di, pos] = av(a) / (cnt if q == "e2" else 1); Z[q] = z[good]
    Z.update(mk=mk[good], x=x[good], m=m[good], kind=D["kind"][good].astype(int), eD=D["eD"][good]); return Z
def design(Z, free=True, w="pull", mass=True):
    mk = Z["mk"]; p = Z["p"]; W = -p if w == "pull" else Z["t"]; C = [Z["x"][:, None] * W] + ([(Z["m"][:, None] - 10.3) * -p] if mass else [])
    if free: B = BSpline.design_matrix(np.clip(p, LO + 1e-6, HI - 1e-6).ravel(), KN, 3).toarray().reshape(*p.shape, NF); C += [B[..., k] for k in range(1, NF)]     # the constant sits in the free level of each disc
    return np.stack(C, -1) * mk[..., None]
def cov(Z, sg):
    """free level per disc, listed errors of star mass, gas mass, distance and ring speeds, own slope with pull (sg[1]) and own wiggle (sg[0])"""
    mk = Z["mk"]; k = Z["kind"]; o = lambda a, s: (a * mk)[:, :, None] * (a * mk)[:, None, :] * np.broadcast_to(s, (len(k),))[:, None, None] ** 2; q = Z["p"] - ((Z["p"] * mk).sum(1) / mk.sum(1))[:, None]; j = np.arange(mk.shape[1])
    V = o(np.ones(mk.shape), .5) + o(Z["S"], SMe[k]) + o(Z["H"], SGe[k]) + o(Z["T"], Z["eD"] / math.log(10)) + o(q, sg[1]); V[:, j, j] += np.where(mk, Z["e2"] + sg[0] ** 2, 1.); return V
def gls(Z, X, sg, Vi=None, turns=4):
    """robust: a disc whose misfit is far beyond chance counts less; returns numbers, per-disc sums for redrawing, weights, chi-square"""
    Vi = np.linalg.inv(cov(Z, sg)) if Vi is None else Vi; y = Z["y"] * Z["mk"]; XV = np.einsum("nkq,nkl->nql", X, Vi); Ai, bi = XV @ X, np.einsum("nql,nl->nq", XV, y); n = Z["mk"].sum(1) - 1.; top = n + 2 * np.sqrt(2 * n); w = np.ones(len(n))
    for _ in range(turns): b = np.linalg.solve(np.tensordot(w, Ai, 1), w @ bi); r = y - X @ b; c = np.einsum("nk,nkl,nl->n", r, Vi, r); w = np.minimum(1, top / np.maximum(c, 1e-9))
    return b, Ai, bi, w, float(np.minimum(c, top).sum())
def sigma():
    """from the real misses the plan takes TWO numbers only: how much discs differ in slope with pull and how much they wiggle; the gas-share number is fitted along and not shown"""
    Z = table(get(), A0["canonical"]); X = design(Z)
    def f(l): sg = np.exp(l); V = cov(Z, sg); b, Ai, bi, w, c = gls(Z, X, sg, np.linalg.inv(V)); return .5 * (w * np.linalg.slogdet(V)[1]).sum() + .5 * c
    o = minimize(f, np.log([.02, .05]), method="Nelder-Mead", options=dict(xatol=.03, fatol=.05, maxiter=60)); sg = np.exp(o.x); json.dump(dict(wiggle=sg[0], slope=sg[1]), open(SIG, "w")); print(len(Z["x"]), "discs", int(Z["mk"].sum()), "steps; own wiggle %.3f, own slope %.3f dex per dex of pull" % tuple(sg))
def sig(): s = json.load(open(SIG)); return s["wiggle"], s["slope"]
def drops():
    """fall of pull from the inside rings to the last ring, middle disc: turns c into the usual 'edge less inside'"""
    D = get(); o = []; i = D["id"].astype(int); p = L10(np.maximum(D["st"] + D["gs"], 1) / D["r"] / A0["canonical"])
    for k in range(len(D["ms"])):
        q = i == k; c = U.E.pick(D["r"][q], D["Rd"][k], "half")
        if c.any(): o.append(np.median(p[q][c]) - p[q][-1])
    return float(np.median(o))
def fake(D, truth, rng, sg, amp, a0=A0["canonical"]):
    """speeds under one truth, then every error. PULL: one curve for all, the law down to a tenth of a0, then falling below it. GASPULL: gas-rich discs fall as the pull falls. GASPLACE: gas-rich discs fall towards the edge. MIX: half PULL, half GASPULL. NONE. Returns what table() needs"""
    N = len(D["ms"]); i = D["id"].astype(int); k = D["kind"].astype(int); n = lambda: rng.normal(size=N); b = np.maximum(D["st"] + D["gs"], 1.); p = L10(b / D["r"] / a0); m = L10(10 ** D["ms"] + 10 ** D["mg"]); x = (D["mg"] - D["ms"] - A.mid(np.clip(m, 8.5, 11.5)))[i]; t = D["r"] / D["last"][i]
    f = {"PULL": -np.clip(-1. - p, 0, None), "GASPULL": -x * np.clip(.2 - p, 0, None), "GASPLACE": -x * t}; miss = 0 * p if truth == "NONE" else .5 * (amp["PULL"] * f["PULL"] + amp["GASPULL"] * f["GASPULL"]) if truth == "MIX" else amp[truth] * f[truth]
    st = np.clip(np.floor((p - LO) / STEP).astype(int), 0, 60); wig = rng.normal(size=(N, 61))[i, st] * sg[0]; im = np.clip(D["inc"] + D["ei"] * n(), 30, 88); tilt = L10(np.sin(np.radians(D["inc"])) / np.sin(np.radians(im)))
    v = 10 ** (L10(A.P.law(b, D["r"], a0)) + miss + wig + (n() * sg[1])[i] * (p + .8) + tilt[i]); v = np.maximum(v + rng.normal(size=len(v)) * np.minimum(D["eV"], .15 * v), 5.); return dict(V=v, es=n() * SMe[k], eg=n() * SGe[k], dd=L10(np.clip(1 + D["eD"] * n(), .5, 2)))
def rows(D):
    K = D["kind"].astype(int); m = L10(10 ** D["ms"] + 10 ** D["mg"]); return {"main": {}, "SPARC alone": dict(keep=K == 0), "fresh alone": dict(keep=K == 1), "last ring left out": dict(drop=True), "beyond two disc lengths": dict(rmin=2.), "above 10^9.5 only": dict(keep=m > 9.5), "SPARC tilt 45 to 80": dict(keep=(K == 1) | ((D["inc"] >= 45) & (D["inc"] <= 80))), "SPARC distance error under 15 per cent": dict(keep=(K == 1) | (D["eD"] < .15))}
def reads(Z, sg):
    """raw = gas number with the law's curve taken as exact; equal = with one free curve in pull; place = the same with the place in the disc; better = chi-square of place less that of pull"""
    Vi = np.linalg.inv(cov(Z, sg)); a, c, q = gls(Z, design(Z, free=False), sg, Vi), gls(Z, design(Z), sg, Vi), gls(Z, design(Z, w="place"), sg, Vi); return dict(raw=float(a[0][0]), equal=float(c[0][0]), place=float(q[0][0]), better=q[4] - c[4])
TR = ("PULL", "GASPULL", "GASPLACE", "MIX", "NONE"); AMP = os.path.join(HERE, "eqp1_amps.json")
def amps(D, sg, want, M=12):
    """strength of each truth that makes the usual reading (law taken as exact) equal to the wanted one"""
    o = dict(NONE=0.); a0 = A0["canonical"]
    for t in TR[:3]: r = [np.mean([reads(table(D, a0, **fake(D, t, np.random.default_rng(50 + j), sg, {t: s})), sg)["raw"] for j in range(M)]) for s in (0., .1)]; o[t] = float((want - r[0]) / (r[1] - r[0]) * .1)
    return o
def plan(seed, M):
    D, sg, a = get(), sig(), json.load(open(AMP)); rng = np.random.default_rng(seed); R = {}; rw = rows(D)
    for t in TR:
        for _ in range(M):
            F = fake(D, t, rng, sg, a)
            for q, kw in rw.items(): R.setdefault(f"{t}|{q}", []).append(reads(table(D, A0["canonical"], **F, **kw), sg))
            R.setdefault(f"{t}|main alt", []).append(reads(table(D, A0["alt"], **fake(D, t, rng, sg, a, A0["alt"])), sg))
    json.dump(R, open(os.path.join(HERE, f"eqp1_plan_{seed}.json"), "w"))
def pooled():
    R = {}
    for f in sorted(glob.glob(os.path.join(HERE, "eqp1_plan_*.json"))):
        for t, v in json.load(open(f)).items(): R.setdefault(t, []).extend(v)
    return {t: {k: np.array([u[k] for u in v]) for k in v[0]} for t, v in R.items()}
def lines(R, q):
    g = lambda t, k, c: float(np.percentile(R[f"{t}|{q}"][k], c)); return dict(raw_none=g("NONE", "raw", 2.5), gone=g("PULL", "equal", 2.5), full=max(g("GASPULL", "equal", 97.5), g("GASPLACE", "equal", 97.5)), pull=g("GASPLACE", "better", 97.5), place=g("GASPULL", "better", 2.5))
def word(o, l):
    if o["raw"] > l["raw_none"]: return "NO TREND TO EXPLAIN"
    if l["full"] >= l["gone"]: return "GOES AWAY" if o["equal"] > l["full"] else "STAYS" if o["equal"] < l["gone"] else "CANNOT TELL"
    return "GOES AWAY" if o["equal"] >= l["gone"] else "STAYS" if o["equal"] <= l["full"] else "PARTLY"
def where(o, l): a, b = o["better"] > l["pull"], o["better"] < l["place"]; return "FOLLOWS THE PULL" if a and not b else "FOLLOWS THE PLACE" if b and not a else "CANNOT TELL PULL FROM PLACE"
def rules():
    R = pooled(); P("made-up skies per truth: %d" % len(R["PULL|main"]["raw"])); a = json.load(open(AMP)); P("strengths " + ", ".join(f"{k} {v:.3f}" for k, v in a.items()) + "; own wiggle %.3f, own slope %.3f" % sig())
    for q in list(rows(get())) + ["main alt"]:
        l = lines(R, q); P(f"{q}: GOES AWAY at or above {l['gone']:+.3f}, STAYS at or below {l['full']:+.3f}; usual reading must be below {l['raw_none']:+.3f}; pull if better > {l['pull']:+.1f}, place if better < {l['place']:+.1f}")
        for t in TR: v = R[f"{t}|{q}"]; w = [word({k: v[k][j] for k in v}, l) for j in range(len(v["raw"]))]; P(f"   {t:9s} usual {v['raw'].mean():+.3f} +- {v['raw'].std():.3f}, equal pull {v['equal'].mean():+.3f} +- {v['equal'].std():.3f}, by place {v['place'].mean():+.3f}, better {np.percentile(v['better'], 2.5):+.1f} to {np.percentile(v['better'], 97.5):+.1f} | " + ", ".join(f"{u} {w.count(u) / len(w):.0%}" for u in sorted(set(w))))
def redraw(D, a0, sg, n=1000):
    Z = table(D, a0); Vi = np.linalg.inv(cov(Z, sg)); rng = np.random.default_rng(9); I = rng.integers(0, len(Z["x"]), (n, len(Z["x"]))); o = {}
    for k, X in dict(raw=design(Z, free=False), equal=design(Z)).items(): b, Ai, bi, w, c = gls(Z, X, sg, Vi); o[k] = np.array([np.linalg.solve(np.tensordot(w[i], Ai[i], 1), w[i] @ bi[i])[0] for i in I])
    return dict(raw=float(o["raw"].std()), equal=float(o["equal"].std()), share=[float(v) for v in np.percentile(1 - o["equal"] / o["raw"], (16, 84))])
def run():
    st = subprocess.run(["git", "status", "--porcelain", "--", "FROZEN_CRITERIA.md", "eqp1.py", "eqp1_rules.out"], cwd=HERE, capture_output=True, text=True); lg = subprocess.run(["git", "log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md"], cwd=HERE, capture_output=True, text=True)
    if st.returncode or st.stdout.strip() or not lg.stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    D, sg, R = get(), sig(), pooled(); J = {}; d = json.load(open(AMP))["drop"]
    for F in ("canonical", "alt"):
        l = lines(R, "main" if F == "canonical" else "main alt"); Z = table(D, A0[F]); o = reads(Z, sg); e = redraw(D, A0[F], sg); w = word(o, l); J[F] = dict(o, err=e, word=w, where=where(o, l), rows={}); fr = []
        P(f"== {F}: {len(Z['x'])} discs, {int(Z['mk'].sum())} steps. Per factor ten of pull lost and factor ten more gas: usual reading {o['raw']:+.3f} +- {e['raw']:.3f}, at equal pull {o['equal']:+.3f} +- {e['equal']:.3f} (GOES AWAY from {l['gone']:+.3f} up, STAYS from {l['full']:+.3f} down) -> {w}; the curve takes {1 - o['equal'] / o['raw']:.0%} (68%: {e['share'][0]:.0%} to {e['share'][1]:.0%})"); P(f"   by place in the disc {o['place']:+.3f}; better {o['better']:+.1f} -> {where(o, l)}; as edge less inside: usual {o['raw'] * d:+.3f}, at equal pull {o['equal'] * d:+.3f}")
        for q, kw in rows(D).items():
            if q == "main": continue
            u = reads(table(D, A0[F], **kw), sg); lq = lines(R, q); wq = word(u, lq); J[F]["rows"][q] = dict(u, word=wq); fr += [q] if wq != w else []; P(f"   row {q}: usual {u['raw']:+.3f}, equal pull {u['equal']:+.3f}, better {u['better']:+.1f} -> {wq}")
        J[F]["changed"] = fr; P(f"   rows that change the word: {', '.join(fr) if fr else 'none'}")
    two = J["canonical"]["word"] != J["alt"]["word"]; P(f"WORD canonical {J['canonical']['word']}, alt {J['alt']['word']}" + ("; FRAGILE" if two or J["canonical"]["changed"] or J["alt"]["changed"] else "; not fragile")); json.dump(J, open(os.path.join(HERE, "eqp1.json"), "w"), indent=1)
END = "EQP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "store": store()
    if a[0] == "sigma": sigma()
    if a[0] == "amps": d = drops(); o = dict(amps(get(), sig(), -.062 / d), drop=d); json.dump(o, open(AMP, "w")); print(o)
    if a[0] == "plan": plan(int(a[1]), int(a[2]))
    if a[0] in ("rules", "run"): {"rules": rules, "run": run}[a[0]](); P(END); open(os.path.join(HERE, "eqp1_rules.out" if a[0] == "rules" else "eqp1.out"), "w").write("\n".join(OUT) + "\n")
