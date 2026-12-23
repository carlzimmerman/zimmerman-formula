"""OPR8B step 4: the pairs' score and words. python3 -B fall_grade.py [sabotage] -> fall_grade[_sabotage].out, .json. Stored ratios D (13 draws) from WGH1; forecasts from fall_replay.py; third reading from fall_third.py. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, os, json, math; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR8B_SCRATCH"]; REPO = os.path.dirname(os.path.dirname(HERE)); SAB = "sabotage" in sys.argv; AL, ER = .876, .127; a0, s0 = .5 * math.log(AL), .5 * ER / AL; D = np.load(REPO + "/_external_data/wgh1/score.npz")["D"]; ROWS = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"); TH = (.5, .8, .95); MU = (2., 3.5, 6.3, 10., 16.); OUT = []; R = {}
def P(s): print(s, flush=True); OUT.append(s)
def score(x, e, lp):
    """least chi-square over a common factor A of the speeds, prior from the weighed halos; 0.05 added to each ring's error"""
    v = np.r_[e ** 2 + .05 ** 2, s0 ** 2]; y = np.r_[x - lp, a0]; A = (y / v).sum() / (1 / v).sum(); return math.sqrt((((y - A) ** 2) / v).sum())
word = lambda x: "RULED OUT" if x >= 5 else "STRAINED" if x >= 3 else "ALLOWED"; side = lambda x: (x >= 3) + (x >= 5)
def load(f): o = {}; [o.update(json.load(open(f"{SC}/{n}"))) for n in sorted(os.listdir(SC)) if n.startswith(f"p_{'sabotage_' if SAB else ''}{f}_") and n.endswith(".json")]; return {k: np.log(np.array(v)) for k, v in o.items()}
tz = np.load(SC + "/third_data.npz"); D3 = tz["D"].copy(); D3[:, 0] = np.log(D3[:, 0])
for foot, sh in (("canonical", "can"), ("alt", "alt")):
    p = load(foot); base = lambda r: p["none|back" if r == "back" else "none|alpha" if r == "alpha" else "none|main"]; q = {k: np.log(np.array(v)) for k, v in json.load(open(f"{SC}/third_{'sabotage_' if SAB else ''}{sh}.json")).items()} if os.path.exists(f"{SC}/third_{'sabotage_' if SAB else ''}{sh}.json") else None
    def ours(f, full=True):
        """[draw, row] scores: five data rows with forecast f(main), then held 3, lag, back, alpha"""
        g = lambda r: f(r) - base(r); L = [[score(*D[i, k], g("main")[k]) for i in range(5)] + ([score(*D[0, k], g(r)[k]) for r in ("held 3", "lag", "back", "alpha")] if full else []) for k in range(13)]; return np.array(L)
    def third(key):
        if q is None or (key and f"{key}|main" not in q): return None
        b = lambda r: q["none|" + (r if r in ("back", "alpha") else "main")]; g = lambda r: (q[f"{key}|{r}"] - b(r)) if key else np.zeros(4); v = {n: score(*D3[i], g("main")) for i, n in enumerate(ROWS)}
        if key: v.update({r: score(*D3[0], g(r)) for r in ("back", "held 3", "alpha")})
        return v
    names = list(ROWS) + ["held 3", "lag", "back", "alpha"]
    def grade(key, tag):
        w = ours(lambda r: p[f"{key}|{r}"]) if key else ours(lambda r: base("main"), False); m = w.min(1); t = third(key); three = [m[0], m[1:].mean()] + ([min(t.values())] if t else []); return dict(pub=m[0], mean=m[1:].mean(), third=three[2] if t else None, counts=min(three), main=[w[0, 0], w[1:, 0].mean()] + ([t["main"]] if t else []), row=names[int(w[0].argmin())], rowm=names[int(w[1:].mean(0).argmin())], row3=min(t, key=t.get) if t else None, sd=float(m[1:].std()))
    show = lambda g: f"main {' / '.join(f'{x:.2f}' for x in g['main'])}; weakest: published draw {g['pub']:.2f} ({g['row']}), twelve {g['mean']:.2f} +- {g['sd']:.2f} ({g['rowm']}), blind program {g['third'] if g['third'] is None else round(g['third'], 2)} ({g['row3']}); counts {g['counts']:.2f}"
    P(f"\n[{foot}]" + (" SABOTAGE: the push turned round" if SAB else "")); inf = grade(None, "inf"); R[f"{foot}|inf"] = inf; P(f"   mu infinite, no push: {show(inf)} -> {word(inf['counts'])}")
    if not SAB:
        w = np.array([[score(*D[i, k], p["inf6|main"][k] - base("main")[k]) for i in range(5)] for k in range(13)]); P(f"   beside it, rule 6's halos, soft only where they touch: p {np.exp((p['inf6|main'] - base('main')).mean(0)).round(3).tolist()}, weakest data row {min(w[0].min(), w[1:].min(1).mean()):.2f}"); P(f"   stiff everywhere (mu 1000): p {np.exp((p['key|0.8|1000.0|main'] - base('main')).mean(0)).round(4).tolist()}")
        for m in (0., 2., 3.5, 6.3, 10., 16.): g = grade(f"const|{m}", "const"); R[f"{foot}|const|{m}"] = g; P(f"   one stiffness {m:g} {"(WGH1's row)" if m < 5 else "(added, D5; no third reading)"}: p {np.exp((p[f'const|{m}|main'] - base('main')).mean(0)).round(2).tolist()}; {show(g)}")
    for th in TH:
        W = {}
        for mu in MU:
            k = f"key|{th}|{mu}"; g = grade(k, ""); g["p"] = np.exp((p[k + "|main"] - base("main")).mean(0)).round(3).tolist(); x = ""
            if not SAB:
                dr = lambda n: (lambda w: min(w[0].min(), w[1:].min(1).mean()))(ours(lambda r: p[f"{k}|{n}"], False)); z, f, pl, kp, mn = (dr(n) for n in ("over zero", "over full", "over plan", "over keep", "main")); g.update(zero=z, full=f, plan=pl, keep=kp, data=mn, ne=bool(side(z) != side(f) and abs(z - f) > 1)); x = f" | weakest data row {mn:.2f}; overlaps no push {z:.2f}, full push {f:.2f}{' -> NOT EVALUABLE' if g['ne'] else ''}; cut as planned {pl:.2f}, charge kept {kp:.2f}"
            g["word"] = "NOT EVALUABLE" if g.get("ne") else word(g["counts"]); W[mu] = g["word"]; R[f"{foot}|{th}|{mu}"] = g; P(f"   theta {th:g} mu {mu:4g}: p {g['p']}; {show(g)} -> {g['word']}{x}")
        ok = [m for m in MU if W[m] != "NOT EVALUABLE"]; ro = [m for m in ok if all(W[n] == "RULED OUT" for n in ok if n <= m)]; al = [m for m in ok if all(W[n] == "ALLOWED" for n in ok if n >= m)]; s = f"RULED OUT up to {ro[-1]:g}" if ro else "RULED OUT nowhere"; st = [m for m in ok if W[m] == "STRAINED"]; s += f"; STRAINED at {', '.join(f'{m:g}' for m in st) or 'none'}; ALLOWED from {f'{al[0]:g}' if al else 'infinity only'}"; ne = [m for m in MU if m not in ok]; s += f"; NOT EVALUABLE at {ne}" if ne else ""; R[f"WORD {foot} {th}"] = s; P(f"   WORD {foot} theta {th:g}: {s}")
json.dump(R, open(f"{HERE}/fall_grade{'_sabotage' if SAB else ''}.json", "w"), indent=0, default=float); open(f"{HERE}/fall_grade{'_sabotage' if SAB else ''}.out", "w").write("\n".join(OUT) + "\n")
if SAB: o = json.load(open(HERE + "/fall_grade.json")); ch = [k for k in o if k.startswith("WORD") and o[k] != R[k]]; t = f"SABOTAGE: words changed: {ch}" if ch else "SABOTAGE: NOT CHANGED, the test is blind"; print(t); open(f"{HERE}/fall_grade_sabotage.out", "a").write(t + "\n")
