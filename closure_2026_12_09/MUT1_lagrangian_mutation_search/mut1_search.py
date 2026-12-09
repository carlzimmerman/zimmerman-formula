"""MUT1 search: controls, the evolutionary runs per footing, the mutated-null population, the words.
usage: python3 mut1_search.py [--mutate] [--k1-only] [--smoke]
--mutate: the member's a0 x 10 (graders keep the record's a0); K0 form B and the best member must change card.
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, time, signal, copy, resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut1_core as M
P = M.P
MUT = "--mutate" in sys.argv; SMOKE = "--smoke" in sys.argv; K1ONLY = "--k1-only" in sys.argv
SFX = "MUTATE" if MUT else ("smoke" if SMOKE else "main")
T0 = time.time()
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
def dump(path, obj):
    tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o)); os.replace(tmp, path)
CK = os.path.join(HERE, f"mut1_{SFX}_ckpt.json")
BUDGET = dict(runs=4, pop=200, gens=60, elite=10, wall_h_per_footing=3.5)
if SMOKE: BUDGET = dict(runs=1, pop=16, gens=3, elite=2, wall_h_per_footing=0.2)
RES = dict(lane="MUT1", mode=SFX, budget=BUDGET, note="kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word")
P(f"MUT1 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word; no network")
P(f"budget {BUDGET}")

# ======================================================================== genome operators
PC, AU, LMAX = M.PC, M.AU, M.LMAX
def logu(rng, lo, hi): return float(math.exp(rng.uniform(math.log(lo), math.log(hi))))
def rand_factor(rng):
    key = rng.choice(M.KEYS, p=[0.5, 0.15, 0.1, 0.15, 0.1])
    f = dict(key=str(key), shape=str(rng.choice(M.SHAPES)))
    if key == "B": f["L"] = logu(rng, *M.PAR_RANGE["L"]); f["gamma"] = float(rng.choice(M.GAMMAS))
    elif key in ("Tf", "Rho"): f["Ts"] = logu(rng, *M.PAR_RANGE["Ts"])
    elif key == "Gf": f["gs"] = logu(rng, *M.PAR_RANGE["gs"])
    else: f["alpha"] = float(rng.choice(M.ALPHAS)); f["shape"] = "step"
    for k in M.SHAPE_PARS[f["shape"]]: f[k] = logu(rng, *M.PAR_RANGE[k])
    return f
def rand_branch(rng): return [rand_factor(rng) for _ in range(1 if rng.random() < 0.7 else 2)]
def rand_screen(rng):
    u = rng.random()
    if u < 0.1: return None
    if u < 0.55: return M.single(*rand_branch(rng))
    return M.switch(float(rng.choice(M.GSTARS)), rand_branch(rng), rand_branch(rng) if rng.random() < 0.9 else [])
def norm_chg(chg, X):
    if chg is None: return None
    c = dict(chg)
    if X == "env":
        c["rc"] = 3.0
        if c["family"] == "PL": c["q"] = 3
    return c
def rand_chg(rng, X):
    c = dict(M.CSHAPES[int(rng.integers(len(M.CSHAPES)))]); c["A"] = logu(rng, *M.PAR_RANGE["A"]); return norm_chg(c, X)
def rand_member(rng):
    C = str(rng.choice(M.CARR, p=[0.125, 0.125, 0.5, 0.125, 0.125]))
    F = str(rng.choice(M.FS, p=[0.7, 0.075, 0.075, 0.075, 0.075]))
    E = str(rng.choice(M.EXT[C])); W = list(M.WS[int(rng.integers(6))]) if C in ("Q", "A") else None
    s = 1 if rng.random() < 0.85 else -1
    X = str(rng.choice(M.XS, p=[0.05, 0.45, 0.05, 0.05, 0.05, 0.05, 0.15, 0.15]))
    return M.member(C, F, E, W, s, X, rand_screen(rng), rand_chg(rng, X) if X in ("comp", "env") else None)
def repair(g):
    if g["C"] in ("Q", "A"):
        if g["W"] is None: g["W"] = [0.0, 0.0]
    else: g["W"] = None
    if g["E"] not in M.EXT[g["C"]]: g["E"] = M.EXT[g["C"]][0]
    if g["X"] in ("comp", "env"):
        if g.get("chg") is None: g["chg"] = dict(M.CSHAPES[0], A=0.1)
        g["chg"] = norm_chg(g["chg"], g["X"])
    else: g["chg"] = None
    s = g["scr"]
    if s is not None:
        if s["mode"] == "single": s["lo"] = []; s["gstar"] = 0.0
        if s["mode"] == "single" and not s["hi"]: g["scr"] = None
        for f in M.all_factors(s):
            if f["key"] == "V": f["shape"] = "step"
            for k in M.SHAPE_PARS[f["shape"]]:
                if k not in f: f[k] = math.sqrt(M.PAR_RANGE[k][0] * M.PAR_RANGE[k][1])
            for k, (lo, hi) in M.PAR_RANGE.items():
                if k in f and k in ("L", "Ts", "gs") + tuple(M.SHAPE_PARS[f["shape"]]): f[k] = float(min(max(f[k], lo), hi))
    return g
def perturb_factor(rng, f):
    for k in list(f):
        if k in ("L", "Ts", "gs"): f[k] *= 10 ** rng.normal(0, 0.3)
        elif k in ("m", "m1", "m2", "w", "b", "x0"): f[k] *= 10 ** rng.normal(0, 0.15)
def mutate(rng, g):
    g = copy.deepcopy(g); op = rng.choice(["point", "const", "insert", "delete"], p=[0.3, 0.4, 0.15, 0.15])
    fs = M.all_factors(g["scr"])
    if op == "const":
        if fs and (g["chg"] is None or rng.random() < 0.7):
            for f in (fs if rng.random() < 0.3 else [fs[int(rng.integers(len(fs)))]]): perturb_factor(rng, f)
        elif g["chg"] is not None: g["chg"]["A"] = float(min(max(g["chg"]["A"] * 10 ** rng.normal(0, 0.3), 0.005), 6.0))
        elif g["scr"] is not None and g["scr"]["mode"] == "switch": g["scr"]["gstar"] = float(rng.choice(M.GSTARS))
    elif op == "point":
        ax = rng.choice(["C", "F", "E", "W", "s", "X", "key", "shape", "gamma", "gstar", "chgshape"])
        if ax == "C": g["C"] = str(rng.choice(M.CARR))
        elif ax == "F": g["F"] = str(rng.choice(M.FS))
        elif ax == "E": g["E"] = str(rng.choice(M.EXT[g["C"]]))
        elif ax == "W" and g["C"] in ("Q", "A"): g["W"] = list(M.WS[int(rng.integers(6))])
        elif ax == "s": g["s"] = -g["s"]
        elif ax == "X":
            g["X"] = str(rng.choice(M.XS)); g["chg"] = rand_chg(rng, g["X"]) if g["X"] in ("comp", "env") else None
        elif ax in ("key", "shape", "gamma") and fs:
            i = int(rng.integers(len(fs))); f = fs[i]
            if ax == "key": nf = rand_factor(rng); f.clear(); f.update(nf)
            elif ax == "shape" and f["key"] != "V":
                f["shape"] = str(rng.choice(M.SHAPES))
                for k in M.SHAPE_PARS[f["shape"]]: f.setdefault(k, logu(rng, *M.PAR_RANGE[k]))
            elif ax == "gamma" and f["key"] == "B": f["gamma"] = float(rng.choice(M.GAMMAS))
        elif ax == "gstar" and g["scr"] is not None and g["scr"]["mode"] == "switch": g["scr"]["gstar"] = float(rng.choice(M.GSTARS))
        elif ax == "chgshape" and g["chg"] is not None:
            A = g["chg"]["A"]; g["chg"] = dict(M.CSHAPES[int(rng.integers(len(M.CSHAPES)))], A=A)
    elif op == "insert":
        u = rng.random()
        if g["scr"] is None: g["scr"] = M.single(rand_factor(rng))
        elif u < 0.4 and g["scr"]["mode"] == "single":
            g["scr"] = M.switch(float(rng.choice(M.GSTARS)), g["scr"]["hi"], copy.deepcopy(g["scr"]["hi"]) if rng.random() < 0.5 else rand_branch(rng))
        elif u < 0.8:
            br = g["scr"]["hi"] if (g["scr"]["mode"] == "single" or rng.random() < 0.5) else g["scr"]["lo"]
            if len(br) < 2: br.append(rand_factor(rng))
        else:
            g["X"] = str(rng.choice(["comp", "env"])); g["chg"] = rand_chg(rng, g["X"])
    else:
        u = rng.random()
        if g["scr"] is not None and g["scr"]["mode"] == "switch" and u < 0.3: g["scr"] = M.single(*g["scr"]["hi"]) if g["scr"]["hi"] else None
        elif g["scr"] is not None and u < 0.7:
            br = g["scr"]["hi"] if (g["scr"]["mode"] == "single" or rng.random() < 0.5) else g["scr"]["lo"]
            if br: br.pop(int(rng.integers(len(br))))
        elif g["chg"] is not None: g["X"] = "rules"; g["chg"] = None
    return repair(g)
def crossover(rng, a, b):
    c = copy.deepcopy(a); b = copy.deepcopy(b)
    if rng.random() < 0.5:
        for k in ("C", "F", "E", "W", "s"): c[k] = b[k]
    if rng.random() < 0.5: c["X"], c["chg"] = b["X"], b["chg"]
    sa, sb = c["scr"], b["scr"]
    if rng.random() < 0.5 and sb is not None:
        if sa is None or rng.random() < 0.3: c["scr"] = sb
        else:
            if sa["mode"] == "switch" and sb["mode"] == "switch" and rng.random() < 0.5: sa["lo"] = sb["lo"]; sa["gstar"] = sb["gstar"]
            else: sa["hi"] = sb["hi"]
    return repair(c)

# ======================================================================== memoised evaluation
MEMO = {}; ORIGIN = {}; CUR = {'origin': 'controls'}
def summarise(g, r):
    out = dict(stage=r["stage"], why=r.get("why", ""), score=list(M.score(r)), dist={k: (None if v is None else float(v)) for k, v in r["dist"].items()},
               carried=r.get("carried", []), nfit=M.n_fit(g))
    if r["stage"] == "card": out.update(tally=list(r["tally"]), row=r["row"], ladder={k: list(v) for k, v in r["ladder"].items()})
    num = {k: v for k, v in r["num"].items() if k in ("law_dev", "G1_park", "pal4_maxS", "ppn", "lengths_pc", "G10a_rows", "cT")}
    if "G2" in r["num"]: num["G2"] = {k: v for k, v in r["num"]["G2"].items() if k in ("chi2", "zmax", "S4", "EXT")}
    if "charge" in r["num"]:
        cc = r["num"]["charge"]; num["charge"] = dict(Z=cc["Z"], Zmid=cc["Zmid"], g11_B1=cc["g11_B1"], g11_B2_pass=cc["g11_B2_pass"], bmax=cc["bmax"])
    if "planets" in r["num"]: num["planets"] = r["num"]["planets"]
    out["num"] = num
    return out
def ev(g, foot, a0m=None):
    k = (M.canon(g), foot, a0m)
    if k not in MEMO:
        try: r = M.evaluate(g, foot, a0m)
        except Exception as e:
            r = dict(stage="i", why=f"evaluation error {e!r}"[:200], dist={"law": 1e9}, num={})
        MEMO[k] = summarise(g, r); ORIGIN[k] = CUR['origin']
    return MEMO[k]

# ======================================================================== controls
P("\n================ controls")
for n in M.ASG1_SELFCHECK_FAILS: M.check(f"ASG1_slice_{n}", False, "ASG1's own self-check failed in the exec'd slice")
M.check("ASG1_slice", not M.ASG1_SELFCHECK_FAILS, "ASG1's exec'd slice: K_PA6 and K_NOGO2 pass (jet engine reproduces NOGO2's M1 rows)")
TR = json.load(open(os.path.join(M.REPO, "deepseek_push/AGENTS_2026_12_09_WAVE8/TIDAL_REGRADE/tr_g2.json")))
ALL_SCREENED = M.single(M.factor("B", "step", L=1e30))
REF_BINS = {"canonical": dict(A4=8.186896, S1=48.831, S0=27.672), "alt": dict(A4=9.1168, S1=84.536, S0=27.672)}
REF_POOL = {"canonical": (1.146875, 0.9925), "alt": (1.206875, 1.013125)}
for f in M.FOOT:
    a4 = M.single(M.factor("Tf", "pow", Ts=10 ** (-203 / 8), m=0.7))
    b = {k: M.g2_grade(s, f, M.A0[f], full=False)["chi2"] for k, s in (("A4", a4), ("S1", None), ("S0", ALL_SCREENED))}
    ok = all(abs(b[k] / REF_BINS[f][k] - 1) <= 1e-4 for k in b)
    M.check(f"K0_bins_{f}", ok, "bins chi2 " + ", ".join(f"{k} {v:.6f} (ref {REF_BINS[f][k]})" for k, v in b.items()))
    p1 = M.g2_grade(M.single(M.factor("B", "step", L=1e-30)), f, M.A0[f]); p0 = M.g2_grade(ALL_SCREENED, f, M.A0[f])
    A = M.harness("arm")
    # pooled values are only computed by g2_grade when the bins are within 3x; compute directly here
    def pool(scr, pops, tag):
        a0 = A.A0[f]; vals = []
        for k_, pop in enumerate(pops):
            Sp = M.pair_S(scr, pop, f, a0)
            gam = 1.0 + Sp * (A.SPQ[f].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
            vals.append(A.fit(f, A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0))), pop, np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, tag])))
        return float(np.mean(vals))
    s1, s0 = pool(None, A.SAVED[f], 0), pool(ALL_SCREENED, A.SAVED[f], 0); e0 = pool(ALL_SCREENED, A.EXT, 1)
    refE = M.CW[f]["25pc"]["num"]["EXT"]
    M.check(f"K0_pooled_{f}", abs(s1 - REF_POOL[f][0]) <= 1e-6 and abs(s0 - REF_POOL[f][1]) <= 1e-6 and abs(e0 - refE) <= 1e-6,
            f"S4 bare {s1:.6f} (ref {REF_POOL[f][0]}), all screened {s0:.6f} (ref {REF_POOL[f][1]}); EXT all screened {e0:.8f} (JGS1 {refE:.8f})")
    # Solver: sfun step == CQ1's rscr; plain Cassini against cq1.json
    a0 = M.A0[f]; rM = math.sqrt(M.G * M.MS_CW / a0); eta = M.eta_newton(M.GE_SUN, a0)
    CQ1 = json.load(open(os.path.join(M.REPO, "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")))
    plain = M.Scr(eta, "PQ"); qpark = M.PARK / (1.5 * a0 / rM)
    e_pl = abs(plain.q() / qpark / CQ1["PQ_plain_x_ceiling"][f] - 1)
    xs = CQ1["G1_G2"][f]["x_s_min"]
    s_r = M.Scr(eta, "PQ", rscr=xs); s_f = M.Scr(eta, "PQ", sfun=lambda X: (X >= xs).astype(float))
    e_eq = abs(s_r.q() / s_f.q() - 1)
    # x_s,min by TWR1's own qcurve rule on the plain solver
    f_ = (plain.a[:, 2] - 2 * plain.b[:, 2]) / plain.x; seg = 0.5 * plain.du * (f_[:-1] + f_[1:])
    tail = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]]); c2 = 0.6 * (tail + 0.5 * plain.du * f_); c2[0] = 0.6 * tail[0]
    qk = 2 * np.abs(c2); bad = np.where(~(qk <= qpark))[0]; kk = int(bad.max() + 1) if bad.size else 0
    xsm = float(plain.x[min(kk, plain.x.size - 1)])
    M.check(f"K0_solver_{f}", e_pl <= 1e-6 and e_eq <= 1e-12 and abs(xsm / xs - 1) <= 1e-6,
            f"plain {plain.q() / qpark:.4f} x Park (cq1 {CQ1['PQ_plain_x_ceiling'][f]:.4f}); sfun step = rscr step (rel {e_eq:.1e}); x_s,min {xsm:.6f} (cq1 {xs:.6f})")
# members
K0M = {"form B": M.FORM_B,
       "ASG1 tie: Lstep k70": M.member(scr=M.single(M.factor("B", "step", L=M.AS["LVAL"]["k70"]))),
       "ASG1 tie: two-length k20 / 25 pc at g* 1e-10": M.member(scr=M.switch(1e-10, [M.factor("B", "step", L=M.AS["LVAL"]["k20"])], [M.factor("B", "step", L=25 * PC)]))}
K0ROWS = {}
for f in M.FOOT:
    for nm, g in K0M.items():
        r = ev(g, f); K0ROWS[f"{nm}|{f}"] = r
        ok = r["stage"] == "card" and tuple(r["tally"]) == (10, 5, 2, 0)
        if nm == "form B": ok = ok and r["row"] == M.FRZ_ROW
        M.check(f"K0_{nm}_{f}", ok, f"{r['stage']} {r.get('tally')} " + ("= FRZ1's seventeen words" if (nm == "form B" and ok) else ""))
    r = M.evaluate(M.AQUAL, f, stop_iv=False); rw = r["row"]
    M.check(f"K0_AQUAL_{f}", rw["G4"] == "PASSES" and all(rw[k] == "FAILS" for k in ("G1", "G3", "G5", "G14")),
            f"planted AQUAL: G1 {rw['G1']} G3 {rw['G3']} G4 {rw['G4']} G5 {rw['G5']} G14 {rw['G14']} (law dev {r['num']['law_dev']:.1e})")
# MUTATE: a0 x 10 in the member
for f in M.FOOT:
    r = ev(M.FORM_B, f, a0m=10 * M.A0[f])
    M.check(f"K_MUTATE_formB_{f}", not (r["stage"] == "card" and tuple(r.get("tally", ())) == (10, 5, 2, 0)),
            f"form B with a0 x 10: {r['stage']} {r.get('tally')} ({r['why']})")
# charge harnesses at A = 0 (MASTER_CHARGE's exec'd stacks): G13a must give ZN4's cells, G11a the committed baselines
_g0 = M.member(X="env", scr=M.single(M.factor("B", "step", L=25 * PC)), chg=dict(family="GA", w=0.2, rs=0.6, rc=3.0, A=0.0))
REF11 = {"canonical": 319.0076962026908, "alt": 316.8995892535}
for f in M.FOOT:
    cc = M.charge_card(_g0, f); zn = M.zn4_cells()
    dz = max(abs(cc["Z"][hk] - zn[hk]["G-OUT-M3"]["Z"]) for hk in zn)
    M.check(f"K0_charge_{f}", dz <= 0.01 and abs(cc["g11_B1"]["chi2"] / REF11[f] - 1) <= 1e-6,
            f"A = 0: G13a Z " + " / ".join(f"{cc['Z'][hk]:+.3f}" for hk in zn) + " (ZN4 " + " / ".join(f"{zn[hk]['G-OUT-M3']['Z']:+.3f}" for hk in zn)
            + f"); G11a B1 chi2 {cc['g11_B1']['chi2']:.6f} (ref {REF11[f]:.6f})")

# ======================================================================== K1: planted member recovered
def k1(f):
    rng = np.random.default_rng(20261209)
    hidden = M.member(scr=M.switch(1e-10, [M.factor("B", "cbox", L=logu(rng, 5e3 * AU, 4e4 * AU), x0=float(rng.uniform(0.05, 0.5)), gamma=0.0)],
                                   [M.factor("B", "step", L=25 * PC)]))
    th = ev(hidden, f)
    if th["stage"] != "card":
        M.check(f"K1_planted_{f}", False, f"hidden member stopped at ({th['stage']}): {th['why']}"); return dict(hidden=hidden, stage=th["stage"])
    tgt = dict(G1=th["dist"]["G1"], bins=th["num"]["G2"]["chi2"], pal4=th["num"]["pal4_maxS"] + 1e-3)
    def fit_k1(g):
        r = ev(g, f)
        if r["stage"] != "card": return -1e9
        v = dict(G1=r["dist"]["G1"], bins=r["num"]["G2"]["chi2"], pal4=r["num"]["pal4_maxS"] + 1e-3)
        return -max(abs(math.log(max(v[k], 1e-300) / tgt[k])) for k in tgt)
    rng2 = np.random.default_rng(7); pop = []
    while len(pop) < 100:
        fb = rand_factor(rng2)
        while fb["key"] != "B": fb = rand_factor(rng2)
        fb["gamma"] = 0.0
        g = M.member(scr=M.switch(1e-10, [fb], [M.factor("B", "step", L=25 * PC)])); repair(g); pop.append(g)
    best = None
    for gen in range(60):
        sc = [fit_k1(g) for g in pop]; order = np.argsort(sc)[::-1]
        if best is None or sc[order[0]] > best[0]: best = (sc[order[0]], pop[order[0]])
        if best[0] >= math.log(1.02) * -1: break
        new = [pop[i] for i in order[:6]]
        while len(new) < 100:
            a, b = pop[order[int(rng2.integers(20))]], pop[order[int(rng2.integers(20))]]
            c = crossover(rng2, a, b) if rng2.random() < 0.3 else copy.deepcopy(a)
            c = mutate(rng2, c); c["scr"] = M.switch(1e-10, c["scr"]["hi"] if c["scr"] else [rand_factor(rng2)], [M.factor("B", "step", L=25 * PC)]) \
                if (c["scr"] is None or c["scr"]["mode"] != "switch") else c["scr"]
            c["C"], c["F"], c["s"], c["X"], c["chg"], c["W"] = "Q", "simple", 1, "rules", None, [0.0, 0.0]; repair(c); new.append(c)
        pop = new
    ok = best[0] >= -math.log(1.02)
    M.check(f"K1_planted_{f}", ok, f"hidden {M.lagrangian(hidden)['screen']}; target {tgt}; recovered within {100 * (math.exp(-best[0]) - 1):.2f} % "
            f"after {gen + 1} generations: {M.lagrangian(best[1])['screen']}")
    return dict(hidden=hidden, target=tgt, best=best[1], dev=-best[0], gens=gen + 1)
CUR['origin'] = 'K1'
RES["K1"] = {f: k1(f) for f in M.FOOT}
RES["controls"] = M.CHECKS
if K1ONLY: dump(os.path.join(HERE, f"mut1_{SFX}.json"), RES); sys.exit(0)

# ======================================================================== seeds
LV = M.AS["LVAL"]
SEEDS = [M.FORM_B, K0M["ASG1 tie: Lstep k70"], K0M["ASG1 tie: two-length k20 / 25 pc at g* 1e-10"],
         M.member(scr=M.single(M.factor("Tf", "pow", Ts=10 ** (-203 / 8), m=0.7))),                       # TSS1 template (Ts n 0.7)
         M.member(C="K", E="newton", W=None, scr=M.single(M.factor("Tf", "pow", Ts=10 ** (-203 / 8), m=0.7))),
         M.member(scr=M.single(M.factor("B", "gk", L=6.978e3 * AU))),                                       # RGT2's Gaussian filter, as a body-keyed kernel
         M.member(scr=M.switch(1e-10, [M.factor("B", "gk", L=6.978e3 * AU)], [M.factor("B", "step", L=25 * PC)])),
         M.member(scr=M.single(M.factor("Tf", "cbox", Ts=3.162e-26, x0=0.5))),                              # MASTER_SCREEN's band, upper edge
         M.member(X="comp", scr=M.single(M.factor("B", "step", L=25 * PC)), chg=dict(family="BS", rc0=0.05, rs=0.2, rc=3.0, A=1.0)),
         M.member(X="env", scr=M.single(M.factor("B", "step", L=25 * PC)), chg=norm_chg(dict(family="GA", w=0.2, rs=0.6, rc=3.0, A=1.0), "env"))]

# ======================================================================== the evolutionary runs
def tournament(rng, pop, sc, k=3):
    idx = rng.integers(len(pop), size=k); return pop[max(idx, key=lambda i: sc[i])]
STATE = json.load(open(CK)) if os.path.exists(CK) else {}
def ga(f, run, deadline):
    key = f"{f}|run{run}"
    if key in STATE and STATE[key].get("done"): return STATE[key]
    rng = np.random.default_rng([20261209, run, 0 if f == "canonical" else 1])
    pop = [copy.deepcopy(s) for s in SEEDS] + [rand_member(rng) for _ in range(BUDGET["pop"] - len(SEEDS))]
    hist = []; best_seen = None
    for gen in range(BUDGET["gens"]):
        if STOP["flag"]: return None
        sc = [tuple(ev(g, f)["score"]) for g in pop]
        order = sorted(range(len(pop)), key=lambda i: sc[i], reverse=True)
        b = ev(pop[order[0]], f)
        if best_seen is None or tuple(b["score"]) > tuple(ev(best_seen, f)["score"]): best_seen = copy.deepcopy(pop[order[0]])
        hist.append(dict(gen=gen, best=b.get("tally"), best_score=b["score"], distinct=len(MEMO), wall=time.time() - T0))
        if gen % 5 == 0 or gen == BUDGET["gens"] - 1:
            P(f"  [{f} run {run}] gen {gen}: best {b.get('tally')} score {[round(x, 3) for x in b['score']]}; distinct members {len(MEMO):,}; "
              f"wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.2f} GB")
        if time.time() > deadline: P(f"  [{f} run {run}] wall line reached at gen {gen}"); break
        new = [copy.deepcopy(pop[i]) for i in order[:BUDGET["elite"]]]
        while len(new) < BUDGET["pop"]:
            a = tournament(rng, pop, sc)
            c = crossover(rng, a, tournament(rng, pop, sc)) if rng.random() < 0.3 else copy.deepcopy(a)
            c = mutate(rng, c)
            if rng.random() < 0.3: c = mutate(rng, c)
            new.append(c)
        pop = new
    STATE[key] = dict(done=True, best=best_seen, hist=hist); dump(CK, STATE)
    return STATE[key]

def null_population(f, n, seed):
    rng = np.random.default_rng([424242, seed, 0 if f == "canonical" else 1]); out = {}
    while len(out) < n:
        if STOP["flag"]: break
        g = rand_member(rng); k = M.canon(g)
        if k in out: continue
        out[k] = ev(g, f)
    return out

def tkey(r): return tuple(r["tally"]) if r["stage"] == "card" else None
FB = {f: M.canon(M.FORM_B) for f in M.FOOT}
RES["footings"] = {}
for f in M.FOOT:
    P(f"\n================ [{f}] a0 {M.A0[f]:.4e}")
    deadline = time.time() + BUDGET["wall_h_per_footing"] * 3600
    m0 = {k for k in MEMO if k[1] == f and k[2] is None}
    runs = []
    for run in range(1, BUDGET["runs"] + 1):
        CUR['origin'] = f'GA run {run}'; st = ga(f, run, deadline)
        if st is None: dump(CK, STATE); P("SIGTERM: checkpoint written"); sys.exit(143)
        runs.append(st)
        if time.time() > deadline: P(f"  [{f}] wall line: {run} of {BUDGET['runs']} runs done"); break
    evolved = {k[0]: v for k, v in MEMO.items() if k[1] == f and k[2] is None}
    n_ev = len(evolved)
    P(f"  distinct members evaluated by the evolutionary runs: {n_ev:,}")
    CUR['origin'] = 'null'; null = null_population(f, n_ev, 1)
    P(f"  mutated-null members: {len(null):,}")
    def summary(pop, label):
        funnel = dict(total=len(pop), stop_i=0, stop_ii=0, stop_iii=0, stop_iv=0, card=0)
        hist = {}; best = None; best_tol = {}; ever = set(); prov = 0
        for k, r in pop.items():
            st = r["stage"]; funnel["card" if st == "card" else f"stop_{st}"] += 1
            if st != "card": continue
            t = tuple(r["tally"]); hist[str(t)] = hist.get(str(t), 0) + 1
            for gg, w in r["row"].items():
                if w == "PASSES": ever.add(gg)
            if best is None or tuple(r["score"]) > tuple(pop[best]["score"]): best = k
            for tol, tt in r["ladder"].items():
                if tol not in best_tol or (tt[0], -tt[1], -tt[3]) > tuple(best_tol[tol]["key"]): best_tol[tol] = dict(key=(tt[0], -tt[1], -tt[3]), tally=tt, member=k)
        return dict(label=label, funnel=funnel, hist=hist, best=best, best_tol=best_tol, never=[g for g in M.ROWS if g not in ever])
    SE, SN = summary(evolved, "evolved"), summary(null, "null")
    beats = [(k, r) for k, r in evolved.items() if r["stage"] == "card" and r["tally"][0] >= 11 and r["tally"][1] <= 5 and r["tally"][3] == 0]
    ties = [(k, r) for k, r in evolved.items() if r["stage"] == "card" and tuple(r["tally"]) == (10, 5, 2, 0) and k != FB[f]]
    full = [k for k, r in evolved.items() if r["stage"] == "card" and tuple(r["tally"]) == (17, 0, 0, 0)]
    grad = [k for k, r in evolved.items() if r["stage"] == "card" and tuple(r["tally"]) == (15, 0, 2, 0)]
    P(f"  beating members by origin: { {o: sum(1 for k, _ in beats if ORIGIN.get((k, f, None)) == o) for o in set(ORIGIN.values())} }")
    word = "BEATS FORM B" if beats else ("TIES" if ties else "NO MEMBER BEATS FORM B")
    if beats and any(r["carried"] for _, r in beats): word += " (carried)"
    surplus = {}
    for t in set(SE["hist"]) | set(SN["hist"]):
        tt = eval(t)
        if (tt[0], -tt[1], -tt[3]) >= (10, -5, 0): surplus[t] = SE["hist"].get(t, 0) - SN["hist"].get(t, 0)
    bk = SE["best"]; br = evolved[bk]; bg = json.loads(bk)
    P(f"  funnel (evolved): {SE['funnel']}")
    P(f"  funnel (null):    {SN['funnel']}")
    P(f"  tally histogram (evolved, top): {sorted(SE['hist'].items(), key=lambda kv: eval(kv[0]), reverse=True)[:8]}")
    P(f"  tally histogram (null, top):    {sorted(SN['hist'].items(), key=lambda kv: eval(kv[0]), reverse=True)[:8]}")
    P(f"  surplus evolved - null at tallies >= form B's: {surplus}")
    P(f"  rows that pass for no evolved member: {SE['never']}")
    P(f"  best member: tally {br['tally']}, N_fit extra {br['nfit']}, carried {br['carried']}")
    for kk, vv in M.lagrangian(bg).items(): P(f"    {kk}: {vv}")
    P(f"    card: {br['row']}")
    P(f"    distances: { {k: (round(v, 4) if v is not None else None) for k, v in br['dist'].items()} }")
    P(f"    ladder: {br['ladder']}")
    for tol, d in SE["best_tol"].items():
        P(f"  best at {tol} (diagnostic only): {d['tally']}  {M.lagrangian(json.loads(d['member']))['screen']} | X {json.loads(d['member'])['X']}")
    P(f"  WORD [{f}]: {word}  (beating members {len(beats)}, tying members other than form B {len(ties)}); "
      f"PASSES EVERY GATE: {'YES' if full else 'NO'}; PASSES EVERY GRADABLE GATE: {'YES' if grad else 'NO'}")
    RES["footings"][f] = dict(word=word, n_beats=len(beats), n_ties=len(ties), full17=len(full), gradable15=len(grad),
                              evolved=SE, null=SN, surplus=surplus, best=dict(member=bg, result=br, lagrangian=M.lagrangian(bg)),
                              beats=[dict(member=json.loads(k), result=r) for k, r in beats[:50]],
                              ties_examples=[dict(member=json.loads(k), result=r) for k, r in ties[:30]],
                              best_tol={t: dict(tally=d["tally"], member=json.loads(d["member"]), result=evolved[d["member"]]) for t, d in SE["best_tol"].items()},
                              runs=[dict(hist=r["hist"]) for r in runs])
    if MUT:
        rb = ev(bg, f, a0m=10 * M.A0[f])
        M.check(f"K_MUTATE_best_{f}", rb["stage"] != "card" or tuple(rb.get("tally", ())) != tuple(br["tally"]) or rb["row"] != br["row"],
                f"best member with a0 x 10: {rb['stage']} {rb.get('tally')} ({rb['why']})")
    dump(CK, STATE)
RES["controls"] = M.CHECKS
RES["failed_controls"] = [k for k, v in M.CHECKS.items() if not v["ok"]]
RES["wall_s"] = time.time() - T0; RES["peak_rss_gb"] = peak_gb(); RES["distinct_total"] = len(MEMO)
P(f"\nfailed controls: {RES['failed_controls']}; wall {RES['wall_s']:.0f} s; peak RSS {RES['peak_rss_gb']:.2f} GB")
dump(os.path.join(HERE, f"mut1_{SFX}.json"), RES)
open(os.path.join(HERE, f"mut1_{SFX}.out"), "w").write("\n".join(M.LOG) + "\n")
if os.path.exists(CK) and not RES["failed_controls"]: os.remove(CK)
sys.exit(1 if RES["failed_controls"] else 0)
