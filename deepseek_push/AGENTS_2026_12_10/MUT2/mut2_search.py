#!/usr/bin/env python3
"""MUT2 search: the genetic program over the symbolic Lagrangian, the null population,
the Pareto front and the words.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.

usage: python3 -u mut2_search.py [--smoke] [--mutate] [--gens N] [--pop N] [--runs N] [--workers N]
"""
import os, sys, json, math, time, copy, signal, resource, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
import mut2_screen as SC
import mut2_charge as CH
import mut1_core as M1

SMOKE = "--smoke" in sys.argv
MUT = "--mutate" in sys.argv
SFX = "MUTATE" if MUT else ("smoke" if SMOKE else "main")
def arg(name, default):
    if name in sys.argv:
        return type(default)(sys.argv[sys.argv.index(name) + 1])
    return default
BUDGET = dict(runs=arg("--runs", 3), pop=arg("--pop", 100), gens=arg("--gens", 30), elite=8)
WORKERS = arg("--workers", 10)
NULL_CAP = arg("--null", 2000)
if SMOKE:
    BUDGET = dict(runs=1, pop=12, gens=3, elite=2); WORKERS = min(WORKERS, 4)
P = M1.P
T0 = time.time()
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
def dump(path, obj):
    tmp = path + ".tmp"
    json.dump(obj, open(tmp, "w"), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
    os.replace(tmp, path)
CK = os.path.join(HERE, f"mut2_{SFX}_ckpt.json")
RES = dict(lane="MUT2", mode=SFX, budget=BUDGET, workers=WORKERS,
           note="kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word; no network")
P(f"MUT2 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word; no network")
P(f"budget {BUDGET}; workers {WORKERS}")

# ======================================================================== genome generators
PC, AU, LMAX = M.PC, M.AU, M.LMAX
GAMMAS = [-1 / 3, -1 / 6, 0.0, 1 / 6, 1 / 3, 1 / 2]
ALPHAS = [1e-7, 1e-6, 1e-5]
GSTARS = M1.GSTARS
def logu(rng, lo, hi): return float(math.exp(rng.uniform(math.log(lo), math.log(hi))))
def choice(rng, xs, p=None): return str(rng.choice(xs, p=p))

def rand_1d(rng):
    key = choice(rng, ["B", "Tf", "T2", "Qc", "Qe", "Gf"], p=[0.30, 0.15, 0.10, 0.20, 0.15, 0.10])
    shape = choice(rng, SC.SHAPES1, p=[0.14, 0.10, 0.12, 0.08, 0.06, 0.05, 0.05, 0.05, 0.08, 0.08, 0.05, 0.06, 0.04, 0.04])
    f = dict(key=key, shape=shape)
    if key == "B":
        f["L"] = logu(rng, 0.1e3 * AU, LMAX); f["gamma"] = float(rng.choice(GAMMAS))
    elif key == "Tf":
        f["Ts"] = logu(rng, 1e-35, 1e-21)
    elif key == "T2":
        f["u0"] = float(rng.uniform(-34, -22))
    elif key in ("Qc", "Qe"):
        f["qs"] = logu(rng, 1e-4, 1e2)
    elif key == "Gf":
        f["gs"] = logu(rng, 1e-12, 1e-9); f["shape"] = "step"
    for k in SC.SPARS[shape]:
        if shape in ("exp", "rexp", "rpow"):
            f["vs"] = logu(rng, 1e-4, 1e2) if key in ("Qc", "Qe") else logu(rng, 1e-30, 1e-20)
            f["n"] = float(rng.uniform(0.5, 6))
        elif shape == "band":
            if key in ("Qc", "Qe"):
                a = float(rng.uniform(-4, 1)); f["v1"] = 10 ** a; f["v2"] = 10 ** (a + rng.uniform(0.2, 2.5))
            else:
                a = float(rng.uniform(-33, -25)); f["v1"] = 10 ** a; f["v2"] = 10 ** (a + rng.uniform(0.5, 3))
            f["n1"] = float(rng.uniform(1, 10)); f["n2"] = float(rng.uniform(1, 10))
        elif shape == "notch":
            f["vn"] = float(rng.uniform(-33, -25)) if key in ("Tf", "T2") else float(rng.uniform(-3, 0))
            f["wn"] = float(rng.uniform(0.1, 1.2))
        elif shape == "notchedge":
            f["vn"] = float(rng.uniform(-33, -25)); f["wn"] = float(rng.uniform(0.1, 1.0)); f["vc"] = float(rng.uniform(-32, -24)); f["n"] = float(rng.uniform(1, 10))
        else:
            f[k] = logu(rng, *{"m": (0.2, 12), "m1": (0.2, 12), "m2": (0.2, 12), "w": (0.05, 6), "b": (1, 1e3), "x0": (1e-3, 0.9)}[k])
    return f

PYSR2 = None
_p = os.path.join(HERE, "pysr_proposals.json")
if os.path.exists(_p):
    _y = json.load(open(_p))
    _pr = (_y.get("proposals") or {}).get("pysr2d")
    if _pr and _pr.get("n_const", 99) <= 4 and ("u" in _pr.get("expr", "") or "v" in _pr.get("expr", "")):
        PYSR2 = _pr["expr"]
_PYFAMS = [f for f in SC.FAMS2 if f != "pysr2d"] + (["pysr2d"] if PYSR2 else [])
_PYP = ([0.20, 0.16, 0.18, 0.11, 0.09, 0.09, 0.07] + ([0.10] if PYSR2 else []))
_PYP = [x / sum(_PYP) for x in _PYP]

def rand_2d(rng):
    fam = choice(rng, _PYFAMS, p=_PYP)
    if fam == "pysr2d":
        return M.fac2("pysr2d", "qcos", expr=PYSR2)
    vkey = "qcos" if rng.random() < 0.7 else "qext"
    p = {}
    if fam == "prod":
        p["u1"] = float(rng.uniform(-34, -22)); p["n1"] = float(rng.uniform(1, 10))
        p["v1"] = float(rng.uniform(-4, 0)); p["n2"] = float(rng.uniform(1, 10))
    elif fam == "tiltband":
        p["b"] = float(rng.uniform(-2, 2)); p["w1"] = float(rng.uniform(-36, -24))
        p["w2"] = p["w1"] + float(rng.uniform(0.5, 6)); p["n"] = float(rng.uniform(1, 10))
    elif fam == "qnotch":
        p["un"] = float(rng.uniform(-34, -24)); p["vn"] = float(rng.uniform(-4, 0))
        p["wu"] = float(rng.uniform(0.1, 2)); p["wv"] = float(rng.uniform(0.1, 1.5))
    elif fam == "qedge":
        p["u0"] = float(rng.uniform(-34, -24)); p["b"] = float(rng.uniform(-2, 2)); p["n"] = float(rng.uniform(1, 10))
    elif fam == "ridge2d":
        p["u0"] = float(rng.uniform(-34, -24)); p["v0"] = float(rng.uniform(-4, 0))
        p["wu"] = float(rng.uniform(0.1, 2)); p["wv"] = float(rng.uniform(0.1, 1.5))
    elif fam == "qband":
        a = float(rng.uniform(-4, 0)); p["v1"] = 10 ** a; p["v2"] = 10 ** (a + rng.uniform(0.2, 2))
        p["n1"] = float(rng.uniform(1, 10)); p["n2"] = float(rng.uniform(1, 10))
    elif fam == "uband":
        a = float(rng.uniform(-34, -26)); p["u1"] = 10 ** a; p["u2"] = 10 ** (a + rng.uniform(0.5, 3))
        p["n1"] = float(rng.uniform(1, 10)); p["n2"] = float(rng.uniform(1, 10))
    return M.fac2(fam, vkey, **p)

def rand_branch(rng):
    u = rng.random()
    if u < 0.62: return [rand_1d(rng)]
    if u < 0.82: return [rand_2d(rng)]
    return [rand_1d(rng), rand_2d(rng) if rng.random() < 0.5 else rand_1d(rng)]

def rand_screen(rng):
    u = rng.random()
    if u < 0.05: return None
    if u < 0.60: return M.single(*rand_branch(rng))
    return M.switch(float(rng.choice(GSTARS)), rand_branch(rng), rand_branch(rng) if rng.random() < 0.9 else [])

CSHAPES_EXT = []
for fam in ("PL", "GA", "BS"):
    for rs in (0.2, 0.6, 1.0, 1.5, 2.0, 2.5, 3.0):
        for rc in (1.5, 2.5, 3.0, 4.0):
            if fam == "PL":
                for p in (0.0, 1.0, 2.0):
                    CSHAPES_EXT.append(dict(family="PL", p=p, q=3, rs=rs, rc=rc))
            elif fam == "GA":
                for w in (0.2, 0.6):
                    CSHAPES_EXT.append(dict(family="GA", w=w, rs=rs, rc=rc))
            else:
                for rc0 in (0.05, 0.2):
                    CSHAPES_EXT.append(dict(family="BS", rc0=rc0, rs=rs, rc=rc))

def rand_charge(rng):
    sec = choice(rng, CH.SECTORS, p=[0.55, 0.08, 0.02, 0.05, 0.03, 0.02, 0.02, 0.15, 0.08])
    if sec in ("chameleon", "symmetron"):
        prof = choice(rng, ["none", "yukawa", "thinshell"], p=[0.15, 0.65, 0.20])
        ch = dict(sector=sec, profile=prof, beta=logu(rng, 0.05, 2.0), m=logu(rng, 0.05, 10.0),
                  rho_c=logu(rng, 1e-27, 1e-19), p_s=float(rng.choice([1 / 3, 0.5, 1.0, 2.0])),
                  M_S=logu(rng, 1e8, 1e15))
    else:
        prof = choice(rng, ["none", "comp", "env"], p=[0.55, 0.25, 0.20])
        ch = dict(sector=sec, profile=prof)
    if prof in ("comp", "env"):
        c = dict(CSHAPES_EXT[int(rng.integers(len(CSHAPES_EXT)))])
        c["A"] = logu(rng, 0.02, 3.0)
        ch.update(c)
    return ch

def rand_member(rng):
    C = choice(rng, ["Q", "K", "A", "D", "N", "NL", "X"], p=[0.62, 0.10, 0.06, 0.06, 0.06, 0.05, 0.05])
    F = choice(rng, ["simple", "standard", "exp", "deep", "flipped"], p=[0.80, 0.05, 0.05, 0.05, 0.05])
    E = choice(rng, M1.EXT[C]) if C in M1.EXT else "na"
    W = list(M1.WS[int(rng.integers(6))]) if C in ("Q", "A") else None
    s = 1 if rng.random() < 0.9 else -1
    X = choice(rng, ["rules", "none", "action", "hat", "wind", "sc5"], p=[0.75, 0.05, 0.05, 0.05, 0.05, 0.05])
    kin = dict(family="lawF") if rng.random() < 0.9 else dict(family="pysr", c1=logu(rng, 1e-4, 1e-1), c2=logu(rng, 1e-6, 1e-2))
    pot = dict(family="none") if rng.random() < 0.8 else (
        dict(family="quad", m2=logu(rng, 1e-3, 1e3)) if rng.random() < 0.5 else
        dict(family="quartic", m2=logu(rng, 1e-3, 1e3), lam=logu(rng, 1e-6, 1e-1)))
    return M.member(C, F, E, W, s, X, rand_screen(rng), None, kin, pot,
                    dict(conformal=logu(rng, 0.1, 3.0) if rng.random() < 0.2 else 1.0,
                         disformal=1e-6 if rng.random() < 0.05 else 0.0),
                    rand_charge(rng))

# ======================================================================== repair / mutation
def repair(g):
    if g["C"] in ("Q", "A"):
        if g.get("W") is None: g["W"] = [0.0, 0.0]
    else:
        g["W"] = None
    if g["C"] not in M1.EXT: g["E"] = "na"
    elif g["E"] not in M1.EXT[g["C"]]: g["E"] = M1.EXT[g["C"]][0]
    ch = g.get("charge") or dict(sector="one_modulus", profile="none")
    if ch.get("profile") in ("yukawa", "thinshell") and ch.get("sector") not in ("chameleon", "symmetron"):
        ch["sector"] = "chameleon"
    if ch.get("profile") in ("comp", "env"):
        if ch.get("sector") in ("chameleon", "symmetron", "second_scalar", "gauss_bonnet", "nonminimal", "nonlocal"):
            ch["profile"] = "none"
    if ch.get("sector") == "chameleon" and ch.get("profile") == "none" and "p_s" not in ch:
        ch.update(beta=1.0, m=1.0, rho_c=1e-21, p_s=1 / 3, M_S=1e12)
    g["charge"] = ch
    X = g["X"]
    prof = (g.get("charge") or {}).get("profile", "none")
    if prof in ("comp", "env"):
        c = dict(g.get("chg") or {})
        for k in ("family", "p", "q", "rs", "rc", "w", "rc0", "A"):
            if k in g["charge"]: c[k] = g["charge"][k]
        c.setdefault("family", "PL"); c.setdefault("p", 0.0); c.setdefault("q", 3)
        c.setdefault("rs", 0.6); c.setdefault("rc", 3.0); c.setdefault("A", 0.2)
        if prof == "env": c["rc"] = 3.0
        c["A"] = float(min(max(c.get("A", 0.2), 0.005), 6.0))
        g["chg"] = c
    else:
        g["chg"] = None
    s = g.get("scr")
    if s is not None:
        for br in ("hi", "lo"):
            for f in s.get(br, []):
                for k, (lo, hi) in {"L": (0.1e3 * AU, LMAX), "Ts": (1e-35, 1e-21), "gs": (1e-12, 1e-9),
                                    "m": (0.2, 12), "m1": (0.2, 12), "m2": (0.2, 12), "w": (0.05, 6),
                                    "b": (1, 1e3), "x0": (1e-3, 0.9), "u0": (-35, -20), "u1": (-35, -20),
                                    "u2": (-35, -18), "un": (-35, -20), "w1": (-36, -20), "w2": (-35, -18),
                                    "wu": (0.05, 3), "wv": (0.05, 3), "wn": (0.05, 3), "vn": (-35, 0),
                                    "vc": (-35, -18), "v0": (-4, 0), "v1": (1e-5, 10), "v2": (1e-4, 100),
                                    "qs": (1e-4, 1e2), "n": (0.2, 12), "n1": (0.2, 12), "n2": (0.2, 12)}.items():
                    if k in f and isinstance(f[k], float):
                        f[k] = float(min(max(f[k], lo), hi))
                if f.get("shape") in ("band",) and "v1" in f and "v2" in f and f["v2"] <= f["v1"] * 1.05:
                    f["v2"] = f["v1"] * 10.0
                if f.get("key") == "2D" and f.get("fam") == "qband" and f["p"].get("v2", 1) <= f["p"].get("v1", 0) * 1.05:
                    f["p"]["v2"] = f["p"].get("v1", 1e-3) * 10.0
        if s["mode"] == "single":
            s["lo"] = []; s["gstar"] = 0.0
        if s["mode"] == "single" and not s["hi"]:
            g["scr"] = None
    if M.n_fit(g) > 8:
        g["charge"] = dict(sector="one_modulus", profile="none")
        if g.get("scr") is not None and s["mode"] == "switch":
            g["scr"] = M.single(*s["hi"])
    return g

def pert(rng, f):
    for k in list(f):
        if isinstance(f[k], str) or not isinstance(f[k], float):
            continue
        if k in ("L", "Ts", "gs", "qs", "beta", "m", "rho_c", "M_S"):
            f[k] *= 10 ** rng.normal(0, 0.3)
        elif k in ("m", "m1", "m2", "w", "wu", "wv", "wn", "n", "n1", "n2"):
            f[k] *= 10 ** rng.normal(0, 0.15)
        elif k in ("u0", "u1", "u2", "un", "w1", "w2", "vn", "vc", "v0"):
            f[k] += rng.normal(0, 0.4)
        elif k in ("v1", "v2"):
            f[k] *= 10 ** rng.normal(0, 0.2)
        elif k in ("b",):
            f[k] += rng.normal(0, 0.3)

def mutate(rng, g):
    g = copy.deepcopy(g)
    op = choice(rng, ["point", "const", "insert", "delete"], p=[0.3, 0.4, 0.15, 0.15])
    fs = SC.all_factors(g.get("scr"))
    if op == "const":
        u = rng.random()
        if fs and u < 0.55:
            for f in (fs if rng.random() < 0.3 else [fs[int(rng.integers(len(fs)))]]):
                if f["key"] == "2D": pert(rng, f["p"])
                else: pert(rng, f)
        elif g.get("charge", {}).get("sector") in ("chameleon", "symmetron") and u < 0.8:
            ch = g["charge"]; pert(rng, ch)
        elif g.get("chg") is not None:
            g["chg"]["A"] = float(min(max(g["chg"]["A"] * 10 ** rng.normal(0, 0.3), 0.005), 6.0))
        elif g.get("scr") is not None and g["scr"]["mode"] == "switch":
            g["scr"]["gstar"] = float(rng.choice(GSTARS))
    elif op == "point":
        ax = choice(rng, ["C", "F", "E", "W", "s", "X", "key", "shape", "gamma", "gstar", "fam", "vkey", "sector", "profile", "kin", "pot"])
        if ax == "C": g["C"] = choice(rng, ["Q", "K", "A", "D", "N", "NL", "X"])
        elif ax == "F": g["F"] = choice(rng, M1.FS)
        elif ax == "E" and g["C"] in M1.EXT: g["E"] = choice(rng, M1.EXT[g["C"]])
        elif ax == "W" and g["C"] in ("Q", "A"): g["W"] = list(M1.WS[int(rng.integers(6))])
        elif ax == "s": g["s"] = -g["s"]
        elif ax == "X":
            g["X"] = choice(rng, ["rules", "none", "action", "hat", "wind", "sc5"])
            g["chg"] = rand_charge(rng) if g["X"] in ("comp", "env") else None
            if g["X"] in ("comp", "env"):
                g["chg"].update(dict(CSHAPES_EXT[int(rng.integers(len(CSHAPES_EXT)))]))
                g["chg"]["A"] = logu(rng, 0.02, 3.0)
        elif ax == "kin":
            g["kin"] = dict(family="lawF") if rng.random() < 0.6 else dict(family="pysr", c1=logu(rng, 1e-4, 1e-1), c2=logu(rng, 1e-6, 1e-2))
        elif ax == "pot":
            g["pot"] = dict(family="none") if rng.random() < 0.5 else (dict(family="quad", m2=logu(rng, 1e-3, 1e3)) if rng.random() < 0.5 else dict(family="quartic", m2=logu(rng, 1e-3, 1e3), lam=logu(rng, 1e-6, 1e-1)))
        elif ax == "sector": g["charge"]["sector"] = choice(rng, CH.SECTORS)
        elif ax == "profile": g["charge"]["profile"] = choice(rng, CH.PROFILES)
        elif ax in ("key", "shape", "gamma", "fam", "vkey") and fs:
            f = fs[int(rng.integers(len(fs)))]
            if ax == "key":
                nf = rand_1d(rng) if f["key"] != "2D" else rand_2d(rng)
                f.clear(); f.update(nf)
            elif ax == "shape" and f["key"] != "2D":
                f["shape"] = choice(rng, SC.SHAPES1)
                for k in SC.SPARS[f["shape"]]:
                    if k not in f: f[k] = logu(rng, 0.2, 6)
            elif ax == "gamma" and f["key"] == "B": f["gamma"] = float(rng.choice(GAMMAS))
            elif ax == "fam" and f["key"] == "2D":
                nf = rand_2d(rng); f["fam"] = nf["fam"]; f["p"] = nf["p"]
            elif ax == "vkey" and f["key"] == "2D": f["vkey"] = "qcos" if f["vkey"] != "qcos" else "qext"
        elif ax == "gstar" and g.get("scr") and g["scr"]["mode"] == "switch": g["scr"]["gstar"] = float(rng.choice(GSTARS))
    elif op == "insert":
        u = rng.random()
        if g.get("scr") is None:
            g["scr"] = M.single(rand_1d(rng) if u < 0.6 else rand_2d(rng))
        elif u < 0.35 and g["scr"]["mode"] == "single":
            g["scr"] = M.switch(float(rng.choice(GSTARS)), g["scr"]["hi"],
                                copy.deepcopy(g["scr"]["hi"]) if rng.random() < 0.5 else rand_branch(rng))
        elif u < 0.75:
            br = g["scr"]["hi"] if (g["scr"]["mode"] == "single" or rng.random() < 0.5) else g["scr"]["lo"]
            if len(br) < 2:
                br.append(rand_2d(rng) if rng.random() < 0.5 else rand_1d(rng))
        else:
            g["charge"] = rand_charge(rng)
    else:
        u = rng.random()
        if g.get("scr") and g["scr"]["mode"] == "switch" and u < 0.3:
            g["scr"] = M.single(*g["scr"]["hi"]) if g["scr"]["hi"] else None
        elif g.get("scr") and u < 0.7:
            br = g["scr"]["hi"] if (g["scr"]["mode"] == "single" or rng.random() < 0.5) else g["scr"]["lo"]
            if br: br.pop(int(rng.integers(len(br))))
        elif g.get("charge"):
            g["charge"] = dict(sector="one_modulus", profile="none")
    return repair(g)

def crossover(rng, a, b):
    c = copy.deepcopy(a); b = copy.deepcopy(b)
    if rng.random() < 0.5:
        for k in ("C", "F", "E", "W", "s", "kin", "pot", "matter"):
            c[k] = copy.deepcopy(b[k])
    if rng.random() < 0.4: c["X"], c["chg"] = b["X"], copy.deepcopy(b["chg"])
    if rng.random() < 0.4: c["charge"] = copy.deepcopy(b["charge"])
    sa, sb = c.get("scr"), b.get("scr")
    if rng.random() < 0.5 and sb is not None:
        if sa is None or rng.random() < 0.3: c["scr"] = copy.deepcopy(sb)
        elif sa["mode"] == "switch" and sb["mode"] == "switch" and rng.random() < 0.5:
            sa["lo"] = copy.deepcopy(sb["lo"]); sa["gstar"] = sb["gstar"]
        else:
            sa["hi"] = copy.deepcopy(sb["hi"])
    return repair(c)

# ======================================================================== seeds
def seeds():
    S = [M.FORM_B, M.MUT1_WIN]
    LV = M1.AS["LVAL"]
    S.append(M.member(scr=M.single(M.factor("B", "step", L=LV["k70"]))))
    S.append(M.member(scr=M.switch(1e-10, [M.factor("B", "step", L=LV["k20"])], [M.factor("B", "step", L=25 * PC)])))
    S.append(M.member(scr=M.single(M.factor("B", "erf", L=11.74e3 * AU, w=1.23, gamma=0.0))))
    S.append(M.member(scr=M.switch(1e-10, [M.factor("B", "erf", L=11.74e3 * AU, w=1.23, gamma=0.0)], [M.factor("B", "step", L=25 * PC)])))
    S.append(M.member(scr=M.single(M.factor("Tf", "pow", Ts=10 ** (-203 / 8), m=0.7))))       # TSS1
    S.append(M.member(scr=M.single(M.factor("B", "gk", L=6.978e3 * AU))))                       # RGT2
    S.append(M.member(scr=M.switch(1e-10, [M.factor("B", "gk", L=6.978e3 * AU)], [M.factor("B", "step", L=25 * PC)])))
    S.append(M.member(scr=M.single(M.factor("Tf", "cbox", Ts=3.162e-26, x0=0.5))))              # MS band
    S.append(M.member(scr=M.single(M.fac2("qnotch", "qcos", un=-33.45, vn=-2.65, wu=0.4, wv=0.2))))  # TWOKEY
    S.append(M.member(scr=M.single(M.fac2("prod", "qcos", u1=-31.5, n1=8, v1=-1.5, n2=1.5))))
    S.append(M.member(scr=M.single(M.fac2("qedge", "qcos", u0=-26.0, b=0.5, n=4))))
    S.append(M.member(scr=M.single(M.fac2("qband", "qcos", v1=10 ** -2.4, v2=1.0, n1=8, n2=8))))
    S.append(M.member(scr=M.single(M.factor("Qc", "band", v1=10 ** -2.4, v2=1.0, n1=8, n2=8))))
    S.append(M.member(scr=M.single(M.factor("Qc", "pow", m=2.0, qs=1e-2))))
    S.append(M.member(scr=M.single(M.factor("B", "cedge", L=1.0e4 * AU, m=4.0, gamma=-1 / 3))))
    S.append(M.member(scr=M.switch(1e-10, [M.factor("B", "erf", L=1.18e4 * AU, w=1.0, gamma=0.0)], [M.factor("B", "step", L=25 * PC)])))
    S.append(M.member(X="comp", scr=M.single(M.factor("B", "step", L=25 * PC)), chg=dict(family="BS", rc0=0.05, rs=0.2, rc=3.0, A=1.0),
                      charge=dict(sector="one_modulus", profile="comp", family="BS", rc0=0.05, rs=0.2, rc=3.0, A=1.0)))
    S.append(M.member(X="env", scr=M.single(M.factor("B", "step", L=25 * PC)), chg=dict(family="PL", p=0.0, q=3, rs=2.5, rc=3.0, A=1.0),
                      charge=dict(sector="one_modulus", profile="env", family="PL", p=0.0, q=3, rs=2.5, rc=3.0, A=1.0)))
    for beta in (0.5, 1.0, 1.5):
        for m in (0.3, 1.0, 3.0):
            S.append(M.member(scr=M.single(M.factor("B", "step", L=25 * PC)),
                              charge=dict(sector="chameleon", profile="yukawa", beta=beta, m=m, rho_c=1e-21, p_s=1 / 3)))
    if PYSR2:
        S.append(M.member(scr=M.single(M.fac2("pysr2d", "qcos", expr=PYSR2))))
    return [repair(copy.deepcopy(s)) for s in S]

SEEDS = seeds()

# ======================================================================== parallel evaluation
MEMO = {}
def summarise(g, r):
    out = dict(stage=r["stage"], why=r.get("why", ""), score=list(M.score(r)),
               dist={k: (None if v is None else float(v)) for k, v in r["dist"].items()},
               carried=r.get("carried", []), nfit=M.n_fit(g))
    if r["stage"] == "card":
        out.update(tally=list(r["tally"]), row=r["row"], ladder={k: list(v) for k, v in r["ladder"].items()})
    num = {}
    for k in ("law_dev", "G1_park", "pal4_maxS", "pal4_minS", "ppn", "lengths_pc", "G10a_rows", "cT", "thin_shell"):
        if k in r["num"]: num[k] = r["num"][k]
    if "G2" in r["num"]:
        num["G2"] = {k: r["num"]["G2"].get(k) for k in ("chi2", "zmax", "S4", "EXT", "carrier_row")}
    if "G10c" in r["num"]:
        num["G10c"] = {lev: {k: r["num"]["G10c"][lev].get(k) for k in ("hud_med", "rms", "n_words", "z105", "S_hud_med", "S_sp_med", "words")}
                       for lev in ("L1", "L2", "P", "L1_noThost", "L2_noThost")}
    if "G10a" in r["num"]: num["G10a"] = r["num"]["G10a"]
    if "charge" in r["num"]:
        cc = r["num"]["charge"]
        num["charge"] = dict(Z=cc.get("Z"), Zmid=cc.get("Zmid"), g11_B1=cc.get("g11_B1"),
                             g11_B2_pass=cc.get("g11_B2_pass"), bmax=cc.get("bmax"),
                             beta2=cc.get("beta2"), m=cc.get("m"), eps_gal=cc.get("eps_gal"), eps_cl=cc.get("eps_cl"))
    out["num"] = num
    return out

def _work(args):
    cs, foot = args
    g = json.loads(cs)
    try:
        r = M.evaluate(g, foot)
    except Exception as e:
        import traceback
        r = dict(stage="i", why=f"evaluation error {e!r}"[:300], dist={"law": 1e9}, num={})
    return cs, foot, summarise(g, r)

def ensure_loaded():
    """Pre-load the committed harnesses in the parent so fork shares them."""
    M1.harness("bins"); M1.harness("arm"); M1.harness("g10c")
    try:
        M1._mods()
    except Exception as e:
        P(f"  charge stacks not loaded: {e!r}")

# ======================================================================== the runs
def tournament(rng, pop, sc, k=3):
    idx = rng.integers(len(pop), size=k)
    return pop[max(idx, key=lambda i: sc[i])]

STATE = json.load(open(CK)) if os.path.exists(CK) else {}

def ga(f, run, deadline, pool):
    key = f"{f}|run{run}"
    if key in STATE and STATE[key].get("done"):
        return STATE[key]
    rng = np.random.default_rng([20261210, run, 0 if f == "canonical" else 1])
    pop = [copy.deepcopy(s) for s in SEEDS] + [rand_member(rng) for _ in range(max(0, BUDGET["pop"] - len(SEEDS)))]
    pop = [repair(p) for p in pop]
    hist = []; best_seen = None
    for gen in range(BUDGET["gens"]):
        if STOP["flag"]:
            dump(CK, STATE); P("SIGTERM: checkpoint written"); return None
        need = []
        for g in pop:
            cs = M.canon(g)
            if (cs, f) not in MEMO and cs not in need:
                need.append(cs)
        if need:
            for cs, foot, sm in pool.map(_work, [(cs, f) for cs in need], chunksize=1):
                MEMO[(cs, foot)] = sm
        sc = [tuple(MEMO[(M.canon(g), f)]["score"]) for g in pop]
        order = sorted(range(len(pop)), key=lambda i: sc[i], reverse=True)
        b = MEMO[(M.canon(pop[order[0]]), f)]
        if best_seen is None or tuple(b["score"]) > tuple(MEMO[(M.canon(best_seen), f)]["score"]):
            best_seen = copy.deepcopy(pop[order[0]])
        hist.append(dict(gen=gen, best=b.get("tally"), best_score=b["score"], distinct=len(MEMO), wall=time.time() - T0))
        if gen % 5 == 0 or gen == BUDGET["gens"] - 1:
            P(f"  [{f} run {run}] gen {gen}: best {b.get('tally')} score {[round(x, 3) for x in b['score']]}; "
              f"distinct {len(MEMO):,}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.2f} GB")
        if time.time() > deadline:
            P(f"  [{f} run {run}] wall line reached at gen {gen}"); break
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

def null_population(f, n, seed, pool):
    rng = np.random.default_rng([424243, seed, 0 if f == "canonical" else 1]); out = {}
    batch = []
    while len(out) + len(batch) < n:
        if STOP["flag"]: break
        g = rand_member(rng); cs = M.canon(g)
        if cs in out or cs in batch: continue
        batch.append(cs)
    for i in range(0, len(batch), 200):
        chunk = batch[i:i + 200]
        for cs, foot, sm in pool.map(_work, [(c, f) for c in chunk], chunksize=1):
            out[cs] = sm
    return out

def summary(pop, label):
    funnel = dict(total=len(pop), stop_i=0, stop_ii=0, stop_iii=0, stop_iv=0, card=0)
    hist = {}; best = None; best_tol = {}; ever = set()
    for k, r in pop.items():
        st = r["stage"]; funnel["card" if st == "card" else f"stop_{st}"] += 1
        if st != "card": continue
        t = tuple(r["tally"]); hist[str(t)] = hist.get(str(t), 0) + 1
        for gg, w in r["row"].items():
            if w == "PASSES": ever.add(gg)
        if best is None or tuple(r["score"]) > tuple(pop[best]["score"]): best = k
        for tol, tt in r["ladder"].items():
            if tol not in best_tol or (tt[0], -tt[1], -tt[3]) > tuple(best_tol[tol]["key"]):
                best_tol[tol] = dict(key=(tt[0], -tt[1], -tt[3]), tally=tt, member=k)
    return dict(label=label, funnel=funnel, hist=hist, best=best, best_tol=best_tol,
                never=[g for g in M.ROWS if g not in ever])

def no_go(pop):
    """Axis aggregation over every carded member the footing evaluated."""
    axis = {}
    def key_of(g, ax):
        if ax == "carrier": return g["C"]
        if ax == "kinetic": return g.get("kin", {}).get("family", "lawF")
        if ax == "potential": return g.get("pot", {}).get("family", "none")
        if ax == "charge": return g.get("charge", {}).get("sector", "one_modulus")
        if ax == "profile": return g.get("charge", {}).get("profile", "none")
        if ax == "key":
            ks = SC.keys_of(g.get("scr"))
            return "+".join(sorted(ks)) if ks else "none"
        if ax == "shape":
            return "+".join(sorted(f.get("shape", f.get("fam", "")) for f in SC.all_factors(g.get("scr")))) or "none"
        if ax == "mode": return (g.get("scr") or {}).get("mode", "none")
        if ax == "X": return g["X"]
        return "?"
    for ax in ("carrier", "kinetic", "potential", "charge", "profile", "key", "shape", "mode", "X"):
        d = {}
        for k, r in pop.items():
            if r["stage"] != "card": continue
            g = json.loads(k); v = key_of(g, ax)
            e = d.setdefault(v, dict(n=0, best=None, chi2=0.0))
            e["n"] += 1
            if e["best"] is None or tuple(r["score"]) > tuple(e["best"]):
                e["best"] = r["score"]; e["tally"] = r["tally"]; e["chi2"] = 0.0
        axis[ax] = {v: dict(n=e["n"], best=(e.get("tally")), score=e["best"]) for v, e in
                    sorted(d.items(), key=lambda kv: -kv[1]["n"])}
    structural = dict(
        G2_G6_G8=sum(1 for r in pop.values() if r["stage"] == "card" and all(r["row"][x] == "PASSES" for x in ("G2", "G6", "G8"))),
        G10c_L1_L2=sum(1 for r in pop.values() if r["stage"] == "card" and r["num"].get("G10c", {}).get("L1", {}).get("n_words") == 5 and r["num"].get("G10c", {}).get("L2", {}).get("n_words") == 5),
        G11_G13=sum(1 for r in pop.values() if r["stage"] == "card" and r["row"]["G11"] == "PASSES" and r["row"]["G13"] == "PASSES"),
        G10c_P_only=sum(1 for r in pop.values() if r["stage"] == "card" and r["num"].get("G10c", {}).get("P", {}).get("n_words") == 5 and r["num"].get("G10c", {}).get("L1", {}).get("n_words") < 5),
        carded=sum(1 for r in pop.values() if r["stage"] == "card"))
    return dict(axis=axis, structural=structural)

def pareto(pop):
    out = []
    for k, r in pop.items():
        if r["stage"] != "card": continue
        t = r["tally"]; pen = r["score"][4]
        out.append(dict(member=json.loads(k), tally=t, nfit=r["nfit"], chi2=None, score=r["score"], health=r["row"]["G8"]))
    out.sort(key=lambda x: (-x["tally"][0], x["tally"][1], x["nfit"], -x["score"][4]))
    front = []
    for x in out:
        dom = False
        for y in front:
            if (y["tally"][0] >= x["tally"][0] and y["tally"][1] <= x["tally"][1] and y["nfit"] <= x["nfit"]
                    and y["score"][4] >= x["score"][4] and (y["tally"][0] > x["tally"][0] or y["tally"][1] < x["tally"][1] or y["nfit"] < x["nfit"])):
                dom = True; break
        if not dom:
            front.append(x)
    return front[:60]

def main():
    ensure_loaded()
    P(f"harnesses loaded; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.2f} GB")
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    RES["footings"] = {}
    with ctx.Pool(processes=WORKERS) as pool:
        for f in M.FOOT:
            P(f"\n================ [{f}] a0 {M.A0[f]:.4e}")
            deadline = time.time() + 45 * 60
            m0 = sum(1 for k in MEMO if k[1] == f)
            runs = []
            for run in range(1, BUDGET["runs"] + 1):
                st = ga(f, run, deadline, pool)
                if st is None: return 143
                runs.append(dict(hist=st["hist"]))
                if time.time() > deadline:
                    P(f"  [{f}] wall line: {run} of {BUDGET['runs']} runs done"); break
            evolved = {k[0]: v for k, v in MEMO.items() if k[1] == f}
            n_ev = len(evolved) - m0
            P(f"  distinct members evaluated by the evolutionary runs: {n_ev:,}")
            null = null_population(f, max(50, min(n_ev, NULL_CAP)), 1, pool)
            P(f"  mutated-null members: {len(null):,}")
            SE, SN = summary(evolved, "evolved"), summary(null, "null")
            FB = M.canon(M.FORM_B)
            beats = [(k, r) for k, r in evolved.items() if r["stage"] == "card" and r["tally"][0] >= 11 and r["tally"][1] <= 5 and r["tally"][3] == 0]
            ties = [(k, r) for k, r in evolved.items() if r["stage"] == "card" and tuple(r["tally"]) == (10, 5, 2, 0) and k != FB]
            full = [k for k, r in evolved.items() if r["stage"] == "card" and tuple(r["tally"]) == (15, 0, 2, 0)]
            full17 = [k for k, r in evolved.items() if r["stage"] == "card" and tuple(r["tally"]) == (17, 0, 0, 0)]
            word = "BEATS FORM B" if beats else ("TIES" if ties else "NO MEMBER BEATS FORM B")
            if beats and any(r["carried"] for _, r in beats): word += " (carried)"
            surplus = {}
            for t in set(SE["hist"]) | set(SN["hist"]):
                tt = eval(t)
                if (tt[0], -tt[1], -tt[3]) >= (10, -5, 0):
                    surplus[t] = SE["hist"].get(t, 0) - SN["hist"].get(t, 0)
            bk = SE["best"]; br = evolved[bk]; bg = json.loads(bk)
            P(f"  funnel (evolved): {SE['funnel']}")
            P(f"  funnel (null):    {SN['funnel']}")
            P(f"  tally histogram (evolved, top): {sorted(SE['hist'].items(), key=lambda kv: eval(kv[0]), reverse=True)[:8]}")
            P(f"  tally histogram (null, top):    {sorted(SN['hist'].items(), key=lambda kv: eval(kv[0]), reverse=True)[:8]}")
            P(f"  surplus evolved - null at tallies >= form B's: {surplus}")
            P(f"  rows that pass for no evolved member: {SE['never']}")
            P(f"  best member: tally {br['tally']}, N_fit {br['nfit']}, carried {br['carried']}")
            for kk, vv in M.lagrangian(bg).items(): P(f"    {kk}: {vv}")
            P(f"    card: {br['row']}")
            P(f"    distances: { {k: (round(v, 4) if v is not None else None) for k, v in br['dist'].items()} }")
            P(f"    ladder: {br['ladder']}")
            for tol, d in SE["best_tol"].items():
                P(f"  best at {tol} (diagnostic only): {d['tally']}")
            P(f"  WORD [{f}]: {word}  (beating {len(beats)}, tying {len(ties)}); PASS: {'YES' if full else 'NO'}; "
              f"PASS 17: {'YES' if full17 else 'NO'}")
            RES["footings"][f] = dict(word=word, n_beats=len(beats), n_ties=len(ties), full15=len(full), full17=len(full17),
                                      evolved=SE, null=SN, surplus=surplus,
                                      best=dict(member=bg, result=br, lagrangian=M.lagrangian(bg)),
                                      beats=[dict(member=json.loads(k), result=r) for k, r in beats[:40]],
                                      ties_examples=[dict(member=json.loads(k), result=r) for k, r in ties[:20]],
                                      best_tol={t: dict(tally=d["tally"], member=json.loads(d["member"]), result=evolved[d["member"]]) for t, d in SE["best_tol"].items()},
                                      runs=runs)
            RES[f"pareto_{f}"] = pareto(evolved)
            RES[f"no_go_{f}"] = no_go(evolved)
            if MUT:
                rb = M.evaluate(bg, f, a0m=10 * M.A0[f])
                P(f"  K_MUTATE best [{f}]: a0 x 10 -> {rb['stage']} {rb.get('tally')} ({rb.get('why')})")
            dump(CK, STATE)
    RES["wall_s"] = time.time() - T0; RES["peak_rss_gb"] = peak_gb(); RES["distinct_total"] = len(MEMO)
    P(f"\nwall {RES['wall_s']:.0f} s; peak RSS {RES['peak_rss_gb']:.2f} GB; distinct {RES['distinct_total']:,}")
    dump(os.path.join(HERE, f"mut2_{SFX}.json"), RES)
    open(os.path.join(HERE, f"mut2_{SFX}.out"), "w").write("\n".join(M1.LOG) + "\n")
    return 0

if __name__ == "__main__":
    sys.exit(main())
