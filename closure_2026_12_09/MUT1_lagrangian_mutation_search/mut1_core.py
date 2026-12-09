"""MUT1 core: the genome, the ordered funnel and the gate card, every row from a grader already on the record.
FROZEN_CRITERIA.md (origin 749d24b8d7) is the spec; DEPARTURES.md lists every point the code fixes beyond it.
Graders reused read-only: ASG1 (exec'd slice of asg1.py: carriers, law test set, jet engine, gradient test, c_T,
JGS1 class words), CW1's Solver as TWR1 builds it (G1, G3), MASTER_SCREEN's ARA6 bins and TWR1 S4 / EXT pooled
fits (G2), RGT1's S-prime kernel via MASTER_SCREEN (Tf keys only), MASTER_CHARGE's cluster and KiDS harnesses
(G13a, G11a; loaded only when a charge-profile member reaches the card).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, time, hashlib, contextlib, io, importlib
import numpy as np
from scipy.special import erf as _erf

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FOOT = ("canonical", "alt")
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
LOG = []
def P(s=""): print(s, flush=True); LOG.append(str(s))
CHECKS = {}
def check(name, ok, msg):
    CHECKS[name] = dict(ok=bool(ok), msg=msg); P(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")
def sha(p): return hashlib.sha256(open(os.path.join(REPO, p), "rb").read()).hexdigest()

# ======================================================================== ASG1 slice (exec'd from committed source)
ASG1_PY = "closure_2026_12_09/ASG1_action_grammar_search/asg1.py"
_src = open(os.path.join(REPO, ASG1_PY)).read()
_a = _src.index("# ================================================================== constants (record values)")
_b = _src.index("# ================================================================== the grammar")
AS = dict(os=os, sys=sys, json=json, math=math, np=np, time=time, itertools=__import__("itertools"),
          sp=__import__("sympy"), REPO=REPO, HERE=os.path.dirname(os.path.join(REPO, ASG1_PY)), MUT=False, T0=time.time(),
          P=lambda s="": None, FAILS=[], OUT=[], peak_gb=lambda: 0.0)
AS["check"] = lambda n, ok, m: AS["FAILS"].append(n) if not ok else None
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src[_a:_b], "asg1.py:graders", "exec"), AS)
ASG1_SELFCHECK_FAILS = list(AS["FAILS"])
G, MSUN, AU, PC, KPC = AS["G"], AS["MSUN"], AS["AU"], AS["PC"], AS["KPC"]
A0 = dict(AS["A0"]); T_HOST = AS["T_HOST"]; LMAX = AS["LMAX_PC"] * PC; SHARE = AS["SHARE"]
CW, GE, FRZ_ROW = AS["CW"], AS["GE"], AS["FRZ_ROW"]
nu_law, nu_of, label_down = AS["nu_law"], AS["nu_of"], AS["label_down"]
LINE_LAW, LINE_CT, LINE_A1 = 1e-3, 1e-15, 1e-4
L95 = {"canonical": 21.68 * PC, "alt": 22.85 * PC}           # D10's L*_95 at P1 E_mid (JGS1's G6 line)
GE_SUN, GE_WB = 2.32e-10, 1.9e-10
GSTARS = [1e-12, 3e-12, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1.5e-10, 1e-9]

# ======================================================================== the genome
CARR = ["K", "D", "Q", "A", "N"]; FS = ["simple", "standard", "exp", "deep", "flipped"]
EXT = {"K": ["even", "odd", "newton"], "D": ["even", "odd", "newton"], "Q": ["na"], "A": ["na"], "N": ["na"]}
WS = [(0.0, 0.0), (0.0, 1e-6), (0.0, 1e-3), (1e-3, 0.0), (1e-3, 1e-6), (1e-3, 1e-3)]
XS = ["none", "rules", "action", "hat", "wind", "sc5", "comp", "env"]
KEYS = ["B", "Tf", "Rho", "Gf", "V"]
SHAPES = ["step", "erf", "pow", "cedge", "dpl", "logramp", "gk", "cbox"]
GAMMAS = [-1 / 3, -1 / 6, 0.0, 1 / 6, 1 / 3, 1 / 2]
ALPHAS = [1e-7, 1e-6, 1e-5]
SHAPE_PARS = {"step": [], "erf": ["w"], "pow": ["m"], "cedge": ["m"], "dpl": ["m1", "m2", "b"], "logramp": ["w"], "gk": [],
              "cbox": ["x0"]}
PAR_RANGE = {"m": (0.2, 12.0), "m1": (0.2, 12.0), "m2": (0.2, 12.0), "w": (0.05, 6.0), "b": (1.0, 1e3), "x0": (1e-3, 0.9),
             "L": (0.1e3 * AU, LMAX), "Ts": (1e-35, 1e-21), "gs": (1e-12, 1e-9), "A": (0.005, 6.0)}
# MASTER_CHARGE's committed shape grids (G11a grid; env ignores rc)
def charge_shapes():
    pts = []
    for p in (0.0, 0.5, 1.0, 1.5, 2.0):
        for rs in (0.2, 0.6, 1.0):
            for rc in (1.5, 2.5, 3.0):
                for q in (2, 3, 4):
                    pts.append(dict(family="PL", p=p, q=q, rs=rs, rc=rc))
    for w in (0.1, 0.2, 0.3):
        for rs in (0.2, 0.6, 1.0):
            for rc in (1.5, 2.5, 3.0):
                pts.append(dict(family="GA", w=w, rs=rs, rc=rc))
    for rc0 in (0.05, 0.1, 0.2):
        for rs in (0.2, 0.6, 1.0):
            for rc in (1.5, 2.5, 3.0):
                pts.append(dict(family="BS", rc0=rc0, rs=rs, rc=rc))
    return pts
CSHAPES = charge_shapes()

def h_shape(shape, x, f):
    """h(x): 0 screened (x small) -> 1 law (x large)."""
    x = np.asarray(x, float)
    with np.errstate(all="ignore"):
        lx = np.log(np.maximum(x, 1e-300))
        if shape == "step": return (x >= 1.0).astype(float)
        if shape == "erf": return 0.5 * (1.0 + _erf(lx / f["w"]))
        if shape == "pow": return 1.0 / (1.0 + np.exp(np.minimum(-f["m"] * lx, 700.0)))
        if shape == "cedge": return np.exp(-np.exp(np.minimum(-f["m"] * lx, 700.0)))
        if shape == "dpl":
            return 1.0 / (1.0 + np.exp(np.minimum(-f["m1"] * lx, 700.0)) + np.exp(np.minimum(-f["m2"] * (lx - math.log(f["b"])), 700.0)))
        if shape == "logramp": return np.clip(0.5 + lx / f["w"], 0.0, 1.0)
        if shape == "gk": return 1.0 - np.exp(-np.minimum(x * x, 1e300) / 2.0)
        if shape == "cbox":
            t = np.clip((lx - math.log(f["x0"])) / (-math.log(f["x0"])), 0.0, 1.0); return 3 * t * t - 2 * t ** 3
    raise ValueError(shape)

def key_x(f, ctx, a0):
    """x for a factor at the points of a context: ctx has r, M (Msun), T, g, rho (arrays or scalars)."""
    k = f["key"]
    with np.errstate(all="ignore"):
        if k == "B": return ctx["r"] / (f["L"] * np.power(ctx["M"], f["gamma"]))
        if k == "Tf": return f["Ts"] / np.maximum(ctx["T"], 1e-300)
        if k == "Rho": return np.where(ctx["rho"] > 0, f["Ts"] / np.maximum(4 * np.pi * G * ctx["rho"], 1e-300), np.inf)
        if k == "Gf": return f["gs"] / np.maximum(ctx["g"], 1e-300)
        if k == "V":
            rM = np.sqrt(G * ctx["M"] * MSUN / a0); return ctx["r"] / (rM * math.sqrt(f["alpha"] / 2.0))
    raise ValueError(k)

def S_branch(factors, ctx, a0):
    S = np.ones(np.broadcast(ctx["r"], ctx["M"]).shape)
    for f in factors:
        shape = "step" if f["key"] == "V" else f["shape"]
        S = S * h_shape(shape, key_x(f, ctx, a0), f)
    return S

def S_member(scr, ctx, a0, ge):
    """ge: the body's external field (scalar). Field switch picks hi where ge >= g*."""
    if scr is None: return np.ones(np.broadcast(ctx["r"], ctx["M"]).shape)
    if scr["mode"] == "switch": return S_branch(scr["hi"] if ge >= scr["gstar"] else scr["lo"], ctx, a0)
    return S_branch(scr["hi"], ctx, a0)

def branches(scr): return [] if scr is None else ([scr["hi"], scr["lo"]] if scr["mode"] == "switch" else [scr["hi"]])
def all_factors(scr): return [f for b in branches(scr) for f in b]
def has_key(scr, k): return any(f["key"] == k for f in all_factors(scr))

def n_fit(g):
    n = 0
    for f in all_factors(g["scr"]):
        if f["key"] == "V": n += 1; continue
        if f["key"] == "B" and f["shape"] == "step" and abs(f.get("L", 0.0) / (25 * PC) - 1) < 1e-9 and f.get("gamma") == 0.0: pass
        else: n += 1
        n += len(SHAPE_PARS[f["shape"]]) + (1 if (f["key"] == "B" and f.get("gamma", 0.0) != 0.0) else 0)
    if g["scr"] is not None and g["scr"]["mode"] == "switch": n += 1
    X = g["X"]; n += {"none": -1, "rules": 0, "action": 0, "hat": 1, "wind": 1, "sc5": 1}.get(X, 0)
    if X in ("comp", "env"):
        ks = ("p", "rs", "w", "rc0") if X == "env" else ("p", "q", "rs", "rc", "w", "rc0")
        n += 1 + len([k for k in ks if k in g["chg"]])
    return n

def canon(g):
    def r6(v): return float(f"{v:.6g}") if isinstance(v, float) else v
    def fz(f): return {k: r6(v) for k, v in sorted(f.items())}
    s = None if g["scr"] is None else dict(mode=g["scr"]["mode"], gstar=r6(g["scr"].get("gstar", 0.0)),
                                            hi=[fz(f) for f in g["scr"]["hi"]], lo=[fz(f) for f in g["scr"].get("lo", [])])
    c = None if g.get("chg") is None else fz(g["chg"])
    return json.dumps(dict(C=g["C"], F=g["F"], E=g["E"], W=list(g["W"]) if g["W"] else None, s=g["s"], X=g["X"], scr=s, chg=c),
                      sort_keys=True)

def lagrangian(g):
    """The member's action written out term by term (weak-field / carrier form, as ASG1 names its carriers)."""
    C = g["C"]
    car = {"Q": "S = S_EH[g] + S_ae[u; c1=-c3, c13=%g, c14=%g] (khronon frame u) + S_QUMOND[Phi, Phi_N] + S_m[psi; g]" % tuple(g["W"]),
           "A": "S = S_EH + S_AeST[A, phi; c13=%g, c14=%g] + S_m" % tuple(g["W"]),
           "K": "S = S_EH + int sqrt(-g) a0^2/(8 pi G) F(-2X/a0^2) + S_m[psi; e^{2 s phi} g], extension %s" % g["E"],
           "D": "S = S_EH + S_vec[A] + int sqrt(-g) a0^2/(8 pi G) F(-2X/a0^2) + S_m[psi; disformal g~], extension %s" % g["E"],
           "N": "E = int [ |grad Phi|^2 - 2 grad Phi . grad Phi_N ... ] (non-relativistic QUMOND, no covariant completion)"}[C]
    F = {"simple": "nu(y) = 1/2 + sqrt(1/4 + 1/y) (mu = x/(1+x))", "standard": "mu = x/sqrt(1+x^2)", "exp": "nu = 1/(1-exp(-sqrt y))",
         "deep": "mu = x", "flipped": "mu -> -mu"}[g["F"]]
    def fstr(f):
        if f["key"] == "B": x = "r/(%.4g pc (M/Msun)^%.4g)" % (f["L"] / PC, f["gamma"])
        elif f["key"] == "Tf": x = "%.4g s^-2 / T_tide" % f["Ts"]
        elif f["key"] == "Rho": x = "%.4g s^-2 / (4 pi G rho)" % f["Ts"]
        elif f["key"] == "Gf": x = "%.4g m s^-2 / |g|" % f["gs"]
        else: return "step(r/(r_M sqrt(%.0e/2)))" % f["alpha"]
        pars = ", ".join("%s=%.4g" % (k, f[k]) for k in SHAPE_PARS[f["shape"]])
        return "%s[x = %s%s]" % (f["shape"], x, (", " + pars) if pars else "")
    scr = g["scr"]
    if scr is None: ss = "S = 1 (no screen)"
    elif scr["mode"] == "switch":
        ss = "S = { %s  if g_e >= %.3g m s^-2 ;  %s  otherwise }" % (" x ".join(map(fstr, scr["hi"])) or "1", scr["gstar"],
                                                                     " x ".join(map(fstr, scr["lo"])) or "1")
    else: ss = "S = " + (" x ".join(map(fstr, scr["hi"])) or "1")
    X = g["X"]
    xs = {"none": "no cold sector", "rules": "cold dark energy share 5.41 x baryons, rules 5 + 6 imposed (form B)",
          "action": "share 5.41, action-only layout", "hat": "share selected by V = -mu^2 s^2/2 + beta s^4/4 (beta fitted)",
          "wind": "share labelled by a winding / boundary integer (its mass fitted)", "sc5": "share carried by a 5.0732 GeV scalar",
          "comp": "rules + compensated charge profile %s, A = %.4g" % (g.get("chg"), (g.get("chg") or {}).get("A", 0)),
          "env": "rules + uncompensated charge source on the baryon current, lobe %s, A = %.4g" % (g.get("chg"), (g.get("chg") or {}).get("A", 0))}[X]
    return dict(carrier=car, kinetic=F, matter_sign=g["s"], screen="phantom term multiplied by " + ss, cold_sector=xs)

# ======================================================================== CW1 Solver with a multiplicative screen
CW1 = "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py"
assert sha(CW1) == "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc", "CW1 pin changed"
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
_cs = open(os.path.join(REPO, CW1)).read()
_NU = _cs[_cs.index("if MUT:\n    nu = lambda"):_cs.index("# ---------------- the solver ----------------")]
_SOL = _cs[_cs.index("def legendre(L, mu):"):_cs.index("def interp2(")]
_PL = _cs[_cs.index('PL = json.load(open(os.path.join(RB, "RQ3_acceptance_v2'):_cs.index("KS = list(range(")]
_ANCHOR = "        Fr = (nf - 1) * gfr - (nue - 1) * eta * M; Ft = -(nf - nue) * eta * ST * np.ones_like(X)\n"
_ADD = ("        if getattr(s, 'rscr', 0.0) > 0: Fr = np.where(X < s.rscr, 0.0, Fr); Ft = np.where(X < s.rscr, 0.0, Ft)   # CQ1's one option\n"
        "        if getattr(s, 'sfun', None) is not None: _S = s.sfun(X) * np.ones_like(M); Fr = _S * Fr; Ft = _S * Ft   # MUT1: smooth multiplicative S\n")
assert _SOL.count(_ANCHOR) == 1
_TRAPZ = getattr(np, "trapezoid", None) or np.trapz
def _build(src):
    ns = dict(np=np, math=math, brentq=brentq, erf=_erf, CubicSpline=CubicSpline, MUT=False, json=json, os=os,
              RB=os.path.join(REPO, "rebuild_2026_10_22"), AU=AU)
    if not hasattr(np, "trapz"): np.trapz = _TRAPZ
    exec(compile(_NU, "cw1.py:nu", "exec"), ns); exec(compile(src, "cw1.py:Solver", "exec"), ns); exec(compile(_PL, "cw1.py:planets", "exec"), ns)
    return ns
SNS = _build(_SOL.replace(_ANCHOR, _ANCHOR + _ADD))
eta_newton, cw_nu = SNS["eta_newton"], SNS["nu"]
class Scr(SNS["Solver"]):
    def __init__(s, eta, form="PQ", rscr=0.0, sfun=None, **k): s.rscr = rscr; s.sfun = sfun; super().__init__(eta, form, **k)
PARK, HEES = 5.2e-27, 9.0e-27
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
MS_CW = 1.98892e30

def sun_grade(scr, foot, a0m=None, want_sv=False):
    """G1 (Q2 / Park) and G3 (planet anomalies) on the screened Solver; a0m: the member's a0 (MUTATE)."""
    a0 = A0[foot]; a0x = a0 if a0m is None else a0m
    rM = math.sqrt(G * MS_CW / a0); eta = eta_newton(GE_SUN, a0)
    def sfun(X):
        r = X * rM; ctx = dict(r=r, M=1.0, T=2 * G * MSUN / r ** 3 + T_HOST, g=np.sqrt((G * MSUN / r ** 2) ** 2 + GE_SUN ** 2), rho=0.0 * r)
        return S_member(scr, ctx, a0x, GE_SUN)
    sv = Scr(eta, "PQ", sfun=None if scr is None else sfun)
    Q2 = sv.q() * 1.5 * a0 / rM
    an = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) * G * MS_CW / (r * AU) ** 2 for nm, (r, _) in PLAN.items()}
    ratio = {nm: an[nm] / PLAN[nm][1] for nm in PLAN}
    # Newtonian-limit extra field at 1 AU (RGT2's PPN line 2.3e-5)
    r1 = AU; ctx1 = dict(r=np.array([r1]), M=1.0, T=np.array([2 * G * MSUN / r1 ** 3 + T_HOST]),
                         g=np.array([math.hypot(G * MSUN / r1 ** 2, GE_SUN)]), rho=np.array([0.0]))
    S1 = float(S_member(scr, ctx1, a0x, GE_SUN)[0]); gN1 = G * MSUN / r1 ** 2
    ppn = S1 * (float(nu_law(gN1 / a0)) - 1.0)
    out = dict(Q2=Q2, park=Q2 / PARK, planets=ratio, worst_planet=max(ratio.values()), ppn=ppn)
    if want_sv: out["sv"] = sv
    return out

# ======================================================================== Tf S-prime kernel (RGT1 via MASTER_SCREEN)
_MSDIR = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_SCREEN")
_HARN = {}
def harness(name):
    if name in _HARN: return _HARN[name]
    if _MSDIR not in sys.path: sys.path.insert(0, _MSDIR)
    import ms_harness as H
    with contextlib.redirect_stdout(io.StringIO()):
        if name == "bins": _HARN[name] = H.BinsHarness(verbose=False)
        elif name == "arm":
            A = H.ArmHarness(verbose=False)
            TWR1 = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
            line = "rngE = np.random.default_rng(20261209); EXT = [draw(rngE) for _ in range(16)]"
            assert TWR1.count(line) == 1
            ns = dict(np=np, draw=A.draw); exec(line, ns); A.EXT = ns["EXT"]
            _HARN[name] = A
        elif name == "g1k": _HARN[name] = H.G1Harness(verbose=False)
        elif name == "g10c": _HARN[name] = H.G10cHarness()
        elif name == "M": _HARN[name] = H.M
    return _HARN[name]

def tf_sprime(scr, foot, a0x):
    """RGT1's l = 2 total (template + S') on the Sun for a member whose screen reads the field tide."""
    K = harness("g1k"); T = K.T; r = K.r
    def Sof(TT):
        ctx = dict(r=r, M=1.0, T=TT, g=np.sqrt((G * MSUN / r ** 2) ** 2 + GE_SUN ** 2), rho=0.0 * r)
        return S_member(scr, ctx, a0x, GE_SUN)
    S = Sof(T); eps = 1e-4
    Sp = (Sof(T * math.exp(eps)) - Sof(T * math.exp(-eps))) / (T * (math.exp(eps) - math.exp(-eps)))
    tA = float(K.TR(S * K.Wt[foot], K.u)); tB = float(K.TR(Sp * K.Ws[foot], K.u))
    return dict(template_park=1.5 * abs(tA) / PARK, sp_park=1.5 * abs(tB) / PARK, total_park=1.5 * abs(tA + tB) / PARK)

# ======================================================================== G2: bins + pooled S4 / EXT
def pair_S(scr, pop, foot, a0x, TAU=None):
    r = pop["r3d"]; M = pop["Mt"]
    T = 2 * G * M * MSUN / r ** 3 + T_HOST if TAU is None else TAU
    ctx = dict(r=r, M=M, T=T, g=np.sqrt((G * M * MSUN / r ** 2) ** 2 + GE_WB ** 2), rho=0.0 * r)
    return S_member(scr, ctx, a0x, GE_WB)

BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
def band_dist(m, foot):
    lo, hi = BAND[foot]; c = 0.5 * (lo + hi); hw = 0.5 * (hi - lo); return abs(m - c) / hw

def g2_grade(scr, foot, a0x, full=True):
    B = harness("bins")
    S = pair_S(scr, B.pop, foot, a0x, TAU=B.TAU0)
    gb = B.gate_s(S, foot)
    out = dict(chi2=gb["chi2"], chi2_d=gb["chi2"] / 14.067, zmax=gb["zmax"], template=gb["template"])
    out["S4"] = out["EXT"] = None; out["S4_d"] = out["EXT_d"] = 99.0
    if full and out["chi2_d"] <= 3.0:
        A = harness("arm"); a0 = A.A0[foot]
        def pool(pops, tag):
            vals = []
            for k_, pop in enumerate(pops):
                Sp = pair_S(scr, pop, foot, a0x)
                gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
                v = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
                vals.append(A.fit(foot, v, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, tag])))
            return float(np.mean(vals))
        out["S4"] = pool(A.SAVED[foot], 0); out["S4_d"] = band_dist(out["S4"], foot)
        if out["S4_d"] <= 3.0:
            out["EXT"] = pool(A.EXT, 1); out["EXT_d"] = band_dist(out["EXT"], foot)
    return out

# ======================================================================== class radii: Pal 4 (G6), SPARC (G10a), lengths (G12, G16)
RGRID = np.geomspace(1e-3 * AU, 1e6 * PC, 2401)
def class_ctx(M, r):
    return dict(r=r, M=M, T=2 * G * M * MSUN / r ** 3 + T_HOST, g=np.sqrt((G * M * MSUN / r ** 2) ** 2), rho=0.0 * r)
def r99(scr, M, ge, a0x, branch_only=None):
    """Smallest r beyond which S >= 0.99 (point mass M, external field ge, vacuum)."""
    ctx = class_ctx(M, RGRID); ctx["g"] = np.sqrt(ctx["g"] ** 2 + ge ** 2)
    S = S_member(scr, ctx, a0x, ge)
    bad = np.where(S < 0.99)[0]
    if bad.size == 0: return 0.0
    k = bad.max() + 1
    return float(RGRID[k]) if k < RGRID.size else float("inf")
def pal4(scr, foot, a0x):
    out = []
    rlo = (2 * G * 3e4 * MSUN / 1.660e-28) ** (1 / 3)
    r = np.geomspace(min(rlo, L95[foot]) * 0.999, L95[foot], 200)
    for ge in GE[foot]["P4"]:
        ctx = dict(r=r, M=3e4, T=2 * G * 3e4 * MSUN / r ** 3, g=np.sqrt((G * 3e4 * MSUN / r ** 2) ** 2 + ge ** 2), rho=0.0 * r)
        out.append(float(np.max(S_member(scr, ctx, a0x, ge))))
    return max(out)

# ======================================================================== (i) static law on ASG1's test set
def charge_pos(chg, r_mpc):
    """MASTER_CHARGE positive lobe at radius (Mpc); r_x = min(rs (+2w for GA), 3 Mpc)."""
    fam = chg["family"]; r = np.asarray(r_mpc, float)
    if fam == "PL": rx = min(chg["rs"], 3.0); return np.where((r > 0) & (r <= rx), (np.maximum(r, 1e-9) / chg["rs"]) ** (-chg["p"]), 0.0)
    if fam == "GA": rx = min(chg["rs"] + 2 * chg["w"], 3.0); return np.where((r > 0) & (r <= rx), np.exp(-((r - chg["rs"]) ** 2) / (2 * chg["w"] ** 2)), 0.0)
    if fam == "BS": rx = min(chg["rs"], 3.0); return np.where((r > 0) & (r <= rx), 1.0 / (1.0 + (r / chg["rc0"]) ** 2), 0.0)
    raise ValueError(fam)

def law_dev(g, foot, a0m=None):
    a0 = A0[foot]; a0x = a0 if a0m is None else a0m
    C, F, s, X = g["C"], g["F"], g["s"], g["X"]; worst = 0.0
    for T in AS["TEST"]:
        gN = T["gN"]; glaw = nu_law(gN / a0) * gN
        if C in ("K", "D", "A"): gm = AS["solve_mu"](F, s, gN, a0x)
        else:
            gm = gN - (nu_of("simple", gN / a0x) - 1) * gN if (F == "flipped" or s < 0) else nu_of(F, gN / a0x) * gN
        r = T["r"]; ctx = dict(r=r, M=T["Mb"], T=T["tide"], g=gN, rho=T["rho"])
        S = S_member(g["scr"], ctx, a0x, 0.0)
        gg = gN + S * (gm - gN)
        if X in ("comp", "env"):
            # extra charge A pos(r) on the phantom (the halo IS the charge in Q), enclosed exactly on a fine grid
            rf = np.geomspace(1e-3 * KPC, r[-1], 4000)
            gNf = np.interp(rf, r, gN); Mph = (nu_law(gNf / a0) - 1) * gNf * rf ** 2 / G
            dM = np.diff(Mph, prepend=0.0); Mpos = np.cumsum(charge_pos(g["chg"], rf / (1e3 * KPC)) * dM) * g["chg"]["A"]
            gg = gg + G * np.interp(r, rf, Mpos) / r ** 2
        if X == "action":
            if C == "Q": gg = gN + 0.12 * (gg - gN)
            else: gg = gg + G * 0.01 * SHARE * T["Menc"] / r ** 2
        if X == "none" and C == "Q": gg = gN + 0.0 * (gg - gN)
        d = np.nanmax(np.abs(gg / glaw - 1)) if np.all(np.isfinite(gg)) else np.inf
        worst = max(worst, float(d))
    return worst

# ======================================================================== (ii) health
YG = np.logspace(-6, 8, 4001)
def jet_member(factor, a0x, foot):
    """ASG1's jet engine on the member's own shape: N = (1/2) d^2 S(K(H + e n n))/de^2 (NOGO2 sign, N > 0 growth)."""
    kind = "trace" if factor["key"] == "Rho" else "full"; Ts = factor["Ts"]
    if factor["shape"] == "step":
        jh = AS["jet_health"](kind, "step", Ts, 1.0, foot); return jh["ok"], jh["Nmax"], jh["where"]
    def Sf(K): return float(h_shape(factor["shape"], np.array([Ts / max(K, 1e-300)]), factor)[0])
    worst, where = -np.inf, None
    for name, H in AS["media"](Ts, foot):
        sc = max(np.max(np.abs(H)), Ts)
        for v in AS["DIRS"]:
            N = AS["Nq"](kind, Sf, H, v, sc) * Ts ** 2
            if N > worst: worst, where = N, name
    return worst <= 1e-9, float(worst), where

def gf_wellposed(factor, a0x):
    if factor["shape"] == "step": return AS["gradkey_wellposed"](factor["gs"], a0x)
    S = h_shape(factor["shape"], factor["gs"] / (YG * a0x), factor)
    f = (1 + S * (nu_law(YG) - 1)) * YG
    return bool(np.all(np.diff(f) > 0))

def bkey_kinetic_ok(factors, a0x):
    """2 I + S Hess W_Q positive for every S the shape takes (computed on the S range and on y in [1e-6, 1e8])."""
    xs = np.geomspace(1e-6, 1e6, 241); Smin, Smax = 1.0, 0.0
    for f in factors:
        hs = h_shape(f["shape"], xs, f); Smin = min(Smin, float(hs.min())); Smax = max(Smax, float(hs.max()))
    if Smin < -1e-12 or Smax > 1 + 1e-12: return False, "S outside [0, 1]"
    y = YG; nu = nu_law(y); dWdg = 2 * y * (nu - 1)                    # in a0 units
    d2W = np.gradient(dWdg, y)
    for Sv in np.linspace(0, 1, 21):
        rad = 2 + Sv * d2W; tra = 2 + Sv * dWdg / y
        if np.min(rad) <= 0 or np.min(tra) <= 0: return False, f"kinetic eigenvalue <= 0 at S {Sv:.2f}"
    return True, "2 I + S Hess W_Q > 0 for S in [0, 1], y in [1e-6, 1e8]"

def switch_ok(scr, a0x):
    if scr is None or scr["mode"] != "switch": return True, ""
    rr = np.geomspace(1e-3 * AU, 1e3 * PC, 600)
    for M in (1.0, 1.5, 3e4, 1e7, 1e9, 1e11):
        ctx = class_ctx(M, rr); ctx["g"] = np.sqrt(ctx["g"] ** 2 + scr["gstar"] ** 2)
        if np.any(S_branch(scr["hi"], ctx, a0x) < S_branch(scr["lo"], ctx, a0x) - 1e-12):
            return False, "switch tightens the screen as the field rises (S_hi < S_lo somewhere)"
    if not AS["gradkey_wellposed"](scr["gstar"], a0x, increasing=True): return False, "switch ill-posed at g* (ASG1 test)"
    return True, "switch loosens as the field rises; ASG1 test passes"

def health(g, foot, a0x):
    """(ok, provisional, why)."""
    C, F, E = g["C"], g["F"], g["E"]; why = []; prov = False
    if C in ("K", "D"):
        h = AS["kinetic_health"](F, E)
        if not h["H3"]: return False, False, f"kinetic H1 {h['H1']} H2 {h['H2']} (P_X min {h['PXmin']:.3g})"
        if C == "D": prov = True; why.append("vector sector NOT EVALUATED")
    elif C == "A": prov = True; why.append("AeST sector NOT EVALUATED")
    elif C == "N":
        ok = bool(np.all(np.diff(nu_of(F, YG) * YG) > 0)) and F != "flipped"
        if not ok: return False, False, "QUMOND nu y not increasing"
    elif C == "Q" and F != "simple": return False, False, "Q record graded for the law's F only"
    ok, msg = switch_ok(g["scr"], a0x)
    if not ok: return False, False, msg
    for f in all_factors(g["scr"]):
        k = f["key"]
        if k == "Tf" and C == "Q": return False, False, "GHOST (NOGO2 theorem 1, GMA1)"
        if k in ("Tf", "Rho"):
            ok, N, where = jet_member(f, a0x, foot)
            if not ok: return False, False, f"jet growth N T*^2 {N:.3g} in {where}"
        elif k == "Gf":
            if not gf_wellposed(f, a0x): return False, False, "gradient key ill-posed (d(nu_eff y)/dy <= 0)"
            if C == "Q": prov = True; why.append("Gf khronon symbol NOT EVALUATED")
        elif k == "B":
            if C == "Q":
                ok, msg = bkey_kinetic_ok([f], a0x)
                if not ok: return False, False, msg
            else: prov = True; why.append("body-keyed screen NOT EVALUATED outside Q")
    if g["X"] == "comp":
        bm = charge_bmax(g["chg"])
        if bm is not None and g["chg"]["A"] * bm > 1.0: return False, False, f"comp infeasible: A Bmax {g['chg']['A'] * bm:.3g} > 1"
    if g["X"] == "env": prov = True; why.append("charge source (non-conservation) NOT EVALUATED")
    return True, prov, "; ".join(why)

# ======================================================================== charge harnesses (lazy)
_CH = {}; CHG_CACHE = os.path.join(HERE, "mut1_charge_cache.json")
def _load_cache():
    if "cache" not in _CH: _CH["cache"] = json.load(open(CHG_CACHE)) if os.path.exists(CHG_CACHE) else {}
    return _CH["cache"]
def _save_cache():
    tmp = CHG_CACHE + ".tmp"; json.dump(_CH["cache"], open(tmp, "w")); os.replace(tmp, CHG_CACHE)
def shape_key(chg): return json.dumps({k: chg[k] for k in sorted(chg) if k != "A"}, sort_keys=True)
def _mods():
    if "g13" not in _CH:
        d = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_CHARGE")
        if d not in sys.path: sys.path.insert(0, d)
        argv = sys.argv; sys.argv = [argv[0]]
        with contextlib.redirect_stdout(io.StringIO()):
            _CH["g13"] = importlib.import_module("mc_g13a")
            _CH["g11"] = importlib.import_module("mc_g11a")
        sys.argv = argv
    return _CH["g13"], _CH["g11"]
def charge_coefs(chg):
    """Per shape: G13a OUTER/MID coefficients split into the lobe (U) and the deficit (kappa V) parts; G11a U, V stacks; Bmax."""
    c = _load_cache(); k = shape_key(chg)
    if k in c: return c[k]
    m13, m11 = _mods(); C_ = m13.C
    fam = chg["family"]
    if fam == "PL": pos, neg, rx, _ = C_.prof_PL(chg["p"], chg["q"], chg["rs"], chg["rc"], 3.0)
    elif fam == "GA": pos, neg, rx, _ = C_.prof_GA(chg["w"], chg["rs"], chg["rc"], 3.0)
    else: pos, neg, rx, _ = C_.prof_BS(chg["rc0"], chg["rs"], chg["rc"], 3.0)
    rr = m13.RG; pos_v = pos(rr); neg_v = neg(rr); MPC = m13.MPC; RM = m13.RM
    Mneg_unit = m13.CHG * C_.RHO_B0_KG * np.cumsum(neg_v * 4 * math.pi * (rr * MPC) ** 2 * np.diff(rr * MPC, prepend=rr[0] * MPC))
    Mneg_unit = np.maximum.accumulate(Mneg_unit)
    Sig_neg = m13.project_floor(np.gradient(Mneg_unit, RM) / (4 * math.pi * RM ** 2))
    out = dict(g13={}, bmax13=0.0)
    for hk in m13.HK:
        Gg = m13.GLOB[hk]; Wm, Pz, S1, MB3 = Gg["Wm"], Gg["Pz"], Gg["S1"], Gg["MB3"]
        nI = len(m13.IDS); U = np.empty((nI, 8)); V = np.empty((nI, 8)); kap = np.empty(nI)
        for a, i in enumerate(m13.IDS):
            Mb = MB3[a]; dM = np.diff(Mb, prepend=0.0); Mpos = m13.CHG * np.cumsum(pos_v * dM)
            mnt = float(Mneg_unit[-1]); kap[a] = float(Mpos[-1]) / mnt if mnt > 0 else 1e12
            z = float(m13.zc[i]); offd = float(m13.off[i])
            U[a] = m13.dsig_M(Mpos, offd, z, hk)
            d = math.radians(offd) * float(m13.DM(z, m13.HMAP[hk])) / (1 + z)
            V[a] = m13.at_bins(m13.dsig_from_sig(m13.offset_floor(Sig_neg, d) if offd > 0 else Sig_neg)) / m13.KG_PC2
        co = {}
        for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
            den = (Wm[:, jj] * Pz[:, jj]).sum()
            co[band] = dict(base=float((Wm[:, jj] * S1[:, jj]).sum() / den), dU=float((Wm[:, jj] * U[:, jj]).sum() / den),
                            dV=float((Wm[:, jj] * (kap[:, None] * V[:, jj])).sum() / den))
        out["g13"][hk] = co
        bm = kap * (rx / chg["rc"]) ** (-chg["q"]) if fam == "PL" else kap
        out["bmax13"] = max(out["bmax13"], float(np.max(bm)))
    with contextlib.redirect_stdout(io.StringIO()):
        e = m11.eval_point(dict(chg, **{"family": fam}))
    out["g11"] = dict(U=e["U"], V=e["V"]); out["bmax11"] = float(e["Bmax"])
    c[k] = out; _save_cache()
    return out
def charge_bmax(chg):
    c = _load_cache(); k = shape_key(chg)
    if k in c: return max(c[k]["bmax13"], c[k]["bmax11"])
    return None     # not yet computed: feasibility decided at the card (charge_card computes and re-checks)
def zn4_cells():
    m13, _ = _mods(); return {hk: m13.ZN4[hk] for hk in m13.HK}
def charge_card(g, foot):
    """G11a (B1 word, B2 beside) and G13a (ZN4 OUTER, anchored to the record) for comp / env members."""
    chg = g["chg"]; A = chg["A"]; co = charge_coefs(chg); comp = g["X"] == "comp"
    bmax = max(co["bmax13"], co["bmax11"])
    m13, m11 = _mods(); Z = {}; Zmid = {}
    for hk in m13.HK:
        o = co["g13"][hk]["outer"]; mi = co["g13"][hk]["mid"]
        R = (o["base"] + A * (o["dU"] - (o["dV"] if comp else 0.0))) / o["base"]
        Rm = (mi["base"] + A * (mi["dU"] - (mi["dV"] if comp else 0.0))) / mi["base"]
        c = m13.ZN4[hk]["G-OUT-M3"]; cm = m13.ZN4[hk]["G-MID-T3"]
        Z[hk] = (c["meas"] - c["pred"] * R) / c["s"]; Zmid[hk] = (cm["meas"] - cm["pred"] * Rm) / cm["s"]
    v = co["g11"]["V"] if comp else {f: {k: [0.0] * len(x) for k, x in d.items()} for f, d in co["g11"]["V"].items()}
    with contextlib.redirect_stdout(io.StringIO()):
        gs = m11.grade_A(co["g11"]["U"], v, A)
    b1 = gs[f"B1_FBR1|{foot}"]; b2 = gs[f"B2_ISO1|{foot}"]
    g11d = max(max(abs(x["nsig"]) for x in b1["groups"].values()) / 2.0, 0.01 / max(b1["p"], 1e-300))
    return dict(Z=Z, Zmid=Zmid, g13_d=max(abs(z) for z in Z.values()) / 2.0, g13_pass=all(abs(z) <= 2 for z in Z.values()),
                g11_B1=dict(chi2=b1["chi2"], p=b1["p"], nsig={k: x["nsig"] for k, x in b1["groups"].items()}), g11_pass=bool(b1["pass_"]),
                g11_B2_pass=bool(b2["pass_"]), g11_d=g11d, bmax=bmax, feasible=bool(A * bmax <= 1.0) if comp else True)

# ======================================================================== the evaluation of one member
def worst(ws): return "FAILS" if "FAILS" in ws else ("NOT GRADED" if "NOT GRADED" in ws else "PASSES")
def tally(row): return tuple(sum(1 for w in row if w == t) for t in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED"))

def evaluate(g, foot, a0m=None, full=True, stop_iv=True):
    """Returns dict(stage, why, row, tally, dist, ladder, num). stage: 'i','ii','iii','iv' (stopped) or 'card'."""
    a0 = A0[foot]; a0x = a0 if a0m is None else a0m
    res = dict(stage=None, why="", num={}, dist={}, carried=[])
    # (i)
    d = law_dev(g, foot, a0m); res["num"]["law_dev"] = d; res["dist"]["law"] = d / LINE_LAW
    if not d <= LINE_LAW: res.update(stage="i", why=f"law deviation {d:.3g}"); return res
    # (ii)
    ok, prov, why = health(g, foot, a0x); res["prov"] = prov; res["health_why"] = why
    if not ok: res.update(stage="ii", why=why); return res
    # (iii)
    gw = AS["gw_dev"](g["C"], tuple(g["W"]) if g["W"] else None); res["num"]["cT"] = gw
    if gw is not None and gw > LINE_CT: res.update(stage="iii", why=f"|c_T/c - 1| {gw:.3g}"); res["dist"]["cT"] = gw / LINE_CT; return res
    # (iv)
    X = g["X"]
    g14 = {"none": "FAILS", "hat": "FAILS", "env": "NOT GRADED"}.get(X, "PASSES"); g7 = "FAILS" if X == "sc5" else "PASSES"
    if X == "hat": res["dist"]["cmb"] = 1.0 / 1.333e-6
    if stop_iv and (g14 == "FAILS" or g7 == "FAILS"): res.update(stage="iv", why=f"G14 {g14}, G7 {g7}"); return res
    # (v) card
    r = {}; scr = g["scr"]; C = g["C"]
    keys_ = {f["key"] for f in all_factors(scr)}
    covkey = scr is None or (C == "Q" and keys_ <= {"B", "Tf"} and (scr["mode"] == "single"))
    g0a = "PASSES" if (C in ("K", "D", "Q", "A") and covkey) else ("FAILS" if C == "N" else "NOT GRADED")
    if g0a == "PASSES" and C == "Q" and "B" in keys_: res["carried"].append("G0a (Lstep's covariant writing)")
    g0b = "PASSES" if X in ("none", "action") else "FAILS"
    r["G0"] = worst([g0a, g0b])
    # G1, G3: the Sun
    su = sun_grade(scr, foot, a0m)
    if "Tf" in keys_:
        tk = tf_sprime(scr, foot, a0x); res["num"]["g1_kernel"] = tk; g1v = tk["total_park"]
    else: g1v = su["park"]
    res["num"]["G1_park"] = g1v; res["dist"]["G1"] = g1v
    r["G1"] = "PASSES" if g1v <= 1.0 else "FAILS"
    if "Gf" in keys_ and r["G1"] == "PASSES": r["G1"] = "NOT GRADED"
    res["num"]["planets"] = su["planets"]; res["num"]["ppn"] = su["ppn"]
    res["dist"]["G3"] = su["worst_planet"]; res["dist"]["ppn"] = su["ppn"] / 2.3e-5
    r["G3"] = "PASSES" if (su["worst_planet"] <= 1.0 and su["ppn"] <= 2.3e-5) else "FAILS"
    # G2
    g2 = g2_grade(scr, foot, a0x, full=full); res["num"]["G2"] = {k: v for k, v in g2.items() if k != "template"}
    res["num"]["G2"]["template"] = g2["template"]
    res["dist"]["bins"] = g2["chi2_d"]; res["dist"]["S4"] = g2["S4_d"]; res["dist"]["EXT"] = g2["EXT_d"]
    r["G2"] = "PASSES" if (g2["chi2_d"] <= 1 and g2["S4_d"] <= 1 and g2["EXT_d"] <= 1) else "FAILS"
    # G4, G5, G9
    r["G4"] = "NOT GRADED" if gw is None else ("PASSES" if gw <= LINE_CT else "FAILS")
    r["G5"] = {"K": "FAILS", "D": "PASSES", "A": "PASSES", "Q": "PASSES", "N": "NOT GRADED"}[C]
    if C == "Q" and "B" in keys_: res["carried"].append("G5 (V3W's Lstep record)")
    r["G9"] = {"K": "PASSES", "A": "FAILS", "D": "NOT GRADED", "N": "NOT GRADED"}.get(C) if C != "Q" else \
        ("PASSES" if (g["W"][0] == 0 and 4 * g["W"][1] <= LINE_A1) else "FAILS")
    # G6
    if "Rho" in keys_ and keys_ == {"Rho"}: p4 = 1.0
    else: p4 = pal4(scr, foot, a0x)
    res["num"]["pal4_maxS"] = p4; res["dist"]["G6"] = p4 / 0.02
    r["G6"] = "PASSES" if p4 <= 0.02 else "FAILS"
    # G7, G8
    r["G7"] = g7
    r["G8"] = "PASSES" if not prov else "NOT GRADED"
    # G10
    lens = {}
    for cl, M, ge in (("Sun", 1.0, GE_SUN), ("WB", 1.5, GE_WB)):
        lens[cl] = r99(scr, M, ge, a0x)
    lens["P4"] = max(r99(scr, 3e4, ge, a0x) for ge in GE[foot]["P4"])
    sp = [r99(scr, M, ge, a0x) for M in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in GE[foot]["SP"]]
    lens["SP"] = max(sp); res["num"]["lengths_pc"] = {k: v / PC for k, v in lens.items()}
    if "Tf" in keys_:
        Q = harness("g10c"); rows_ = []
        for rows in (Q.sp,):
            T_ = np.array([x["T"] for x in rows]); R_ = np.array([x["R"] for x in rows])
            ctx = dict(r=R_, M=np.array([x["gself"] * x["R"] ** 2 / (G * MSUN) for x in rows]), T=T_,
                       g=np.array([x["gself"] for x in rows]), rho=0.0 * T_)
            S = S_member(scr, ctx, a0x, 0.0); D = np.array([x["D"] for x in rows]); nu = np.array([x["nu"] for x in rows])
            dd = D + np.log10(nu / (1 + S * (nu - 1))); disp = np.log10(nu / (1 + S * (nu - 1)))
            rms = float(np.sqrt(np.mean(disp ** 2))); med = float(np.median(dd))
        g10a = "PASSES" if (-0.034 <= med <= 0.031 and rms <= 0.0344) else "FAILS"; res["num"]["G10a_rows"] = dict(med=med, rms=rms)
        res["dist"]["G10a"] = rms / 0.0344
    elif lens["SP"] <= LMAX * (1 + 1e-9):
        g10a = CW[foot][label_down(lens["SP"])]["G10a"]
    else: g10a = "NOT GRADED"
    r["G10"] = worst([g10a, "FAILS"])                      # G10c FAILS for every member that passes (i)
    # G11, G13
    if X in ("comp", "env"):
        cc = charge_card(g, foot); res["num"]["charge"] = cc
        if X == "comp" and not cc["feasible"]:
            res.update(stage="ii", why=f"comp infeasible: A Bmax {g['chg']['A'] * cc['bmax']:.3g} > 1"); return res
        r["G11"] = "PASSES" if cc["g11_pass"] else "FAILS"; r["G13"] = "PASSES" if cc["g13_pass"] else "FAILS"
        res["dist"]["G11a"] = cc["g11_d"]; res["dist"]["G13a"] = cc["g13_d"]
    else:
        r["G11"] = "FAILS"; r["G13"] = "FAILS"
    # G12, G14, G15, G16
    lmax = max(lens.values())
    r["G12"] = "PASSES" if lmax <= LMAX * (1 + 1e-9) else "NOT GRADED"
    r["G14"] = g14; r["G15"] = "NOT DECIDED"
    r["G16"] = "NOT DECIDED" if lmax <= LMAX * (1 + 1e-9) else "NOT GRADED"
    row = tuple(r[k] for k in ROWS)
    res.update(stage="card", row=dict(zip(ROWS, row)), tally=tally(row))
    res["ladder"] = ladder(res)
    return res

# ======================================================================== tolerance ladder (diagnostic only)
LADDER_ROWS = {"G1": ["G1"], "G2": ["bins", "S4", "EXT"], "G3": ["G3", "ppn"], "G6": ["G6"], "G11": ["G11a"], "G13": ["G13a"]}
def ladder(res):
    out = {}
    for fac in (1.0, 1.5, 2.0, 3.0):
        row = dict(res["row"])
        for gate, ds in LADDER_ROWS.items():
            vals = [res["dist"].get(k) for k in ds]
            if any(v is None for v in vals): continue
            if row[gate] in ("PASSES", "FAILS") and not (gate in ("G11", "G13") and "G11a" not in res["dist"] and "G13a" not in res["dist"]):
                row[gate] = "PASSES" if all(v <= fac for v in vals) else "FAILS"
        out[f"{fac:g}x"] = tally(tuple(row[k] for k in ROWS))
    return out

def score(res):
    """Fitness: carded members by (P, -F, -NG), then minus the summed log-distance over failing lines; stopped ones below."""
    stage_rank = {"i": 0, "ii": 1, "iii": 2, "iv": 3, "card": 4}[res["stage"]]
    if res["stage"] != "card":
        return (stage_rank, 0, 0, 0, -math.log10(max(res["dist"].get("law", 1.0), 1.0)))
    t = res["tally"]; pen = 0.0
    for k, v in res["dist"].items():
        if v is not None and v > 1.0 and k != "law": pen += math.log10(min(v, 1e6))
    return (stage_rank, t[0], -t[1], -t[3], -pen)

# ======================================================================== named members
def factor(key, shape="step", **k):
    f = dict(key=key, shape=shape); f.update(k)
    if key == "B": f.setdefault("gamma", 0.0)
    return f
def member(C="Q", F="simple", E="na", W=(0.0, 0.0), s=1, X="rules", scr=None, chg=None):
    return dict(C=C, F=F, E=E, W=list(W) if W is not None else None, s=s, X=X, scr=scr, chg=chg)
def single(*fs): return dict(mode="single", gstar=0.0, hi=list(fs), lo=[])
def switch(gs, hi, lo): return dict(mode="switch", gstar=gs, hi=list(hi), lo=list(lo))
FORM_B = member(scr=single(factor("B", "step", L=25 * PC)))
AQUAL = member(C="K", E="newton", W=None, X="none", scr=None)
