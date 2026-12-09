"""ASG1: brute-force search over ACTIONS from the fixed grammar of FROZEN_CRITERIA.md (origin 3310282055), with the
gates as fitness.  Funnel (i) static law, (ii) health (criterion B; criterion A beside), (iii) c_T, (iv) gate card from
the record's graders.  Usage:  python3 asg1.py [--mutate]
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, time, signal, resource, itertools, textwrap
import numpy as np
import sympy as sp

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = "--mutate" in sys.argv; SFX = "MUTATE_lsprov" if MUT else "lsprov"
OUT = []; FAILS = []; RES = dict(lane="ASG1", mutate=MUT, note="kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
def P(s=""): print(s, flush=True); OUT.append(str(s))
def rel(p): return os.path.relpath(p, REPO)
def check(name, ok, msg):
    P(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def dump(path, obj):
    tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
CK = os.path.join(HERE, f"asg1_{SFX}_ckpt.json")
def finish(code):
    RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb())
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
    dump(os.path.join(HERE, f"asg1_{SFX}.json"), RES); open(os.path.join(HERE, f"asg1_{SFX}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(code)
P(f"ASG1 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word; no network")

# ================================================================== constants (record values)
G, MSUN, AU, PC, KPC, C = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 3.0856775814913673e19, 299792458.0
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt")
T_HOST = 9.078628914060305e-30           # GQS1 / NOGO2
LMAX_PC = 10 ** (76 / 16) * 1e3 * 1.495978707e11 / 3.0856775814913673e16   # JGS1's longest length k76 = 272.63 pc (D3)
LINE_LAW, LINE_CT, LINE_A1 = 1e-3, 1e-15, 1e-4
M_CLASS = dict(Sun=1.0, WB=1.5, P4=3e4, SP=1e10)   # Msun, stated in the criteria
SHARE = 5.41
def nu_law(y): y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def nu_of(F, y):
    y = np.maximum(np.asarray(y, float), 1e-300)
    if F in ("simple", "flipped"): return nu_law(y)            # flipped: same |nu|, sign handled in mu
    if F == "standard": return np.sqrt(0.5 + np.sqrt(0.25 + 1.0 / y ** 2))
    if F == "exp": return 1.0 / (1.0 - np.exp(-np.sqrt(y)))
    if F == "deep": return 1.0 / np.sqrt(y)
    raise ValueError(F)

# ================================================================== record graders (read-only)
JG = json.load(open(os.path.join(REPO, "closure_2026_12_08/JGS1_joint_gate_search/jgs1_grade.json")))
CW = JG["class_words"]; GE = JG["ext_brackets"]; EW = JG["edge_words"]
assert all(JG["K0"][f]["match"] for f in FOOT)
RG = json.load(open(os.path.join(REPO, "closure_2026_12_08/RGT2_form_bg_regrade/rgt2_grade.json")))["words"]
FRZ_ROW = JG["K0"]["canonical"]["row"]       # FRZ1's seventeen words as reproduced by JGS1's joint grader
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
LG_LABELS = ["0"] + [f"k{k}" for k in range(77)] + ["21.68pc", "22.85pc", "25pc"]
LVAL = {"0": 0.0, "21.68pc": 21.68 * PC, "22.85pc": 22.85 * PC, "25pc": 25 * PC}
LVAL.update({f"k{k}": 10 ** (k / 16) * 1e3 * AU for k in range(77)})
LSORT = sorted(LG_LABELS, key=lambda l: LVAL[l])
TLAB = [f"T{k}" for k in range(-216, -183)]; TVAL = {f"T{k}": 10 ** (k / 8) for k in range(-216, -183)}
GSTAR = [1e-12, 3e-12, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1.5e-10, 1e-9]
def label_down(L):
    lab = "0"
    for l in LSORT:
        if LVAL[l] <= L * (1 + 1e-12): lab = l
    return lab
P(f"record graders: JGS1 class words {len(CW['canonical'])} labels per footing (K0 match True); RGT2 words; "
  f"edge words {len(EW['canonical'])}; FRZ1 row via JGS1 K0")

# ================================================================== PA6 Tier-0 graders, exec'd from pinned source
PA6 = os.path.join(REPO, "particle_path_a/PA6_action_grammar_kill_cascade/pa6_cascade.py")
src = open(PA6).read()
a = src.index('X, M4, x = sp.symbols("X M4 x", positive=True)'); b = src.index("KA = {}")
NSP = dict(sp=sp, PASS="PASSES", FAIL="FAILS"); exec(compile(src[a:b], "pa6_cascade.py:Tier0", "exec"), NSP)
speeds, t0_scalar = NSP["speeds"], NSP["t0_scalar"]
o = speeds(lambda Z: Z + Z ** 2 / 2, Xval_time=[0.05, 0.3, 1.0])
check("K_PA6_cs", all(abs(c - (1 + v) / (1 + 3 * v)) < 1e-12 for c, v in zip(o["time"], [0.05, 0.3, 1.0])) and t0_scalar(o)[1] == "PASSES",
      "PA6 speeds: k-essence P = X + X^2/2 gives c_s^2 = (1+X)/(1+3X) exactly")
o = speeds(lambda Z: Z - Z ** 2 / 2, Xval_time=[0.05, 0.3])
check("K_PA6_superluminal", t0_scalar(o)[1] == "FAILS", "PA6 speeds: P = X - X^2/2 caught superluminal")
o = speeds(lambda Z: -sp.Rational(2, 3) * (-2 * Z) ** sp.Rational(3, 2), Xval_space=[-0.1, -2.0])
check("K_PA6_deep_c2", all(abs(c - 2.0) < 1e-12 for c in o["space"]), "PA6 speeds: deep AQUAL c^2 = 2 along the gradient")

# ================================================================== (i) static law on the Plummer test set
def plummer(Mb, r):
    a = 2 * KPC * (Mb / 1e10) ** (1 / 3); M = Mb * MSUN
    Menc = M * r ** 3 / (r ** 2 + a ** 2) ** 1.5; rho = 3 * M / (4 * np.pi * a ** 3) * (1 + r ** 2 / a ** 2) ** -2.5
    return Menc, rho
RT = np.logspace(np.log10(0.3 * KPC), np.log10(100 * KPC), 40)
TEST = []
for Mb in (1e7, 1e8, 1e9, 1e10, 1e11):
    Menc, rho = plummer(Mb, RT); gN = G * Menc / RT ** 2
    TEST.append(dict(Mb=Mb, r=RT, Menc=Menc, rho=rho, gN=gN, tide=2 * G * Menc / RT ** 3 + T_HOST, dens=4 * np.pi * G * rho))
def solve_mu(F, s, gN, a0):
    """AQUAL-type spherical: s * mu_F(g/a0) g = g_N for g > 0; returns g or nan (no solution)."""
    if F == "flipped" or s < 0: return np.full_like(gN, np.nan)      # -mu(x) x = y > 0 has no root with g > 0
    return nu_of(F, gN / a0) * gN                                     # mu x = y inverted exactly by nu (monotone)
def screen_at(key, sc, T, f, mut=False):
    """S at the galaxy test points (1 = law on).  sc: scale / tuple."""
    r = T["r"]
    if key == "none": return np.ones_like(r)
    if key == "Lstep": return (r < LVAL[sc]).astype(float) if mut else (r >= LVAL[sc]).astype(float)
    if key == "LG": return (r >= LVAL[sc[1]]).astype(float)                 # g_e = 0: L_lo
    if key == "Tstep": return (T["tide"] <= TVAL[sc]).astype(float)
    if key == "R": return (T["dens"] <= TVAL[sc]).astype(float)
    if key == "Gk": return (T["gN"] <= sc).astype(float)
    if key == "V":
        rM = math.sqrt(G * T["Mb"] * MSUN / A0[f]); return (r >= rM * math.sqrt(sc / 2)).astype(float)
    if key == "Ls":    # Gaussian filter of the potential at width l: phantom kept to 1 - exp(-r^2 / 2 l^2) (bound)
        l = 6.978e3 * AU; return 1 - np.exp(-r ** 2 / (2 * l ** 2))
    if key == "Ts":
        n, Ts = sc; return 1 / (1 + (T["tide"] / Ts) ** n)
    raise ValueError(key)
def law_dev(C, F, s, key, sc, X, f, mut=False):
    a0 = A0[f]; worst = 0.0
    for T in TEST:
        gN = T["gN"]; glaw = nu_law(gN / a0) * gN
        if C in ("K", "D", "A"): gm = solve_mu(F, s, gN, a0)
        else:
            if F == "flipped" or s < 0: gm = gN - (nu_of("simple", gN / a0) - 1) * gN      # phantom with flipped sign
            else: gm = nu_of(F, gN / a0) * gN
        S = screen_at(key, sc, T, f, mut)
        g = gN + S * (gm - gN)
        if X == "action":
            if C == "Q": g = gN + 0.12 * (g - gN)                             # charge delivered <= 12 % (FORM6)
            else: g = g + G * 0.01 * SHARE * T["Menc"] / T["r"] ** 2 * 1.0   # clustering cold field >= 1 % of the share
        if X == "none" and C == "Q": g = gN + 0.0 * (g - gN)                  # no charge: no law's halo (D1)
        d = np.nanmax(np.abs(g / glaw - 1)) if np.all(np.isfinite(g)) else np.inf
        worst = max(worst, d)
    return worst

# ================================================================== (ii) health
FUNCS = {}
x_ = sp.Symbol("x_", positive=True)
def Fexpr(F, z):
    """F(z), F'(z) = mu_F(sqrt z), z >= 0 (analytic)."""
    u = sp.sqrt(z)
    if F == "simple": return z - 2 * u + 2 * sp.log(1 + u)
    if F == "flipped": return -(z - 2 * u + 2 * sp.log(1 + u))
    if F == "standard": return u * sp.sqrt(1 + z) - sp.asinh(u)
    if F == "deep": return sp.Rational(2, 3) * u ** 3
    if F == "exp": return z - 2 * u + 2 * sp.log(1 + u)       # stand-in for the kinetic sign only (exp dies at (i))
    raise ValueError(F)
def P_space(F):  # PA6 convention: P(X) = -F(-2X), static spacelike X < 0
    return lambda Z: -Fexpr(F, -2 * Z)
def P_time(F, E):  # timelike X > 0: F at negative argument through the extension
    if E == "even": return lambda Z: -Fexpr(F, 2 * Z)
    if E == "odd": return lambda Z: Fexpr(F, 2 * Z)
    if E == "newton": return lambda Z: 2 * Z
    raise ValueError(E)
XS = [-0.5e-6, -0.5e-2, -0.5e8]          # X = -z/2 for z = 1e-6, 1e-2, 1e8
XT = [0.5e-6, 0.5e-2, 0.5, 50.0]
HK_CACHE = {}
def kinetic_health(F, E):
    k = (F, E)
    if k in HK_CACHE: return HK_CACHE[k]
    os_ = speeds(P_space(F), Xval_space=XS); ot = speeds(P_time(F, E), Xval_time=XT)
    pxs, cs = os_["PX_space"], os_["space"]; pxt, ct = ot["PX_time"], ot["time"]
    H1 = min(pxs + pxt) > 0; H2 = min(cs + ct) > 0
    critA = max(cs + ct) <= 1 + 1e-12
    HK_CACHE[k] = dict(H1=H1, H2=H2, H3=H1 and H2, critA=critA, c2max=max(cs + ct), PXmin=min(pxs + pxt))
    return HK_CACHE[k]

# jet engine: N = (1/2) d^2 S(K(H + e n n))/de^2 per unit W (NOGO2 theorem 2 convention, N > 0 = growth)
def Kfun(kind, H):
    if kind == "full": return math.sqrt(2 / 3 * float(np.sum(H * H))) + T_HOST
    if kind == "trace": return abs(float(np.trace(H)))
    raise ValueError(kind)
def Sshape(shape, Ts, n=1.0, w=0.01):
    if shape == "smooth": return lambda K: 1 / (1 + (max(K, 0.0) / Ts) ** n)
    return lambda K: 1 / (1 + math.exp(min(700.0, math.log(max(K, 1e-300) / Ts) / w)))
def Nq(kind, Sf, H, nvec, scale):
    e = 1e-4 * scale; nn = np.outer(nvec, nvec)
    s0, sp_, sm = Sf(Kfun(kind, H)), Sf(Kfun(kind, H + e * nn)), Sf(Kfun(kind, H - e * nn))
    return 0.5 * (sp_ - 2 * s0 + sm) / e ** 2
MP = 1.6726e-27
DIRS = [np.array(v, float) / np.linalg.norm(v) for v in
        [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1), (2, 1, 0), (1, 2, 3), (3, 1, 2)]]
def media(Ts, f):
    out = []
    for nH2 in np.logspace(np.log10(5e2), np.log10(3e4), 9):
        h = 4 * np.pi * G * nH2 * 1e6 * 2.8 * MP
        out += [("M1 sheet", np.diag([h, 0, 0])), ("M1 filament", np.diag([h / 2, h / 2, 0])), ("M1 sphere", np.diag([h, h, h]) / 3)]
    h = Ts; out += [("M1 sheet at T*", np.diag([h, 0, 0]))]
    for name, M, r in (("M2 binary shell", 1.5, 15e3 * AU),):
        t = G * M * MSUN / r ** 3; out.append((name, t * np.diag([-2, 1, 1])))
    for rho_pc in (1e2, 1e4):          # M4 Plummer cores, Msun / pc^3
        h = 4 * np.pi * G * rho_pc * MSUN / PC ** 3; out.append(("M4 core", np.diag([h, h, h]) / 3))
    rh = (2 * G * MSUN / max(Ts - T_HOST, 1e-40)) ** (1 / 3)       # M3: the Sun at the tide key's half point
    t = G * MSUN / rh ** 3; out.append(("M3 Sun half point", t * np.diag([-2, 1, 1])))
    return out
JET_CACHE = {}
def jet_health(kind, shape, Ts, n=1.0, f="canonical"):
    k = (kind, shape, Ts, n, f)
    if k in JET_CACHE: return JET_CACHE[k]
    worst, where = -np.inf, None
    for w in ((0.01, 0.003) if shape == "step" else (None,)):
        Sf = Sshape(shape, Ts, n, w if w else 0.01)
        for name, H in media(Ts, f):
            sc = max(np.max(np.abs(H)), Ts)
            for v in DIRS:
                N = Nq(kind, Sf, H, v, sc) * Ts ** 2      # dimensionless
                if N > worst: worst, where = N, name
    ok = worst <= 1e-9
    JET_CACHE[k] = dict(ok=ok, Nmax=float(worst), where=where)
    return JET_CACHE[k]
GW_CACHE = {}
def gradkey_wellposed(gstar, a0, w=0.01, increasing=False):
    kk = (gstar, a0, w, increasing)
    if kk in GW_CACHE: return GW_CACHE[kk]
    GW_CACHE[kk] = _gradkey(gstar, a0, w, increasing); return GW_CACHE[kk]
def _gradkey(gstar, a0, w=0.01, increasing=False):
    """d(nu_eff y)/dy > 0, nu_eff = 1 + S(y)(nu - 1); S = 1 below g*, 0 above (or the reverse when increasing)."""
    y = np.logspace(-6, 8, 20001); ys = gstar / a0; out = True
    for ww in (w, 0.003):
        L = 1 / (1 + np.exp(np.clip(np.log(y / ys) / ww, -700, 700)))
        S = 1 - L if increasing else L
        f = (1 + S * (nu_law(y) - 1)) * y
        out = out and bool(np.all(np.diff(f) > 0))
    return out

# NOGO2 control: M1 rows through the jet engine (n = 1, full key, sheet at h = T*)
NG = json.load(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09/NOGO2/nogo2_core.json")))
emax = 0.0
for row in NG["T2_M1_rows"]:
    Ts = row["Tstar"]; Sf = Sshape("smooth", Ts, 1.0); H = np.diag([Ts, 0, 0])
    N1 = Nq("full", Sf, H, np.array([1.0, 0, 0]), Ts)
    # cylinder reading of NOGO2 (sheet tau, q = 1/2): the closed form through the same S
    K = Kfun("full", H); h = 1e-4 * K
    S1 = (Sf(K + h) - Sf(K - h)) / (2 * h); S2 = (Sf(K + h) - 2 * Sf(K) + Sf(K - h)) / h ** 2; TF = K - T_HOST
    Nc = 0.5 * (S2 * (2 / 3) * 0.5 + S1 * (2 / 3) * 0.5 / TF)
    emax = max(emax, abs(N1 / row["N_sheet"] - 1), abs(Nc / row["N_cyl"] - 1))
check("K_NOGO2", emax <= 1e-6, f"jet engine reproduces NOGO2's M1 rows N(1), N(1/2) at all four T*: max rel {emax:.2e} (line 1e-6)")

# ================================================================== (iii) GW speed
PHI_S = None
def gw_dev(C, W):
    global PHI_S
    if C in ("Q", "A"): return abs(1 / math.sqrt(1 - W[0]) - 1)
    if C == "K": return 0.0
    if C == "N": return None
    if C == "D":
        if PHI_S is None:
            Mmw = 1e11 * MSUN; PHI_S = math.sqrt(G * Mmw * A0["canonical"]) * math.log(10) / 299792458.0 ** 2   # 10 -> 100 kpc
        return 2 * PHI_S
    raise ValueError(C)

# ================================================================== the grammar
CARR = ["K", "D", "Q", "A", "N"]; FS = ["simple", "standard", "exp", "deep", "flipped"]
EXT = {"K": ["even", "odd", "newton"], "D": ["even", "odd", "newton"], "Q": ["na"], "A": ["na"], "N": ["na"]}
WS = {"Q": [(c13, c14) for c13 in (0.0, 1e-3) for c14 in (0.0, 1e-6, 1e-3)]}; WS["A"] = WS["Q"]
for c in ("K", "D", "N"): WS[c] = [None]
XS_ = ["none", "rules", "action"]; SIGNS = [1, -1]
def keys(f):
    out = [("none", None)] + [("Lstep", l) for l in LG_LABELS[1:]] + [("Tstep", t) for t in TLAB] + [("Ls", 6.978)]
    ts_pts = {"canonical": [(0.7, 4.22e-26), (0.7, 5.62e-26), (1.0, 3.65e-26), (1.0, 4.22e-26)],
              "alt": [(0.7, 4.22e-26), (0.7, 5.62e-26), (1.0, 2.98e-26), (1.0, 3.16e-26)]}[f]
    out += [("Ts", p) for p in ts_pts] + [("R", t) for t in TLAB] + [("Gk", g) for g in GSTAR] + [("V", al) for al in (1e-7, 1e-6, 1e-5)]
    out += [("LG", (hi, lo, gs)) for hi in LG_LABELS for lo in LG_LABELS for gs in GSTAR]
    return out
P("\ngrammar: carriers " + ",".join(CARR) + "; F " + ",".join(FS) + "; keys: none, Lstep 80, Tstep 33, Ls 1, Ts 4, R 33, Gk 10, V 3, LG 65,610")

# ================================================================== member-level evaluation (memoised by the axes each filter reads)
C1 = {}; C2 = {}; C3 = {}; CARD = {}
def f1(C, F, s, key, sc, X, f):
    ct = "Q" if C == "Q" else ("N" if C == "N" else "KDA")       # (i) reads only the carrier's static type
    k = (ct, F, s, key if key != "LG" else "LGlo", sc if key != "LG" else sc[1], X, f)
    if k not in C1: C1[k] = law_dev(C, F, s, key, sc, X, f, mut=MUT and key == "Lstep")
    return C1[k]
def health(C, F, E, key, sc, f):
    k = (C, F, E, key, (sc[0] == sc[1], LVAL[sc[0]] > LVAL[sc[1]], sc[2]) if key == "LG" else sc, f)
    if k in C2: return C2[k]
    prov = False; why = []; ok = True; critA = None
    if C in ("K", "D"):
        h = kinetic_health(F, E); critA = h["critA"]
        if not h["H3"]: ok = False; why.append(f"kinetic H1 {h['H1']} H2 {h['H2']} (P_X min {h['PXmin']:.3g})")
        if C == "D": prov = True; why.append("vector sector NOT EVALUATED")
    elif C == "A": prov = True; why.append("AeST sector NOT EVALUATED")
    elif C == "N":
        y = np.logspace(-6, 8, 2001); ok = ok and bool(np.all(np.diff(nu_of(F, y) * y) > 0)) and F != "flipped"
        if not ok: why.append("QUMOND nu y not increasing")
    elif C == "Q":
        if F != "simple": ok = False; why.append("Q record graded for the law's F only (F dies at (i) anyway)")
    if ok:
        if key in ("Tstep", "Ts") and C == "Q": ok = False; why.append("GHOST (NOGO2 theorem 1, GMA1)")
        elif key == "Ls" and C == "Q": prov = True; why.append("filter lift in Q with aether couplings NOT EVALUATED (VFR1 check: provisional pass, was UNSTABLE (SFR1))")
        elif key in ("Tstep", "Ts", "R"):
            kind = "trace" if key == "R" else "full"
            if key == "Ts": jh = jet_health(kind, "smooth", sc[1], sc[0], f)
            else: jh = jet_health(kind, "step", TVAL[sc], 1.0, f)
            if not jh["ok"]: ok = False; why.append(f"jet growth N*T*^2 {jh['Nmax']:.3g} in {jh['where']}")
        elif key == "Gk":
            if not gradkey_wellposed(sc, A0[f]): ok = False; why.append("gradient key ill-posed (d(nu_eff y)/dy < 0)")
        elif key == "LG":
            hi, lo, gs = sc
            if hi != lo and LVAL[hi] > LVAL[lo]:
                if not gradkey_wellposed(gs, A0[f]): ok = False; why.append("LG field switch ill-posed")
            if C != "Q" and ok: prov = True; why.append("length part NOT EVALUATED outside Q")
        elif key == "Lstep" and C != "Q": prov = True; why.append("length screen NOT EVALUATED outside Q")
        elif key == "Ls": prov = True; why.append("filter lift NOT EVALUATED outside Q")
    C2[k] = dict(ok=ok, prov=prov, why="; ".join(why), critA=critA)
    return C2[k]
def worst(ws): return "FAILS" if "FAILS" in ws else ("NOT GRADED" if "NOT GRADED" in ws else "PASSES")
def class_labels(key, sc, f):
    """effective JGS1 labels per class (Sun, WB, P4, SP)."""
    if key == "none" or key == "R": return {c: ["0"] for c in ("Sun", "WB", "P4", "SP")}
    if key == "Lstep": return {c: [sc] for c in ("Sun", "WB", "P4", "SP")}
    if key == "Tstep": return {c: [sc] for c in ("Sun", "WB", "P4", "SP")}
    if key == "LG":
        hi, lo, gs = sc; out = {}
        for c, (a, b) in GE[f].items():
            s = set()
            if b >= gs: s.add(hi)
            if a < gs: s.add(lo)
            out[c] = sorted(s)
        return out
    if key == "V": return {c: [label_down(math.sqrt(G * M_CLASS[c] * MSUN / A0[f]) * math.sqrt(sc / 2))] for c in M_CLASS}
    if key == "Gk": return {c: [label_down(math.sqrt(G * M_CLASS[c] * MSUN / sc))] for c in M_CLASS}
    raise ValueError(key)
def card(C, F, E, W, key, sc, X, f, gw, hl):
    k = (C, W, key, sc, X, f, hl["ok"], hl["prov"])
    if k in CARD: return CARD[k]
    r = {}
    covkey = key == "none" or (C == "Q" and key in ("Lstep", "Tstep", "Ts", "Ls"))
    g0a = "PASSES" if (C in ("K", "D", "Q", "A") and covkey) else ("FAILS" if C == "N" else "NOT GRADED")
    g0b = "FAILS" if X == "rules" else "PASSES"
    r["G0"] = worst([g0a, g0b])
    if key == "Ls":
        w = RG[f]; r.update(G1=w["G1"], G2=w["G2"], G3=w["G3"], G6=w["G6"]); g10a = w["G10a"]; lmax = 6.978e3 * AU
    elif key == "Ts":
        r.update(G1="PASSES", G2="PASSES", G3="PASSES", G6="FAILS"); g10a = "PASSES"; lmax = 0.0   # SGS1/TSS1 template words
    else:
        lab = class_labels(key, sc, f); cw = CW[f]
        r["G1"] = worst([cw[l]["G1"] for l in lab["Sun"]]); r["G3"] = worst([cw[l]["G3"] for l in lab["Sun"]])
        r["G2"] = worst([cw[l]["G2R"] for l in lab["WB"]]); r["G6"] = worst([cw[l]["G6"] for l in lab["P4"]])
        g10a = worst([cw[l]["G10a"] for l in lab["SP"]]); lmax = max(LVAL.get(l, 0.0) for v in lab.values() for l in v)
    r["G4"] = "NOT GRADED" if gw is None else ("PASSES" if gw <= LINE_CT else "FAILS")
    r["G5"] = {"K": "FAILS", "D": "PASSES", "A": "PASSES", "Q": "PASSES", "N": "NOT GRADED"}[C]
    r["G7"] = "PASSES"
    r["G8"] = "PASSES" if (hl["ok"] and not hl["prov"]) else ("NOT GRADED" if hl["ok"] else "FAILS")
    r["G9"] = {"K": "PASSES", "A": "FAILS", "D": "NOT GRADED", "N": "NOT GRADED"}.get(C) if C != "Q" else \
        ("PASSES" if (W[0] == 0 and 4 * W[1] <= LINE_A1) else "FAILS")
    r["G10"] = worst([g10a, "FAILS"]); r["G11"] = "FAILS"
    r["G12"] = "PASSES" if lmax <= LMAX_PC * PC * (1 + 1e-9) else "NOT GRADED"
    r["G13"] = "FAILS"; r["G14"] = "FAILS" if X == "none" else "PASSES"
    r["G15"] = "NOT DECIDED"; r["G16"] = "NOT DECIDED" if lmax <= LMAX_PC * PC * (1 + 1e-9) else "NOT GRADED"
    row = tuple(r[g] for g in ROWS)
    CARD[k] = row
    return row
def tally(row): return tuple(sum(1 for w in row if w == t) for t in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED"))

# ================================================================== enumeration
STATE = json.load(open(CK)) if os.path.exists(CK) else {}
RES["footings"] = {}
for f in FOOT:
    KEYS = keys(f)
    tot = sum(len(EXT[c]) * len(FS) * len(WS[c]) for c in CARR) * len(KEYS) * len(XS_) * len(SIGNS)
    P(f"\n================ [{f}] a0 {A0[f]:.4e}; members {tot:,}")
    if f in STATE: RES["footings"][f] = STATE[f]; P("  (from checkpoint)"); continue
    cnt = dict(total=0, stop_i=0, stop_ii=0, stop_iii=0, prov_ii=0, graded=0)
    per_carrier = {c: dict(total=0, stop_i=0, stop_ii=0, stop_iii=0, graded=0, best=None) for c in CARR}
    kill_i, kill_ii = {}, {}; groups = {}; ever_pass = set(); n_fb = 0
    tie_parts = {}; opt_best = {}; together = {}
    for C in CARR:
        for F, E, W in itertools.product(FS, EXT[C], WS[C]):
            if STOP["flag"]: dump(CK, STATE); P("SIGTERM: checkpoint written"); sys.exit(143)
            gw = gw_dev(C, W)
            for X, s in itertools.product(XS_, SIGNS):
                for key, sc in KEYS:
                    cnt["total"] += 1; pc = per_carrier[C]; pc["total"] += 1
                    d = f1(C, F, s, key, sc, X, f)
                    if not d <= LINE_LAW:
                        cnt["stop_i"] += 1; pc["stop_i"] += 1; kk = f"{C}|{F}|s{s}|{X}|{key}"; kill_i[kk] = kill_i.get(kk, 0) + 1; continue
                    hl = health(C, F, E, key, sc, f)
                    if not hl["ok"]:
                        cnt["stop_ii"] += 1; pc["stop_ii"] += 1; kk = f"{C}|{key}|{hl['why'][:60]}"; kill_ii[kk] = kill_ii.get(kk, 0) + 1; continue
                    if hl["prov"]: cnt["prov_ii"] += 1
                    if gw is not None and gw > LINE_CT:
                        cnt["stop_iii"] += 1; pc["stop_iii"] += 1; continue
                    row = card(C, F, E, W, key, sc, X, f, gw, hl); t = tally(row)
                    cnt["graded"] += 1; pc["graded"] += 1
                    for g, w in zip(ROWS, row):
                        if w == "PASSES": ever_pass.add(g)
                    if pc["best"] is None or (t[0], -t[1], -t[3]) > (pc["best"][0], -pc["best"][1], -pc["best"][3]): pc["best"] = list(t)
                    if (C, F, W, X, s, key, sc) == ("Q", "simple", (0.0, 0.0), "rules", 1, "Lstep", "25pc"): n_fb += 1
                    rw = dict(zip(ROWS, row))
                    if t == (10, 5, 2, 0):
                        tk = f"{C}|{key}|W{W}|X {X}|s{s}" + (f"|hi==lo {sc[0] == sc[1]}" if key == "LG" else "")
                        tie_parts[tk] = tie_parts.get(tk, 0) + 1
                    ot = (t[0] + t[3], t[1], t[2], 0)          # information: every NOT GRADED read as PASSES
                    if C not in opt_best or ot > tuple(opt_best[C]["tally"]): opt_best[C] = dict(tally=list(ot), example=f"{F} {E} W{W} X {X} s{s} {key} {sc}")
                    for a_, b_ in (("G2", "G6"), ("G2", "G1"), ("G2", "G8"), ("G2", "G5"), ("G2", "G9")):
                        if rw[a_] == "PASSES" and rw[b_] == "PASSES": together[f"{a_}&{b_}|{C}"] = together.get(f"{a_}&{b_}|{C}", 0) + 1
                    gk = "|".join(row)
                    if gk not in groups: groups[gk] = dict(row=dict(zip(ROWS, row)), tally=list(t), n=0, examples=[])
                    gr = groups[gk]; gr["n"] += 1
                    if len(gr["examples"]) < 12: gr["examples"].append(dict(C=C, F=F, E=E, W=W, X=X, s=s, key=key, sc=sc, law_dev=d, why=hl["why"]))
        P(f"  carrier {C}: {per_carrier[C]}  (peak RSS {peak_gb():.3f} GB, {time.time() - T0:.0f} s)")
    assert cnt["total"] == tot
    def score(t): return (t[0], -t[1], -t[3])
    gl = sorted(groups.values(), key=lambda g: score(g["tally"]), reverse=True)
    fb = tuple(FRZ_ROW[g] for g in ROWS)
    formb_t = tally(fb)
    beats = [g for g in gl if g["tally"][0] >= 11 and g["tally"][1] <= 5 and g["tally"][3] == 0]
    ties = [g for g in gl if tuple(g["tally"]) == formb_t]
    if beats: word = "BEATS FORM B"
    elif sum(g["n"] for g in ties) - n_fb > 0: word = "TIES"
    else: word = "NO MEMBER BEATS FORM B IN THIS GRAMMAR"
    never = [g for g in ROWS if g not in ever_pass]
    P(f"  funnel: {cnt}")
    P(f"  top (i) kills: {sorted(kill_i.items(), key=lambda t: -t[1])[:8]}")
    P(f"  top (ii) kills: {sorted(kill_ii.items(), key=lambda t: -t[1])[:10]}")
    P(f"  best groups:")
    for g in gl[:8]:
        e = g["examples"][0]
        P(f"    tally {g['tally']} n {g['n']:,}: e.g. {e['C']} {e['F']} {e['E']} W{e['W']} X {e['X']} s{e['s']} {e['key']} {e['sc']}; "
          + " ".join(f"{k}:{v[0]}" for k, v in g["row"].items() if v != FRZ_ROW[k]))
    P(f"  rows that pass for no graded member: {never}")
    P(f"  WORD [{f}]: {word}  (beating groups {len(beats)}, tying groups {len(ties)}, tying members {sum(g['n'] for g in ties):,})")
    P(f"  tie composition: {tie_parts}")
    P(f"  (information, post hoc) optimistic ceiling per carrier, NOT GRADED read as PASSES: {opt_best}")
    P(f"  (information, post hoc) G2 passing together with: {together}")
    # Pal 4 class-mass sensitivity (frozen: x/÷ 3) for the V and Gk mappings
    sens = {}
    for fac in (1 / 3, 1, 3):
        M_CLASS["P4"] = 3e4 * fac
        sens[f"{fac:.3g}"] = dict(V=[class_labels("V", al, f)["P4"] for al in (1e-7, 1e-6, 1e-5)], Gk=[class_labels("Gk", g, f)["P4"] for g in GSTAR])
    M_CLASS["P4"] = 3e4
    P(f"  Pal 4 mass x/÷3: effective P4 labels {sens}")
    STATE[f] = dict(n_formb_exact=n_fb, tie_parts=tie_parts, optimistic=opt_best, together=together, p4_sensitivity=sens, total=tot, funnel=cnt, per_carrier=per_carrier, kill_i=kill_i, kill_ii=kill_ii,
                    groups=gl[:60], n_groups=len(gl), word=word, never=never, formb_tally=list(formb_t),
                    ties=[dict(tally=g["tally"], n=g["n"], examples=g["examples"]) for g in ties],
                    beats=[dict(tally=g["tally"], n=g["n"], row=g["row"], examples=g["examples"]) for g in beats])
    RES["footings"][f] = STATE[f]; dump(CK, STATE)

# ================================================================== controls
P("\n================ controls")
for f in FOOT:
    # K0-formB: planted form B
    hl = health("Q", "simple", "na", "Lstep", "25pc", f); d = f1("Q", "simple", 1, "Lstep", "25pc", "rules", f)
    row = card("Q", "simple", "na", (0.0, 0.0), "Lstep", "25pc", "rules", f, gw_dev("Q", (0.0, 0.0)), hl) if (d <= LINE_LAW and hl["ok"]) else None
    ok = row is not None and row == tuple(FRZ_ROW[g] for g in ROWS)
    check(f"K0_formB_{f}", ok, f"planted form B: (i) {d:.2e}, (ii) {hl['ok']}, row {'= FRZ1 (10/5/2/0)' if ok else row}")
    d = f1("K", "simple", 1, "none", None, "none", f); h = kinetic_health("simple", "newton")
    row = card("K", "simple", "newton", None, "none", None, "none", f, gw_dev("K", None), health("K", "simple", "newton", "none", None, f))
    rw = dict(zip(ROWS, row))
    ok = d <= 1e-12 and h["H3"] and not h["critA"] and rw["G4"] == "PASSES" and all(rw[g] == "FAILS" for g in ("G1", "G3", "G5", "G14"))
    check(f"K0_AQUAL_{f}", ok, f"planted AQUAL: law dev {d:.1e}; H1-H3 {h['H3']}; criterion A {h['critA']} (c^2 max {h['c2max']:.3f}); "
          f"G1 {rw['G1']} G3 {rw['G3']} G4 {rw['G4']} G5 {rw['G5']} G14 {rw['G14']}")
    kf = dict(standard=f1("Q", "standard", 1, "Lstep", "25pc", "rules", f), exp=f1("Q", "exp", 1, "Lstep", "25pc", "rules", f),
              deep=f1("Q", "deep", 1, "Lstep", "25pc", "rules", f), flipped=f1("K", "flipped", 1, "none", None, "rules", f),
              action_Q=f1("Q", "simple", 1, "Lstep", "25pc", "action", f))
    check(f"K_filter_i_{f}", all(v > LINE_LAW for v in kf.values()), "standard, exp, deep, flipped, Q action-only killed at (i): " + ", ".join(f"{k} {v:.3g}" for k, v in kf.items()))
    check(f"K_filter_ii_{f}", (not health("Q", "simple", "na", "Tstep", "T-203", f)["ok"]) and (not health("K", "simple", "newton", "R", "T-203", f)["ok"])
          and (not kinetic_health("simple", "even")["H1"]), "Tstep in Q (GMA1), R in K (sheet), even extension (FRW ghost) killed at (ii)")
    check(f"K_filter_iii_{f}", gw_dev("Q", (1e-3, 0.0)) > LINE_CT and gw_dev("D", None) > LINE_CT,
          f"c13 = 1e-3 -> |dc/c| {gw_dev('Q', (1e-3, 0.0)):.2e}; D -> {gw_dev('D', None):.2e} (PA6 KA0c: 2 x 4.45e-7)")
if MUT:
    P("MUTATE: Lstep inverted (screen OUTSIDE L); K0_formB must FAIL")
    k0 = [c for c in FAILS if c.startswith("K0_formB")]
    FAILS[:] = [c for c in FAILS if not c.startswith("K0_formB")]
    check("MUTATE_bites", len(k0) == 2, f"K0_formB failed on {len(k0)} of 2 footings under the mutant")
for f in FOOT: RES["footings"][f]["controls"] = [c for c in FAILS if f in c]
if os.path.exists(CK) and not FAILS: os.remove(CK)
finish(1 if FAILS else 0)
