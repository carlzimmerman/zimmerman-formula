#!/usr/bin/env python3
"""TWR1: CQ1's tidal-threshold / Vainshtein screen with the globulars out of the window; G2 through the registered pipeline.
Criteria TWR1_CRITERIA.md (committed alone first). OMP_NUM_THREADS=1 nice -n 15 python3 -I -B twr1.py [--mutate]
Read only: CW1's cw1.py (Solver, nu, planets; exec'd from source, never run), the frozen DR4 pipeline (imported),
cq1.json, p4r1.json, cw1.json, outcome_map_dr4.out. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import contextlib, hashlib, inspect, io, json, math, os, resource, signal, sys, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22")
MUT = "--mutate" in sys.argv; SFX = "_MUTATE" if MUT else ""; OUT = []; RES = dict(lane="TWR1", mutate=MUT); FAILS = []
def P(s=""): print(s, flush=True); OUT.append(s)
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES.setdefault("checks", {})[name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *_: STOP.__setitem__("flag", True))
P(f"TWR1{'  [MUTATE: screen inequality reversed]' if MUT else ''}; kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing")

# ---------------- pins ----------------
PINS = {"cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py": "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc",
        "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
        "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json": "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
        "closure_2026_12_08/P4R1_pal4_robustness/p4r1.json": "93e73682a4d87df7eaf936a6c2c4f2b875ee3e807f40e4bb1ab4e8d15778f7af"}
INFO_PINS = ["cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json", "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out"]
sha = lambda p_: hashlib.sha256(open(os.path.join(REPO, p_), "rb").read()).hexdigest()
for p_, h in PINS.items():
    got = sha(p_); P(f"pin {p_}: {got[:16]}... {'OK' if got == h else 'MISMATCH'}")
    if got != h: sys.exit("pinned input changed; stop")
RES["pins"] = dict(PINS, **{p_: sha(p_) for p_ in INFO_PINS}); [P(f"info pin {p_}: {RES['pins'][p_][:16]}...") for p_ in INFO_PINS]
CQ1 = json.load(open(os.path.join(REPO, "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")))
CW1J = json.load(open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json")))
P4 = json.load(open(os.path.join(REPO, "closure_2026_12_08/P4R1_pal4_robustness/p4r1.json")))

G, MS, AU, CL = 6.6743e-11, 1.98892e30, 1.495978707e11, 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GCAS, GPRI = 2.32e-10, 1.9e-10; HEES, PARK = 9.0e-27, 5.2e-27; T_HOST = 9.078628914060305e-30
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}; G15 = {"canonical": (1.1375, 0.0629), "alt": (1.1575, 0.0572)}
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}

# ---------------- CW1's solver with CQ1's one line ----------------
SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py")).read()
NU_SRC = SRC[SRC.index("if MUT:\n    nu = lambda"):SRC.index("# ---------------- the solver ----------------")]
SOL_SRC = SRC[SRC.index("def legendre(L, mu):"):SRC.index("def interp2(")]
PL_SRC = SRC[SRC.index('PL = json.load(open(os.path.join(RB, "RQ3_acceptance_v2'):SRC.index("KS = list(range(")]
ANCHOR = "        Fr = (nf - 1) * gfr - (nue - 1) * eta * M; Ft = -(nf - nue) * eta * ST * np.ones_like(X)\n"
ADD = "        if getattr(s, 'rscr', 0.0) > 0: Fr = np.where(X < s.rscr, 0.0, Fr); Ft = np.where(X < s.rscr, 0.0, Ft)   # CQ1's one option\n"
if MUT: ADD = ADD.replace("X < s.rscr", "X > s.rscr")
assert SOL_SRC.count(ANCHOR) == 1
def build(src):
    ns = dict(np=np, math=math, brentq=brentq, erf=erf, CubicSpline=CubicSpline, MUT=False, json=json, os=os, RB=RB, AU=AU)
    exec(compile(NU_SRC, "cw1.py:nu", "exec"), ns); exec(compile(src, "cw1.py:Solver", "exec"), ns); exec(compile(PL_SRC, "cw1.py:planets", "exec"), ns); return ns
NS, NS0 = build(SOL_SRC.replace(ANCHOR, ANCHOR + ADD)), build(SOL_SRC); eta_newton, nu, planets = NS["eta_newton"], NS["nu"], NS["planets"]
class Screened(NS["Solver"]):
    def __init__(s, eta, form="PQ", rscr=0.0, **k): s.rscr = rscr; super().__init__(eta, form, **k)
def qcurve(sv):
    """q with F zeroed at nodes below k (the screen) or, under MUTATE, above k: CW1's C2 = 0.6 trapz(d_2/x, u) restricted."""
    f = (sv.a[:, 2] - 2 * sv.b[:, 2]) / sv.x; seg = 0.5 * sv.du * (f[:-1] + f[1:])
    if not MUT:
        tail = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]]); c2 = 0.6 * (tail + 0.5 * sv.du * f); c2[0] = 0.6 * tail[0]
    else:
        head = np.concatenate([[0.0], np.cumsum(seg)]); c2 = 0.6 * (head + 0.5 * sv.du * f); c2[-1] = 0.6 * head[-1]
    return 2 * np.abs(c2)

# ---------------- KG: the l = 0 field is local, so the screened gamma_avg is a step ----------------
P("\n== KG: patched solver's l = 0 coefficient vs the step")
eg = 0.0
for foot, a0 in A0.items():
    eta = eta_newton(GPRI, a0); base = NS0["Solver"](eta, "PQ")
    for rs in (0.3, 0.73, 2.0):
        sv = Screened(eta, "PQ", rscr=rs); inside = (sv.x > rs) if MUT else (sv.x < rs)
        step = np.where(inside, 0.0, base.a[:, 0]); eg = max(eg, float(np.max(np.abs(sv.a[:, 0] - step) / np.maximum(np.abs(base.a[:, 0]), 1e-300))), float(np.max(np.abs(sv.gr[:, 0] - sv.a[:, 0]))))
check("KG", eg <= 1e-12, f"screened a_0 = unscreened a_0 outside, 0 inside; g_r,0 = a_0 at nodes; max rel {eg:.1e} (line 1e-12)")

# ---------------- K0a, K1, G1 Cassini ----------------
P("\n== G1 Cassini (eta from 2.32e-10 inverted; CQ1's x_s,min rule)")
def xsmin(sv, line, rM, a0):
    qk = qcurve(sv); qp = line / (1.5 * a0 / rM); ok = qk <= qp; bad = np.where(~ok)[0]; k = int(bad.max() + 1) if bad.size else 0
    return float(sv.x[min(k, sv.x.size - 1)]), qk, qp
CAS = {}; e0, e1 = 0.0, 0.0
for foot, a0 in A0.items():
    rM = math.sqrt(G * MS / a0); eta = eta_newton(GCAS, a0); sv = Screened(eta, "PQ"); qpark = PARK / (1.5 * a0 / rM)
    plain = sv.q() / qpark; e0 = max(e0, abs(plain / CQ1["PQ_plain_x_ceiling"][foot] - 1))
    xs_p, qk, _ = xsmin(sv, PARK, rM, a0); xs_h, _, qh = xsmin(sv, HEES, rM, a0); e1 = max(e1, abs(xs_p / CQ1["G1_G2"][foot]["x_s_min"] - 1))
    dir_h = Screened(eta, "PQ", rscr=xs_h).q() / qh
    sv2 = Screened(1.778e-10 / a0, "PQ"); xs_h2, _, _ = xsmin(sv2, HEES, rM, a0); xs_p2, _, _ = xsmin(sv2, PARK, rM, a0)
    Th = lambda xs: 2 * G * MS / (xs * rM) ** 3
    CAS[foot] = dict(rM_AU=rM / AU, plain_x_park=plain, x_s_park=xs_p, x_s_hees=xs_h, direct_q_over_hees_at_xs=dir_h, T_hi_hees=Th(xs_h), T_hi_park=Th(xs_p),
                     r_s_hees_AU=xs_h * rM / AU, r_s_park_AU=xs_p * rM / AU, x_s_hees_g1778=xs_h2, x_s_park_g1778=xs_p2, T_hi_hees_g1778=Th(xs_h2), T_hi_park_g1778=Th(xs_p2))
    P(f"  [{foot}] r_M {rM / AU:.0f} AU; plain {plain:.6g} x Park; x_s,min Park {xs_p:.6f} (cq1 {CQ1['G1_G2'][foot]['x_s_min']:.6f}), Hees {xs_h:.6f} ({xs_h * rM / AU:.0f} AU; direct q there {dir_h:.3f} x Hees)")
    P(f"      T* upper: Hees {Th(xs_h):.4g}, Park {Th(xs_p):.4g} s^-2;  beside, g_ext 1.778e-10 as Newtonian: x_s Hees {xs_h2:.4f} -> {Th(xs_h2):.4g}, Park {xs_p2:.4f} -> {Th(xs_p2):.4g}")
check("K0a", e0 <= 1e-9, f"rscr = 0 plain Cassini equals cq1.json (6.063 / 6.601 x Park), max rel {e0:.1e} (line 1e-9)")
check("K1", e1 <= 1e-9, f"x_s,min at Park's line equals cq1.json 0.732825 / 0.841395, max rel {e1:.1e} (line 1e-9)")
RES["G1"] = CAS

# ---------------- windows ----------------
P("\n== Windows (lows from cq1.json; Cassini from this run; planets from cq1.json)")
FAM = {"i": "i_tidal", "ii": "ii_vainshtein"}; WIN = {}
for foot in A0:
    for fam, key in FAM.items():
        w = CQ1["windows"][foot][key]["no_G3"]; lows = [tuple(l_) for l_ in w["lows"]]; pl = [h for h in w["highs"] if h[0].startswith("G2 planets")][0]
        for line, thi in (("hees", CAS[foot]["T_hi_hees"]), ("park", CAS[foot]["T_hi_park"])):
            highs = [("G1 Cassini (" + line + ")", thi), ("G3 planets (cq1)", pl[1])]; lo = max(lows, key=lambda t: t[1]); hi = min(highs, key=lambda t: t[1])
            WIN[f"{foot}|{fam}|{line}"] = dict(lo=lo, hi=hi, open=bool(lo[1] < hi[1]), lows=lows, highs=highs)
        wh = WIN[f"{foot}|{fam}|hees"]; wp = WIN[f"{foot}|{fam}|park"]
        ell = lambda T: CL / math.sqrt(T) / 3.0857e19
        P(f"  [{foot}] ({fam}) Hees: [{wh['lo'][1]:.4g}, {wh['hi'][1]:.4g}] s^-2 {'OPEN' if wh['open'] else 'CLOSED'} ({wh['lo'][0]} / {wh['hi'][0]})"
          + (f"; ell {ell(wh['hi'][1]):.2f}-{ell(wh['lo'][1]):.2f} kpc" if fam == "ii" else "") + f";  Park: [{wp['lo'][1]:.4g}, {wp['hi'][1]:.4g}]")
RES["windows"] = WIN

# ---------------- G3 planets on the screened solver ----------------
P("\n== G3 planets (monopole anomaly; CZ3 Z and Q2 r beside)")
G3 = {}
def g3row(foot, a0, T):
    rM = math.sqrt(G * MS / a0); eta = eta_newton(GCAS, a0); rs = (2 * G * MS / (T - T_HOST)) ** (1 / 3); sv = Screened(eta, "PQ", rscr=rs / rM)
    an = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) * G * MS / (r * AU) ** 2 for nm, (r, _) in PLAN.items()}
    Q2 = sv.q() * 1.5 * a0 / rM; z = planets(sv, a0)
    return dict(T=T, r_s_AU=rs / AU, anomaly=an, ratio={nm: an[nm] / PLAN[nm][1] for nm in PLAN}, pass_=all(an[nm] <= PLAN[nm][1] for nm in PLAN),
                Q2=Q2, Q2r={nm: Q2 * PLAN[nm][0] * AU for nm in PLAN}, cz3_worstZ=max(z.values()))

# ---------------- the pipeline (read only) with the population's own masses ----------------
P("\n== Frozen DR4 pipeline, imported read only")
sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep")); import wide_binary_pipeline as wbp; sys.path.pop(0)
MP_SRC = inspect.getsource(wbp.make_population); OLDL = "                g_true=g_true[sel],\n"; NEWL = "                g_true=g_true[sel], Mt=Mt[sel], M1=M1[sel], r3d=r3d[sel],\n"
assert MP_SRC.count(OLDL) == 1
GNS = dict(wbp.__dict__); exec(compile(MP_SRC.replace(OLDL, NEWL), "wide_binary_pipeline.py:make_population(+masses)", "exec"), GNS); make_pop = GNS["make_population"]
ra, rb_ = np.random.default_rng(7), np.random.default_rng(7); pa = wbp.make_population(200_000, ra, dr4=True); pb = make_pop(200_000, rb_, dr4=True)
kp = all(np.array_equal(pa[k], pb[k]) for k in pa) and ra.bit_generator.state == rb_.bit_generator.state and set(pb) - set(pa) == {"Mt", "M1", "r3d"}
check("KP", kp, f"patched make_population: {len(pa)} original keys bit-identical, rng state identical, adds Mt / M1 / r3d")
GP, MSP = wbp.G, wbp.MSUN
SPQ = {foot: Screened(eta_newton(GPRI, a0), "PQ") for foot, a0 in A0.items()}
def gam_pair(pop, foot, T, variant="S"):
    """TWR1's per-pair boost: T = 0 no screen, inf all screened. S: CQ1's screen (step); V1: heavier star's mass; V2: phantom density zeroed."""
    a0 = A0[foot]; x = (pop["g_true"] / a0) ** -0.5; gpq = SPQ[foot].gamma_avg(x)
    if T == 0: rs = np.zeros_like(x)
    elif math.isinf(T): rs = np.full_like(x, np.inf)
    else: rs = (2 * GP * (pop["M1"] if variant == "V1" else pop["Mt"]) * MSP / (T - T_HOST)) ** (1 / 3)
    scr = (pop["r3d"] > rs) if MUT else (pop["r3d"] < rs)
    if variant == "V2" and 0 < T < np.inf:
        xs = rs / np.sqrt(GP * pop["Mt"] * MSP / a0); gpq = gpq - (SPQ[foot].gamma_avg(xs) - 1)
    return np.where(scr, 1.0, gpq), float(np.mean(scr))
def vt_custom(pop, gv):
    vX = (gv * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.); vY = (gv * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.); return np.hypot(vX, vY) / pop['vc_obs']
PA0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}; ND = 30000; NREAL = 4

# ---------------- replay of CW1's pipeline block (K0b, K2) ----------------
P("replaying CW1's pipeline block in its own random-number order (master 1e6) ...")
rng = np.random.default_rng(20261216); pop_m = make_pop(1_000_000, rng, dr4=True)
with contextlib.redirect_stdout(io.StringIO()):
    MOD = {"canonical": wbp.model_medians(pop_m, wbp.A0_CAN, wbp.GRID, rng), "alt": wbp.model_medians(pop_m, wbp.A0_ALT, wbp.GRID, rng)}
del pop_m
def draw(r_):
    pop = make_pop(int(ND * 2.7), r_, dr4=True); keep = r_.permutation(len(pop['s_obs']))[:ND]; return {k: v[keep] for k, v in pop.items()}
def fit(foot, vt_d, pop, r_):
    with contextlib.redirect_stdout(io.StringIO()): g, sg, med, sgm, cnt = wbp.run_fit(np.log10(pop['g_proj'] / PA0[foot]), vt_d, MOD[foot], r_, "twr1")
    return g
for gi in (1.00, 1.1614): pop = draw(rng); fit("canonical", wbp.vtilde_of(pop, gi, wbp.A0_CAN), pop, rng)
SOLV = {(foot, f): Screened(eta_newton(GPRI, a0), f) for foot, a0 in A0.items() for f in ("LOC3", "LOC1", "E55", "HALF")}
REPLAY = {}; SAVED = {}; same_gv = True
for foot, a0 in A0.items():
    REPLAY[foot] = {}; SAVED[foot] = []
    for f in ("N", "PQ", "LOC3", "LOC1", "E55", "HALF"):
        gs_ = []
        for _ in range(NREAL):
            pop = draw(rng); xt = (pop['g_true'] / a0) ** -0.5
            if f == "N": gam, _ = gam_pair(pop, foot, math.inf); gv = np.sqrt(gam); same_gv &= bool(np.array_equal(gv, np.ones_like(xt))) or MUT
            elif f == "PQ": gam, _ = gam_pair(pop, foot, 0.0); gv = np.sqrt(np.maximum(gam, 0)); same_gv &= bool(np.array_equal(gv, np.sqrt(np.maximum(SPQ[foot].gamma_avg(xt), 0)))) or MUT; SAVED[foot].append(pop)
            else: gv = np.sqrt(np.maximum(SOLV[(foot, f)].gamma_avg(xt), 0))
            gs_.append(fit(foot, vt_custom(pop, gv), pop, rng))
        REPLAY[foot][f] = gs_
    P(f"  [{foot}] " + "; ".join(f"{f} {np.mean(v):.4f} ({' '.join(f'{x:.4f}' for x in v)})" for f, v in REPLAY[foot].items()))
ref = CW1J["pipeline"]["out"]
d0 = max(abs(a - b) for foot in A0 for a, b in zip(REPLAY[foot]["PQ"], ref[foot]["PQ"]["each"]))
d2 = max(abs(a - b) for foot in A0 for a, b in zip(REPLAY[foot]["N"], ref[foot]["N"]["each"]))
dall = max(abs(a - b) for foot in A0 for f in REPLAY[foot] for a, b in zip(REPLAY[foot][f], ref[foot][f]["each"]))
check("K0b", d0 <= 1e-12, f"PQ through TWR1's screen at r_s = 0 reproduces every CW1 realisation, max |d| {d0:.1e}; means {np.mean(REPLAY['canonical']['PQ']):.4f} / {np.mean(REPLAY['alt']['PQ']):.4f} (S4 1.149 / 1.208)")
check("K2", d2 <= 1e-12, f"planted all-Newtonian screen reproduces CW1's N, max |d| {d2:.1e}; means {np.mean(REPLAY['canonical']['N']):.4f} / {np.mean(REPLAY['alt']['N']):.4f} (S4 1.002 / 1.010)")
P(f"  (all six forms replayed: max |d| {dall:.1e}; injection arrays identical to CW1's: {same_gv})")
RES["replay"] = REPLAY

# ---------------- grid ----------------
CK = os.path.join(HERE, f"twr1_ckpt{SFX}.json"); GR = json.load(open(CK)) if os.path.exists(CK) else {}
def ckpt(): json.dump(GR, open(CK, "w"))
def fitkey(set_, foot, var, k, T): return f"{set_}|{foot}|{var}|{k}|{T!r}"
TGRID = [10 ** (k / 8) for k in range(-216, -183)]
def tlist(foot):
    w = WIN[f"{foot}|i|hees"]; wp = WIN[f"{foot}|i|park"]; ext = [w["lo"][1], w["hi"][1], wp["hi"][1], math.sqrt(w["lo"][1] * w["hi"][1])]
    return sorted(set(TGRID + ext)), ext
rngE = np.random.default_rng(20261209); EXT = [draw(rngE) for _ in range(16)]
def gpool(set_, foot, T, var="S"):
    pops = SAVED[foot] if set_ == "S4" else EXT; out = []; fr = []
    for k, pop in enumerate(pops):
        key = fitkey(set_, foot, var, k, T)
        if key not in GR:
            if STOP["flag"]: ckpt(); P("SIGTERM: checkpoint written"); sys.exit(143)
            gam, f_ = gam_pair(pop, foot, T, var); g = fit(foot, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k, 0 if set_ == "S4" else 1]))
            GR[key] = [g, f_]
        out.append(GR[key][0]); fr.append(GR[key][1])
    return float(np.mean(out)), float(np.std(out)), float(np.mean(fr)), out
P("\n== G2: pooled gamma_inf through the pipeline (mean over CW1's 4 PQ populations; common random numbers)")
G2 = {}
for foot in A0:
    ts, ext = tlist(foot); rows = []
    for T in [0.0] + ts + [math.inf]:
        m, s_, fr, each = gpool("S4", foot, T); me, se, _, _ = gpool("EXT", foot, T)
        rows.append(dict(T=T, mean=m, spread=s_, frac_screened=fr, each=each, ext_mean=me, ext_spread=se))
        if len(rows) % 6 == 0: ckpt()
    G2[foot] = dict(rows=rows, ext_points=ext)
    lo_, hi_ = BAND[foot]
    P(f"[{foot}] band {lo_}-{hi_}; PQ (T* 0) {rows[0]['mean']:.4f}; all screened {rows[-1]['mean']:.4f}")
    for r in rows[1:-1]:
        tag = " <window>" if WIN[f"{foot}|i|hees"]["lo"][1] <= r["T"] <= WIN[f"{foot}|i|hees"]["hi"][1] else ""
        P(f"   T* {r['T']:.4g}: gamma {r['mean']:.4f} +- {r['spread']:.4f} (ext {r['ext_mean']:.4f} +- {r['ext_spread']:.4f}), screened {100 * r['frac_screened']:.1f} %{tag}")
ckpt()

# variants at the window points
P("\n== Variants (information): V1 heavier star's mass, V2 phantom density zeroed")
VAR = {}
for foot in A0:
    w = WIN[f"{foot}|i|hees"]; VAR[foot] = []
    for T in [t for t in tlist(foot)[0] if w["lo"][1] <= t <= w["hi"][1]]:
        v1 = gpool("S4", foot, T, "V1"); v2 = gpool("S4", foot, T, "V2"); VAR[foot].append(dict(T=T, V1=v1[0], V2=v2[0], V1_frac=v1[2], V2_frac=v2[2]))
        P(f"  [{foot}] T* {T:.4g}: V1 {v1[0]:.4f} (screened {100 * v1[2]:.1f} %), V2 {v2[0]:.4f}")
ckpt()

# ---------------- words ----------------
P("\n== Words")
def iword(lo, hi, gs, fl, tp):
    if lo > hi: return "NO WINDOW"
    if any(fl <= g <= tp for g in gs): return "WINDOW, G2 IN BAND"
    if all(g < fl for g in gs): return "WINDOW, G2 BELOW BAND"
    if all(g > tp for g in gs): return "WINDOW, G2 ABOVE BAND"
    return "WINDOW, G2 STRADDLES"
WORDS = {}; LEAN = {}
for foot in A0:
    fl, tp = BAND[foot]; rows = G2[foot]["rows"]
    for fam in FAM:
        for line in ("hees", "park"):
            w = WIN[f"{foot}|{fam}|{line}"]; lo, hi = w["lo"][1], w["hi"][1]; inw = [r for r in rows[1:-1] if lo <= r["T"] <= hi]
            gs = [r["mean"] for r in inw]; gse = [r["ext_mean"] for r in inw]
            # bisection across an edge between adjacent window points
            bis = []
            for a, b in zip(inw[:-1], inw[1:]):
                for edge in (fl, tp):
                    if (a["mean"] - edge) * (b["mean"] - edge) < 0 and not (fl <= a["mean"] <= tp) and not (fl <= b["mean"] <= tp):
                        la, lb = math.log(a["T"]), math.log(b["T"])
                        for _ in range(12):
                            lm = 0.5 * (la + lb); gm = gpool("S4", foot, math.exp(lm))[0]; bis.append((math.exp(lm), gm))
                            if fl <= gm <= tp: break
                            if (gm - edge) * (a["mean"] - edge) > 0: la = lm
                            else: lb = lm
            gs_all = gs + [g for _, g in bis]
            wd = "NOT EVALUABLE" if FAILS else iword(lo, hi, gs_all, fl, tp); we = "NOT EVALUABLE" if FAILS else iword(lo, hi, gse, fl, tp)
            if wd != we and not FAILS and not wd.startswith("NO"): wd_print = wd + " (FRAGILE: extended set reads " + we.split(", ")[-1] + ")"
            else: wd_print = wd
            best = max(inw, key=lambda r: r["mean"]) if inw else None
            # integer twin for Lean: T in 1e-30 s^-2 units, gamma x 1e4 (floor)
            ints = dict(lo=int(round(lo * 1e30)), hi=int(round(hi * 1e30)), gs=[int(math.floor(g * 1e4)) for g in gs_all], fl=int(round(fl * 1e4)), tp=int(round(tp * 1e4)))
            iw = "NOT EVALUABLE" if FAILS else iword(ints["lo"], ints["hi"], ints["gs"], ints["fl"], ints["tp"])
            WORDS[f"{foot}|{fam}|{line}"] = dict(word=wd, printed=wd_print, ext_word=we, int_word=iw, bisect=bis, n_points=len(inw),
                best=None if best is None else dict(T=best["T"], gamma=best["mean"], spread=best["spread"], ext=best["ext_mean"], gap_to_floor=fl - best["mean"], frac=best["frac_screened"]),
                ends=None if not inw else dict(lo=dict(T=inw[0]["T"], gamma=inw[0]["mean"]), hi=dict(T=inw[-1]["T"], gamma=inw[-1]["mean"])))
            LEAN[f"{foot}_{fam}_{line}"] = ints
            P(f"  [{foot}] ({fam}) {line}: {wd_print}" + (f"; best T* {best['T']:.4g}: gamma {best['mean']:.4f} +- {best['spread']:.4f} (ext {best['ext_mean']:.4f}), gap to floor {fl - best['mean']:+.4f}" if best else "")
              + ("" if iw == wd else f"  [integer twin reads {iw}]"))
RES["words"] = WORDS; RES["G2"] = G2; RES["variants"] = VAR; RES["lean_ints"] = LEAN

# G3 at window ends and centre
for foot, a0 in A0.items():
    w = WIN[f"{foot}|i|hees"]
    if not w["open"]: G3[foot] = []; P(f"  G3 [{foot}] window closed: no rows (D1)"); continue
    G3[foot] = [g3row(foot, a0, T) for T in (w["lo"][1], math.sqrt(w["lo"][1] * w["hi"][1]), w["hi"][1])]
    for r in G3[foot]: P(f"  G3 [{foot}] T* {r['T']:.4g} (Sun's r_s {r['r_s_AU']:.0f} AU): anomaly / line " + ", ".join(f"{k} {v:.2e}" for k, v in r["ratio"].items()) + f" -> {'PASSES' if r['pass_'] else 'FAILS'}; CZ3 worst Z {r['cz3_worstZ']:.2e}; Q2 {r['Q2']:.3g} s^-2, Q2 r: " + ", ".join(f"{k} {v:.2e}" for k, v in r["Q2r"].items()))
RES["G3"] = G3

# G6 and G15 beside
P("\n== G6 (Pal 4 unscreened: P4R1's cells) and G15's data reading")
G6 = {}
for foot in A0:
    c = P4["results"][foot]["cells"]; G6[foot] = {k: dict(Delta=c[k]["Delta"], d100=c[k]["d100"], p_R=c[k]["p_R"], p1000=c[k]["p1000"], word=c[k]["word"]) for k in ("central", "corner")}
    P(f"  [{foot}] central Delta {c['central']['Delta']:+.2f} -> {c['central']['word']}; corner Delta {c['corner']['Delta']:+.2f} (p_R {c['corner']['p_R']:.3f}) -> {c['corner']['word']}")
    gh, st = G15[foot]; b = WORDS[f"{foot}|i|hees"]["best"]
    if b: P(f"  [{foot}] G15 gamma-hat {gh} (sigma_tot {st}); best window point {b['gamma']:.4f}: z {(b['gamma'] - gh) / st:+.2f}")
RES["G6"] = G6

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
check("KR", rss < 2.0, f"peak RSS {rss:.2f} GB (line 2 GB)")
P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s")
RES["failed"] = FAILS; RES["wall_s"] = time.time() - T0; RES["peak_rss_gb"] = rss
open(os.path.join(HERE, f"twr1{SFX}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, f"twr1{SFX}.json"), "w"), indent=1, default=float)
if os.path.exists(CK): os.remove(CK)
sys.exit(1 if (MUT or FAILS) else 0)
