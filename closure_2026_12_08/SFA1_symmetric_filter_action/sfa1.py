#!/usr/bin/env python3
"""SFA1: a symmetric filter action for the law, Phi = phi_N + K Phi_ph[K phi_N] (criteria SFA1_CRITERIA.md).

    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B sfa1.py stage1            -> sfa1_stage1.json / .out   (controls only)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B sfa1.py stage1 --mutate   -> sfa1_stage1_MUTATE.json / .out
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B sfa1.py stage2            -> sfa1_stage2.json / .out   (graded, runs once)

Members: Y1 K^ = 1/(1 + k^2 ell^2) (primary), GA K^ = exp(-k^2 ell^2 / 2). The record's solver (cw1.py), bins (ara6.py),
pipeline (twr1.py, wide_binary_pipeline.py read only) are exec'd from their pinned sources as TSS1 does.
kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing.
"""
import os, sys, math, json, hashlib, time, resource, re, inspect, contextlib, io, signal
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline, RegularGridInterpolator
from scipy.stats import chi2 as CHI2DIST

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
MODE = sys.argv[1] if len(sys.argv) > 1 else ""; MUTF = "--mutate" in sys.argv
if MODE not in ("stage1", "stage2") or (MUTF and MODE != "stage1"): sys.exit(__doc__)
SFX = f"{MODE}_MUTATE" if MUTF else MODE
if MODE == "stage2" and os.path.exists(os.path.join(HERE, "sfa1_stage2.json")): sys.exit("stage 2 has run once; it is not run again")
OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def check(name, ok, msg):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}"); RES.setdefault("checks", {})[name] = dict(ok=bool(ok), msg=msg)
    if not ok: FAILS.append(name)
STOP = {"flag": False}; signal.signal(signal.SIGTERM, lambda *_: STOP.__setitem__("flag", True))
P(f"SFA1 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing")

# ------------------------------------------------------------------ K0 pins (TSS1's hashes)
PINS = {
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py": "7227fcd889223b20c5ce0da30a4832ede0001a80ac34128cfca19b5739b02e2f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py": "3004660c6302fca2fd9af843a2f6ae8a6fbc66c38463b97b56867b506586926f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json": "2b2a0709dd346c4b2b841df25fe152c62cf34e9ef1c49316a591a6250a586efd",
    "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out": "e1cb17e7ffddf958c22d201c8e899b0755d40261d06bc55fd4b6f4a143f4a623",
    "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py": "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json": "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
}
sha = lambda p_: hashlib.sha256(open(os.path.join(REPO, p_), "rb").read()).hexdigest()
bad = [p_ for p_, h in PINS.items() if sha(p_) != h]
check("K0", not bad, f"{len(PINS)} pinned record files equal TSS1's hashes" + (f"; MISMATCH {bad}" if bad else ""))
if bad: sys.exit("pin mismatch; stop")
RES["pins"] = PINS; RES["self_sha256"] = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
TWR1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json")))

# ------------------------------------------------------------------ the record's constants and solver (TWR1's slices of cw1.py)
ARA6_SRC = open(os.path.join(REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read()
TWR1_SRC = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a; return src[i:j]
SRC_TC = sl(TWR1_SRC, "G, MS, AU, CL = 6.6743e-11", "PLAN = {")
SRC_TB = sl(TWR1_SRC, "SRC = open(os.path.join(REPO, \"cw_lanes_2026_11_04", "def qcurve(sv):")
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}   # TWR1's PLAN
NS_T = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=REPO, sys=sys,
            RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False, P=P, check=check)
exec(compile(SRC_TC, "twr1.py:constants", "exec"), NS_T); exec(compile(SRC_TB, "twr1.py:build", "exec"), NS_T)
G, MS, AU = NS_T["G"], NS_T["MS"], NS_T["AU"]; A0, GCAS, GPRI, HEES, PARK, BAND = (NS_T[k] for k in ("A0", "GCAS", "GPRI", "HEES", "PARK", "BAND"))
eta_newton = NS_T["eta_newton"]; FOOT = ("canonical", "alt"); KERN = ("Y1", "GA"); KAU = 1e3 * AU; PC = 3.0856775814913673e16
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.asarray(y, float))                    # the law, as in cw1.py
lam = lambda y: -(1 / y) / (2 * math.sqrt(0.25 + 1 / y))                         # y nu'(y)
c_iso = lambda y: float(nu(y)) - 1 + lam(y) / 3
def mY(t):
    """Enclosed-mass fraction of the Yukawa kernel exp(-t)/(4 pi t), unit length."""
    t = np.asarray(t, float); out = 1 - np.exp(-t) * (1 + t); s = t < 1e-3; out[s] = t[s] ** 2 / 2 - t[s] ** 3 / 3 + t[s] ** 4 / 8; return out
NSK = {"GA": NS_T["build"](NS_T["SOL_SRC"]), "Y1": NS_T["build"](NS_T["SOL_SRC"])}; NSK["Y1"]["fsm"] = mY   # GA keeps cw1's own fsm
def mK(kern, t): return NSK[kern]["fsm"](np.atleast_1d(np.asarray(t, float)))
def mk_solver(ns):
    class SW(ns["Solver"]):
        def __init__(s, eta, xi=None, **k): s.xi0 = xi; super().__init__(eta, "PQ", **k)
        def width(s, X, M): return None if s.xi0 is None else s.xi0 * np.ones_like(X * M)
    return SW
SW = {k: mk_solver(NSK[k]) for k in KERN}
ELL = [10 ** (k / 16) for k in range(8, 25)]                                     # kAU (criteria section 3)
XI = np.geomspace(0.1, 10, 41)

# ------------------------------------------------------------------ the outer filter (criteria section 3, steps 2-4)
def shell_in(kern, r, a, xi):
    """Mass fraction of a K-smoothed thin shell of radius a that lies inside r (closed forms of the criteria)."""
    with np.errstate(all="ignore"):
        if kern == "GA":
            s2 = math.sqrt(2) * xi
            d = np.exp(-(r - a) ** 2 / (2 * xi * xi)) * (-np.expm1(-2 * r * a / (xi * xi)))
            return 0.5 * (erf((r - a) / s2) + erf((r + a) / s2)) - xi / (a * math.sqrt(2 * math.pi)) * d
        e = np.exp(-np.abs(r - a) / xi)
        lo = e / (2 * a) * ((r - xi) + (r + xi) * np.exp(-2 * r / xi))
        hi = 1 - (r + xi) / (2 * a) * e * (-np.expm1(-2 * a / xi))
        return np.where(r <= a, lo, hi)
def phantom(sv):
    m = -sv.x ** 2 * sv.a[:, 0]; return m, np.sqrt(sv.x[:-1] * sv.x[1:]), np.diff(m)
def filt0(sv, kern, xi, xo):
    """gamma_avg - 1 at xo: the K-filtered phantom mass inside xo, in units of M."""
    m, am, dm = phantom(sv); W = shell_in(kern, xo[:, None], am[None, :], xi); assert np.all(np.isfinite(W)), "non-finite shell weights"
    with np.errstate(all="ignore"): out = m[0] * mK(kern, xo / xi) + W @ dm   # Accelerate BLAS raises spurious FP flags in matmul (as in cw1.py); finiteness asserted
    assert np.all(np.isfinite(out)), "non-finite filtered mass"; return out
def ncen(sv, kern, xi):
    """The filtered phantom density at the centre, units M / r_M^3."""
    m, am, dm = phantom(sv)
    if kern == "GA": return float(np.sum((2 * math.pi * xi * xi) ** -1.5 * np.exp(-am ** 2 / (2 * xi * xi)) * dm) + m[0] * (2 * math.pi * xi * xi) ** -1.5)
    return float(np.sum(np.exp(-am / xi) / (4 * math.pi * xi * xi * am) * dm))
def w2(kern, r, xi):
    if kern == "GA": return (4 * math.pi / (15 * xi ** 4)) * r ** 5 * (2 * math.pi * xi * xi) ** -1.5 * np.exp(-r * r / (2 * xi * xi))
    return (1 / (15 * xi * xi)) * np.exp(-r / xi) * (r / xi ** 2 + 3 / xi + 3 / r) * r
def c2f(sv, kern, xi):
    """The filtered l = 2 potential's r^2 coefficient at the centre, units a0 / r_M (Phi_2 = x ph_2)."""
    return float(np.trapz(w2(kern, sv.x, xi) * sv.x * sv.ph[:, 2], sv.u))
def sun_rows(f, kern, ell, outer=True):
    a0 = A0[f]; rM = math.sqrt(G * MS / a0); xi = ell * KAU / rM; sv = SW[kern](eta_newton(GCAS, a0), xi)
    if outer:
        Q2 = 3 * abs(c2f(sv, kern, xi)) * a0 / rM; nc = ncen(sv, kern, xi)
        pl = {nm: abs(a0 * (4 * math.pi / 3) * (r * AU / rM) * nc) / line for nm, (r, line) in PLAN.items()}
    else:   # MUTATE: no outer filter (the single-Yukawa hedgehog shape)
        Q2 = sv.q() * 1.5 * a0 / rM
        pl = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) * G * MS / (r * AU) ** 2 / line for nm, (r, line) in PLAN.items()}
    return dict(Q2=Q2, hees=Q2 / HEES, park=Q2 / PARK, planets=pl, worst=max(pl.values()))
def nodes(sv, lo=1e-3, hi=1e3, step=4):
    i = np.where((sv.x >= lo * (1 - 1e-9)) & (sv.x <= hi * (1 + 1e-9)))[0][::step]; return sv.x[i]
def table(f, kern):
    eta = eta_newton(GPRI, A0[f]); xo = nodes(SW[kern](eta, 1.0)); T = np.empty((XI.size, xo.size)); cons = 0.0
    for i, xi in enumerate(XI):
        sv = SW[kern](eta, float(xi)); T[i] = filt0(sv, kern, float(xi), xo); m, _, _ = phantom(sv); j = int(np.argmin(np.abs(sv.x - 1e4)))
        cons = max(cons, abs(float(filt0(sv, kern, float(xi), sv.x[j:j + 1])[0]) / m[j] - 1))
    fine = np.geomspace(0.1, 10, 401); Tf = CubicSpline(np.log(XI), T, axis=0)(np.log(fine))
    return RegularGridInterpolator((np.log(fine), np.log(xo)), Tf, bounds_error=False, fill_value=None), xo, cons
TAB = {}; XO = {}; CONS = {}
def gam(f, kern, ell, g_true, Mt, Gc, Msun):
    """Per-pair gamma_avg: the record's convention (one body of mass M_t at x = (g_true / a0)^-1/2), xi = ell / r_M(M_t)."""
    a0 = A0[f]; xi = ell * KAU / np.sqrt(Gc * Mt * Msun / a0); x = (g_true / a0) ** -0.5; xo = XO[(f, kern)]
    return 1 + TAB[(f, kern)](np.column_stack([np.log(np.clip(xi, 0.1, 10)), np.log(np.clip(x, xo[0], xo[-1]))])), float(np.mean((xi < 0.1) | (xi > 10)))

def dump(path, obj): tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
def finish(code):
    rss = peak_gb(); RES.update(peak_rss_gb=rss, wall_s=time.time() - T0, failed=FAILS)
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {rss:.3f} GB")
    dump(os.path.join(HERE, f"sfa1_{SFX}.json"), RES); open(os.path.join(HERE, f"sfa1_{SFX}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
try: NICE = os.nice(0)
except Exception: NICE = None
def kr(line=3.0):
    check("KR", peak_gb() < line and (NICE is None or NICE >= 15) and os.environ.get("OMP_NUM_THREADS") == "1",
          f"one thread, niceness {NICE} (>= 15), peak RSS {peak_gb():.3f} GB (line {line} GB)")

# ================================================================================================ MUTATE (cusp)
if MUTF:
    P("\n== MUTATE: Y1 with the outer filter dropped (a single Yukawa in all, the hedgehog shape) at ell = 0.09 pc")
    ell = 0.09 * PC / KAU; ok = True
    for f in FOOT:
        m = sun_rows(f, "Y1", ell, outer=False); u = sun_rows(f, "Y1", ell)
        P(f"  [{f}] mutated: Mars {m['planets']['Mars']:.4g} x line (worst planet {m['worst']:.4g}); unmutated Y1: Mars {u['planets']['Mars']:.4g}, worst {u['worst']:.4g}")
        ok &= m["planets"]["Mars"] > 100 and u["worst"] < 1; RES[f] = dict(mutated=m, unmutated=u)
    check("MUTATE_bites", ok, "the single-Yukawa shape exceeds the Mars line by more than 100 and the symmetric Y1 at the same ell sits under 1")
    kr(); finish(1 if FAILS else 0)

# ------------------------------------------------------------------ bins (ARA6 through TSS1's slices) and pipeline (TWR1's block)
P("\n== Loading ARA6's bins and TWR1's pipeline block from their pinned sources")
SRC_DATA = sl(ARA6_SRC, "FOOT = (\"canonical\", \"alt\")\nSEPBINS", "CI = C.chain_inputs()")
SRC_POP = sl(ARA6_SRC, "PL = C.load_pipeline()", "\n\n\ndef key(M, s, th):")
SRC_SB = sl(ARA6_SRC, "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):")
SRC_CHI2 = sl(ARA6_SRC, "def chi2(T):", "\n\n\n# ")
NS_A = dict(np=np, re=re, os=os, math=math, ROOT=REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m))
exec(compile(SRC_DATA, "ara6.py:data", "exec"), NS_A); RBD, SBD = np.asarray(NS_A["RB"], float), np.asarray(NS_A["SB"], float)
ns_ = dict(np=np, RB=RBD, SB=SBD); exec(compile(SRC_CHI2, "ara6.py:chi2", "exec"), ns_); chi2 = ns_["chi2"]
sys.path.insert(0, os.path.join(REPO, "real_research/cross_thread_review_2026_09_26")); import XR22_common as C; sys.path.pop(0)
NS_A["C"] = C; NS_A["check"] = lambda n, ok, m: check("K1p_ara6", ok, m)
exec(compile(SRC_POP, "ara6.py:population", "exec"), NS_A); PL, popF = NS_A["PL"], NS_A["popF"]
exec(compile(SRC_SB, "ara6.py:sepbins", "exec"), NS_A); sepbins = NS_A["sepbins"]
def template(B, f): return np.array([r["ratio"] for r in sepbins(B, f, boot=4)])
CW1J = json.load(open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json")))
SRC_PIPE = sl(TWR1_SRC, "# ---------------- the pipeline (read only)", "# ---------------- grid ----------------")
NS_T.update(CW1J=CW1J, inspect=inspect, contextlib=contextlib, io=io, Screened=NS_T["Screened"], FAILS=FAILS, RES=RES)
NS_T["check"] = lambda n, ok, m: check("pipe_" + n, ok, m)        # TWR1's own KP, K0b, K2, kept apart from this lane's K2
exec(compile(SRC_PIPE, "twr1.py:pipeline", "exec"), NS_T)
for k_ in ("pa", "pb"): NS_T.pop(k_, None)                                                   # the KP check's two spare populations, not used again
import gc; gc.collect()
SAVED, fit, vt_custom, draw, GP, MSP, SPQ = (NS_T[k] for k in ("SAVED", "fit", "vt_custom", "draw", "GP", "MSP", "SPQ"))
rngE = np.random.default_rng(20261209); EXT = [draw(rngE) for _ in range(16)]                 # TSS1's extended set
P(f"ARA6 population {len(popF['s_obs'])} pairs; S4 4 x {len(SAVED['canonical'][0]['s_obs'])}; EXT 16; peak RSS {peak_gb():.3f} GB")
CK = os.path.join(HERE, f"sfa1_{SFX}_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
def pooled(f, tag, gfun, set_="S4"):
    pops = SAVED[f] if set_ == "S4" else EXT; out = []
    for k_, pop in enumerate(pops):
        kk = f"{set_}|{f}|{tag}|{k_}"
        if kk not in R:
            if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
            R[kk] = fit(f, vt_custom(pop, np.sqrt(np.maximum(gfun(pop), 0))), pop, np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0 if set_ == "S4" else 1]))
        out.append(R[kk])
    dump(CK, R); return float(np.mean(out)), out
for f in FOOT:
    for kern in KERN: TAB[(f, kern)], XO[(f, kern)], CONS[(f, kern)] = table(f, kern)
P(f"tables built: 41 xi nodes x {len(XO[('canonical', 'Y1')])} x nodes per member and footing; wall {time.time() - T0:.0f} s")

# ================================================================================================ STAGE 1 (controls only)
if MODE == "stage1":
    P("\n== K1: no filter")
    e_t = 0.0; e_b = 0.0; e_p = 0.0
    for f in FOOT:
        eta = eta_newton(GPRI, A0[f]); xo = XO[(f, "Y1")]; xs = xo[(xo >= 0.05) & (xo <= 100)]; ref = SPQ[f].gamma_avg(xs) - 1
        for kern in KERN: e_t = max(e_t, float(np.max(np.abs(filt0(SW[kern](eta, 1e-4), kern, 1e-4, xs) - ref))))
        gpq = SPQ[f].gamma_avg((popF["g_true"] / A0[f]) ** -0.5); cb = chi2(template(gpq, f)); e_b = max(e_b, abs(cb - {"canonical": 48.83, "alt": 84.54}[f]))
        g1 = pooled(f, "K1bare", lambda pop: SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5))[0]; e_p = max(e_p, abs(g1 - TWR1J["G2"][f]["rows"][0]["mean"]))
        P(f"  [{f}] S = 1 bins chi2 {cb:.4f}; pooled {g1:.6f} (TWR1 {TWR1J['G2'][f]['rows'][0]['mean']:.6f})")
    e_z = abs(chi2(np.zeros(7)) - 27.67)
    check("K1", e_t <= 1e-4 and e_b <= 0.05 and e_z <= 0.01 and e_p <= 1e-4,
          f"xi = 1e-4 table equals unfiltered gamma_PQ,avg, max |d| {e_t:.1e} (line 1e-4); bare bins max |d| {e_b:.3f} (0.05); zero template {chi2(np.zeros(7)):.4f} (27.67, 0.01); pooled K = 1 max |d| {e_p:.1e} (1e-4)")
    P("\n== K2: linear asymptote")
    e2 = 0.0
    for f in FOOT:
        eta = eta_newton(GPRI, A0[f]); got = float(SPQ[f].gamma_avg(np.array([1e3]))[0]) - 1; e2 = max(e2, abs(got / c_iso(eta) - 1))
        P(f"  [{f}] eta {eta:.4f}: solver gamma_avg - 1 at x = 1e3 {got:.6f}; nu_e - 1 + lambda/3 = {c_iso(eta):.6f}")
    check("K2", e2 <= 1e-3, f"unfiltered solver's asymptote equals the linear value, max rel {e2:.1e} (line 1e-3)")
    P("\n== K3: the outer filter")
    r = np.geomspace(0.01, 30, 200); e3a = max(float(np.max(np.abs(shell_in(k, r, 1e-6, xi) - mK(k, r / xi)))) for k in KERN for xi in (0.3, 1.0, 3.0))
    sv0 = SW["GA"](eta_newton(GCAS, A0["canonical"]), None); fake = type("F", (), {})(); fake.x, fake.u = sv0.x, sv0.u; fake.ph = np.zeros_like(sv0.ph); fake.ph[:, 2] = 0.37 * sv0.x
    e3b = max(abs(c2f(fake, k, xi) / 0.37 - 1) for k in KERN for xi in (0.3, 1.0, 3.0))
    e3c = max(CONS.values())
    # added beyond the frozen list: the smoothed shell against a direct Fourier integral, rho^(k) = sinc(k a) K^(k)
    kk = np.linspace(1e-6, 400, 2_000_001); e3d = 0.0
    for k in KERN:
        for a, xi, rr in ((1.0, 0.5, 0.7), (1.0, 0.5, 1.3), (2.0, 0.4, 2.1)):
            Kh = np.exp(-kk * kk * xi * xi / 2) if k == "GA" else 1 / (1 + kk * kk * xi * xi)
            # enclosed mass = (2/pi) int K^ sinc(k a) [sin(k r) - k r cos(k r)] / k dk
            num = (2 / math.pi) * float(np.trapz(Kh * np.sinc(kk * a / math.pi) * (np.sin(kk * rr) - kk * rr * np.cos(kk * rr)) / kk, kk))
            e3d = max(e3d, abs(num - float(shell_in(k, np.array([[rr]]), np.array([[a]]), xi)[0, 0])))
    check("K3", e3a <= 1e-9 and e3b <= 1e-6 and e3c <= 1e-6, f"(a) point phantom mass gives m_K, max |d| {e3a:.1e} (1e-9); (b) Phi_2 = C x^2 returns C, max rel {e3b:.1e} (1e-6); "
          f"(c) phantom mass conserved at x = 1e4 on every table node, max rel {e3c:.1e} (1e-6)")
    check("K3d_added", e3d <= 2e-4, f"smoothed-shell closed forms against a direct Fourier integral, max |d| {e3d:.1e} (line 2e-4; added beyond the frozen list)")
    P("\n== K4: end to end in the linear regime (eta = 50, xi = 1)")
    e4 = 0.0
    for k in KERN:
        sv = SW[k](50.0, 1.0); nK = (4 * math.pi) ** -1.5 if k == "GA" else 1 / (8 * math.pi)
        n_got, n_exp = ncen(sv, k, 1.0), c_iso(50.0) * nK; q_got, q_exp = 3 * abs(c2f(sv, k, 1.0)), (8 * math.pi / 15) * abs(lam(50.0)) * nK
        e4 = max(e4, abs(n_got / n_exp - 1), abs(q_got / q_exp - 1)); P(f"  [{k}] n_c {n_got:.6e} (linear {n_exp:.6e}); Q2 {q_got:.6e} (linear {q_exp:.6e})")
    check("K4", e4 <= 0.02, f"pipeline centre density and Q2 equal the linear formulas, max rel {e4:.2e} (line 2 %)")
    P("\n== K5: convergence (nodes per decade and L halved)")
    e5g = e5q = 0.0
    for f in FOOT:
        for k in KERN:
            for xi in (0.3, 1.0, 3.0):
                eb, es = eta_newton(GPRI, A0[f]), eta_newton(GCAS, A0[f])
                a_, b_ = SW[k](eb, xi), SW[k](eb, xi, per_dec=100, L=32); xs = nodes(b_, 0.3, 30, 1)
                e5g = max(e5g, float(np.max(np.abs(filt0(b_, k, xi, xs) / filt0(a_, k, xi, xs) - 1))))
                a_, b_ = SW[k](es, xi), SW[k](es, xi, per_dec=100, L=32)
                e5q = max(e5q, abs(c2f(b_, k, xi) / c2f(a_, k, xi) - 1), abs(ncen(b_, k, xi) / ncen(a_, k, xi) - 1))
    check("K5", e5g <= 1e-3 and e5q <= 0.01, f"gamma - 1 on x 0.3-30 max rel change {e5g:.1e} (line 1e-3); Q2 and n_c max rel change {e5q:.1e} (line 1 %)")
    P("\n== K6: table against direct")
    e6 = 0.0
    for f in FOOT:
        for k in KERN:
            for xi in (0.37, 1.9, 4.3):
                xo = XO[(f, k)]; d = filt0(SW[k](eta_newton(GPRI, A0[f]), xi), k, xi, xo); t = TAB[(f, k)](np.column_stack([np.full(xo.size, math.log(xi)), np.log(xo)]))
                e6 = max(e6, float(np.max(np.abs(d - t))))
    check("K6", e6 <= 1e-3, f"interpolated table against the direct solve at xi 0.37, 1.9, 4.3: max |d| in gamma - 1 {e6:.1e} (line 1e-3)")
    kr()
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ STAGE 2 (graded, once)
S1 = json.load(open(os.path.join(HERE, "sfa1_stage1.json"))); SM = json.load(open(os.path.join(HERE, "sfa1_stage1_MUTATE.json")))
if S1["failed"] or SM["failed"]: sys.exit("stage 1 has failed checks; stage 2 does not run")
CRIT = float(CHI2DIST.isf(0.05, 7)); P(f"\n== Stage 2. chi2 line {CRIT:.3f} (p = 0.05, 7 bins); Park {PARK:g}, Hees {HEES:g}; band {BAND}")
ROWS = {}
for kern in KERN:
    for f in FOOT:
        P(f"\n-- member {kern}, footing {f}")
        for ell in ELL:
            s = sun_rows(f, kern, ell); g, clip = gam(f, kern, ell, popF["g_true"], popF["Mt"], PL["G"], PL["MSUN"]); t = template(g, f)
            z = ((RBD - t) / SBD) ** 2; c = float(chi2(t)); tag = f"{kern}|{ell!r}"
            gf = lambda pop, ell=ell: gam(f, kern, ell, pop["g_true"], pop["Mt"], GP, MSP)[0]
            m4, e4_ = pooled(f, tag, gf); r = dict(kern=kern, f=f, ell_kAU=ell, ell_pc=ell * KAU / PC, chi2=c, p=float(CHI2DIST.sf(c, 7)), inner4=float(z[:4].sum()), outer3=float(z[4:].sum()),
                                                 template=t.tolist(), hees=s["hees"], park=s["park"], planets=s["planets"], worst_planet=s["worst"], S4=m4, S4_each=e4_, xi_clipped=clip)
            r.update(bins_ok=c <= CRIT, park_ok=s["park"] <= 1, hees_ok=s["hees"] <= 1, pl_ok=s["worst"] <= 1, S4_in=BAND[f][0] <= m4 <= BAND[f][1])
            if r["bins_ok"] and r["hees_ok"] and r["pl_ok"]:      # EXT only where the word could turn on it (the conjunction needs all rows)
                me, ee = pooled(f, tag, gf, "EXT"); r.update(EXT=me, EXT_each=ee, EXT_se=float(np.std(ee, ddof=1) / 4), EXT_in=BAND[f][0] <= me <= BAND[f][1])
            else: r.update(EXT=None, EXT_in=False)
            r["all_hees"] = bool(r["bins_ok"] and r["hees_ok"] and r["pl_ok"] and r["S4_in"] and r["EXT_in"]); r["all_park"] = bool(r["all_hees"] and r["park_ok"])
            ROWS[f"{kern}|{f}|{ell!r}"] = r
            P(f"   ell {ell:6.2f} kAU ({r['ell_pc']:.4f} pc): chi2 {c:7.3f} (in/out {r['inner4']:.2f}/{r['outer3']:.2f}) | Q2 {s['park']:.3g} x Park ({s['hees']:.3g} x Hees) | worst planet {s['worst']:.3g} | "
              f"S4 {m4:.4f} | EXT {'-' if r['EXT'] is None else format(r['EXT'], '.4f')} | " + " ".join(n_ for n_, ok in (("bins", r["bins_ok"]), ("Park", r["park_ok"]), ("planets", r["pl_ok"]), ("S4", r["S4_in"]), ("EXT", r["EXT_in"])) if ok)
              + ("   <== EVERY LINE" if r["all_park"] else ("   <== every line but Park" if r["all_hees"] else "")))
RES["rows"] = ROWS; RES["raw_fits"] = R

# ------------------------------------------------------------------ R5 and the health rows
P("\n== R5 SPARC bound (analytic, not re-run)")
R_MIN_PC = 80.0; b5 = 2 * (max(ELL) * KAU / PC / R_MIN_PC) ** 2
RES["R5"] = dict(bound=b5, ell_max_pc=max(ELL) * KAU / PC, R_min_pc=R_MIN_PC, ok=b5 <= 1e-4); P(f"  2 (ell / R)^2 at ell {max(ELL) * KAU / PC:.4f} pc, R {R_MIN_PC:g} pc: {b5:.2e} (line 1e-4): {'holds' if b5 <= 1e-4 else 'FAILS'}")
P("\n== Health rows")
yy = np.geomspace(1e-6, 1e6, 2401); e_t_ = nu(yy) - 1; e_l_ = -0.5 + (yy + 2) / (2 * np.sqrt(yy * yy + 4 * yy))        # d[y (nu - 1)] / dy, closed form
num_l = np.gradient(yy * (nu(yy) - 1), yy); H1 = bool(np.all(e_t_ > 0) and np.all(e_l_ > 0)); dnum = float(np.max(np.abs(num_l[5:-5] / e_l_[5:-5] - 1)))
P(f"  H1 convexity: min(nu - 1) {e_t_.min():.3e}, min d[y(nu - 1)]/dy {e_l_.min():.3e} on y 1e-6 to 1e6 (closed form against finite differences: {dnum:.1e}): {'holds' if H1 else 'FAILS'}")
kl = np.geomspace(1e-4, 1e4, 1601); KH = {"Y1": 1 / (1 + kl * kl), "GA": np.exp(-kl * kl / 2)}; H2 = all(bool(np.all(v > 0) and np.all(v <= 1)) for v in KH.values())
P(f"  H2 filter: 0 < K^ <= 1 on k ell 1e-4 to 1e4 (GA positive in exact arithmetic; smallest float {KH['GA'].min():.1e}, Y1 {KH['Y1'].min():.1e}): {'holds' if H2 else 'FAILS'}")
kl3 = np.geomspace(1e-3, 1e3, 1201); K3h = {"Y1": 1 / (1 + kl3 * kl3), "GA": np.exp(-kl3 * kl3 / 2)}; H3a = True; H3b = True; H3 = {}
for k in KERN:
    H3a &= bool(K3h[k][-1] ** 2 / kl3[-1] ** 2 < 1e-12 and np.all(np.diff(K3h[k] ** 2 / kl3 ** 2) < 0))    # (extra attraction) / k^2 falls to zero; units 4 pi G rho0 ell^2 m
    for y in (0.1, 1.0, 1.36, 1.77, 10.0):
        ex = float(np.max(1 + K3h[k] ** 2 * (float(nu(y)) - 1))); H3b &= ex <= float(nu(y)) * (1 + 1e-12)
MH, KB = 1.67262192e-27, 1.380649e-23; cs = math.sqrt(KB * 10 / (2.33 * MH)); grows = 0; H3c = {}
for lab, rho0 in (("n_H2 1e4 cm^-3", 1e4 * 1e6 * 2.33 * MH), ("rho0 = T*/(4 pi G), T* 4.22e-26", 4.22e-26 / (4 * math.pi * G))):
    for f in FOOT:
        y = eta_newton(GPRI, A0[f]); nv = float(nu(y)); wj2 = 4 * math.pi * G * rho0
        for k in KERN:
            Kf = lambda q: (1 / (1 + q * q)) if k == "Y1" else math.exp(-q * q / 2)
            ratio = {q: math.sqrt(1 + Kf(q) ** 2 * (nv - 1)) for q in (0.1, 1.0, 10.0, 100.0)}
            for ell in ELL:
                kv = kl3 / (ell * KAU); g2 = wj2 * (1 + (K3h[k] ** 2) * (nv - 1)) - cs * cs * kv * kv; grows += int(np.sum((g2 > 0) & (cs * cs * kv * kv > wj2 * nv)))
            H3c[f"{lab}|{f}|{k}"] = dict(y=y, nu=nv, jeans_newton_per_s=math.sqrt(wj2), ratio=ratio)
    P(f"  H3c {lab}: c_s {cs:.1f} m/s, Newtonian Jeans rate {math.sqrt(4 * math.pi * G * rho0):.3e} /s (t {1 / math.sqrt(4 * math.pi * G * rho0) / 3.156e7:.3g} yr); pressureless growth / Newton at k ell 0.1, 1, 10, 100: "
      + "; ".join(f"{f} {k} " + " ".join(f"{H3c[f'{lab}|{f}|{k}']['ratio'][q]:.4f}" for q in (0.1, 1.0, 10.0, 100.0)) for f in FOOT for k in KERN))
P(f"  H3a contact speed: (extra attraction)/k^2 -> 0 as k -> infinity for both members (GQS1's screen: 0.26 to 0.34 km/s): {'holds' if H3a else 'FAILS'}")
P(f"  H3b growth^2 <= 4 pi G rho0 nu at every k and y in (0.1, 1, 1.36, 1.77, 10): {'holds' if H3b else 'FAILS'}; H3c wavenumbers above the law's own Jeans line that grow: {grows}")
import sympy as sp
t_, x_ = sp.symbols("t x"); flds = [sp.Function(n_)(t_, x_) for n_ in ("Phi", "phi", "psi", "sigma")]; Gs, a0s, ls = sp.symbols("G a0 ell", positive=True); Qf = sp.Function("Q")
Phi_, phi_, psi_, sig_ = flds
Lf = -(1 / (8 * sp.pi * Gs)) * (2 * sp.diff(Phi_, x_) * sp.diff(phi_, x_) - sp.diff(phi_, x_) ** 2 - a0s ** 2 * Qf(sp.diff(psi_, x_) ** 2 / a0s ** 2)) + sig_ * (psi_ - ls ** 2 * sp.diff(psi_, x_, 2) - phi_) / (4 * sp.pi * Gs)
vel = [sp.diff(q_, t_) for q_ in flds]; Hs = sp.Matrix(4, 4, lambda i, j: sp.diff(Lf, vel[i], vel[j])); H4 = bool(Hs == sp.zeros(4, 4)) and all(not Lf.has(v) for v in vel)
EL_Phi = sp.simplify(sp.diff(Lf, Phi_) - sp.diff(sp.diff(Lf, sp.diff(Phi_, x_)), x_))                 # = phi'' / (4 pi G): with the matter term -rho this is Poisson
P(f"  H4 degrees of freedom (Y1's local form, one space dimension shown): velocity Hessian of the field sector is the 4 x 4 zero matrix and no field velocity appears: {'holds' if H4 else 'FAILS'}; d L / d Phi variation: {EL_Phi}")
HEALTH = bool(H1 and H2 and H3a and H3b and grows == 0 and H4)
RES["health"] = dict(H1=H1, H2=H2, H3a=H3a, H3b=H3b, H3c=H3c, H3c_grows=grows, H4=H4, word="HEALTHY (NON-RELATIVISTIC)" if HEALTH else "NOT HEALTHY")
P(f"  health word: {RES['health']['word']}")

# ------------------------------------------------------------------ words
P("\n== Words")
WORDS = {}
for kern in KERN:
    WORDS[kern] = {}
    for f in FOOT:
        rs = [ROWS[f"{kern}|{f}|{ell!r}"] for ell in ELL]; ap = [r["ell_kAU"] for r in rs if r["all_park"]]; ah = [r["ell_kAU"] for r in rs if r["all_hees"]]
        if ap: w = "MEETS EVERY LINE"
        elif ah: w = "MEETS EVERY LINE BUT PARK"
        else:
            names = ("bins_ok", "park_ok", "pl_ok", "S4_in", "EXT_in"); best = max(rs, key=lambda r: (sum(bool(r[n_]) for n_ in names), -r["chi2"]))
            w = "NO WINDOW: " + ", ".join(n_.replace("_ok", "").replace("_in", "") for n_ in names if not best[n_]) + f" fail at the nearest miss (ell {best['ell_kAU']:.2f} kAU)"
        WORDS[kern][f] = dict(word=w, ell_park=ap, ell_hees=ah)
        P(f"  [{kern}] [{f}] {w}" + (f"; ell (Park) {', '.join(f'{e:.2f}' for e in ap)} kAU" if ap else "") + (f"; ell (Hees) {', '.join(f'{e:.2f}' for e in ah)} kAU" if ah and not ap else ""))
    cp = sorted(set(WORDS[kern]["canonical"]["ell_park"]) & set(WORDS[kern]["alt"]["ell_park"])); ch = sorted(set(WORDS[kern]["canonical"]["ell_hees"]) & set(WORDS[kern]["alt"]["ell_hees"]))
    WORDS[kern]["one_ell"] = dict(park=cp, hees=ch)
    P(f"  [{kern}] ONE ELL ON BOTH FOOTINGS: " + (f"yes, on Park: {', '.join(f'{e:.2f}' for e in cp)} kAU" if cp else (f"on Hees only: {', '.join(f'{e:.2f}' for e in ch)} kAU" if ch else "no")))
RES["words"] = WORDS
kr()
if os.path.exists(CK): os.remove(CK)
finish(1 if FAILS else 0)
