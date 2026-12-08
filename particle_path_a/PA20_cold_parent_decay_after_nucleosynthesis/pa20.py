#!/usr/bin/env python3
"""PA20: a cold parent that decays into PA5's light fermion after nucleosynthesis (PA19's open case (a)).
Usage: OMP_NUM_THREADS=1 nice python3 -I -B pa20.py stage1 [--mutate] | stage2
Stage 1 = controls only (no number at the real floors). Stage 2 runs once and refuses to run again.
Reads PA19, PA18, PA5, PA2 and SLR1 files at pinned hashes; re-runs none of them."""
import os, sys, json, math, hashlib, random, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); PA = os.path.join(HERE, "..")
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
D19 = os.path.join(PA, "PA19_radiation_floor_any_momentum_distribution")
D18 = os.path.join(PA, "PA18_light_fermion_regrade_measured_ellipticals")
D5 = os.path.join(PA, "PA5_pauli_limited_fermion_medium")
FILES = {"pa19.py": os.path.join(D19, "pa19.py"), "pa19_stage2.json": os.path.join(D19, "pa19_stage2.json"),
         "pa18_stage2.json": os.path.join(D18, "pa18_stage2.json"), "PA18_RESULT.md": os.path.join(D18, "RESULT.md"),
         "pa5.py": os.path.join(D5, "pa5.py"), "pa2_lib.py": os.path.join(D5, "pa2_lib.py"),
         "SLR1_REQUIREMENTS.md": os.path.join(PA, "..", "closure_2026_11_20", "SLR1_second_law_requirements", "REQUIREMENTS.md")}
PIN = {"pa19.py": "abb4552ab9ce42a4c47ecf592c20f7743c79849e99e98e99dfc6afcd46825e48",
       "pa19_stage2.json": "50994ed9f78fe96c7f33ddf686c4c094256392ac9caf1a44fecf493f76b4d1e4",
       "pa18_stage2.json": "916114cafe5c9543effcefdd92c874f5780359111176d62881455196b3880735",
       "PA18_RESULT.md": "ed07a529d1d9fa6984f189cef9273d9a25c73ab7ff480958bb33ba34c0ab86cd",
       "pa5.py": "aef1013573159e3154a09c4a5fed56ed670e968ae5e979f2b935dc18a86c30e5",
       "pa2_lib.py": "2f4bca268adf2ed4a7d2a53e90dc9893f5e8abf7bfc26ef767c44057261ec1e6",
       "SLR1_REQUIREMENTS.md": "e5ee23e76f09872051d075fbd435789e2dabc2b61addc99cdaa489a7e1aeb43b"}
LINES = {"pa2_lib.py": ["OD, H0 = 0.1196, 65.0; hh = H0 / 100; OMD0 = OD / hh ** 2; RHOD0 = OD * 277.5; JLINE = 0.42 / hh",
                        "a = 1 / (1 + z); kJ = math.sqrt(1.5 * OMD0 * a ** -3) * H0 / cs; return 2 * math.pi * (1 + z) / kJ"],
         "pa5.py": ["def lam_fs(m_eV, z, xi=1.0, OL=0.6847, h=0.674):",
                    "k = 0.82 * math.sqrt(OL + (1 - OL) * (1 + z) ** 3) / (1 + z) ** 2 * (m_eV / xi) * h"],
         "SLR1_REQUIREMENTS.md": ["dust-like to lambda_hm <= 0.42 Mpc/h through z 2-3 (c_s <= 6-13 km/s)"],
         "PA18_RESULT.md": ["(b) dwarf spheroidals: PA5's row, shift below 1e-7 against 0.05, clear"]}
LIMIT = 0.3; TUNE = 0.01; GLIST = [0.1, 0.3, 1, 3, 10, 30, 100, 1000]; MUT = False
MSUN = 1.98847e30; YEAR = 3.15576e7; NNU = 3.044; OMD = 0.1196; OLH2 = 0.6847 * 0.674 ** 2

# ------------------------------------------------------------------ PA2's and PA5's P6 formulas (copied; checked verbatim in K0)
ODJ, H0J = 0.1196, 65.0; hhJ = H0J / 100; OMD0 = ODJ / hhJ ** 2; JLINE = 0.42 / hhJ
def lamJ(z, cs):
    a = 1 / (1 + z); kJ = math.sqrt(1.5 * OMD0 * a ** -3) * H0J / cs; return 2 * math.pi * (1 + z) / kJ
def lam_fs(m_eV, z, xi=1.0, OL=0.6847, h=0.674):
    k = 0.82 * math.sqrt(OL + (1 - OL) * (1 + z) ** 3) / (1 + z) ** 2 * (m_eV / xi) * h
    return 2 * math.pi / k


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def load19():
    if sha(FILES["pa19.py"]) != PIN["pa19.py"]: return None
    spec = importlib.util.spec_from_file_location("pa19", FILES["pa19.py"]); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m


# ------------------------------------------------------------------ closed forms over a uniformly filled sea with top x = p / (m c)
def R_f(x):                      # 3 P over the relativistic-limit energy
    if MUT: return 1.0
    if x < 0.02: return x * (0.8 - x * x * (2 / 7 - x * x * (1 / 6 - x * x * 5 / 44)))
    r = math.sqrt(1 + x * x); return 4 / x ** 4 * (x ** 3 * r / 4 - 0.375 * (x * r - math.asinh(x)))
def em1_f(x):                    # mean energy per particle over m c^2, minus 1
    if MUT: return 0.75 * x
    if x < 0.05: x2 = x * x; return x2 * (0.3 - x2 * (3 / 56 - x2 * (1 / 48 - x2 * 15 / 1408)))
    r = math.sqrt(1 + x * x); return 3 / x ** 3 * (x * (2 * x * x + 1) * r - math.asinh(x)) / 8 - 1
def b2_f(x):                     # mean beta^2
    if x < 0.05: x2 = x * x; return 3 * x2 * (1 / 5 - x2 * (1 / 7 - x2 * (1 / 9 - x2 / 11)))
    return 1 - 3 / x ** 2 + 3 * math.atan(x) / x ** 3
def Am1_f(x0): return x0 * x0 / (math.sqrt(1 + x0 * x0) + 1)        # m_P / (2 m) - 1
def R_quad(x, P): return 4 / x ** 4 * P.quad(lambda u: u ** 4 / np.sqrt(1 + u * u), 0.0, x, 400)
def e_quad(x, P): return 3 / x ** 3 * P.quad(lambda u: u ** 4 / (np.sqrt(1 + u * u) + 1), 0.0, x, 400)

# throttled limit: both measures in units of PA19's floor, at s = (1 + z_f) / (1 + z)
def DP_thr(s, x0): return s ** 4 * R_f(x0) if s <= 1 else R_f(x0 / s)
def DE_thr(s, x0):
    if s <= 1: return 4 * s / (3 * x0) * (Am1_f(x0) * (1 - s ** 3) + s ** 3 * em1_f(x0))
    return 4 * s / (3 * x0) * em1_f(x0 / s)
def DE_peak(x0):                 # largest energy measure over all epochs (closed form; checked against a grid in K1)
    A, E = Am1_f(x0), em1_f(x0)
    s = 1.0 if A - E <= 0 else min(1.0, (A / (4 * (A - E))) ** (1 / 3))
    return DE_thr(s, x0), s
def Dmax(x0):
    p, (e, s) = R_f(x0), DE_peak(x0)
    return (p, "pressure", 1.0) if p >= e else (e, "energy", s)
def x_max(floor, fn=lambda x: Dmax(x)[0], lo=1e-8, hi=1e6, its=200):
    if floor <= LIMIT: return float("inf")
    lo, hi = math.log(lo), math.log(hi)
    for _ in range(its):
        mid = 0.5 * (lo + hi)
        if floor * fn(math.exp(mid)) <= LIMIT: lo = mid
        else: hi = mid
    return math.exp(lo)
def count_at(z1, x0, zF1, floor):
    s = x0 * zF1 / z1; return floor * max(DP_thr(s, x0), DE_thr(s, x0))


# ------------------------------------------------------------------ finite decay rate
def E2(z1, om):                  # (H / 100 km/s/Mpc)^2
    return om["r"] * z1 ** 4 + om["m"] * z1 ** 3 + om["L"]
def solve(G, zf1=None, om=None, form="c", n=8000, s_end=None):
    """dy/ds = -3 s^2 F(G y / (3 h s^3)); exact update per step with the rate frozen at the step's geometric middle.
    zf1 None: radiation only (h = s^-2). Returns step edges S, birth middles sm, births b, occupancy fraction Fb, y after each step."""
    smin = 1e-4 * min(1.0, G); s_end = s_end or (zf1 if zf1 else 1e3)
    if s_end > 1:                # s = 1 is a step edge, so the end of the throttled decay is not straddled
        n1 = max(1, min(n - 1, int(round(n * math.log(1 / smin) / math.log(s_end / smin)))))
        S = np.concatenate([np.geomspace(smin, 1.0, n1 + 1), np.geomspace(1.0, s_end, n - n1 + 1)[1:]])
    else: S = np.geomspace(smin, s_end, n + 1)
    sm = np.sqrt(S[:-1] * S[1:])
    if zf1 is None: hh = sm ** -2
    else:
        z1 = np.maximum(zf1 / sm, 1.0); hh = np.sqrt(E2(z1, om) / E2(zf1, om))
    kap = G / (3 * hh * sm ** 3); cap = S[1:] ** 3 - S[:-1] ** 3
    y = 1 - smin ** 3; b = np.zeros(n); ye = np.zeros(n)
    lp = lambda L: math.log1p(math.exp(-abs(L))) if abs(L) < 700 else 0.0
    for i in range(n):                                   # births are computed directly, never as a difference of two y
        k, c = float(kap[i]), float(cap[i])
        if y <= 1e-300: y = 0.0; continue
        a = k * y
        if a < 1e-6: bi = -y * math.expm1(-k * c)        # free decay: F(u) = u in both forms
        elif form == "c":
            L0 = a if a > 35 else math.log(math.expm1(a)); L1 = L0 - k * c
            bi = ((k * c if L1 >= 0 else max(L0, 0.0)) + lp(L0) - lp(L1)) / k
        else:                                            # b - c - log(1 - b / y) / k = 0, Newton from the right
            bi = min(c * a / (1 + a), y * (1 - 1e-15))
            for _ in range(80):
                db = (bi - c - math.log1p(-bi / y) / k) / (1 + 1 / (k * (y - bi))); bi -= db
                if abs(db) <= 1e-15 * abs(bi): break
        bi = min(max(bi, 0.0), y); b[i] = bi; y -= bi; ye[i] = y
    return S, sm, b, b / cap, ye
def measures(x0, S, sm, b, ye, epochs):
    A = Am1_f(x0); dp, de = [], []
    for s in epochs:
        k = int(np.searchsorted(S[1:], s, side="right"))
        if k == 0: dp.append(0.0); de.append(4 * s / (3 * x0) * A); continue
        xs = x0 * sm[:k] / s; r = np.sqrt(1 + xs * xs)
        beta = np.ones(k) if MUT else xs / r; eps1 = xs if MUT else xs * xs / (r + 1)
        dp.append(4 / 3 * float(np.sum(b[:k] * sm[:k] * beta)))
        de.append(4 * s / (3 * x0) * (A * float(ye[k - 1]) + float(np.sum(b[:k] * eps1))))
    return np.array(dp), np.array(de)
def Dmax_G(x0, G, zf1=None, om=None, form="c", n=8000):
    S, sm, b, Fb, ye = solve(G, zf1, om, form, n, s_end=min(zf1, 3000.0) if zf1 else 1e3)
    ep = np.unique(np.concatenate([np.geomspace(0.05, min(300.0, S[-1]), 600), [min(1.0, S[-1])]]))
    dp, de = measures(x0, S, sm, b, ye, ep); return float(max(dp.max(), de.max())), float(dp.max()), float(de.max())
def frac90(G, zf1=None, om=None, form="c", n=8000):
    S, sm, b, Fb, ye = solve(G, zf1, om, form, n, s_end=min(zf1, 3000.0) if zf1 else 1e3)
    return float(np.sum(b[Fb >= 0.9]) / np.sum(b))
def y_at(S, ye, s):
    if s <= S[1]: return 1.0
    if s >= S[-1]: return float(ye[-1])
    return float(np.interp(math.log(s), np.log(S[1:]), ye))
def rk4(G, s_end, n, form="c"):  # independent integrator, radiation only
    F = (lambda u: -math.expm1(-u)) if form == "c" else (lambda u: u / (1 + u))
    f = lambda s, y: -3 * s * s * F(G * max(y, 0.0) / (3 * s)); s0 = 1e-4 * min(1.0, G); y = 1 - s0 ** 3
    S = np.exp(np.linspace(math.log(s0), math.log(s_end), n + 1))
    for i in range(n):
        s, h = float(S[i]), float(S[i + 1] - S[i])
        k1 = f(s, y); k2 = f(s + h / 2, y + h / 2 * k1); k3 = f(s + h / 2, y + h / 2 * k2); k4 = f(s + h, y + h * k3)
        y = max(y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0.0)
    return y


# ------------------------------------------------------------------ stage 1
def stage1(mutate):
    global MUT
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER); P_(f"PA20 stage 1 (controls){' MUTATE: daughters counted as radiation whatever their speed' if mutate else ''}. kappa = 1/2 and 5.41 FITTED. No D1 to D7 number at the real floors is printed here.")
    ck = {}; Rj = dict(banner=BANNER, lane="PA20", stage=1, mutate=mutate)
    # K0
    hs = {k: sha(p) for k, p in FILES.items()}; ck["K0_pins"] = bool(all(hs[k] == PIN[k] for k in PIN))
    txt = {k: open(FILES[k], encoding="utf-8").read() for k in LINES}
    ck["K0_lines"] = bool(all(s in txt[k] for k, L in LINES.items() for s in L))
    P_(f"K0 pins {'match' if ck['K0_pins'] else 'DO NOT MATCH: ' + ', '.join(k for k in PIN if hs[k] != PIN[k])}; formula and requirement lines {'found verbatim' if ck['K0_lines'] else 'NOT FOUND'}")
    P = load19()
    if P is None: P_("pa19.py does not match its pin: NOT READY"); sys.exit(1)
    J18 = json.load(open(FILES["pa18_stage2.json"])); J19 = json.load(open(FILES["pa19_stage2.json"])); mab = P.m_abund(); ok0 = True
    for f in P.FEET:
        eg, same = P.foot_inputs(J18, f); e, el = eg["m_high"], eg["m_low"]; S1 = P.SHARE * e["m"] / mab; nu1 = e["R_median"] / S1
        fl = P.C0 * nu1 ** (4 / 3); n = P.n0() * nu1; pF = P.HBAR * (6 * math.pi ** 2 * n) ** (1 / 3); zF1 = e["m"] * P.EVKG * P.C / pF
        fl_low = P.C0 * (el["R_median"] / (P.SHARE * el["m"] / mab)) ** (4 / 3); j = J19["per_foot"][f]; i5 = j["I5"]["Q1"]
        d = [fl / j["floor"] - 1, n / 1e6 / i5["n_cm3"] - 1, pF * P.C / P.EVJ / i5["pF_eV"] - 1, zF1 / i5["one_plus_z_rel"] - 1, fl_low / j["I4_floor_m_low"] - 1]
        d += [P.C0 * (v / S1) ** (4 / 3) / j["per_cluster"][k] - 1 for k, v in e["R"].items()]
        ok0 &= same and max(abs(v) for v in d) <= 1e-9
        P_(f"   [{f}] PA19's floor, needed number, top momentum, 1 + z_F, bottom-edge floor and seven cluster floors reproduced: largest relative difference {max(abs(v) for v in d):.1e}")
    ck["K0_pa19"] = bool(ok0)
    MUT = mutate
    # K1
    xs = [1e-3, 0.1, 0.5, 1.0, 3.0, 30.0]; MUT = False
    dR = max(abs(R_f(x) / R_quad(x, P) - 1) for x in xs); dE = max(abs(em1_f(x) / e_quad(x, P) - 1) for x in xs)
    lims = (abs(R_f(1e-4) / (4e-4 / 5) - 1), abs(R_f(1e4) - 1)); g = np.geomspace(1e-6, 1e4, 2000)
    mono = bool(np.all(np.diff([R_f(float(x)) for x in g]) > 0) and np.all(np.diff([Dmax(float(x))[0] for x in g]) > 0))
    sg = np.concatenate([np.geomspace(1e-4, 1, 20001), np.geomspace(1, 50, 4001)])
    dpk = max(abs(max(DE_thr(float(s), x) for s in sg) / DE_peak(x)[0] - 1) for x in (0.05, 0.3, 1.0, 3.0, 30.0))
    ck["K1_closed_forms"] = bool(dR <= 1e-9 and dE <= 1e-9); ck["K1_limits"] = bool(lims[0] <= 1e-6 and lims[1] <= 1e-6)
    ck["K1_monotone"] = mono; ck["K1_energy_peak"] = bool(dpk <= 1e-6)
    P_(f"K1 closed forms against quadrature: R {dR:.1e}, e - 1 {dE:.1e} (line 1e-9); limits R(1e-4) / (4e-4 / 5) - 1 = {lims[0]:.1e}, R(1e4) - 1 = {lims[1]:.1e} (line 1e-6); R and the graded count rise with x0 on 2,000 points: {mono}; "
       f"closed-form peak of the energy measure against a grid of epochs: {dpk:.1e} (line 1e-6)")
    MUT = mutate
    # K2
    k2a = []; S, sm, b, Fb, ye = solve(1e6)
    dy = float(np.max(np.abs(ye - np.maximum(0.0, 1 - np.minimum(S[1:], 1.0) ** 3))))
    for x0 in (0.3, 1.0, 3.0): k2a.append(abs(Dmax_G(x0, 1e6)[1] / R_f(x0) - 1))
    ck["K2_throttled_limit"] = bool(dy <= 1e-3 and max(k2a) <= 1e-3)
    P_(f"K2 at G = 1e6: largest |y - (1 - s^3)| = {dy:.1e}; largest pressure measure against R(x0) at x0 = 0.3, 1, 3: {max(k2a):.1e} (line 1e-3)")
    cons, occ, cross = 0.0, 0.0, 0.0
    for G in GLIST:
        for form in ("c", "o"):
            S, sm, b, Fb, ye = solve(G, form=form); cons = max(cons, abs((1 - S[0] ** 3) - float(ye[-1]) - float(np.sum(b)))); occ = max(occ, float(Fb.max()))
    for G in (0.1, 1.0):
        for form in ("c", "o"):
            S, sm, b, Fb, ye = solve(G, form=form, s_end=1.5); cross = max(cross, abs(float(ye[-1]) - rk4(G, 1.5, 200000, form)))
    S2, _, _, _, ye2 = solve(1.0, n=32000, s_end=20.0); S1_, _, _, _, ye1 = solve(1.0, n=8000, s_end=20.0)
    conv = max(abs(y_at(S1_, ye1, s) - y_at(S2, ye2, s)) for s in (0.3, 1.0, 2.0, 5.0))
    ck["K2_conservation"] = bool(cons <= 1e-6 and occ <= 1 + 1e-9); ck["K2_cross_check"] = bool(cross <= 1e-4 and conv <= 1e-4)
    P_(f"K2 at G = {GLIST}, both forms: daughters made against parents lost {cons:.1e} (line 1e-6); largest occupancy over f_s {occ:.6f} (line 1); "
       f"against an independent Runge-Kutta run at G = 0.1 and 1 (added by the builder): {cross:.1e}; 8,000 against 32,000 steps: {conv:.1e} (line 1e-4)")
    S, sm, b, Fb, ye = solve(1e-3, n=16000); rat = y_at(S, ye, 30.0) / y_at(S, ye, 10.0); want = math.exp(-1e-3 * (900 - 100) / 2)
    ck["K2_free_decay"] = bool(abs(rat / want - 1) <= 0.01)
    P_(f"K2 at G = 1e-3, radiation only: y(30) / y(10) = {rat:.5f} against exp(-G (900 - 100) / 2) = {want:.5f} (line 1 %)")
    # K3
    rng = random.Random(20261208); e = P.foot_inputs(J18, "canonical")[0]["m_high"]; nu1 = e["R_median"] / (P.SHARE * e["m"] / mab); d3 = 0.0
    for x0 in [1.0] + [math.exp(rng.uniform(math.log(1e-3), math.log(1e3))) for _ in range(20)]:
        for Q in (1.0, 2.0, 4.0):
            n = P.n0() * nu1 * Q ** 0.25; mQ = e["m"] * Q ** -0.25; pF = P.HBAR * (6 * math.pi ** 2 * n / Q) ** (1 / 3)
            p0 = x0 * mQ * P.EVKG * P.C; af = pF / p0; made = Q * (4 * math.pi / 3) * p0 ** 3 * af ** 3 / (2 * math.pi * P.HBAR) ** 3
            d3 = max(d3, abs(made / n - 1), abs((1 / af) / (x0 * mQ * P.EVKG * P.C / pF) - 1), abs(p0 * af / pF - 1))
    heavy = abs(Dmax(1e3)[0] - 1)
    ck["K3_sea"] = bool(d3 <= 1e-9); ck["K3_heavy_parent"] = bool(heavy <= 1e-5)
    P_(f"K3 at the end of the throttled decay: number made against PA19's needed number, 1 + z_f against x0 (1 + z_F), top momentum against p0 at z_f: {d3:.1e} (line 1e-9, 21 x0 times 3 Q); "
       f"x0 = 1e3: largest count over PA19's floor - 1 = {Dmax(1e3)[0] - 1:.1e} (line 1e-5)")
    # K4 twins at a unit floor 0.43
    hv = 0.43 * Dmax(10.0)[0]; lt = 0.43 * Dmax(0.1)[0]; xm = x_max(0.43)
    ck["K4_heavy_twin"] = bool(hv > LIMIT); ck["K4_light_twin"] = bool(lt <= LIMIT and xm > 0.1)
    P_(f"K4 twins at a unit floor 0.43: planted x0 = 10 reads {hv:.3f} ({'above' if hv > LIMIT else 'NOT above'} 0.3); planted x0 = 0.1 reads {lt:.3f} ({'under' if lt <= LIMIT else 'NOT under'} 0.3"
       f"{', inside the window' if (lt <= LIMIT and xm > 0.1) else ''})")
    ready = all(ck.values()); Rj.update(checks=ck, ready=bool(ready), pins=hs)
    P_(("READY" if ready else "NOT READY: " + ", ".join(k for k, v in ck.items() if not v)) + (" (MUTATE)" if mutate else ""))
    tag = "_MUTATE" if mutate else ""
    open(os.path.join(HERE, f"pa20_stage1{tag}.out"), "w").write("\n".join(OUT) + "\n")
    if not mutate: json.dump(Rj, open(os.path.join(HERE, "pa20_stage1.json"), "w"), indent=1)


# ------------------------------------------------------------------ stage 2
def stage2():
    p2 = os.path.join(HERE, "pa20_stage2.json")
    if os.path.exists(p2): sys.exit("pa20_stage2.json exists: stage 2 runs once.")
    s1 = json.load(open(os.path.join(HERE, "pa20_stage1.json")))
    if not s1.get("ready"): sys.exit("stage 1 is NOT READY: no word.")
    if any(sha(FILES[k]) != PIN[k] for k in PIN): sys.exit("a pin does not match: no word.")
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P = load19(); J18 = json.load(open(FILES["pa18_stage2.json"])); mab = P.m_abund()
    P_(BANNER); P_("PA20 stage 2 (run once). kappa = 1/2 and 5.41 FITTED; canonical / alt never pooled. A pass would not be an adoption.")
    P_("Class: a cold boson parent P -> f + f, x0 = p0 / (m c), m_P = 2 m sqrt(1 + x0^2); primary case g = 2, saturation occupancy 1/2 (Q = 1). BUDGET SET BY THE PARENT'S ABUNDANCE (CHOSEN).")
    og = math.pi ** 2 / 15 * (P.KB * P.TCMB) ** 4 / (P.HBAR * P.C) ** 3 / P.C ** 2 / P.RHOC_H2
    om = dict(r=og * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * NNU), m=OMD * (1 + 1 / P.SHARE), L=OLH2)
    Hs = lambda z1: 1e5 / P.MPC * math.sqrt(E2(z1, om)); PTH = 7 * math.pi ** 4 / (180 * P.ZETA3); kTnu = P.KB * P.TNU0
    Rj = dict(banner=BANNER, lane="PA20", stage=2, limit=LIMIT, tune_line=TUNE, omegas=om, per_foot={}); lean = {}
    for f in P.FEET:
        eg, same = P.foot_inputs(J18, f); e, el = eg["m_high"], eg["m_low"]; S1 = P.SHARE * e["m"] / mab; nu1 = e["R_median"] / S1
        fl = P.C0 * nu1 ** (4 / 3); per = {k: P.C0 * (v / S1) ** (4 / 3) for k, v in e["R"].items()}; share = e["R_median"] / P.SHARE
        def sea(m_eV, nu, Q):
            n = P.n0() * nu * Q ** 0.25; mQ = m_eV * Q ** -0.25; pF = P.HBAR * (6 * math.pi ** 2 * n / Q) ** (1 / 3)
            return n, mQ, pF, mQ * P.EVKG * P.C / pF
        n, m, pF, zF1 = sea(e["m"], nu1, 1.0)
        # ---- D1
        xm = x_max(fl); dm, which, speak = Dmax(xm); c1 = 2 * math.sqrt(1 + xm * xm); w = Am1_f(xm)
        D1 = (f"A DECAY WINDOW EXISTS ON RADIATION (2 m < m_P <= {c1:.3f} m, width {w:.3f})" if w >= TUNE else f"A DECAY WINDOW EXISTS ONLY BY TUNING (width {w:.2e})")
        P_(f"[{f}] window top {m:.3f} eV; need (median) {e['R_median']:.3f} per baryon = {share:.3f} of the cold amount; PA19's floor {fl:.4f}; needed number {n / 1e6:.2f} per cm^3; 1 + z_F = {zF1:.0f}")
        P_(f"   D1 strictest reading (the count at every epoch), throttled limit: x_max = {xm:.4f} ({which} measure binds, at s = {speak:.3f}); parent mass {2 * m:.2f} to {c1 * m:.2f} eV; decay ends at 1 + z_f up to {xm * zF1:.0f}")
        P_(f"      -> {D1}")
        wc = {k: Am1_f(x_max(v)) for k, v in per.items()}; xc = {k: x_max(v) for k, v in per.items()}; kmin = min(wc, key=wc.get); k7 = sum(v >= TUNE for v in wc.values())
        P_("   D1b per cluster, width of its own window: " + ", ".join(f"{k} {v:.3f}" for k, v in sorted(wc.items(), key=lambda kv: kv[1])) +
           f" -> common to all seven: x0 <= {xc[kmin]:.4f}, m_P <= {2 * math.sqrt(1 + xc[kmin] ** 2):.3f} m, width {wc[kmin]:.3f} ({kmin} binds); {k7} of 7 at or above the 1 % line")
        # ---- D1c
        zb = np.geomspace(1e8, 1e10, 201); bbn = lambda x0: max(count_at(float(z), x0, zF1, fl) for z in zb)
        lo, hi = math.log(1e-3), math.log(1e9)
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if bbn(math.exp(mid)) <= LIMIT: lo = mid
            else: hi = mid
        xb = math.exp(lo)
        P_(f"   D1c as PA5 read the line (the count at nucleosynthesis, 1 + z from 1e8 to 1e10): at x_max the count is {bbn(xm):.1e}; that reading alone allows x0 up to {xb:.3g} (m_P up to {2 * math.sqrt(1 + xb * xb) * m / 1e3:.3g} keV)")
        zl = [1090.0, 3400.0, 1e4, 2.5e4, 8.4e4, 1e8]; xl = [0.1, 0.5, xm, 3.0, 10.0, 100.0]; tab = {}
        P_("   D1c the count (larger of the two measures) at 1 + z = " + ", ".join(f"{z:g}" for z in zl) + ":")
        for x0 in xl:
            row = [count_at(z, x0, zF1, fl) for z in zl]; tab[f"{x0:.6g}"] = row
            P_(f"      x0 = {x0:<7.4g} (m_P = {2 * math.sqrt(1 + x0 * x0):.3f} m, 1 + z_f = {x0 * zF1:.3g}): " + ", ".join(f"{v:.4f}" if v >= 1e-4 else f"{v:.1e}" for v in row) + f"; largest at any epoch {fl * Dmax(x0)[0]:.4f}")
        nul = el["R_median"] / (P.SHARE * el["m"] / mab); fl_low = P.C0 * nul ** (4 / 3); xml = x_max(fl_low); nlo, mlo, pFlo, zF1lo = sea(el["m"], nul, 1.0)
        P_(f"   D1c at PA18's bottom edge {el['m']:.3f} eV (floor {fl_low:.3f}): x_max = {xml:.4f}, m_P <= {2 * math.sqrt(1 + xml * xml):.3f} m, width {Am1_f(xml):.3f}; 1 + z_F = {zF1lo:.0f}")
        qrow = {}
        for Q in (2.0, 4.0):
            nq, mq, pq, zq = sea(e["m"], nu1, Q); qrow[f"Q{Q:g}"] = dict(m_top=mq, n_cm3=nq / 1e6, one_plus_zF=zq)
            P_(f"   D1c Q = {Q:g}: window top {mq:.3f} eV, needed number {nq / 1e6:.1f} per cm^3, 1 + z_F = {zq:.0f}; x_max and the width are unchanged (the floor does not depend on Q); parent {2 * mq:.2f} to {c1 * mq:.2f} eV")
        # ---- D2
        P_("   D2 finite decay rate, G = Gamma / H(z_f), primary form (information):")
        d2 = {}
        for G in GLIST:
            xg = x_max(fl, fn=lambda x: Dmax_G(x, G, x * zF1, om)[0], lo=1e-3, hi=30.0, its=30); zf = 0.5 * zF1
            S, sm, b, Fb, ye = solve(G, zf, om); f90 = float(np.sum(b[Fb >= 0.9]) / np.sum(b)); left = [y_at(S, ye, zf / z) for z in (1090.0, 21.0, 1.0)]
            d2[f"{G:g}"] = dict(x_max=xg, width=Am1_f(xg), frac90_at_x05=f90, parent_left_at_x05=left)
            P_(f"      G = {G:<6g}: x_max {xg:.4f} (width {Am1_f(xg):.3f}); at x0 = 0.5: daughters born at occupancy >= 0.9 f_s {f90:.3f}; parent left at 1 + z = 1090, 21, 1: " + ", ".join(f"{v:.2e}" for v in left))
        g90 = {}
        for lab, x0 in (("x0 = 0.5", 0.5), ("x_max", xm)):
            for form in ("c", "o"):
                lo, hi = math.log(0.05), math.log(1e7)
                for _ in range(30):
                    mid = 0.5 * (lo + hi)
                    if frac90(math.exp(mid), x0 * zF1, om, form) >= 0.9: hi = mid
                    else: lo = mid
                Gs = math.exp(hi); tau = 1 / (Gs * Hs(x0 * zF1)) / YEAR; g90[f"{lab} {form}"] = dict(G90=Gs, lifetime_yr=tau, one_plus_zf=x0 * zF1)
                P_(f"      least G with 90 % of daughters born at occupancy >= 0.9 f_s, {lab}, {'primary' if form == 'c' else 'one-way'} form: G = {Gs:.3g}; free lifetime at most {tau:.3g} yr (H at 1 + z_f = {x0 * zF1:.3g})")
        # ---- D3
        xgal = 21.0 / zF1
        P_(f"   D3 throttled limit: the parent is exhausted at 1 + z_f = x0 * {zF1:.0f}; parent left at 1 + z = 21 and today is 0 for x0 >= {xgal:.2e} (m_P / (2 m) - 1 >= {Am1_f(xgal):.1e}); below that parent halos would exist at 1 + z = 21 (PA7 / PA14 rows; not graded)")
        P_(f"      -> PARENT GONE BEFORE GALAXIES (for x0 >= {xgal:.2e})")
        d3 = {}
        for x0 in (0.1, 0.5, xm):
            xe, xr = min(x0, 3400.0 / zF1), min(x0, 1090.0 / zF1); d3[f"{x0:.6g}"] = dict(birth_speed_c=x0 / math.sqrt(1 + x0 * x0), rest_energy_to_motion=1 - 1 / math.sqrt(1 + x0 * x0),
                                                                                       not_rest_at_3400=em1_f(xe) / (1 + em1_f(xe)), not_rest_at_1090=em1_f(xr) / (1 + em1_f(xr)))
            P_(f"      x0 = {x0:.4g}: birth speed {x0 / math.sqrt(1 + x0 * x0):.3f} c; share of the parent's rest energy that ends as motion {1 - 1 / math.sqrt(1 + x0 * x0):.3f}; "
               f"share of the dark sector's energy not in rest mass at 1 + z = 3400: {em1_f(xe) / (1 + em1_f(xe)):.2e}, at 1090: {em1_f(xr) / (1 + em1_f(xr)):.2e}")
        # ---- D4
        def sig(z1, zF): return P.C / 1e3 * math.sqrt(b2_f(z1 / zF) / 3)
        d4 = {}
        for lab, zF, mm in (("top", zF1, m), ("bottom", zF1lo, mlo)):
            row = {z: dict(sigma_kms=sig(z + 1, zF), lamJ=lamJ(z, sig(z + 1, zF))) for z in (10, 1089)}; ratio = max(v["lamJ"] for v in row.values()) / JLINE
            d4[lab] = dict(m=mm, rows={str(k): v for k, v in row.items()}, ratio=ratio)
            P_(f"   D4 window {lab} ({mm:.3f} eV), decay complete before the epoch read, PA5's P6 rule: z 10 sigma {row[10]['sigma_kms']:.3g} km/s lambda_J {row[10]['lamJ']:.3g} Mpc; z 1089 sigma {row[1089]['sigma_kms']:.4g} km/s lambda_J {row[1089]['lamJ']:.3g} Mpc; line {JLINE:.3f} Mpc: as if whole {'PASSES' if ratio <= 1 else f'FAILS BY {ratio:.3g}'}")
        r4 = d4["top"]["ratio"]; whole = share >= 1 - 1e-9; w4 = 'PASSES' if r4 <= 1 else f'FAILS BY {r4:.3g}'
        D4 = w4 if whole else f"NOT EVALUABLE (mixed early universe: the daughters are {share:.2f} of the cold amount; as if whole: {w4})"
        xcr = 1090.0 * 0.1 ** (1 / 3) / zF1; wcr = Am1_f(xcr); D4c = f"COLD AT RECOMBINATION ONLY BY TUNING (width {wcr:.2e})" if wcr < TUNE else f"COLD AT RECOMBINATION WITHOUT TUNING (width {wcr:.3f})"
        P_(f"      -> {D4}")
        P_(f"      corner: 90 % of the parent undecayed at 1 + z = 1090 needs 1 + z_f <= {xcr * zF1:.0f}, x0 <= {xcr:.4f}, m_P / (2 m) - 1 <= {wcr:.2e} -> {D4c}; inside it the parent is also gone by 1 + z = 21 for x0 >= {xgal:.2e}")
        # ---- D5
        vF = P.C / 1e3 * (1 / zF1) / math.sqrt(1 + zF1 ** -2); s0 = sig(1.0, zF1); sz = {z: sig(1 + z, zF1) for z in (2.0, 2.5, 3.0)}
        xi = 0.75 * pF * P.C / (PTH * kTnu); lf = {z: lam_fs(m, z, xi) for z in (2.5, 3.0, 10.0, 1089.0)}; hline = 0.42 / 0.674
        mfs = {z: 4 * math.pi / 3 * (lf[z] * P.MPC / 2) ** 3 * om["m"] * P.RHOC_H2 / MSUN for z in (3.0, 10.0)}
        if sz[3.0] <= 6: D5a = "AS THE STRUCTURE CARRIER: PASSES"
        elif sz[2.0] > 13: D5a = f"AS THE STRUCTURE CARRIER: FAILS BY {sz[2.0] / 13:.3g} to {sz[3.0] / 6:.3g}"
        else: D5a = "AS THE STRUCTURE CARRIER: INSIDE H7'S OWN RANGE"
        P_(f"   D5 speeds: top speed today {vF:.2f} km/s; sigma today {s0:.2f} km/s; sigma at z = 2, 2.5, 3: {sz[2.0]:.1f}, {sz[2.5]:.1f}, {sz[3.0]:.1f} km/s against H7's c_s <= 6 to 13 km/s")
        P_(f"      free-streaming length (PA5's formula at the sea's mean momentum, xi_eff {xi:.4f}): z 2.5 {lf[2.5]:.2f} Mpc, z 3 {lf[3.0]:.2f} Mpc, z 10 {lf[10.0]:.2f} Mpc, z 1089 {lf[1089.0]:.1f} Mpc, against 0.42 Mpc/h = {hline:.3f} Mpc "
           f"(over by {lf[2.5] / hline:.3g} at z 2.5, {lf[3.0] / hline:.3g} at z 3); free-streaming mass {mfs[3.0]:.2e} M_sun at z 3, {mfs[10.0]:.2e} at z 10")
        P_(f"      -> {D5a}")
        P_(f"      -> AS A CLUSTER-ONLY SHARE: NOT EVALUABLE (the daughters are {share:.3f} of the cold amount and smooth below these lengths; the remaining {1 - share:.3f} would have to carry the structure; no grader on the record reads the forest for a mixed cold component)")
        # ---- D6, D7, first line
        D6 = "REASON STATED; (a) AND (b) CLEAR" if w >= TUNE else "FAILS AT (a)"
        P_(f"   D6 non-detection: (a) radiation D1; (b) dwarf spheroidals PA5's row (read from PA18: shift below 1e-7 against 0.05, clear); (c) laboratory: the fermion only through mixing with neutrinos (at zero mixing none applies), the parent gone and coupled only to the fermion (stated reasons, not computed); (d) D5 -> {D6}")
        xlate = 3.5 / zF1
        P_(f"   D7 decay still running at 1 + z <= 3.5 needs x0 <= {xlate:.2e}, m_P / (2 m) - 1 <= {Am1_f(xlate):.1e}; no map to SLR1's edge in R_fold units is built: NOT MAPPED")
        cand = (w >= TUNE) and whole and (r4 <= 1) and D6.startswith("REASON")
        if cand: first = "A CANDIDATE ON THE ROWS GRADED HERE"
        elif w >= TUNE and not whole: first = f"RADIATION STOP LIFTED BY A DECAYING COLD PARENT; NOT A CANDIDATE (cold enough early NOT EVALUABLE; as if whole {w4})"
        elif w >= TUNE: first = f"RADIATION STOP LIFTED BY A DECAYING COLD PARENT; NOT A CANDIDATE (cold enough early {w4})"
        else: first = "RADIATION STOP LIFTED ONLY BY TUNING; NOT A CANDIDATE"
        rob = "ROBUST ACROSS CLUSTERS" if k7 == 7 else f"FRAGILE ({k7} of 7)"
        P_(f"   first line [{f}]: {D1}; {rob}. {first}")
        Rj["per_foot"][f] = dict(m_top=m, need=e["R_median"], share=share, floor=fl, n_cm3=n / 1e6, one_plus_zF=zF1, x_max=xm, binds=which, c_max=c1, width=w, D1=D1,
                                 per_cluster_floor=per, per_cluster_xmax=xc, per_cluster_width=wc, common_xmax=xc[kmin], common_width=wc[kmin], common_binds=kmin, k7=int(k7), robust=rob,
                                 bbn_count_at_xmax=bbn(xm), bbn_x_allowed=xb, epoch_table=dict(one_plus_z=zl, rows=tab), bottom=dict(m=el["m"], floor=fl_low, x_max=xml, width=Am1_f(xml), one_plus_zF=zF1lo),
                                 Q=qrow, D2=d2, G90=g90, x_gal=xgal, D3=d3, D4=dict(word=D4, cells=d4, x_corner=xcr, width_corner=wcr, corner_word=D4c),
                                 D5=dict(vF_kms=vF, sigma0=s0, sigma_z={str(k): v for k, v in sz.items()}, xi_eff=xi, lam_fs={str(k): v for k, v in lf.items()}, line_Mpc=hline, M_fs={str(k): v for k, v in mfs.items()}, carrier=D5a,
                                         share_word="AS A CLUSTER-ONLY SHARE: NOT EVALUABLE"),
                                 D6=D6, x_late=xlate, width_late=Am1_f(xlate), candidate=bool(cand), first_line=first, rows_agree=bool(same))
        xe = math.floor(xc[kmin] * 1000) / 1000
        lean[f] = dict(floor_up=math.ceil(fl * 1e6), D_at_1_up=math.ceil(Dmax(1.0)[0] * 1e6), x_edge_x1000=int(round(xe * 1000)), D_edge_up=math.ceil(Dmax(xe)[0] * 1e6),
                       cluster_floor_up={k: math.ceil(v * 1e6) for k, v in per.items()}, wc_up_x1e9=math.ceil(wcr * 1e9), sig2_down_x1000=math.floor(sz[2.0] * 1000),
                       floor_down=math.floor(fl * 1e6), D_at_10_down=math.floor(Dmax(10.0)[0] * 1e6))
    Rj["lean_ints"] = lean
    Rj["first_line"] = {f: Rj["per_foot"][f]["first_line"] for f in P.FEET}
    json.dump(Rj, open(p2, "w"), indent=1); open(os.path.join(HERE, "pa20_stage2.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("stage1", "stage2"): sys.exit(__doc__)
    if sys.argv[1] == "stage1": stage1("--mutate" in sys.argv)
    else: stage2()
