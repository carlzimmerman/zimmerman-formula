#!/usr/bin/env python3
# TKS1 addendum A1 (FROZEN_CRITERIA_A1.md): the discretisation known answer at a precision double arithmetic can give,
# a second unseen case, and the instability gate re-read on an independent full static solve.
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Cold dark energy; footings canonical / alt never pooled. Reads tks1.json; imports nothing from tks1.py.
# Choice fixed before this script's first run: KA4a applies the stencil in its flux-difference form,
# W2 [ v_i + (l2/Nbar) (v_{i+1} - 2 v_i + v_{i-1}) / h^2 ]; the assembled-matrix product is printed beside, not graded.
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import json, math, sys, time
import numpy as np
from scipy.integrate import solve_ivp

T_WALL = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
K = 4 * math.pi * G
FOOT = {"canonical": dict(a0=9.3603e-11, mu_f=1.00), "alt": dict(a0=1.1312e-10, mu_f=0.765)}
MASSES = [(1e9, 1.0), (6e10, 3.0), (2e11, 5.0)]
QFAC = 59.5
MAIN = json.load(open(os.path.join(HERE, "tks1.json")))
RES = dict(lane="TKS1", addendum="A1")
P("TKS1 addendum A1. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")

# ---------------------------------------------------------------- KA4a / KA4b / A1-K1: periodic constant-coefficient test
def periodic_case(tag, n, h, W2, lr):
    """W2 in Gyr^-2, lr = l2/Nbar in kpc^2, h in kpc. Returns dict with the graded numbers."""
    c = lr / h ** 2
    x = np.arange(n) * h
    kj = 2 * np.pi * np.fft.fftfreq(n, d=h); kh = (2 / h) * np.sin(kj * h / 2)
    want = W2 * (1 - lr * kh ** 2)
    A = np.zeros((n, n))
    for i in range(n):
        A[i, i] = W2 * (1 - 2 * c); A[i, (i + 1) % n] += W2 * c; A[i, (i - 1) % n] += W2 * c
    rel_flux = 0.0; rel_mat = 0.0
    for k, w in zip(kj, want):
        v = np.exp(1j * k * x)
        flux = W2 * (v + lr * (np.roll(v, -1) - 2 * v + np.roll(v, 1)) / h ** 2)
        rel_flux = max(rel_flux, float(np.max(np.abs(flux / v - w)) / abs(w)))
        Av = np.array([np.dot(A[i], v) for i in range(n)])
        rel_mat = max(rel_mat, float(np.max(np.abs(Av / v - w)) / abs(w)))
    lam = np.sort(np.linalg.eigvals(A).real); ws = np.sort(want)
    eig_abs = float(np.max(np.abs(lam - ws))); big = float(np.max(np.abs(ws)))
    oka = rel_flux <= 1e-8; okb = eig_abs <= 1e-8 * big
    P(f"  [{tag}] n {n}, h {h:.5f} kpc, W2 {W2:.6e} Gyr^-2, l2/Nbar {lr:.6e} kpc^2")
    P(f"      KA4a stencil (flux-difference form) on each grid Fourier mode: largest rel {rel_flux:.3e} (line 1e-8) -> {'PASS' if oka else 'FAIL'}"
      f"   [beside, not graded: assembled-matrix product {rel_mat:.3e}]")
    P(f"      KA4b eigensolver vs formula: largest abs {eig_abs:.3e} Gyr^-2 = {eig_abs / big:.3e} of the largest |value| {big:.4e} (line 1e-8) -> {'PASS' if okb else 'FAIL'}")
    return dict(n=n, h_kpc=h, W2=W2, l2_over_Nbar_kpc2=lr, stencil_flux_rel=rel_flux, stencil_matrix_rel_beside=rel_mat,
                eig_abs=eig_abs, eig_rel_to_largest=eig_abs / big, pass_a=bool(oka), pass_b=bool(okb))

P("\nKA4a, KA4b (seen case: the main run's KA4 constants)")
k4 = MAIN["KA"]["KA4"]
RES["KA4"] = periodic_case("6e10 canonical r 30, n 400", int(k4["n"]), float(k4["h_kpc"]), float(k4["W2"]), float(k4["l2_over_Nbar_kpc2"]))
P("\nA1-K1 (case not seen before freezing A1): 6e10 Msun, alt, r = 10 kpc, n = 800")
at = MAIN["N3"]["alt|6e+10"]["at"]["10"]; row = [r for r in MAIN["N4"]["alt|6e+10"]["rows"] if abs(r["r_kpc"] - 10) < 1e-6][0]
RES["A1K1"] = periodic_case("6e10 alt r 10, n 800", 800, 58.0 / 800, at["W2"] * GYR ** 2, row["l2"] / at["Nbar"] / KPC ** 2)
ok_k4 = RES["KA4"]["pass_a"] and RES["KA4"]["pass_b"]; ok_k1 = RES["A1K1"]["pass_a"] and RES["A1K1"]["pass_b"]

# ---------------------------------------------------------------- A1-K2: independent full static solve at mu_f (cold mass kept)
def static_full(Mb_sun, ah_kpc, a0, mu, qfac, rmin_kpc=1.0, Rmax_Mpc=40.0):
    """Interior: charged shells at rest (law on baryons + enclosed cold mass; cold gas hydrostatic rho' = -(m/K) g).
    Exterior: no charge, S decaying; shoot on the central cold density so that S -> 0 as the cold mass -> q_tot."""
    Mb = Mb_sun * MSUN; ah = ah_kpc * KPC; m = (mu / MPC) ** 2; qtot = qfac * Mb; rmin = rmin_kpc * KPC
    Mbr = lambda r: Mb * r * r / (r + ah) ** 2
    law = lambda gN: 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    def interior(rho_c):
        def f(x, y):
            r = math.exp(x); g = law(G * (Mbr(r) + max(y[1], 0.0)) / r ** 2); return [-(m / K) * g * r, 4 * math.pi * r ** 3 * y[0]]
        def ev_q(x, y):
            r = math.exp(x); return law(G * (Mbr(r) + y[1]) / r ** 2) * r * r / G - Mbr(r) - qtot
        ev_q.terminal = True; ev_q.direction = 1
        def ev_rho(x, y): return y[0]
        ev_rho.terminal = True; ev_rho.direction = -1
        return solve_ivp(f, [math.log(rmin), math.log(Rmax_Mpc * MPC)], [rho_c, 0.0], events=[ev_q, ev_rho], rtol=1e-10,
                         atol=[rho_c * 1e-14, Mb * 1e-14], dense_output=True, method="DOP853")
    def exterior(Rc, S0, Mc0):
        def sfun(u): return a0 * u / (1 - abs(u)) if abs(u) < 1 else math.copysign(1e30, u)
        def f(x, y):
            r = math.exp(x); return [sfun(G * (qtot - y[1]) / (a0 * r * r)) * r, -(m / G) * r ** 3 * y[0]]
        def ev_S(x, y): return y[0]
        ev_S.terminal = True; ev_S.direction = 1
        def ev_M(x, y): return y[1] - qtot
        ev_M.terminal = True; ev_M.direction = 1
        s = solve_ivp(f, [math.log(Rc), math.log(Rmax_Mpc * MPC)], [S0, Mc0], events=[ev_S, ev_M], rtol=1e-10,
                      atol=[abs(S0) * 1e-13 + 1e-6, Mb * 1e-13], method="DOP853")
        return +1 if s.t_events[0].size else (-1 if s.t_events[1].size else 0)
    def classify(rho_c):
        s = interior(rho_c)
        if not s.t_events[0].size: return +1, s
        ye = s.y_events[0][0]; return exterior(math.exp(s.t_events[0][0]), -(K / m) * ye[0], ye[1]), s
    prev = None; br = None
    for rc in np.logspace(-30, -15, 61):
        c, _ = classify(rc)
        if prev is not None and prev[1] == +1 and c == -1: br = (prev[0], rc); break
        prev = (rc, c)
    if br is None: return None
    lo, hi = br
    for _ in range(200):
        mid = math.sqrt(lo * hi); c, _ = classify(mid)
        if c == +1: lo = mid
        else: hi = mid
        if hi / lo - 1 < 1e-13: break
    _, s = classify(lo); Rc = math.exp(s.t_events[0][0])
    def at(r):
        y = s.sol(math.log(r)); g = law(G * (Mbr(r) + y[1]) / r ** 2); return y[0], y[1], g * r * r / G - Mbr(r), g
    return at, Mbr, m, Rc

P("\nA1-K2 the instability gate on an independent full static solve at mu_f (cold mass kept; Sbar = -(K/m) rho from the lock;")
P("      Nbar = q'/(4 pi r^2); W2 = -d acc/d r at fixed enclosed charge and cold mass); e-folds per Gyr at 1 kpc wavelength")
RES["A1K2"] = {}; ok_k2 = True
for foot, fp in FOOT.items():
    for Mb, ah in MASSES:
        key = "%s|%.0e" % (foot, Mb); m2 = MAIN["N4"][key]["m2"]
        sol = static_full(Mb, ah, fp["a0"], fp["mu_f"], QFAC)
        if sol is None:
            P(f"  [{key}] no bracket for the static solve -> FAIL"); ok_k2 = False; RES["A1K2"][key] = dict(pass_=False); continue
        at, Mbr, m, Rc = sol; rows = {}
        for rk in (10, 30):
            r = rk * KPC; e = 1e-4
            rho, Mc, q, g = at(r)
            Nbar = (at(r * (1 + e))[2] - at(r * (1 - e))[2]) / (2 * e * r) / (4 * math.pi * r * r)
            Sbar = -(K / m) * rho
            def acc(rr):
                u = G * (q - Mc) / (fp["a0"] * rr * rr); return fp["a0"] * u * u / (1 - u) - G * (Mbr(rr) + Mc) / rr ** 2
            W2 = -(acc(r * (1 + e)) - acc(r * (1 - e))) / (2 * e * r)
            l2 = m2 * Sbar ** 2 / (2 * K); k = 2 * math.pi / KPC; x = l2 * k * k / Nbar - 1
            ef = math.sqrt(W2 * x) * GYR if x > 0 else 0.0
            main_ef = MAIN["words"][foot]["G_INST"]["%.0e" % Mb]["efolds"][str(rk)]
            ratio = ef / main_ef if main_ef > 0 else float("inf")
            ok = ef > 10 and (1 / 1.5 <= ratio <= 1.5); ok_k2 &= ok
            rows[str(rk)] = dict(Sbar_kms2=Sbar / 1e6, Nbar=Nbar, W2=W2, kstar_per_Mpc=math.sqrt(Nbar / l2) * MPC, efolds_per_Gyr=ef, main_efolds=main_ef, ratio=ratio, pass_=bool(ok))
            P(f"  [{key}] r {rk} kpc: edge {Rc / KPC:.1f} kpc, Sbar {Sbar / 1e6:.4e} (km/s)^2, k* {math.sqrt(Nbar / l2) * MPC:.3f} per Mpc, "
              f"e-folds {ef:.4e} vs main {main_ef:.4e} (ratio {ratio:.3f}; lines > 10 and within 1.5) -> {'PASS' if ok else 'FAIL'}")
        RES["A1K2"][key] = dict(edge_kpc=Rc / KPC, rows=rows, pass_=all(v["pass_"] for v in rows.values()))

# ---------------------------------------------------------------- A1 words
ka_main = all(MAIN["KA"][k]["pass_"] for k in ("KA1", "KA2", "KA3"))
ax = open(os.path.join(HERE, "tks1_axioms.out")).read(); mu = open(os.path.join(HERE, "tks1_mutate.out")).read()
lean_ok = ("sorryAx" not in "\n".join(l for l in ax.splitlines() if "depends on axioms" in l)) and ax.count("depends on axioms") >= 1 \
          and mu.count("FAILS AS REQUIRED") == 4
a1_ok = ka_main and ok_k4 and ok_k1 and ok_k2
P(f"\nA1 known answers: KA1-KA3 (main run) {'PASS' if ka_main else 'FAIL'}; KA4a/KA4b {'PASS' if ok_k4 else 'FAIL'}; A1-K1 {'PASS' if ok_k1 else 'FAIL'}; A1-K2 {'PASS' if ok_k2 else 'FAIL'}")
WORDS = {}
for foot in FOOT:
    w = MAIN["words"][foot]; inst = all(v["pass_"] for v in w["G_INST"].values()); had = bool(w["G_HAD"])
    grows = [r["grows"] for key in MAIN["N4"] if key.startswith(foot + "|") for r in MAIN["N4"][key]["rows"]]
    if not a1_ok: word = "NOT EVALUABLE (A1)"
    elif inst and had: word = "LAYOUT UNSTABLE, RATE GROWS WITH k (A1)"
    elif not any(grows): word = "LAYOUT STABLE (linear) (A1)"
    else: word = "no word (rows reported) (A1)"
    WORDS[foot] = word
    P(f"WORD: [{foot}] {word}   [G-INST {'PASS' if inst else 'FAIL'}, G-HAD {'PASS' if had else 'FAIL'}, read unchanged on the main run]")
if not a1_ok: lane = "NOT EVALUABLE (A1)"
elif all(v.startswith("LAYOUT UNSTABLE") for v in WORDS.values()) and lean_ok: lane = "CLASS CLOSED (smooth theta-keyed stiffness, stiffer at rest) (A1)"
elif all(v.startswith("LAYOUT STABLE") for v in WORDS.values()): lane = "OPEN (linear) (A1)"
else: lane = "no lane word (A1)"
P(f"Lean files read: axiom lines free of sorryAx and four twins failing as required: {lean_ok}")
P(f"WORD: [lane] as frozen and first run: NOT EVALUABLE (KA4 as first implemented); under A1: {lane}")
RES.update(words=WORDS, lane_word_A1=lane, lane_word_as_frozen="NOT EVALUABLE", lean_ok=bool(lean_ok), a1_known_answers_pass=bool(a1_ok))
P("wall time %.1f s" % (time.time() - T_WALL))
json.dump(RES, open(os.path.join(HERE, "tks1_a1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "tks1_a1.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if a1_ok else 1)
