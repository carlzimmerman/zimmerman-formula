#!/usr/bin/env python3
"""L3K1 Q4: Solar System gates of the L3K1 interpolation, per footing (never pooled). Criteria: CRITERIA.md (d14710aa5d).
(a) Saturn radial delta g = g_N (1/mu - 1) at x(y) (exact mu; Earth and Mars reported); twins T1 (Neon's monomial) and T2
    (simple-mu) must bite.
(b) Cassini Q2 with E2's Route A axisymmetric AQUAL solver (doors_push_2026_10_22/E2_field_equation/aqual_axi.py, imported
    unchanged), production grid RES_A (60 / 96), fields E0-E3 as AX1; known answer KA4 = E2's R1 canonical|none E0.
    QUMOND Q2 from AX1's q_int (copied from rebuild_2026_10_22/AX1_action_for_law/common/ax1_engine.py) reported.
(c) alpha1, alpha2 from BPS (arXiv:1007.3503 eq. 5.34, PROVISIONAL) with local effective couplings on the screened
    background (CRITERIA section Q4c). Reported: wide-binary linear-EFE factors at E2's PREREG fields.
  nice python3 -I -B l3k1_solar.py -> l3k1_solar.json / .out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); import l3k1_mu as LM
sys.path.insert(0, os.path.join(REPO, "doors_push_2026_10_22", "E2_field_equation")); import aqual_axi as RA
OUT, CHK = [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, detail=""):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}")
GM = 1.32712440018e20; AU = 1.495978707e11; C = 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt")
SAT_BOUND, EARTH_BOUND, MARS_BOUND = 7.0e-15, 8.7e-15, 1.4e-15
R = {"Saturn": 9.5826 * AU, "Earth": 1.0 * AU, "Mars": 1.5237 * AU}
H_LO, H_HI = -3.0e-27, 9.0e-27
GNE_E0 = 6.913e-11; GE_KIN = {"E1": 1.9 * 9.36e-11, "E2": 2.2 * 9.36e-11, "E3": 2.6 * 9.36e-11}; EL = ("E0", "E1", "E2", "E3")
RES_A = dict(Nr_per_dec=60, Nt=96)
E2J = json.load(open(os.path.join(REPO, "doors_push_2026_10_22", "E2_field_equation", "e2_field_equation_results.json")))
H0 = 67.4e3 / 3.0857e22
BETA = {f: (2 * A0[f] / (3 * C * H0)) ** 2 for f in FOOT}
RES = dict(beta=BETA)
T0 = time.time()

# ---------------- (a) radial delta g
P("=" * 100); P("(a) radial delta g (isolated Sun; the MW field moves x by < 1e-9 at these radii)"); P("=" * 100)
RES["a"] = {}
for f in FOOT:
    a0 = A0[f]; row = {}
    for pl, r in R.items():
        gN = GM / r ** 2; y = gN / a0
        row[pl] = {n: dict(x=float(LM.x_of_y(y, n)), dg=float(gN * LM.nu_minus_1(y, n))) for n in ("L3K1", "T1", "simple")}
        row[pl]["asymptotic_a0_over_3sqrtx"] = a0 / (3 * math.sqrt(row[pl]["L3K1"]["x"]))
    sat = row["Saturn"]; dg = sat["L3K1"]["dg"]
    word = "PASSES" if dg <= SAT_BOUND else "FAILS"
    RES["a"][f] = dict(rows=row, word=word, over_bound=dg / SAT_BOUND)
    P(f"[{f}] beta {BETA[f]:.4e}; Saturn x {sat['L3K1']['x']:.4e}: delta g {dg:.3e} m/s^2 (a0/(3 sqrt x) {sat['asymptotic_a0_over_3sqrtx']:.3e}) = {dg / SAT_BOUND:.2f} x the 7.0e-15 bound -> (a) {word}")
    P(f"[{f}]   reported: Earth {row['Earth']['L3K1']['dg']:.3e} ({row['Earth']['L3K1']['dg'] / EARTH_BOUND:.2f} x 8.7e-15); Mars {row['Mars']['L3K1']['dg']:.3e} ({row['Mars']['L3K1']['dg'] / MARS_BOUND:.2f} x 1.4e-15)")
    P(f"[{f}]   twins at Saturn: T1 monomial {sat['T1']['dg']:.3e} (a0/3 = {a0 / 3:.3e}); T2 simple-mu {sat['simple']['dg']:.3e}")
    check(f"T1 monomial twin bites at Saturn ({f}): delta g >= 100 x L3K1's", sat["T1"]["dg"] >= 100 * dg, f"{sat['T1']['dg'] / dg:.0f} x")
    check(f"T1 equals Neon's a0/3 to 1e-3 ({f})", abs(sat["T1"]["dg"] / (a0 / 3) - 1) < 1e-3)
    check(f"T2 simple-mu twin bites at Saturn ({f}): delta g > 1e3 x bound", sat["simple"]["dg"] > 1e3 * SAT_BOUND, f"{sat['simple']['dg'] / SAT_BOUND:.3g} x")

# ---------------- (c) alpha1, alpha2 (fast; before the solver)
P("=" * 100); P("(c) alpha1, alpha2: BPS small-parameter formulas with local effective couplings (PROVISIONAL)"); P("=" * 100)
th, Aa, lam, b = sp.symbols("theta A lambda beta", positive=True)
Fs = (th ** 3 + lam ** 3 * Aa ** 3) ** sp.Rational(2, 3)
dF_dA2 = sp.diff(Fs, Aa) / (2 * Aa); d2F_dA = sp.diff(Fs, Aa, 2); d2F_dth = sp.diff(Fs, th, 2); d2F_mix = sp.diff(Fs, th, Aa)
fl = {k: sp.lambdify((th, Aa, lam), v, "mpmath") for k, v in dict(dA2=dF_dA2, dAA=d2F_dA, dtt=d2F_dth, dta=d2F_mix).items()}
import mpmath as mp
mp.mp.dps = 50
RES["c"] = {}
def bps(aB, lp): return -4 * aB, aB * (aB - lp) / (2 * lp)
for f in FOOT:
    a0 = A0[f]; be = BETA[f]; lv = 2 / mp.sqrt(be); out = {}
    for pl in ("Saturn", "Earth"):
        xs = mp.mpf(LM.x_of_y(GM / R[pl] ** 2 / a0)); wv = (1 + mp.sqrt(1 + 4 * xs ** 3)) / 2
        thv = wv ** (mp.mpf(1) / 3); Av = xs / lv                                   # theta_c = 1
        aT = 2 - be / 2 * fl["dA2"](thv, Av, lv); aL = 2 - be / 4 * fl["dAA"](thv, Av, lv); lp = be / 4 * fl["dtt"](thv, Av, lv); mix = be / 2 * fl["dta"](thv, Av, lv)
        muv = xs / wv ** (mp.mpf(2) / 3)
        aB = aT if abs(aT) >= abs(aL) else aL
        a1, a2 = bps(aB, lp)
        a1u, a2u = bps(mp.mpf(2), mp.mpf(be) / 2)
        out[pl] = dict(x=float(xs), alpha_T=float(aT), alpha_T_check_2_1_minus_mu=float(2 * (1 - muv)), alpha_L=float(aL), lambda_prime=float(lp), mixed=float(mix),
                       alpha1=float(a1), alpha2=float(a2), alpha1_unscreened=float(a1u), alpha2_unscreened_outside_validity=float(a2u),
                       needed_supp_alpha1=1e-4 / 8, achieved_supp_alpha1=float(abs(a1) / 8), needed_supp_alpha2=float(2.4e-7 / abs(a2u)), achieved_supp_alpha2=float(abs(a2) / abs(a2u)),
                       small_params=bool(abs(aB) < 0.1 and abs(lp) < 0.1))
        o = out[pl]
        P(f"[{f}] {pl}: x {o['x']:.4e}; alpha_B^T {o['alpha_T']:.3e} (= 2(1 - mu) {o['alpha_T_check_2_1_minus_mu']:.3e}), alpha_B^L {o['alpha_L']:.3e}, lambda' {o['lambda_prime']:.3e}, mixed {o['mixed']:.2e}")
        P(f"[{f}]   alpha1 {o['alpha1']:+.3e} (bound 1e-4), alpha2 {o['alpha2']:+.3e} (bound 2.4e-7; BPS quote 1e-7); unscreened alpha1 -8, alpha2 {o['alpha2_unscreened_outside_validity']:.3g} (outside the formulas' range)")
        P(f"[{f}]   suppression alpha1 needed {o['needed_supp_alpha1']:.2e}, achieved {o['achieved_supp_alpha1']:.2e}; alpha2 needed {o['needed_supp_alpha2']:.2e}, achieved {o['achieved_supp_alpha2']:.2e}")
    ok = all(abs(out[p]["alpha1"]) <= 1e-4 and abs(out[p]["alpha2"]) <= 2.4e-7 for p in out)
    RES["c"][f] = dict(rows=out, word=("PASSES" if ok else "FAILS") + " (PROVISIONAL)")
    check(f"(c) identity alpha_B^T = 2(1 - mu) on the background ({f})", all(abs(out[p]["alpha_T"] / out[p]["alpha_T_check_2_1_minus_mu"] - 1) < 1e-8 for p in out))
    P(f"[{f}] (c) word: {RES['c'][f]['word']}")

# ---------------- wide binaries (reported): linear AQUAL EFE factors
P("=" * 100); P("Reported: wide-binary linear-EFE factors at E2's PREREG fields (no DR4 file read)"); P("=" * 100)
RES["wb"] = {}
for f in FOOT:
    a0 = A0[f]
    for ge in (1.778e-10, 2.078e-10):
        xe = ge / a0; row = {}
        for n in ("L3K1", "simple"):
            m = LM.FUN[n][0]; h = 1e-5; me = float(m(np.array([xe]))[0]); Le = float((np.log(m(np.array([xe * math.exp(h)]))) - np.log(m(np.array([xe * math.exp(-h)])))) / (2 * h))
            row[n] = dict(mu_e=me, L_e=Le, B_par=1 / me, B_perp=1 / (me * math.sqrt(1 + Le)))
        RES["wb"][f"{f}|{ge}"] = row
        P(f"[{f}] g_e {ge:.3e} (x_e {xe:.3f}): L3K1 B_par {row['L3K1']['B_par']:.4f}, B_perp {row['L3K1']['B_perp']:.4f}; simple-mu (form B's law) B_par {row['simple']['B_par']:.4f}, B_perp {row['simple']['B_perp']:.4f}")

# ---------------- (b) Q2, AQUAL, Route A
P("=" * 100); P("(b) Cassini Q2, AQUAL (E2 Route A)"); P("=" * 100)
def q2_SI(law, y_e, a0, mode="AQUAL"):
    s = RA.AxiSolver(law, y_e, mode=mode, **RES_A); s.solve(maxit=800)
    unit = a0 ** 1.5 / math.sqrt(GM); q0, qs = s.q2(r_eval=R["Saturn"] / math.sqrt(GM / a0))
    return q0 * unit, qs * unit, s.iters if hasattr(s, "iters") else None
LAW = RA.law_canonical()
qa, _, _ = q2_SI(LAW, GNE_E0 / 9.36e-11, 9.36e-11)
ref = E2J["R1"]["canonical|none"]["cells"]["E0"]["Q2_AQUAL"]
check("KA4 E2 R1 canonical|none E0 Q2_AQUAL reproduced to 1%", abs(qa / ref - 1) < 0.01, f"{qa:.4e} vs {ref:.4e}  [{time.time() - T0:.0f} s]")
L3 = RA.Law(lambda y: LM.nu_minus_1(y, "L3K1"), LM.one_minus_mu, "L3K1")
xt = np.logspace(-3, 3, 13)
check("Law object: AQUAL 1 - mu from w(y) equals the closed form to 1e-8", np.max(np.abs(L3.one_minus_mu(xt) - RA.Law(lambda y: LM.nu_minus_1(y, 'L3K1'), None).one_minus_mu(xt)) / LM.one_minus_mu(xt)) < 1e-8)
# QUMOND reported: AX1 q_int copied
def q_int(Af, eta, nr=20000, nm=200, rmin=1e-7, rmax=1e5):
    u = np.linspace(math.log(rmin), math.log(rmax), nr); r = np.exp(u); mu_, w_ = np.polynomial.legendre.leggauss(nm)
    g = (1.0 / r ** 2)[:, None]; M = mu_[None, :]
    a = Af(np.sqrt(eta * eta + g * g + 2 * eta * g * M))
    f_ = (a * (eta * (3 * M - 5 * M ** 3) + g * (1 - 3 * M * M))) @ w_
    return 1.5 * float(np.trapz(f_ / r, u))
RES["b"] = {}
for f in FOOT:
    a0 = A0[f]; cells = {}
    for e in EL:
        ye = GNE_E0 / a0 if e == "E0" else float(L3.newton_from_total(np.array([GE_KIN[e] / a0]))[0])
        qA, qS, _ = q2_SI(L3, ye, a0)
        qQ = abs(q_int(lambda yy: LM.nu_minus_1(yy, "L3K1"), ye)) * 1.5 * a0 / math.sqrt(GM / a0)
        cells[e] = dict(y_e=ye, Q2_AQUAL=qA, Q2_AQUAL_Saturn=qS, over_Hees=qA / H_HI, inside=bool(H_LO <= qA <= H_HI), Q2_QUMOND_reported=qQ)
        P(f"[{f}] {e}: y_e {ye:.4f}; Q2 AQUAL {qA:.3e} ({qA / H_HI:.2f} x Hees 9e-27; at Saturn {qS:.3e}); QUMOND (reported) {qQ:.3e}  [{time.time() - T0:.0f} s]")
    ins = [cells[e]["inside"] for e in EL]
    word = "PASSES" if all(ins) else ("FAILS" if not any(ins) else "FAILS (E-DEPENDENT)")
    RES["b"][f] = dict(cells=cells, word=word)
    P(f"[{f}] (b) word: {word}")

RES["words"] = {f: dict(a=RES["a"][f]["word"], b=RES["b"][f]["word"], c=RES["c"][f]["word"]) for f in FOOT}
for f in FOOT:
    w_ = RES["words"][f]; gate = all(v.startswith("PASSES") for v in w_.values())
    RES["words"][f]["Q4"] = "PASSES" if gate else "FAILS AT " + ", ".join(k for k, v in w_.items() if not v.startswith("PASSES"))
    P(f"[{f}] Q4: (a) {w_['a']}; (b) {w_['b']}; (c) {w_['c']} -> {RES['words'][f]['Q4']}")
RES["checks"] = CHK; RES["runtime_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, "l3k1_solar.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "l3k1_solar.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.\n")
sys.exit(0 if all(CHK.values()) else 1)
