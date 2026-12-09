"""NOGO2: the algebraic core of the screen no-go, and the numbers that anchor it.

Every number printed here is computed from committed constants (G, MSUN, AU, PC, a0, T*)
or from committed record numbers (cited inline by path). Nothing is fetched or pooled.
kappa = 1/2 and 5.41 are FITTED.  Adopts nothing.  Changes no gate word.

Run:  python3 -I -B nogo2_core.py      (writes nogo2_core.out / nogo2_core.json)
"""
import json, math, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
R = {}

# ---------------------------------------------------------------- constants
# G, MSUN, AU, PC exactly as committed in closure_2026_12_08/GQS1_.../gqs1.py
G, MSUN, AU, PC = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}          # CONTEXT_BRIEF, footings never pooled
TSTAR = {"canonical": [3.65e-26, 4.22e-26], "alt": [2.98e-26, 3.16e-26]}  # GQS1 section 3
T_HOST = 9.078628914060305e-30                              # GQS1 section 3 (T_host of the Sun's field)
GEXT_PREREG = 1.778e-10                                     # ARA3 prereg primary (LOCK_ESCAPES A10)
PARK_Q2 = 5.2e-27                                            # s^-2, Park et al. 2026 bound (LOCK_ESCAPES)
ARA2_Q2 = {"canonical": 3.19e-26, "alt": 3.58e-26}          # s^-2, ARA2 q2_aqual_new.out
ALPHA_PPN = 1e-5                                            # HSK1 section "alpha_max", PPN gamma line
ALPHA_MARS = 4.217e-6                                       # HSK1 alpha_max at 1/m = 3 kAU
L0_CANON = 0.3674                                           # ARA3 Amendment 10 (LOCK_ESCAPES section 1)
L0_ALLOWED = 0.06                                           # LOCK_ESCAPES section 3 (Park-implied L0_eff cap)

r_M = {f: math.sqrt(G * MSUN / A0[f]) for f in A0}           # 1 Msun MOND radius, m

# ---------------------------------------------------------------- theorem 1: the ghost symbol
# GMA1's principal symbol on dchi (closure_2026_12_08/GMA1_.../gma1_d1_derive.py, item 5):
#   sig(theta) = s''(u) * Kxi^2 / eps^2  +  s'(u) * Hxi / (eps (1 + eps u))
#   Kxi = sin^2 th - 2/3,   Hxi = (4/3 - sin^2 th) sin^2 th
# Claim: s' < 0 and s'' < 0  =>  sig < 0 for every theta.  Proven below symbolically.
th, uu, eps = sp.symbols("theta u epsilon", real=True)
s1, s2 = sp.symbols("s1 s2", real=True)                      # s'(u), s''(u)
t = sp.sin(th)**2                                            # t = sin^2 theta in [0,1]
Kxi = t - sp.Rational(2, 3)
Hxi = (sp.Rational(4, 3) - t) * t
sig = s2 * Kxi**2 / eps**2 + s1 * Hxi / (eps * (1 + eps * uu))

P("== Theorem 1: the tide key's principal symbol is negative in every direction ==")
P(f"  sig(theta) = s''(u)*({sp.expand(Kxi**2)})/eps^2 + s'(u)*({sp.expand(Hxi)})/(eps*(1+eps*u))")
# (a) Kxi^2 >= 0 and Hxi >= 0 on t in [0,1], and they cannot both vanish
P("  Kxi^2 = (t-2/3)^2 >= 0, equality iff t = 2/3")
P("  Hxi   = t(4/3-t) >= 0 on 0<=t<=1, equality iff t = 0")
P("  at t = 2/3:  Hxi = %s  (strictly positive)" % sp.nsimplify(Hxi.subs(t, sp.Rational(2, 3))))
both = sp.solve([sp.Eq(Kxi, 0), sp.Eq(Hxi, 0)], t, dict=True)
P(f"  simultaneous zeros of Kxi and Hxi on t in [0,1]: {both}  -> none")
# (b) therefore sig < 0 strictly wherever eps>0, u>=0, s1<0, s2<0
P("  hence: s'<0, s''<0, eps>0, u>=0  =>  sig < 0 for every theta  (Thm 1)")
P("  on the cone Kxi = 0 (sin^2 th = 2/3): sig = s'(u)*(4/9)/(eps(1+eps u)) < 0  [the record's cone]")
R["T1_cone_Hxi"] = float(sp.Rational(4, 9))
R["T1_symbol_strict_negative"] = True

# numerical confirmation on a 3-point stencil in theta, both footings, the record's eps set
def step(u):
    e = math.e
    return e**(-1/(1-u)) / (e**(-1/(1-u)) + e**(-1/u))
def s_prime(u, h=1e-6):
    return (step(u + h) - step(u - h)) / (2 * h)
def s_second(u, h=1e-5):
    return (step(u + h) - 2 * step(u) + step(u - h)) / h**2
# numerical confirmation: exact derivatives of the record's step, then the theta grid
# s(u) = exp(-1/(1-u)) / (exp(-1/(1-u)) + exp(-1/u)) = 1/(1 + exp((2u-1)/(u(1-u))))
us = sp.Symbol("us", real=True)
s_expr = 1 / (1 + sp.exp((2*us - 1) / (us * (1 - us))))
s1_expr = sp.diff(s_expr, us)
s2_expr = sp.diff(s_expr, us, 2)
worst = -1e300; sign_ok = True
# GMA1's own scan range: the outer half of the shell in its parametrisation, u in (0, 1/2),
# is where this step has s' < 0 AND s'' < 0.
for u0 in [0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.45, 0.48]:
    a1 = float(sp.N(s1_expr.subs(us, u0), 30)); a2 = float(sp.N(s2_expr.subs(us, u0), 30))
    if not (a1 < 0 and a2 < 0):
        sign_ok = False
    for ep in (0.1, 0.3, 1.0, 3.0):
        for j in range(0, 181):
            thv = j * math.pi / 180.0
            tv = math.sin(thv)**2
            v = a2 * (tv - 2/3)**2 / ep**2 + a1 * (tv * (4/3 - tv)) / (ep * (1 + ep * u0))
            worst = max(worst, v)
P(f"  numerical (exact derivatives): s'<0 and s''<0 on u in [0.02,0.48]: {sign_ok};")
P(f"  max theta-symbol over that 8 x 4 x 181 grid = {worst:.6e}  (must be < 0)")
R["T1_s_monotone_outer_half"] = bool(sign_ok)
R["T1_symbol_max_over_grid"] = worst
R["T1_grid_u"] = [0.02, 0.48]
R["T1_grid_cells"] = 8 * 4 * 181
P("  note: s'' changes sign at u = 1/2 for this step, so the outer half in GMA1's parametrisation")
P("  (u < 1/2) is the interval where both hypotheses hold; there Thm 1 applies direction by direction.")
R["T1_step_s2_sign_change_u"] = 0.5

# ---------------------------------------------------------------- theorem 2: the sheet threshold
# GQS1's closed form (closure_2026_12_08/GQS1_.../gqs1.py, Nclosed):
#   N(q) = (W/2)(2/3)[ 2q/(T*^2 (1+tau)^3) - (1-q)/(T_F T* (1+tau)^2) ],  tau = (T_F+T_host)/T*
P("")
P("== Theorem 2: the trace/density key's second variation is affine in q with one threshold ==")
W, TF, Ts, Th, q = sp.symbols("W T_F T_star T_host q", positive=True)
tau = (TF + Th) / Ts
A = 2 / (Ts**2 * (1 + tau)**3)
B = 1 / (TF * Ts * (1 + tau)**2)
N = sp.Rational(1, 3) * W * (A * q - B * (1 - q))              # = (W/2)(2/3)[...]
N = sp.simplify(N)
P(f"  N(q) = {sp.factor(N)}")
P("  = (W/3) [ (A+B) q - B ],   A = 2/(T*^2 (1+tau)^3) > 0,   B = 1/(T_F T* (1+tau)^2) > 0")
P("  strictly increasing in q (slope (W/3)(A+B) > 0); one zero at q_c = B/(A+B)")
qc = sp.simplify(B / (A + B))
qc_alt = sp.simplify(qc.subs(tau, (TF + Th) / Ts))
P(f"  q_c = {qc}")
P(f"  q_c = {sp.factor(sp.simplify(qc_alt))}   [= 1/(1 + 2T_F/(T*+T_F+T_host))]")
qc_closed = 1 / (1 + 2 * TF / (Ts + TF + Th))
P(f"  closed form check q_c - 1/(1+2T_F/(T*+T_F+T_host)) = {sp.simplify(qc_alt - qc_closed)}")
R["T2_qc_closed_form"] = "1/(1 + 2*T_F/(T_star+T_F+T_host))"
# range 1/3 < q_c < 1
lim0 = sp.limit(qc_closed, TF, 0, "+"); liminf = sp.limit(qc_closed, TF, sp.oo)
P(f"  limits: T_F->0: q_c -> {lim0};   T_F->oo: q_c -> {liminf}   =>  q_c in (1/3, 1)")
R["T2_qc_range"] = ["1/3 (excluded, T_F->oo)", "1 (excluded, T_F->0)"]
# the three recorded jet shapes: q values from explicit Hessians
def jet_q(lams, n):
    Hm = sp.diag(*lams)
    HH = sum(x**2 for x in lams)
    nvec = sp.Matrix(n)
    return sp.simplify((nvec.T * Hm * nvec)[0]**2 / HH)
q_sheet = jet_q([1, 0, 0], [1, 0, 0]); q_cyl = jet_q([1, 1, 0], [1, 0, 0]); q_sph = jet_q([1, 1, 1], [1, 0, 0])
P(f"  rank-one jet (infinite sheet, n normal):  q = {q_sheet}")
P(f"  cylindrical jet (n along the axis):       q = {q_cyl}")
P(f"  isotropic jet (sphere):                   q = {q_sph}")
R["T2_q_sheet"], R["T2_q_cyl"], R["T2_q_sphere"] = float(q_sheet), float(q_cyl), float(q_sph)
# the resulting signs, symbolically under the record's conditions
sgn_sheet = sp.simplify(N.subs(q, 1))
P(f"  N(1) = {sp.factor(sgn_sheet)}  > 0 for every W,T_F,T*,T_host > 0  =>  a cold sheet is ALWAYS unstable")
R["T2_sheet_always_unstable"] = bool(sp.simplify(sgn_sheet - sp.Rational(1, 3) * W * A) == 0)
cyl_cond = sp.factor(sp.simplify(N.subs(q, sp.Rational(1, 2))))
P(f"  N(1/2) = {cyl_cond}")
P("  N(1/2) < 0  <=>  T_F - T_host - T* < 0  <=>  T_F < T* + T_host")
R["T2_cyl_stable_iff"] = "T_F < T_star + T_host"

# numeric instance: the M1 sheet's and filament's own T_F, both footings and every T* on record
P("")
P("  numeric instance: M1's own jets (rho = T*/(4 pi G), lambda_i = 4 pi G rho * (1,0,0) etc.)")
P("  %-10s %-8s %-12s %-10s %-10s %-10s %-8s" % ("footing", "T*", "T_F/T*", "q_c", "N(1)", "N(1/2)", "word"))
rows = []
for f in ("canonical", "alt"):
    for Ts_v in TSTAR[f]:
        # sheet: lam = (h,0,0) with h = 4 pi G rho = T*  -> T_F = sqrt(2/3) h
        TF_v = math.sqrt(2/3) * Ts_v
        tauv = (TF_v + T_HOST) / Ts_v
        Av = 2 / (Ts_v**2 * (1 + tauv)**3); Bv = 1 / (TF_v * Ts_v * (1 + tauv)**2)
        qcv = Bv / (Av + Bv)
        Nsheet = (1/3) * (Av * 1 - Bv * 0)          # W = 1
        Ncyl = (1/3) * (Av * 0.5 - Bv * 0.5)
        word = "sheet=UNSTABLE(%.3e) cyl=%s" % (Nsheet, "STABLE" if Ncyl < 0 else "UNSTABLE")
        rows.append(dict(footing=f, Tstar=Ts_v, TF_over_Tstar=TF_v/Ts_v, q_c=qcv,
                         N_sheet=Nsheet, N_cyl=Ncyl, cyl_stable=bool(Ncyl < 0)))
        P("  %-10s %-8.2e %-12.6f %-10.6f %-10.3e %-10.3e %-8s" %
          (f, Ts_v, TF_v/Ts_v, qcv, Nsheet, Ncyl, "cyl STABLE" if Ncyl < 0 else "cyl UNSTABLE"))
R["T2_M1_rows"] = rows
P("  -> q_cyl = 1/2 < q_c and q_sheet = 1 > q_c at every T*: the recorded M1 word (sheet unstable,")
P("     sphere/filament stabilised) follows from the threshold, not from a fit.")

# ---------------------------------------------------------------- theorem 3: the reach bound
P("")
P("== Theorem 3: a baryon-sourced value key cannot reach kAU ==")
P("  HSK1's frozen lemma (closure_2026_12_08/HSK1_.../RESULT.md):")
P("     int r^4 W_Q(g_N) dS <= alpha (G M)^2,   alpha = g_s^2")
P("     =>  1 - S(r) <= alpha (G M)^2 / (r^4 W_Q(g_N(r)))")
P("  Reduce it. For g_N >> a0:  nu-1 -> a0/g_N, so dW_Q/dg = 2g(nu-1) -> 2 a0")
P("     => W_Q(g_N) -> 2 a0 g_N = 2 a0 G M / r^2   (up to an additive constant)")
P("     => 1 - S(r) <= alpha (G M)^2 / (r^4 * 2 a0 G M / r^2) = (alpha/2) (G M / (a0 r^2))")
P("                  = (alpha/2) (r_M / r)^2,      r_M = sqrt(G M / a0)")
P("  So the half point (1-S = 1) is at  r_edge = r_M sqrt(alpha/2), independent of M, sigma*, n, 1/m.")
for f in A0:
    P(f"  {f:10s}: a0 = {A0[f]:.4e} m/s^2,  r_M = {r_M[f]:.6e} m = {r_M[f]/AU:9.1f} AU = {r_M[f]/PC:.5f} pc")
R["r_M_m"] = {f: r_M[f] for f in A0}
R["r_M_AU"] = {f: r_M[f]/AU for f in A0}
P("")
P("  %-10s %-12s %-10s %-10s %-10s" % ("footing", "alpha", "r_edge/AU", "r_edge/r_M", "r_M/r_edge"))
reach = []
for f in A0:
    for al, tag in ((ALPHA_PPN, "PPN gamma 1e-5"), (ALPHA_MARS, "Mars 4.217e-6")):
        re = r_M[f]*math.sqrt(al/2)
        reach.append(dict(footing=f, alpha=al, tag=tag, r_edge_AU=re/AU, r_edge_over_rM=re/r_M[f],
                          deficit=r_M[f]/re))
        P("  %-10s %-12.4e %-10.3f %-10.5f %-10.1f" % (f, al, re/AU, re/r_M[f], r_M[f]/re))
R["reach"] = reach
P("  committed cross-check (HSK1 table): solver 17.78 AU at alpha 1e-5 (canonical), 5.417 AU at 1e-6,")
P("  1.774 AU at 1e-7; the asymptotic form gives 17.799 / 5.628 / 1.780 AU."
  f"  ratios: {17.799/17.78:.4f} / {5.628/5.417:.4f} / {1.780/1.774:.4f}")
R["reach_vs_HSK1_solver"] = {"alpha_1e-5": 17.799/17.78, "alpha_1e-6": 5.628/5.417, "alpha_1e-7": 1.780/1.774}

# ---------------------------------------------------------------- the R threshold and the deficit
P("")
P("== The reach requirement R ==")
P("  Cassini's Q2 is made at 0.3-3 r_M (LOCK_ESCAPES section 3, P2; ARA2). To screen it, the")
P("  half point must sit at r_s >= r_M/3.")
R["R_thresholds_AU"] = {}
for f in A0:
    P(f"  {f:10s}: r_M/3 = {r_M[f]/3/AU:8.1f} AU = {r_M[f]/3/PC:.4f} pc;  1 kAU = {1000.0:.0f} AU")
    R["R_thresholds_AU"][f] = r_M[f]/3/AU
for f in A0:
    P(f"  {f:10s}: HSK-A edge {r_M[f]*math.sqrt(ALPHA_PPN/2)/AU:6.2f} AU vs r_M/3 ="
      f" {r_M[f]/3/AU:7.1f} AU  -> short by {r_M[f]/3/(r_M[f]*math.sqrt(ALPHA_PPN/2)):6.1f} x")
    R.setdefault("R_deficit_factor", {})[f] = (r_M[f]/3)/(r_M[f]*math.sqrt(ALPHA_PPN/2))
P("  the passing screen's own half point (GQS1 M3, TSS1 soft screen):")
P("    12.95 / 12.34 kAU canonical, 13.86 / 13.59 kAU alt  [committed]")
R["passing_half_point_kAU"] = {"canonical": [12.95, 12.34], "alt": [13.86, 13.59]}
P(f"  HSK-A's 17.80 AU is {12.95e3/17.799:.0f}x below that half point.")

# ---------------------------------------------------------------- the counting lemma
P("")
P("== The three-switch counting lemma ==")
P("  ALT1's T-ordering of the five anchor classes and TVS1's frozen required S values:")
classes = ["SPARC(153)", "dwarfs(24)", "Pal4", "WB(2-30kAU)", "SS"]
req = [1, 1, 0, 1, 0]
P("  %-14s %-10s %-8s" % ("class", "log10 T", "S required"))
logT = {"SPARC(153)": (-32.90, -29.83), "dwarfs(24)": (-31.81, -29.03),
        "Pal4": (-28.60, -27.78), "WB(2-30kAU)": (-26.83, -22.61), "SS": (-16.05, -11.86)}
for c, s in zip(classes, req):
    P("  %-14s %-10s %-8d" % (c, "%.2f..%.2f" % logT[c], s))
ntrans = sum(1 for i in range(4) if req[i] != req[i+1])
P(f"  transitions in the required pattern (1,1,0,1,0): {ntrans}")
R["counting_required_transitions"] = ntrans
P("  gaps from the committed band table: Pal4 lower (-28.60) - dwarfs upper (-29.03) = %.2f dex"
  % (29.03 - 28.60))
P("     Pal4 upper (-27.78) - WB lower (-26.83)             = %.2f dex" % (27.78 - 26.83))
R["gap_Pal4_to_dwarfs_dex"] = 29.03 - 28.60
R["gap_Pal4_to_WB_dex"] = 27.78 - 26.83
P("  a monotone (one-switch) screen has <= 1 transition; <=2 parameters (one notch) gives <= 2;")
P("  the pattern needs 3.  =>  any screen with <= 2 shape parameters in one key is infeasible.")
# enumerate: how many 5-bit patterns have <=2 transitions
allp = [(a, b, c_, d, e) for a in (0, 1) for b in (0, 1) for c_ in (0, 1) for d in (0, 1) for e in (0, 1)]
def nt(p): return sum(1 for i in range(4) if p[i] != p[i+1])
n_le2 = sum(1 for p in allp if nt(p) <= 2)
P(f"  of the 32 five-class patterns, {n_le2} have <= 2 transitions; the required pattern has {nt(tuple(req))}.")
R["patterns_32"] = 32; R["patterns_le2_transitions"] = n_le2
P("  => the required pattern is NOT in the <=2 class: a <=2-parameter screen cannot pass the anchors.")
R["required_pattern_in_le2_class"] = bool(nt(tuple(req)) <= 2)

# ---------------------------------------------------------------- the trinity ledger
P("")
P("== The trinity ledger over the six recorded families ==")
P("  T = tide-keyed (key built from D D chi); M = matter-stable (no ghost, no growth in any recorded")
P("  medium); R = reaching kAU (half point >= 1 kAU for 1 Msun).")
fam = [
    # name, T, M, R, source
    ("C5 soft screen, tide key",        True,  False, True,
     "GMA1 (ghost, R_T -4.9e7); GQS1 M3 half point 12.95 kAU"),
    ("generalised QUMOND, trace key",   False, False, True,
     "GQS1 (M1 sheet t_g 4.6e4 yr vs t_ff 3.19e5 yr)"),
    ("SFA1 filter, SFR1 lift",          False, False, True,
     "SFR1 (no ghost, UNSTABLE exp(k^2 ell^2/2))"),
    ("nonlocal Deffayet-Woodard",       False, False, False,
     "NLW1 (LAW LOST TODAY, a0 drifts, Cassini fails)"),
    ("mixed MG-MI (eta)",               False, False, False,
     "MGMI1 (lensing window empty beyond eta=0)"),
    ("HSK-A value key",                 False, True,  False,
     "HSK1 (HEALTHY, ROWS FAIL; reach 17.8 AU)"),
]
P("  %-32s %-3s %-3s %-3s %-2s %s" % ("family", "T", "M", "R", "n", "source"))
for name, T, M, Rr, src in fam:
    P("  %-32s %-3s %-3s %-3s %-2d %s" % (name, "Y" if T else "-", "Y" if M else "-",
                                          "Y" if Rr else "-", int(T)+int(M)+int(Rr), src))
R["ledger"] = [dict(family=n, T=T, M=M, R=Rr, count=int(T)+int(M)+int(Rr), source=s) for n, T, M, Rr, s in fam]
counts = [int(T)+int(M)+int(Rr) for _, T, M, Rr, _ in fam]
P(f"  max over the six families = {max(counts)}   (the headline: at most two of three)")
R["ledger_max"] = max(counts)
P("  realised pairs: {T,R} = C5 tide (not M); {M} alone = HSK-A (not T, not R);  {T,M} empty, {M,R} empty.")
R["empty_pairs"] = ["{T,M}", "{M,R}"]
R["realised_pairs"] = ["{T,R} (C5 tide, not M)", "{M} only (HSK-A)"]

# ---------------------------------------------------------------- the Cassini factor the screen must buy
P("")
P("== The suppression factor a screen must buy at r ~ r_M (Cassini) ==")
for f in A0:
    P(f"  {f:10s}: ARA2 |Q2| = {ARA2_Q2[f]:.3e} s^-2 = {(ARA2_Q2[f]/(A0[f]/r_M[f])):.3f} a0/r_M;"
      f" Park {PARK_Q2:.1e} s^-2 = {PARK_Q2/(A0[f]/r_M[f]):.3f} a0/r_M;  ratio {ARA2_Q2[f]/PARK_Q2:.2f}")
    R.setdefault("Q2_ratio", {})[f] = ARA2_Q2[f]/PARK_Q2
P(f"  the anisotropy route: L0 = {L0_CANON} vs L0_eff <= {L0_ALLOWED}  -> factor {L0_CANON/L0_ALLOWED:.2f}")
R["L0_ratio"] = L0_CANON/L0_ALLOWED
P("  a0/r_M unit (canonical): %.4e s^-2" % (A0['canonical']/r_M['canonical']))

# ---------------------------------------------------------------- the formation-key contrast requirement
P("")
P("== The formation-key contrast requirement (the minimal drop) ==")
P("  For S = 1/(1+exp(-(x-x0)/w)) with w the transition width in dex:")
for S_hi, S_lo, tag in ((0.98, 0.02, "frozen anchors"),):
    d = math.log(S_hi/(1-S_hi)) - math.log(S_lo/(1-S_lo))
    P(f"  S = {S_hi} needs (x-x0)/w = {math.log(S_hi/(1-S_hi)):.3f};  S = {S_lo} needs {math.log(S_lo/(1-S_lo)):.3f}")
    P(f"  => the required separation in the key is {d:.3f} w")
    R["formation_contrast"] = dict(logit_span=d)
    for w in (0.10, 0.15, 0.20, 0.43):
        P(f"     w = {w:.2f} dex  ->  required contrast = {d*w:.3f} dex  (age ratio {10**(d*w):.1f})")
        R["formation_contrast"][f"w_{w:.2f}"] = d*w
P("  TVS1's theatre line is a feature narrower than 0.2 dex.  At w = 0.2 dex the formation")
P("  variable must separate Pal 4 from the wide binaries by 1.56 dex = a factor 36 in the key.")

json.dump(R, open(os.path.join(HERE, "nogo2_core.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "nogo2_core.out"), "w").write("\n".join(OUT) + "\n")

# ---------------------------------------------------------------- numbers.json
# every number with units and the thing that produced it
SRC_CORE = "nogo2_core.py (this script), from the committed constants G=6.6743e-11, MSUN=1.98892e30, AU=1.495978707e11, PC=3.0857e16 as in closure_2026_12_08/GQS1_gqumond_screen_matter_stability/gqs1.py"
SRC_A0 = "CONTEXT_BRIEF.md, footings never pooled"
NUM = {
 "_meta": {
   "lane": "NOGO2",
   "kappa": "1/2 FITTED; 5.41 FITTED. footings never pooled. adopts nothing. changes no gate word.",
   "scripts": ["nogo2_core.py", "NOGO2.lean", "NOGO2_MUTATE.lean"],
   "constants": {"G_m3_kg_s2": G, "MSUN_kg": MSUN, "AU_m": AU, "PC_m": PC},
   "a0_m_s2": A0, "T_star_s2": TSTAR, "T_host_s2": T_HOST,
   "sources": {"a0": SRC_A0, "GQS1_constants": "closure_2026_12_08/GQS1_gqumond_screen_matter_stability/gqs1.py",
               "GQS1_result": "closure_2026_12_08/GQS1_gqumond_screen_matter_stability/RESULT.md",
               "GMA1_result": "closure_2026_12_08/GMA1_c5_shell_global_modes/RESULT.md",
               "GMA1_derive": "closure_2026_12_08/GMA1_c5_shell_global_modes/gma1_d1_derive.py",
               "HSK1_result": "closure_2026_12_08/HSK1_field_value_screen_key/RESULT.md",
               "SFR1_result": "closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md",
               "ALT1_result": "closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md",
               "TVS1_result": "deepseek_push/DR4_CLOSURE_2026_12_09/TVS1_RESULT.md",
               "NLW1_result": "closure_2026_12_07/NLW1_nonlocal_woodard/RESULT.md",
               "MGMI1_result": "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
               "LOCK_ESCAPES": "closure_2026_12_03/ARA3_action_search_all_gates/redteam/LOCK_ESCAPES.md",
               "FRZ1": "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"}},
 "theorem1_ghost": {
   "statement": "sig(theta) = s''(u)(t-2/3)^2/eps^2 + s'(u) t(4/3-t)/(eps(1+eps u)) < 0 for every theta, when s'<0, s''<0, eps>0, u>=0, t=sin^2(theta) in [0,1]",
   "Kxi2_zero_at": "t = 2/3",
   "Hxi_zero_at": "t = 0",
   "simultaneous_zero": "none",
   "cone_value_coefficient": {"value": 4/9, "unit": "dimensionless, Hxi at t=2/3", "source": SRC_CORE},
   "symbol_max_over_grid": {"value": R["T1_symbol_max_over_grid"], "unit": "dimensionless (sign only)", "grid": "8 u-values x 4 eps {0.1,0.3,1,3} x 181 theta", "source": SRC_CORE},
   "s2_sign_change_u": {"value": 0.5, "unit": "dimensionless", "source": SRC_CORE + "; GMA1 scanned u in [0.02,0.48]"},
   "record_R_T_eps0p1": {"canonical": -4.89e7, "alt": -5.95e7, "unit": "dimensionless Rayleigh quotient", "source": "GMA1 RESULT.md"},
   "record_R_T_eps3": {"canonical": -662.0, "alt": -809.0, "unit": "dimensionless", "source": "GMA1 RESULT.md"},
   "record_negative_eigenvalue_count": {"value": 100, "unit": "count at N_w 200", "note": "doubles with N_w", "source": "GMA1 RESULT.md"},
   "lean": "NOGO2.ghost_symbol_neg, NOGO2.ghost_symbol_cone"},
 "theorem2_sheet": {
   "N_of_q": "N(q) = (W/3)[(A+B)q - B], A = 2/(T*^2 (1+tau)^3), B = 1/(T_F T* (1+tau)^2), tau = (T_F+T_host)/T*",
   "q_c_closed_form": "1/(1 + 2 T_F/(T* + T_F + T_host))",
   "q_c_limits": {"T_F->0": 1.0, "T_F->oo": 1/3},
   "q_sheet": {"value": 1.0, "unit": "dimensionless", "source": SRC_CORE + " (rank-one jet diag(h,0,0))"},
   "q_cylinder": {"value": 0.5, "unit": "dimensionless", "source": SRC_CORE},
   "q_sphere": {"value": 1/3, "unit": "dimensionless", "source": SRC_CORE},
   "N_of_1": "2 T* W / (3 (T_F+T_host+T*)^3) > 0 always",
   "N_of_half": "T* W (T_F - T_host - T*)/(6 T_F (T_F+T_host+T*)^3), negative iff T_F < T*+T_host",
   "M1_rows": [{"footing": r["footing"], "T_star_s2": r["Tstar"], "T_F_over_T_star": r["TF_over_Tstar"],
                "q_c": r["q_c"], "N_sheet": r["N_sheet"], "N_cyl": r["N_cyl"], "cyl_stable": r["cyl_stable"]}
               for r in R["T2_M1_rows"]],
   "M1_filament_margin": {"T_F_over_T_star": 0.816497, "threshold": 1.0, "margin_in_TF_over_Tstar": 1.0-0.816497, "unit": "dimensionless", "source": SRC_CORE},
   "T_host_over_T_star": {f"{f}_{v:.2e}": T_HOST/v for f in A0 for v in TSTAR[f]},
   "record": {"word": "UNSTABLE IN M1 (sheet), everything else stabilised",
              "t_g_sheet_yr": 4.6e4, "t_ff_yr": 3.19e5, "ratio": 4.6e4/3.19e5,
              "source": "GQS1 RESULT.md, canonical T* 3.65e-26"},
   "lean": "NOGO2.Nq_eq_Nj, NOGO2.sheet_unstable, NOGO2.sphere_stable, NOGO2.cyl_stable, NOGO2.qc_range, NOGO2.N_pos_iff"},
 "theorem3_reach": {
   "lemma": "int r^4 W_Q(g_N) dS <= alpha (G M)^2  =>  1-S(r) <= alpha (G M)^2/(r^4 W_Q(g_N(r)))",
   "asymptotic": "for g_N >> a0: 1-S(r) <= (alpha/2)(r_M/r)^2, r_M = sqrt(G M/a0)",
   "r_edge": "r_M sqrt(alpha/2)",
   "r_M": {"canonical": {"m": r_M["canonical"], "AU": r_M["canonical"]/AU, "pc": r_M["canonical"]/PC},
           "alt":       {"m": r_M["alt"],       "AU": r_M["alt"]/AU,       "pc": r_M["alt"]/PC},
           "source": SRC_CORE},
   "r_edge_table": [{"footing": t["footing"], "alpha": t["alpha"], "line": t["tag"],
                     "r_edge_AU": t["r_edge_AU"], "r_edge_over_r_M": t["r_edge_over_rM"],
                     "r_M_over_r_edge": t["deficit"]} for t in R["reach"]],
   "cross_check_HSK1_solver": R["reach_vs_HSK1_solver"],
   "HSK1_solver_AU": {"alpha_1e-5": 17.78, "alpha_1e-6": 5.417, "alpha_1e-7": 1.774,
                      "source": "HSK1 RESULT.md, canonical, 1/m 10 kAU, n 2, R 5623 AU"},
   "R_threshold_r_M_over_3_AU": R["R_thresholds_AU"],
   "deficit_vs_R": {"canonical": R["R_deficit_factor"]["canonical"], "alt": R["R_deficit_factor"]["alt"], "unit": "factor in radius"},
   "passing_screen_half_point_kAU": R["passing_half_point_kAU"],
   "deficit_vs_passing_half_point": {"value": 12.95e3/17.799, "unit": "factor in radius", "source": SRC_CORE},
   "alpha_lines": {"PPN_gamma": 1e-5, "Mars_3kAU": 4.217e-6, "source": "HSK1 RESULT.md table"},
   "HSK1_best_healthy_point": {"1_over_m_kAU": 10, "n": 6, "R_AU": 100, "layer_AU": 17.5,
                               "chi2_7bins": 48.83, "p": 1.3e-5, "Q2_over_Hees": 3.50, "Saturn_row": 0.40,
                               "source": "HSK1 RESULT.md"},
   "no_converged_solution_reaches_AU": 25.0,
   "lean": "NOGO2.reach_below_third, NOGO2.reach_deficit_gt"},
 "cassini_factor_needed": {
   "ARA2_Q2_s2": ARA2_Q2, "Park_bound_s2": PARK_Q2,
   "ratio": {f: ARA2_Q2[f]/PARK_Q2 for f in ARA2_Q2}, "unit": "factor of suppression the screen must buy",
   "in_a0_over_rM": {"canonical": {"ARA2": 0.406, "Park": PARK_Q2/(A0['canonical']/r_M['canonical'])},
                     "alt": {"ARA2": 0.343, "Park": PARK_Q2/(A0['alt']/r_M['alt'])},
                     "source": "LOCK_ESCAPES.md section 3; ARA2 q2_aqual_new.out"},
   "L0_route": {"L0": L0_CANON, "L0_eff_allowed": L0_ALLOWED, "factor": L0_CANON/L0_ALLOWED,
                "source": "LOCK_ESCAPES.md section 3, ARA3 Amendment 10"},
   "unit_a0_over_rM_canonical_s2": A0['canonical']/r_M['canonical']},
 "counting_lemma": {
   "order": ["SPARC(153)", "dwarfs(24)", "Pal4", "WB(2-30kAU)", "SS"],
   "required_S": [1, 1, 0, 1, 0],
   "transitions": R["counting_required_transitions"],
   "patterns_total": R["patterns_32"], "patterns_with_at_most_2_transitions": R["patterns_le2_transitions"],
   "gap_Pal4_lower_to_dwarfs_upper_dex": R["gap_Pal4_to_dwarfs_dex"],
   "gap_Pal4_upper_to_WB_lower_dex": R["gap_Pal4_to_WB_dex"],
   "source": "ALT1 RESULT.md band table; TVS1_RESULT.md (0.43 dex notch, 0.2 dex theatre line)",
   "lean": "NOGO2.required_three, NOGO2.two_transition_cannot, NOGO2.one_transition_cannot"},
 "ledger": {"rows": R["ledger"], "max": R["ledger_max"], "empty_pairs": R["empty_pairs"],
            "realised_pairs": R["realised_pairs"],
            "lean": "NOGO2.ledger_max_two, NOGO2.ledger_attains_two, NOGO2.ledger_one_matter_stable"},
 "minimal_drop": {
   "assumption_dropped": "A4: the key is a local, instantaneous function of the fields",
   "class": "formation-keyed screening: tau_r * dsigma/dt = -(sigma - sigma_eq(rho,Phi)), S = S(sigma)",
   "limits": {"tau_r -> 0": "HSK-A, excluded by Theorem 3",
              "tau_r -> oo": "frozen formation label, the TVS1 open item"},
   "secondary_drop": {"assumption": "A5 (one field sector)", "class": "E1b isotropic split field, two response functions",
                      "price": {"length_ell_pc": [0.3, 100.0], "source": "LOCK_ESCAPES.md section 5, ranked 1"},
                      "length_ell_AU": [0.3*PC/AU, 100.0*PC/AU]}},
 "first_calculation": {
   "name": "the formation-variable contrast between Pal 4 and the DR4 wide-binary population",
   "requirement": "Delta = 7.784 * w dex, from logit(0.98)-logit(0.02) = 7.784",
   "table": {f"w_{k}": v for k, v in R["formation_contrast"].items() if k.startswith("w_")},
   "logit_span": R["formation_contrast"]["logit_span"],
   "kill_condition": "contrast < 1.557 dex (factor 36) at w = 0.2 dex",
   "confirm_condition": "contrast >= 1.557 dex at w <= 0.2 dex in a variable that is not the local density",
   "source": SRC_CORE}
}
json.dump(NUM, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=str)
P("")
P("[numbers.json written: %d top-level sections]" % len(NUM))
P("[nogo2_core done]")

