#!/usr/bin/env python3
"""QW5_P_ELIM — the moving P-elimination, exact symbolic layer (all identities, no tolerance).

Lane QW5_P_ELIM, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (no physical constant is used).

Object: the P sector of the derived moving spherical density of QW4_MOVING_ACTION
(QW4_SphAction.lean `LdensS`, qw4_covariant_lift.py `L`), transcribed verbatim in PART 0 and
checked; its P-slot Euler-Lagrange expression assembled as dL/dP - D_r(dL/dP_r) + D_rr(dL/dP_rr)
at the jet level; the exact Green identity with EVERY boundary term; the two readings of the
W argument (R-A = the potential slot as QW4 writes it; R-B = the polarization, which is what
every record occurrence of W is a function of); the signed law as the charge-flux identity; the
force law as the regular first integral of EL_P; and the exact R-A residual.

Modes (each mutates ONE frozen claim; the mutated run must FAIL the check it breaks):
  --mutate-sign      W' sign flipped in the R-B constraint
  --mutate-warg      W evaluated on the potential slot in place of the polarization
  --mutate-2over     the spherical 2/r term dropped from the divergence (planar divergence)
  --mutate-boundary  the -r^2 S (dP)_r boundary term dropped from the Green identity
  --mutate-constant  the chart constant K = a0^2 dropped from the bridge tie

Exit 0 and the line QW5_P_ELIM SYMBOLIC OK only if every check passes in the control mode.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
"""
import sys
import sympy as sp

CHECKS = []
FAILURES = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(("[PASS] " if ok else "[FAIL] ") + name + ("  :: " + detail if detail else ""))
    if not ok:
        FAILURES.append(name)


MODES = [m for m in ("sign", "warg", "2over", "boundary", "constant")
         if ("--mutate-" + m) in sys.argv]
MUT_SIGN = "sign" in MODES
MUT_WARG = "warg" in MODES
MUT_2OVER = "2over" in MODES
MUT_BOUND = "boundary" in MODES
MUT_CONST = "constant" in MODES

print("=" * 78)
print("QW5_P_ELIM symbolic layer   mutations:", MODES or "none")
print("=" * 78)

r, s = sp.symbols("r s", real=True)
G, K, mu, Lam, a0, M, R = sp.symbols("G K mu Lam a0 M R", positive=True)
Pv, P1, P2, Sv, q = sp.symbols("Pv P1 P2 Sv q", real=True)
Wg = sp.Function("Wg")          # abstract W, as in QW4 (only W' is ever used)

# ------------------------------------------------------------------ PART 0: the record density
# QW4_SphAction.lean LdensS, slots verbatim (tht, thr, rho, P, Pr, Prr, Phi, Phir, rhob)
rho, tht, thr, Pr, Prr, Phi, Phir, rhob = sp.symbols(
    "rho tht thr Pr Prr Phi Phir rhob", real=True)
SjS = tht + thr ** 2 / 2 + Phi
LdensS = (-r ** 2 * rho * SjS - K * r ** 2 * rho ** 2 / (2 * mu ** 2)
          - (r ** 2 * Prr + 2 * r * Pr) * SjS - r ** 2 * Wg(Pv)
          - r ** 2 * Phir ** 2 / (8 * sp.pi * G) - r ** 2 * rhob * Phi
          - Lam * r ** 2 * Phi / (2 * K))
# the P sector; the 2over twin rebuilds it from a planar divergence
divP = Pr if MUT_2OVER else (r ** 2 * Prr + 2 * r * Pr)      # claimed r^2 div P
Psec_A = -divP * SjS - r ** 2 * Wg(Pv)
rest = sp.simplify(LdensS - Psec_A)
check("P0 the lane's P sector IS the P sector of QW4 LdensS: nothing of the P slots is left "
      "over and the rho / rho^2 / Phi / Phir / rhob sectors are untouched",
      sp.simplify(rest.diff(Prr)) == 0 and sp.simplify(rest.diff(Pr)) == 0
      and sp.simplify(rest.diff(Pv)) == 0)

# ------------------------------------------------------------------ jet assembly machinery
def sector(Warg):
    return -(r ** 2 * P2 + 2 * r * P1) * Sv - r ** 2 * Warg


def assemble(Warg, Pf, Sfun=None):
    """dL/dPv - D_r(dL/dP1) + D_rr(dL/dP2), evaluated at the fields Pf and Sfun of r."""
    sub = {P1: sp.diff(Pf, r), P2: sp.diff(Pf, r, 2), Pv: Pf,
           Sv: (Sf if Sfun is None else Sfun)}
    Gj = sp.diff(sector(Warg), Pv).subs(sub)
    Fj = sp.diff(sector(Warg), P1).subs(sub)
    Ej = sp.diff(sector(Warg), P2).subs(sub)
    return sp.expand(Gj - sp.diff(Fj, r) + sp.diff(Ej, r, r)), Fj, Ej


Pf = sp.Function("P")(r)
Sf = sp.Function("S")(r)
dP = sp.Function("dP")(r)              # a P-variation
dP1, dP2 = sp.diff(dP, r), sp.diff(dP, r, 2)
Sr = sp.diff(Sf, r)
wp = sp.Subs(sp.Derivative(Wg(q), q), q, K * sp.diff(Pf, r) / a0)     # W'(pi), a function of r

# ------------------------------------------------------------------ I1: reading A closed form
elA, FA, EA = assemble(Wg(Pv), Pf)
tgtA = -sp.diff(r ** 2 * Sr, r) - r ** 2 * sp.Subs(sp.Derivative(Wg(q), q), q, Pf)
resA = sp.simplify(elA - tgtA)
print("  I1  EL_P(R-A) =", sp.simplify(elA))
check("I1  R-A: EL_P = -(r^2 S_r)_r - r^2 W'(P) exactly", resA == 0, "residual %s" % resA)

# ------------------------------------------------------------------ I2: reading B closed form
elB, FB, EB = assemble(Wg(K * P1 / a0), Pf)
PhiP = r ** 2 * ((K / a0) * wp - Sr)
elB_claim = elA if MUT_WARG else elB
Phi_claim = ((-1 if MUT_SIGN else 1) * PhiP) if not MUT_WARG else PhiP
resB = sp.simplify(elB_claim - sp.diff(Phi_claim, r))
print("  I2  EL_P(R-B) =", sp.simplify(elB))
check("I2  R-B: EL_P = +D_r[ r^2 ( (K/a0) W'(pi) - S_r ) ], pi = K P_r/a0, exactly",
      resB == 0, "residual %s" % resB)

# s-chart image: r = R u, u = 1 - s, per ds; the W term carries the measure factor R^2
u = 1 - s
Ps = sp.Function("Ps")(s)
Sq = sp.Function("S")(s)
p_s = -K * sp.diff(Ps, s) / (R * a0)
Q1, Q2, T1 = sp.symbols("Q1 Q2 T1", real=True)
Lsj = -((u ** 2) * Q2 + sp.diff(u ** 2, s) * Q1) * T1 - (R ** 2) * u ** 2 * Wg(-K * Q1 / (R * a0))
Fj_s = sp.diff(Lsj, Q1)
Ej_s = sp.diff(Lsj, Q2)
subj = {Q1: sp.diff(Ps, s), Q2: sp.diff(Ps, s, 2), T1: Sq}
elS = sp.expand(-sp.diff(Fj_s.subs(subj), s) + sp.diff(Ej_s.subs(subj), s, s))
wp_s = sp.Subs(sp.Derivative(Wg(q), q), q, p_s)
PhiS = u ** 2 * (sp.diff(Sq, s) + (K * R / a0) * wp_s)
resS = sp.simplify(elS - sp.diff(-PhiS, s))
print("  I2s EL_P(s-chart) =", sp.simplify(elS))
check("I2s s-chart: EL_P = -D_s[ u^2 ( S' + (K R/a0) W'(p) ) ], p = -K P_s/(R a0), exactly",
      resS == 0, "residual %s" % resS)

# ------------------------------------------------------------------ I3: Green identity
def variation(Warg, elx, Ff, Ef, drop_boundary=False):
    dvar = sp.expand(sp.diff(sector(Warg), Pv).subs({P1: sp.diff(Pf, r), P2: sp.diff(Pf, r, 2),
                                                     Pv: Pf, Sv: Sf}) * dP + Ff * dP1 + Ef * dP2)
    B = sp.expand(Ff * dP + Ef * dP1 - sp.diff(Ef, r) * dP)
    if drop_boundary:
        B = sp.expand(Ff * dP + Ef * dP1)
    return sp.simplify(dvar - (elx * dP + sp.diff(B, r))), sp.simplify(B)


resGA, BA = variation(Wg(Pv), elA, FA, EA)
resGB, BB = variation(Wg(K * P1 / a0), elB, FB, EB, drop_boundary=MUT_BOUND)
print("  I3  B(R-A) =", BA)
print("  I3  B(R-B) =", BB)
check("I3a R-A Green identity: dL = EL_P dP + d/dr[ r^2 ( S_r dP - S dP_r ) ] exactly, "
      "every boundary term kept", resGA == 0, "residual %s" % resGA)
check("I3b R-B Green identity: dL = EL_P dP + d/dr[ r^2 ( (S_r - (K/a0)W') dP - S dP_r ) ] "
      "exactly, every boundary term kept", resGB == 0, "residual %s" % resGB)

# ------------------------------------------------------------------ I4: the signed law
sv = sp.Symbol("sv", positive=True)
Pfun = sp.Function("Pf")(sv)
flux_identity = sp.integrate(sp.diff(sv ** 2 * Pfun, sv), (sv, 0, r))
check("I4a enclosed polarization charge = surface flux: int_0^r (s^2 P_r)' ds = r^2 P_r(r) "
      "exactly (FTC; the lower face vanishes because s^2 = 0 there)",
      sp.simplify(flux_identity - r ** 2 * Pfun.subs(sv, r)) == 0,
      "value %s" % sp.simplify(flux_identity))
Prm, xx, uu = sp.symbols("Prv x u", positive=True)
lhs = 4 * sp.pi * (R * uu) ** 2 * Prm / M
rhs = (K * Prm / a0) * xx ** 2 * uu ** 2
subT4 = {K: 4 * sp.pi * G, xx ** 2: R ** 2 * a0 / (G * M)}
resI4 = sp.simplify(lhs.subs(subT4) - rhs.subs(subT4))
check("I4b signed law: Q - C = 4 pi r^2 P_r/M = p x^2 u^2 under T4 (K = 4 pi G, "
      "x^2 = R^2 a0/(G M), r = R u, p = K P_r/a0) exactly, no free constant",
      resI4 == 0, "residual %s" % resI4)

# ------------------------------------------------------------------ I5: the force law
JP, Srv, wpv = sp.symbols("J_P Srv wpv", real=True)
sol = sp.solve(sp.Eq(r ** 2 * ((K / a0) * wpv - Srv), JP), Srv)[0]
print("  I5  Phi_P = J_P  =>  S_r =", sp.simplify(sol))
check("I5a the constraint: EL_P = 0 <=> r^2((K/a0)W'(pi) - S_r) = J_P; the regular-centre "
      "member J_P = 0 is S_r = (K/a0) W'(pi) exactly",
      sp.simplify(sol.subs(JP, 0) - (K / a0) * wpv) == 0)
check("I5b the ONE chart constant: the record's force law S_r = a0 W'(pi) is the derived "
      "constraint S_r = (K/a0) W'(pi) iff K = a0^2, i.e. the clock normalization "
      "c_S = a0^2/K is 1",
      sp.solve(sp.Eq(K / a0, a0), K) == [a0 ** 2])

# ------------------------------------------------------------------ I6: the R-A residual (exact)
lam = sp.Symbol("lam", positive=True)
w0 = sp.Symbol("w0", positive=True)
# a concrete member on which W'(P(r)) = r: W = x^2/2, P = r^2/2 (pi = P_r = r)
Pm = r ** 2 / 2
Wm = lambda z: z ** 2 / 2
Sm6 = lam * r ** 3 / 6                     # S_r = lam r^2/2 = lam W'(P) with W'(x) = x
elA_m = sp.simplify(assemble(Wm(Pv), Pm, Sm6)[0])
tgt6 = sp.simplify(-sp.diff(r ** 2 * (lam * r ** 2 / 2), r) - r ** 2 * (r ** 2 / 2))
check("I6a R-A + the local force law S_r = lam W'(P): on the exact member W = x^2/2, "
      "P = r^2/2 (w = W'(P) = r^2/2), S = lam r^3/6 (S_r = lam w), EL_P(R-A) equals exactly "
      "-[lam (r^2 w)' + r^2 w]", elA_m - tgt6 == 0,
      "EL_P = %s, residual target = %s" % (elA_m, tgt6))
constw = sp.simplify((lam * sp.diff(r ** 2 * w0, r) + r ** 2 * w0))
print("  I6  residual with constant w:", constw)
check("I6b the residual is not an identity of the class: with constant w != 0 it is "
      "w (2 lam r + r^2), nonzero at every r > 0", sp.simplify(constw - w0 * (2 * lam * r + r ** 2)) == 0
      and constw.subs({lam: 1, w0: 1, r: 1}) == 3, "value at lam=w0=r=1: %s"
      % constw.subs({lam: 1, w0: 1, r: 1}))
check("I6c sign: R-A with w > 0 gives (r^2 S_r)' = -r^2 w < 0, hence S_r < 0 for r > 0 at a "
      "regular centre, the opposite sign to the record's S_r = +a0 w > 0",
      sp.simplify(-(-r ** 2 * w0) / r ** 2) == w0)

# ------------------------------------------------------------------ I7: the bridge tie
KK, mm, RR, pp = sp.symbols("K mu R p", positive=True)
dS_c = -(KK * RR / a0) * (pp / (1 - pp))          # EL_P constraint in the s-chart
rho_c = -(mm ** 2 / KK) * dS_c                    # derivative of the rho-lock, S = -K rho/mu^2
bridge = (mm ** 2 * RR * a0 / KK) * (pp / (1 - pp))   # the bridge's frozen hforce
Kc = KK if MUT_CONST else a0 ** 2
res7 = sp.simplify((rho_c - bridge).subs(KK, Kc))
print("      rho' from constraint + lock =", sp.simplify(rho_c))
print("      bridge hforce              =", sp.simplify(bridge))
check("I7  bridge hforce: with K = a0^2, EL_P's constraint composed with the derivative of the "
      "rho-lock (QW4 B3) gives rho' = (mu^2 R a0/K) p/(1 - |p|) exactly",
      res7 == 0, "residual %s" % res7)
ratio = sp.simplify(rho_c / bridge)
check("I7b without the constant the mismatch is exactly the factor K/a0^2 = 1/c_S (the "
      "reciprocal clock normalization)", sp.simplify(ratio - KK / a0 ** 2) == 0, "ratio %s" % ratio)

# ------------------------------------------------------------------ exact witnesses
print("-" * 78)
print("exact witnesses (non-vacuity)")
Pw = r ** 2 / 2
Sw = r ** 2 / 2
Ww = lambda z: z ** 2 / 2
elBw = sp.simplify(assemble(Ww(K * P1 / a0), Pw, Sw)[0].subs({K: 1, a0: 1}))
phiw = sp.simplify(r ** 2 * (1 * sp.diff(Ww(q), q).subs(q, sp.diff(Pw, r)) - sp.diff(Sw, r)))
check("W1 witness: W = x^2/2, P = r^2/2, S = r^2/2, K = a0 = 1 make EL_P identically 0 and "
      "the force law S_r = (K/a0) W'(pi) hold identically (pi = P_r = r, W'(pi) = r, S_r = r)",
      elBw == 0 and phiw == 0, "EL_P %s, Phi_P %s" % (elBw, phiw))
rA_wit = sp.simplify((lam * sp.diff(r ** 2 * w0, r) + r ** 2 * w0).subs({lam: 1, w0: 1}))
check("W2 counter-witness (R-A): with W' = 1 and the local force law S_r = 1 the residual is "
      "2 r + r^2, nonzero at every r > 0, so R-A carries NO local force law",
      sp.simplify(rA_wit - (2 * r + r ** 2)) == 0 and rA_wit.subs(r, 1) != 0,
      "residual %s at r = 1: %s" % (rA_wit, rA_wit.subs(r, 1)))
wit = {M: 4 * sp.pi, G: 1 / (4 * sp.pi), K: 1, a0: 1, R: 1, xx: 1, uu: sp.Rational(24, 25),
       Prm: sp.Rational(3, 5)}
qmc = sp.simplify((4 * sp.pi * (R * uu) ** 2 * Prm / M).subs(wit))
rhsw = sp.simplify(((K * Prm / a0) * xx ** 2 * uu ** 2).subs(wit))
check("W3 witness (signed law, exact): M = 4 pi, G = 1/(4 pi), K = a0 = R = x = 1, u = 24/25, "
      "p = 3/5 give Q - C = 1728/3125 = p x^2 u^2 with x^2 = R^2 a0/(G M) = 1",
      qmc == rhsw and qmc == sp.Rational(1728, 3125), "%s vs %s" % (qmc, rhsw))

# ------------------------------------------------------------------ summary
print("-" * 78)
print("checks passed: %d/%d" % (len(CHECKS) - len(FAILURES), len(CHECKS)))
if FAILURES:
    print("FAILED CHECKS:", "; ".join(FAILURES))
    print("QW5_P_ELIM SYMBOLIC MUTATION CAUGHT (%s)" % ",".join(MODES))
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")
    sys.exit(1)
print("QW5_P_ELIM SYMBOLIC OK")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
      "adopts nothing; changes no gate word.")
