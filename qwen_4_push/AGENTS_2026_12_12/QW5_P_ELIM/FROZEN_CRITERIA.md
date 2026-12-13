# QW5_P_ELIM — FROZEN CRITERIA (committed alone, first)

Lane QW5_P_ELIM, qwen_4_push wave 2026-12-12 (WAVE5_STATUS.md wave 6: "P_ELIM (the bridge's
remaining named obligation: EL_P -> signed + force law)"). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 (no physical constant is used anywhere in this
lane: every statement is in the record's units K, mu, a0, M, R). P14 and P16 are postulates
pending screen selection.

This file is committed ALONE, before any script, number, Lean file or build output exists in
this folder, per qwen_4_push/AGENTS_2026_12_11/BRIEF.md and WAVE5.md.

## 0. The frozen question

QW5_MOVING_BRIDGE (REPORT section 3.4, commit f19121a4d0) left exactly two NAMED-OBLIGATION
slices in the solution -> premises direction, both images of ONE identification: the moving
**P-elimination**,

    hsigned : ∀ s ∈ I, p s * x^2 * (1 - s)^2 = Q s - C s            (signed law)
    hforce  : ∀ t ∈ I, rho' t = (mu^2 * R * a0 / K) * (p t / (1 - |p t|))   (force law)

from the P-slot Euler-Lagrange equation EL_P of the derived moving spherical density
(qw4_covariant_lift.py; QW4_SphAction.lean `LdensS`; QW4_MOVING_ACTION REPORT section 7
item 2). QW4_MOVING_ACTION certified EL_P is third order (its B5) and did not read the
first-order laws off it. Frozen question: **state EL_P exactly, with every boundary term, and
decide by exact identity whether EL_P is equivalent to the signed law + the force law under the
frozen moving assumptions T1-T4 — closing at least one of the two slices and naming exactly what
remains.**

## 1. The frozen objects, verbatim from the record

### 1.1 The density (read-only, cited, not edited)

`QW4_SphAction.lean` line 106-110 (commit 9a2f96ec72's parent lane; the same expression is
`L` in `qw4_covariant_lift.py`):

    LdensS K mu G Lam W W1 r Q =
      -r^2 * Q.rho * SjS Q - K * r^2 * Q.rho^2 / (2 * mu^2)
        - (r^2 * Q.Prr + 2 * r * Q.Pr) * SjS Q - r^2 * W (Q.P)
        - r^2 * Q.Phir^2 / (8 * pi * G) - r^2 * Q.rhob * Q.Phi - Lam * r^2 * Q.Phi / (2 * K)

with SjS Q = Q.tht + Q.thr^2/2 + Q.Phi (= S) and divP = Q.Prr + 2 Q.Pr / r. The P sector is

    L_P(r) = -(r^2 P_rr + 2 r P_r) S - r^2 W(arg)                       (A)

(the charge coupling in integrated-by-parts form, its dropped boundary term recorded by QW4 B1;
the W sector; the coupling of the P slots to S only). This lane writes the P-sector density,
computes its P-slot EL with all boundary terms, and never alters the record's file.

### 1.2 The two W readings — frozen as two separate objects

The density's W is abstract in QW4. The record fixes WHAT the W is a function of:

- **R-B (polarization reading).** W is evaluated on the polarization pi := K P_r / a0, the same
  function the record uses everywhere: astra_63_push/THEORY.md F[C,Q] has
  W((Q-C)/x^2), W(p) = -|p| - log(1-|p|), W'(p) = p/(1-|p|); SRA1 (VERDICT.md) has
  W(K|p|/B) with the P-slot value p; astra_63_push/MOVING_CRITERIA.md has the slice term
  b^2 x^2 (p D + x^2 W(p)) with p the multiplier conjugate to D = dS/ds. In every record
  occurrence W's argument is the polarization, never the potential.
- **R-A (literal QW4 slot reading).** W is evaluated on the slot value P itself (the potential
  whose gradient is the charge), i.e. QW4's `W (Q.P)` read literally.

Both readings are carried separately; the record's own W is R-B (evidence in 1.2); R-A is the
literal reading of QW4's slot and is tested as its own candidate — a reading that fails on
content is REFUTED with its exact residual, not repaired.

### 1.3 The frozen local identities (astra_63_push/THEORY.md "The calculation"; bridge 1.3)

    (T1) p = (Q - C)/(local x)^2, |p| < 1,  i.e.  p x^2 u^2 = Q - C
    (T2) S_s = -R (a_c + g) = -R a0 p/(1 - |p|) = R (K/mu^2) rho_s
    (T3) C_s = -4 pi R^3 u^2 rho / M     (C_r = 4 pi r^2 rho / M)
    (T4) K = 4 pi G, b = mu R, x^2 = R^2 a0/(G M), u = 1 - s, r = R u
    N = rho + div P, no central polarization flux (THEORY.md line 15)

## 2. Frozen identities, with exact thresholds (residual exactly 0; no tolerance anywhere)

Each is a symbolic identity in exact arithmetic (sympy, rational jets) and a Lean theorem under
namespace QW5PE. A nonzero residual on any of I1-I7 is a FAIL reported with its value.

- **I1 (R-A closed form).** EL_P = -(r^2 S_r)_r - r^2 W'(P), i.e.
  EL_P = -( (r^2 S_r)' ) - r^2 W'(P). Exact for C^2 fields.
- **I2 (R-B closed form).** With pi = K P_r/a0 and lam := K/a0,
  EL_P = -D_r[ Phi_P ],  Phi_P := r^2 ( lam W'(pi) - S_r ).
  In the record's s-chart (r = R u, densities per ds): EL_P = -D_s[ u^2 ( S' + Lam W'(p) ) ]
  with p = -K P_s/(R a0), Lam = K R/a0. Exact.
- **I3 (Green identity, every boundary term).** For any P-variation dP (C^2):
  dL_P = EL_P dP + d/dr[ B ], with
  R-A: B = r^2 ( S_r dP - S (dP)_r );
  R-B: B = r^2 ( (S_r - lam W'(pi)) dP - S (dP)_r ).
  Equivalently delta int L_P = int EL_P dP + [B] at both faces. The centre flux
  J_P := lim_{r->0} Phi_P(r) is named, never silently set to zero.
- **I4 (signed law, exact, no free constant).** With C the enclosed carrier (C_r = 4 pi r^2 rho/M)
  and Q the enclosed total charge (N = rho + div P, regular centre), the polarization charge
  enclosed by radius r equals its surface flux:
  int_0^r (s^2 P_r)' ds = r^2 P_r(r), hence Q - C = 4 pi r^2 P_r/M; with p = K P_r/a0,
  K = 4 pi G, x^2 = R^2 a0/(G M), r = R u: Q - C = p x^2 u^2. Residual exactly 0.
- **I5 (force law from EL_P, R-B).** EL_P = 0 on the interval and J_P = 0 (regular centre, the
  record's "no central polarization flux") give the pointwise constraint
  S_r = lam W'(pi) = (K/a0) p/(1 - |p|).  The record's force law has coefficient a0; hence the
  **one chart constant** c_S := a0/lam = a0^2/K (the clock normalization of S, which enters the
  density only linearly and whose scale the action does not fix). With c_S = 1, i.e. **K = a0^2**,
  the derived force law IS the record's S_r = a0 p/(1 - |p|), exactly.
- **I6 (R-A residual).** R-A + the local force law S_r = lam w(P) give
  lam (r^2 w)' + r^2 w = 0 with w = W'(P), i.e. w = C e^{-r/lam}/r^2 only. An explicit exact
  witness with constant w != 0 must show the residual nonzero; the sign statement
  (r^2 S_r)' = -r^2 w < 0 for w > 0, contradicting S_r = +a0 w > 0) is printed. R-A is REFUTED
  as the carrier of the record's force law if I6 holds.
- **I7 (bridge tie, exact).** With K = a0^2, EL_P's constraint (I5) composed with the derivative
  of the rho-lock (S = -K rho/mu^2, QW4 B3, Lean `lock_iff`) gives the bridge's frozen `hforce`
  exactly: rho' = (mu^2 R a0 / K) * p/(1 - |p|). With K != a0^2 the mismatch is the single factor
  a0^2/K, printed.

## 3. Frozen words, and the mapping from outcome to word

Lane words, exactly: **P-ELIMINATION PROVED (scope)** / **PROVED MODULO one named step
(exact)** / **OPEN (exact step)** / **REFUTED** (for a reading that fails on content). Frozen
mapping, decided only by I1-I7:

1. If the signed law and the force law both follow from EL_P (I2-I5, I7) with no leftover at all
   -> P-ELIMINATION PROVED (scope).
2. If the signed law follows with no constant (I4) and the force law follows modulo exactly ONE
   named constant printed in closed form (I5, I7: K = a0^2, equivalently c_S = a0^2/K)
   -> **PROVED MODULO one named step (exact)**, the named step being that constant, and the
   report says plainly whether that constant is a normalization of a field the action does not
   fix (free data) or a missing equation.
3. If the force law cannot be reduced to a constant (a profile equation remains) -> OPEN (exact
   step) with the step printed.
4. Any reading whose exact residual is nonzero where the record needs zero is REFUTED, with the
   value.

The final word is whatever the frozen mapping returns; no word is assumed here.

## 4. Frozen Lean protocol (namespace QW5PE, single module)

- `QW5_P_ELIM.lean`, imports Mathlib only (no record module is imported, so no record file can be
  perturbed; the record's density is transcribed in the module's header and in
  `psecA`/`psecB`, and the transcription is checked symbolically in the lane script).
- Build from source into an EMPTY folder OUTSIDE the repository with the record's own lake build
  folder OFF LEAN_PATH (pattern of closure_2026_12_11/SLP1_radial_slip/build_slp1.py and
  qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/qw5_build.py, REPO depth LANE/../../..):
  Lean 4.34.0-rc2, Mathlib 85e3a25e006c, `-DwarningAsError=true`, nice -n 10,
  LEAN_NUM_THREADS=2, one Lean process at a time.
- Axioms: a Lean command walking the environment over QW5PE must report every theorem on exactly
  [propext, Classical.choice, Quot.sound], non-standard 0, no sorryAx. Source scan: 0 code lines
  with sorry / admit / axiom / native_decide / unsafe / implemented_by.
- A witness (exact rationals) for every hypothesis set; a nonzero-residual witness for I6.
- Twins: each twin must FAIL on content (nonzero exit, error inside the twin file); each control
  must COMPILE. Frozen twin list:
  T1 sign — W' sign flipped in the I2/I5 constraint;
  T2 W-argument — W evaluated on the potential slot in place of the polarization (the decisive
     reading test: the R-B identity must then FAIL);
  T3 measure — the spherical 2/r term dropped from the coupling (planar divergence);
  T4 boundary — the -r^2 S (dP)_r boundary term dropped from I3;
  T5 constant — the chart constant K = a0^2 deleted from I7.
  A twin that compiles is a FINDING reported at value level.
- Peak resident memory (ru_maxrss, maximum over child processes) reported.
- Anchors: SHA-256 of every record source read (QW4_SphAction.lean, qw4_covariant_lift.py,
  THEORY.md, MOVING_CRITERIA.md, QW5_Premises.lean) before = after.
- The run ends **QW5_P_ELIM BUILD OK** only if every item above holds.

## 5. What this lane will NOT claim

- No gate word, no adoption, no change of any record file; the footings never enter and are never
  pooled; kappa, 5.41 and L* stay FITTED.
- The passage from the action integral to the field equation (differentiation under the integral,
  localisation, the moving-boundary machinery) is QW4_MOVING_ACTION REPORT section 7 item 1 and
  stays OPEN; this lane's identities are the local jet-level EL and the exact local Green
  identity with all boundary terms — the same level at which QW4 certified B1-B8 and SRA1 the
  static elimination. Nothing here claims an integral-variation theorem over a field class.
- The value of the chart constant in I5/I7 is not derived: it is either a normalization the
  action leaves free (then FREE DATA, stated with its exact closed form) or a missing equation
  (then OPEN, named). The report says which, by the frozen mapping.
- No claim about existence of a moving solution (CHAIN step 5), about the W domain beyond
  |p| < 1, or about the record's constant matching B9b (which stays exactly as QW4 left it).
- The record's own sign conventions are taken as printed (T1-T4 verbatim); where a record
  document carries a sign discrepancy it is reported as a finding, never repaired.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
