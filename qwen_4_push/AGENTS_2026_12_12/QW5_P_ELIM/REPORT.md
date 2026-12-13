# QW5_P_ELIM — REPORT

Lane QW5_P_ELIM, qwen_4_push wave 2026-12-12 (WAVE5_STATUS.md wave 6: "P_ELIM (the bridge's
remaining named obligation: EL_P -> signed + force law)"). FROZEN_CRITERIA.md commit
242558cd2b (frozen, not edited except as recorded in DEPARTURES D1 — a sign convention in the
I2 statement, the residual-zero threshold unchanged). Information only; adopts nothing; changes
no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 — no physical constant is used anywhere in this
lane; every statement is in the record's units K, mu, a0, M, R. P14 and P16 are postulates
pending screen selection.

## 0. The words this lane claims

- **PROVED MODULO one named step (exact)** for **the moving P-elimination**. The named step is
  the ONE chart constant

      K = a0^2        (equivalently the clock normalization  c_S := a0^2/K = 1),

  a normalization of the clock field S that the action does not fix (S enters the density only
  linearly, through -S r^2 N) and that the record fixes only by its units. Under it the
  identification of QW5_MOVING_BRIDGE section 3.4 is exact: EL_P's regular first integral IS the
  force law (pointwise, no profile condition), and the action's own charge current IS the signed
  law (no constant at all); the two frozen premise forms `hsigned` and `hforce` follow, with every
  boundary term kept.
- **PROVED (scope)** for the **signed-law** slice alone: it follows from the action's own charge
  current, the divergence theorem, the dictionary `p = K P_r/a0` and T4 with **no free
  constant at all** (I4). This is NAMED-OBLIGATION slice 1 of 2, closed.
- **PROVED MODULO one named step (exact)** for the **force-law** slice: the regular-centre first
  integral of EL_P is `S_r = (K/a0) W'(pi) = (K/a0) p/(1-|p|)` (I5), and the record's coefficient
  `a0` is this one iff K = a0^2 (I5b). This is NAMED-OBLIGATION slice 2 of 2: closed modulo the
  one constant above (a FREE-DATA normalization, not a missing equation).
- **REFUTED** for the other reading of the W argument. With QW4's literal slot `W = W(P)` (the
  potential, reading R-A), EL_P is `-(r^2 S_r)' - r^2 W'(P)`; a local force law `S_r = lam W'(P)`
  then forces `lam (r^2 w)' + r^2 w = 0` (the exponential profile only, I6), and for w > 0 it
  forces `S_r < 0`, the opposite sign to the record's `S_r = +a0 p/(1-|p|) > 0`. R-A therefore
  carries no local force law; the record's own W is the polarization argument (R-B), as printed in
  section 2.2.
- **No NO-GO** fired on the identification itself. The only negative result is the R-A reading
  refutation, with its exact residual and witnesses.

So: **of the two NAMED-OBLIGATION slices of QW5_MOVING_BRIDGE section 3.5, one closes exactly
(the signed law) and one closes modulo one printed constant that is a normalization, not an
equation (the force law). CLOSURE step 4's last formal obligation is not a missing derivation any
more: it is one free chart constant.**

## 1. What was asked

QW5_MOVING_BRIDGE (commit f19121a4d0, REPORT section 3.4) left exactly two NAMED-OBLIGATION
slices in the solution -> premises direction, both images of ONE identification: the moving
P-elimination,

    hsigned : ∀ s ∈ I, p s * x^2 * (1 - s)^2 = Q s - C s
    hforce  : ∀ t ∈ I, rho' t = (mu^2 * R * a0 / K) * (p t / (1 - |p t|))

from the P-slot Euler-Lagrange equation EL_P of the derived moving spherical density
(qw4_covariant_lift.py; QW4_SphAction.lean `LdensS`, REPORT section 7 item 2). QW4 certified EL_P
is third order (B5) and did not read the first-order laws off it. This lane states EL_P exactly,
with every boundary term, and decides the equivalence by exact identity.

## 2. The object

### 2.1 The density, verbatim (read-only; the record's file was not touched)

`QW4_SphAction.lean` line 106-110 = `qw4_covariant_lift.py` `L`:

    LdensS K mu G Lam W W1 r Q =
      -r^2 * Q.rho * SjS Q - K * r^2 * Q.rho^2 / (2 * mu^2)
        - (r^2 * Q.Prr + 2 * r * Q.Pr) * SjS Q - r^2 * W (Q.P)
        - r^2 * Q.Phir^2 / (8 * pi * G) - r^2 * Q.rhob * Q.Phi - Lam * r^2 * Q.Phi / (2 * K)

with `SjS Q = Q.tht + Q.thr^2/2 + Q.Phi` (= S) and `Q.Prr + 2 Q.Pr/r` (= div P; the charge
coupling is in integrated-by-parts form `-(r^2 P_r)' S`, its dropped boundary term recorded by
QW4 B1). The P sector is `L_P = -(r^2 P_rr + 2 r P_r) S - r^2 W(arg)`. `qw5_pe_sympy.py` P0
re-derives it from the ten-slot expression and proves that **no P-slot dependence of `LdensS`
is left over** (`qw5pe_sympy.out`, PASS) — the lane's object is the record's own P sector.

### 2.2 The two readings of the W argument, and which one is the record's

QW4's `W` is abstract; only its slot value enters. The **argument** is fixed by the record:

- astra_63_push/THEORY.md: `W(p) = -|p| - log(1-|p|)`, `W'(p) = p/(1-|p|)`, evaluated on
  `p = (Q-C)/x^2`, the polarization;
- SRA1 (VERDICT.md): `W(K|p|/B)` with `p` the P-slot multiplier (the same p that multiplies the
  lapse gradient);
- astra_63_push/MOVING_CRITERIA.md: the slice term `b^2 x^2 (p D + x^2 W(p))`, p the multiplier
  conjugate to `D = dS/ds`.

In every record occurrence W is a function of the **polarization**, never of a potential. In the
moving spherical lift the multiplier conjugate to the clock gradient `S_r` is `r^2 P_r` — so the
record's argument is

    R-B:  W = W(pi),     pi := K P_r / a0         (the polarization; the lane's reading)

and QW4's literal `W (Q.P)` is the other reading

    R-A:  W = W(P)                                 (the potential slot, read literally).

Both are carried separately and never mixed. R-B is not an assumption: it is what the record's
own W is a function of. Section 6 shows R-A cannot carry the record's force law, which is why
the distinction is decisive. (QW4 itself saw the difference without naming it: B9c, "their
P-direction D + x^2 w(p) is affine in (d_s S, W'(p)) while this lane's EL_P is affine in the
clock/potential jets plus higher-order mixed slots, so the fixed-time restriction plus the cited
static P-elimination identifies them up to scale".)

## 3. EL_P, exactly, with every boundary term

`qw5_pe_sympy.py` assembles the P-slot EL at the jet level,
`EL_P = dL/dP - D_r(dL/dP_r) + D_r^2(dL/dP_rr)`, from the partials of the record's P sector
(`-r^2 W'(P)` or `0`, `-2rS` or `-r^2(K/a0)W'(pi) - 2rS`, `-r^2 S`), and compares with closed
forms: every residual exactly 0 in sympy arithmetic (`qw5pe_sympy.out`), and Lean theorems under
`QW5PE` (`qw5_axioms.out`: 21 theorems, non-standard 0). The two readings:

    I1  R-A:  EL_P = -(r^2 S_r)_r - r^2 W'(P)                       (Lean ELPA_closed)
    I2  R-B:  EL_P = +D_r[ Phi_P ],   Phi_P := r^2 ( (K/a0) W'(pi) - S_r )
                                                                   (Lean ELPB_flux)
    I2s s-chart (r = R u, per ds):  EL_P = -D_s[ u^2 ( S' + (K R/a0) W'(p) ) ],
        p = -K P_s/(R a0)                                          (sympy I2s)

**I3, the exact Green identity, every boundary term kept** (sympy I3a/I3b, residuals 0). For any
C^2 P-variation dP on the fixed-time slice, the P-sector first-variation density is

    dL_P = EL_P dP + d/dr[ B ],
    R-A:  B = r^2 ( S_r dP - S (dP)_r )
    R-B:  B = r^2 ( (S_r - (K/a0) W'(pi)) dP - S (dP)_r )

so `delta int L_P = int EL_P dP + [B]` at both faces, with the outer-face term and the centre
term printed, not dropped. The P momentum is the flux

    Pi_P := r^2 ( (K/a0) W'(pi) - S_r ) = -Phi_P ,

and the centre flux constant is

    J_P := lim_{r -> 0} Phi_P(r) = -lim_{r -> 0} Pi_P(r) ,

RETAINED (never silently set to zero; the record's own "no central polarization flux",
THEORY.md line 15, is the hypothesis J_P = 0 used only where it is named).

**Why QW4's "EL_P is third order" and this section are consistent.** EL_P in theta is third
order in both readings (S_r contains theta_rr; D_r adds one more). What changes with the reading
is its *structure*: in R-A the source `-r^2 W'(P)` is not a total derivative and EL_P stays a
genuine third-order equation; in R-B every term is a total derivative, EL_P is `D_r` of the
momentum, and its content is the first-order constraint

    EL_P = 0   <=>   Phi_P = J_P      (the "first-order truncation" of QW4 B9c, exactly).

## 4. NAMED-OBLIGATION slice 1 of 2: the signed law. PROVED (scope), no constant

From the action's own charge sector. EL_theta of the same density is the continuity equation with
the conserved current `(r^2 N, r^2 N v)`, `N = rho + div P` (QW4 B2; Lean
`continuity_source_form`) — so the enclosed total charge is fixed by the action, not chosen:

    Q(r) = C(r) + (4 pi / M) * (enclosed div P),

and the divergence theorem in spherical symmetry (the one analytic input; FTC in Lean,
`enclosed_polarization_eq_flux`) gives the enclosed polarization charge as the surface flux

    int_0^r (s^2 P_r)' ds = r^2 P_r(r)      =>      Q - C = 4 pi r^2 P_r / M.

With the dictionary `p = K P_r/a0` and the chart constants T4 (`K = 4 pi G`, `x^2 = R^2 a0/(G M)`,
`r = R u`):

    Q - C = 4 pi R^2 u^2 (a0 p / K) / M = (R^2 a0/(G M)) u^2 p = x^2 u^2 p,

i.e. `p x^2 u^2 = Q - C` exactly — the physical signed law (Astra's slice form), and at s = 0 the
frozen `p x^2 = Q - C` (the bridge's `h2_edge`). **No free constant.** Lean:
`enclosed_polarization_eq_flux`, `signed_law_of_flux`; sympy I4a/I4b; exact witness W3
(M = 4 pi, G = 1/(4 pi), K = a0 = R = x = 1, u = 24/25, p = 3/5: both sides 1728/3125).

Provenance consequence: **H2a (the signed law) moves from NAMED-OBLIGATION to DERIVED-SLICE**,
given only the action's current structure, the dictionary (B9) and T4. It was never an
independent equation: it is the definition of Q as the enclosed total charge, read through
`p = K P_r/a0`.

## 5. NAMED-OBLIGATION slice 2 of 2: the force law. PROVED MODULO one named step (exact)

Reading R-B makes EL_P the total derivative `D_r[Phi_P]` (I2). EL_P = 0 on the interval is
therefore `Phi_P = J_P`; the regular centre (J_P = 0) gives, pointwise and with no profile
condition,

    I5:   S_r = (K/a0) W'(pi) = (K/a0) * p/(1 - |p|).            (Lean forceLaw_of_elP)

That IS the force law of THEORY.md / T2 — with the action's own coefficient `K/a0` instead of the
record's `a0`. The two coefficients are related by exactly ONE constant:

    I5b:  (K/a0) = a0   <=>   K = a0^2.        (sympy I5b; Lean `hforce_of_constraint`)

Its nature, stated plainly: the density is **linear in S** (S appears only through `-r^2 N S`),
so the action does not fix the normalization of S at all; the record fixes its units in
astra_63_push/MOVING_CRITERIA.md ("potentials in GM/R, time in sqrt(R^3/GM)"). If `S^record = c_S S^action`, then the
derived constraint reads `S_r^record = c_S (K/a0) W'` and the record's force law is this one iff

    c_S = a0^2 / K          (c_S = 1 at K = a0^2).

**I7, the bridge tie, exact.** With K = a0^2 the constraint composed with the derivative of the
rho-lock (`S = -K rho/mu^2`, QW4 B3, Lean `lock_iff`) gives the bridge's frozen `hforce` verbatim:

    rho' = -(mu^2/K) * deriv S = -(mu^2/K)(-(K R/a0) W'(p)) = (mu^2 R a0 / K) * p/(1-|p|)

(sympy I7 residual 0; Lean `hforce_of_constraint`; witness W1 is an exact polynomial member:
W = x^2/2, P = r^2/2, S = r^2/2, K = a0 = 1 gives EL_P identically 0 and `S_r = (K/a0)W'(pi)`
identically). Without the constant the mismatch is exactly the factor

    K/a0^2 = 1/c_S      (sympy I7b; the mutant T5 fails on it).

So the force-law slice is closed **modulo one free chart constant**, printed in closed form. No
profile equation, no truncation, no extra field: the exact statement is `EL_P = D_r[Phi_P]`.
What remains is not a derivation but a **normalization choice** — the same class of item as the
"constant matching not pinned by the record" that QW4 B9b already named.

## 6. Reading R-A is refuted as the carrier of the record's force law

If W is the potential (QW4's literal slot), I1 applies:
`EL_P = -(r^2 S_r)' - r^2 W'(P)`. Substituting a local force law `S_r = lam W'(P)` (with
`w := W'(P(r))`) gives the exact residual identity (sympy I6a on an exact member, Lean
`ELPA_residual`):

    lam (r^2 w)' + r^2 w = 0,

whose only solutions are `w = C exp(-r/lam)/r^2`. It is not an identity of the record's class:
with constant w != 0 the residual is `w (2 lam r + r^2)`, nonzero at every r > 0 (sympy I6b;
Lean `residual_const_w`, value 3 at lam = w0 = r = 1). And the sign is wrong: for w > 0,
`(r^2 S_r)' = -r^2 w < 0` forces `S_r < 0` for r > 0 at a regular centre, while the record's
force law has `S_r = +a0 w > 0` (I6c).

Therefore QW4's literal W slot cannot carry the record's P-elimination, and the reading is
settled by the record's own W (section 2.2): **R-B**. This is the one substantive finding about
QW4's file: its `B5` is correct as stated (EL_P is third order), but the third-order expression
is a total derivative exactly when W is evaluated on the polarization, and only then does the
first-order force law follow. No record file is edited; the reading is reported.

## 7. Lean build, axioms, twins, controls

`build_qw5pe.py <empty folder outside the repository>`, from source, one Lean process at a time,
nice -n 10, `-DwarningAsError=true`, the record's lake build folder OFF `LEAN_PATH` (Lean
4.34.0-rc2, Mathlib 85e3a25e006c). The module imports Mathlib only — no record module — so no
record file can be perturbed; the record's density is transcribed in the module and checked in
sympy (P0). Captures: `qw5pe_build.out`, `qw5pe_axioms.out`, `qw5pe_twins.out`,
`qw5pe_anchors.out`.

| module | exit | wall | errors | warnings | sorry warnings |
|---|---|---|---|---|---|
| QW5_P_ELIM (from source, `-DwarningAsError=true`) | 0 | 9 s | 0 | 0 | 0 |
| QW5PE_AxAll (environment-walk audit) | 0 | — | 0 | 0 | — |

Axioms: **AUDIT QW5PE: theorems 21, non-standard 0** — every theorem on exactly
`[propext, Classical.choice, Quot.sound]`, no `sorryAx` (`qw5pe_axioms.out`). Source scan: 0 code
lines with sorry / admit / axiom / native_decide / unsafe / implemented_by. Record anchors: the
five record sources read are SHA-256 unchanged before = after (`qw5pe_anchors.out`). Peak resident
memory (maximum over child processes, `ru_maxrss`): **3,495,428,096 bytes** (`qw5pe_build.out`,
the committed run of record). The run ends **QW5_P_ELIM BUILD OK**.

Twins (each must fail on content; controls compile) — full list in `qw5pe_twins.out`. The
boundary twin T4 (the `-r^2 S dP_r` term of I3) is the sympy twin `--mutate-boundary`, because
this lane's Lean layer states the closed forms, not the variational Green identity as a theorem
(DEPARTURES D2).

Witnesses: W1 (nonzero polarization, exact polynomial, EL_P identically 0 with the force law
holding identically), W2 (the R-A counter-witness, residual 2r + r^2), W3 (the signed law,
1728/3125 both sides), plus the degenerate constant model `witness_const`.

## 8. The provenance update for QW5_MOVING_BRIDGE

The bridge's section 3.5 table, this lane's changes only:

| row | before | now |
|---|---|---|
| H2a signed law (physical p x^2 u^2 = Q-C) | NAMED-OBLIGATION | **DERIVED-SLICE** (I4; exact, no constant) |
| force law (T2 with the rho-lock) | NAMED-OBLIGATION | **DERIVED-SLICE modulo the one chart constant K = a0^2** (I5, I5b, I7) |
| H3 radial equation | DERIVED-SLICE modulo T1,T2 | unchanged, and now both of its inputs are available |
| H1 | CLASS-REGULARITY | unchanged (and `J_P = 0` belongs here: it is the record's own no-central-flux condition) |
| H2b, H4, H5, H6 | FREE-DATA | unchanged |

So **both** NAMED-OBLIGATION slices are closed — one exactly, one modulo the constant — and the
CLOSURE step-4 last formal obligation becomes: **one free chart constant (the clock
normalization) plus the still-open passage from the action integral to the field equation**
(QW4 REPORT section 7 item 1, untouched here) **plus existence** (CHAIN step 5).

## 9. Files and rerun commands (repo-relative)

- `qw5_pe_sympy.py` — `python3 -B qw5_pe_sympy.py` (control: 18/18 PASS, exit 0) and the five
  frozen mutations `--mutate-{sign,warg,2over,boundary,constant}` (each exit 1, each failing its
  own check). Captures `qw5pe_sympy.out`, `qw5pe_sympy_mutate_*.out`.
- `QW5_P_ELIM.lean` — namespace QW5PE, 21 theorems, Mathlib only.
- `qw5pe_make_twins.py` — regenerates the four Lean twins and their four controls from
  `QW5_P_ELIM.lean` (exact string replacements, refused unless unique).
- `build_qw5pe.py <empty dir outside the repo>` — build, axiom audit, twins, controls, anchors.
- `qw5pe_results.py` — assembles `QW5_P_ELIM_results.json` from the captures only.
- Captures: `qw5pe_sympy.out`, `qw5pe_sympy_mutate_{sign,warg,2over,boundary,constant}.out`,
  `qw5pe_build.out`, `qw5pe_axioms.out`, `qw5pe_twins.out`, `qw5pe_anchors.out`.

## 10. Remaining open steps (named, no closure claimed)

1. **The chart constant K = a0^2 / the clock normalization c_S = a0^2/K.** The one item between
   this lane and an unconditional identification of the force law. It is a normalization of S
   (linear in S in the density), i.e. FREE DATA; nothing in the record fixes it, and this lane
   does not derive it. (Same class as QW4 B9b's unpinned constant matching.)
2. **The passage from the action integral to the field equation** — differentiation under the
   integral, localisation, moving-boundary Leibniz/FTC with the P slot active. QW4_MOVING_ACTION
   REPORT section 7 item 1; untouched here; every identity of this lane is the local jet-level EL
   and the local Green identity (the level at which QW4 certified B1-B8 and SRA1 the Legendre
   step).
3. **The centre flux J_P = 0** is used as the record's own no-central-polarization-flux
   hypothesis (THEORY.md line 15), not derived. A regular-centre derivation of J_P = 0 (or the
   branch with J_P != 0, which shifts the force law by J_P/r^2) is OPEN.
4. **The W function's domain.** W'(p) = p/(1-|p|) needs |p| < 1; the identification is stated on
   that domain (H2b), and no continuation past |p| = 1 is claimed.
5. **Existence and a nonzero-polarization moving solution** (CHAIN step 5): untouched; the
   witnesses here are local members of the hypothesis sets, not solutions.
6. **The record's own sign conventions.** THEORY.md's F[C,Q] paragraph has a sign discrepancy
   between "The Euler equation is exactly the radial equation above" and the printed radial
   equation (F's EL gives `+eta^2 x^2 W'`, the radial equation has `-mu^2 x^2 W'`). This lane
   takes T1-T4 verbatim as frozen and does not repair or exploit that paragraph; it is reported
   here as a finding for the record's owner (DEPARTURES D5).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
