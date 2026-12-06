# TKB1 FROZEN CRITERIA: Track B, a two-dimensional screen loop factor for kappa (2026-12-06)

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark
> energy is a gravitating field component, never a particle. Nothing in this lane is ever called "derived". This lane
> adopts nothing and changes no gate word.

Committed ALONE, before any candidate script.

## 0. Why this lane runs (the owner's words, verbatim, 2026-12-06)

The owner pasted a third-party text describing "the sqrt(8 pi) wall" and three tracks. He was told that Track A is the
already-published postulate in area words and that Track C was run today, and was asked "Do you want Track B run as one
small lane anyway?". His answer, verbatim: "Yes, run Track B".

Track B as pasted (quoted for the record, not adopted): a 2-D field theory on a horizon screen, worldsheet or
domain-wall defect has a one-loop measure d^2k/(2 pi)^2 -> 1/(4 pi), a single power of 1/pi; if a0^2 is set by a 2-D
boundary vacuum fluctuation or screen stiffness as a0^2 proportional to (1/(4 pi)) c^4 Lambda, the derivation
"reduces to proving why the numerical coefficient multiplying 1/(4 pi) is 1/8".

**Question.** Is there a two-dimensional screen construction, with its principle stated before the number is computed,
that yields a0^2 / (c^4 Lambda) with one net power of 1/pi and a coefficient that is computed, not chosen? If so, what
coefficient?

**Not blind (disclosed).** Before writing this file I sketched by hand, with no script written or run: (i) the S^2
heat-kernel and Weyl terms are pi-free in R (expected to bear out the coordinating session's observation); (ii) B1's
Weyl count on a square of side c^2/a0 needs N = 8 modes below sqrt(Lambda) and N = 8/3 below sqrt(Lambda/3), and the
exact square / torus spectra put a pi^2 into every threshold (even weight); (iii) B2's Casimir matching to a classical
partner keeps hbar; (iv) B3's divergent 2-D coefficients are logarithmic and its convergent ones carry a diagram
number 1/(n-1); Gauss-Bonnet's 4 pi cancels the 2-D 1/(4 pi) on a closed screen; (v) B4's 2-D thermal energy of a CFT
at the Unruh temperature carries exactly one 1/pi per a^2, and every partner I could name either cancels it or keeps
hbar. These are expectations; the scripts grade.

## 1. Notation, inputs, known answers

- X = a0^2 / (c^4 Lambda). The law: a0 = kappa c sqrt(G rho_Lambda), rho_Lambda = c^2 Lambda / (8 pi G), so
  kappa^2 = 8 pi X. kappa = 1/2 <=> X = 1/(32 pi) = (1/(4 pi)) (1/8): one net power of 1/pi.
- pi-weight wt(Y): the exponent e when Y = q pi^e with q rational (algebraic numbers other than rationals are flagged
  as "algebraic"; anything else "transcendental other").
- Lengths: L0 = c^2 / a0; de Sitter radius R = sqrt(3 / Lambda); horizon area A_dS = 4 pi R^2 = 12 pi / Lambda;
  H = c sqrt(Lambda / 3).
- Measured range for kappa (brief): 0.32 to 0.68. A candidate value "reaches" 1/2 when it equals 1/2 exactly
  (symbolic) or within 0.5 %.
- Decoys from the record (KDL1): 1/sqrt(pi), 0.4607, 0.6, 0.6043, sqrt(2 pi/3), 2.894, 3.545, 4.342, 5.789.
- Known answers each script reproduces first (if one fails, the script stops and the candidate is NOT GRADED):
  K1 S^2 spectrum l(l+1)/R^2, degeneracy 2l+1: heat trace K(t) = R^2/t + 1/3 + t/(15 R^2) + O(t^2), and the Weyl count
  N(k) ~ R^2 k^2 = A k^2 / (4 pi); K2 kappa^2 = 8 pi X (numerically at both footings: canonical a0 = 9.3603e-11 m/s^2
  with rho_DE, alt a0 = 1.1312e-10 m/s^2 with rho_crit, densities from kappa = 1/2; footings never pooled);
  K3 EQN1's menu: L0^2 = n A_dS gives kappa = sqrt(2 / (3 n)), n = 8/3 gives 1/2;
  K4 flat 2-D Weyl law N(k) ~ S k^2 / (4 pi) for a square (Dirichlet and periodic) by direct lattice count.

## 2. The observation to check first (the coordinating session's; not trusted)

O1: on the de Sitter horizon 2-sphere the 2-D loop factor 1/(4 pi) cancels the sphere's 4 pi, so a screen on the
spherical horizon gives zero net powers of pi in X. Checked by direct computation on S^2 (exact spectrum), and the net
pi-weight of X reported for: (a) the spherical horizon screen, (b) a planar screen of area L0^2, (c) a hemisphere,
(d) a screen whose area is fixed by another rule (L0^2 = n A_dS; a disc of radius L0; a disc of radius R). Wording:
SURVIVES / FAILS / SURVIVES WITH AMENDMENT (the amendment stated).

## 3. Candidates (principle stated before any number is computed)

- **B1 mode count.** A planar screen of side L0 = c^2 / a0 holds exactly N two-dimensional modes with wavenumber below
  the de Sitter wavenumber k_L, k_L^2 = alpha Lambda with alpha = 1 (sqrt(Lambda), the curvature scale of the action's
  constant) or alpha = 1/3 (sqrt(Lambda/3) = H / c, the horizon wavenumber). Computed: the N that kappa = 1/2 needs
  (Weyl term and the exact Dirichlet-square and periodic-torus staircases), whether any N is forced, and the menu
  kappa(N) in the measured range. Variant (stated now): the threshold reading, "a0 is where the N-th mode enters".
- **B2 Casimir energy of a free 2-D field on the screen.** A massless scalar on a 1+1 worldsheet of length L0 (periodic
  and Dirichlet; zeta-regularised: E = -pi hbar c / (6 L) and -pi hbar c / (24 L)) and on a 2+1 square of side L0
  (periodic, Epstein zeta), equated by one of three stated rules to a bulk quantity: P1 the classical vacuum energy
  rho_Lambda c^2 in the region the screen bounds (slab of thickness L0, or volume L0^3); P2 the same field's Casimir
  energy at the de Sitter length; P3 the 3+1 parallel-plate Casimir energy (-pi^2 hbar c S / (720 d^3)) with plate
  area L0^2 and gap R. Computed: does hbar cancel, what sets any cutoff, the resulting X and its pi-weight.
- **B3 screen stiffness / induced coefficients.** One-loop (proper-time heat kernel) induced coefficients of a free
  scalar: the 2-D induced tension and R-term against the 4-D induced cosmological and R-terms; the ratio of the 2-D
  measure to the 4-D measure (1/(4 pi) against 1/(16 pi^2)); the closed-screen evaluation of the 2-D R-term (Gauss-
  Bonnet); and the convergent 2-D one-loop integrals I_n = int d^2k/(2 pi)^2 (k^2 + m^2)^(-n) = 1/(4 pi (n-1) m^(2n-2)).
  Computed: which coefficients are finite and regulator-free, their pi-weights, and what coefficient multiplies 1/(4 pi).
- **B4 2-D conformal data.** A 2-D CFT of central charge c_c on a Rindler screen at acceleration a0 (Unruh temperature
  T = hbar a0 / (2 pi c k_B)), its thermal energy per length u2 = pi c_c (k_B T)^2 / (6 hbar c); the trace anomaly
  <T^mu_mu> = -(c_c / (24 pi)) R on the horizon sphere; Cardy counting S = 2 pi sqrt(c_c L_0 / 6). Partner rules,
  stated now: Q1 the same CFT on the de Sitter horizon (Gibbons-Hawking temperature hbar H / (2 pi k_B)); Q2 the bulk
  classical vacuum energy times a stated length or area; Q3 the 4-D thermal bath at the same temperature. Computed:
  pi-weight, hbar, and the free numbers.

Own additions before freezing: none beyond the B1 threshold variant and the B2 / B4 partner lists above.

## 4. Kill tests (exact wording, frozen)

A candidate is graded by every test that applies; all that apply are listed.

- **PARITY**: the net pi-weight of X that the construction yields is not -1.
- **TRADE**: kappa is exchanged for a free number (the number of fields, a central charge, a cutoff, a mode number, a
  diagram index, a length or area choice, the pasted "1/8"): named.
- **HBAR**: the relation needs hbar or a quantum cutoff the classical theory has no place for, and hbar does not cancel.
- **MENU**: the construction reaches 1/2 only beside other natural values; they are listed, with those inside the
  measured range 0.32 to 0.68 marked.
- **LEDGER DUPLICATE**: the construction is a row already in the 848-row ledger (rows cited).
- **CONDITIONAL**: needs the published postulate c^2 / a0 = 2 L (EQN1) or premise A, by name.
- **NUMEROLOGY**: a count with no equation (for example "8 modes").

Statuses: **KILLED** (which tests), **CONDITIONAL**, **PROMISING**. A candidate is PROMISING only if it yields wt(X) = -1
with a coefficient fixed by an equation, hbar absent or cancelled, no free number, and not a ledger duplicate.

Lane words: **NONE: KAPPA STAYS FITTED** (every candidate KILLED or only CONDITIONAL on the postulate / premise A with
nothing added), **CONDITIONAL** (a candidate that adds a new statement but needs a named premise), **PROMISING (needs
independent review)**. Anything PROMISING is reported to the coordinating session at once with its algebra.

## 5. Procedure

One LEDGER.md entry and one `scripts/verify_b*.py` per candidate (plus `scripts/verify_o1_sphere.py` for the
observation), each its own commit. Every script runs with plain `python3 script.py` from `scripts/`, under 1 GB, and
has a `--mutate` mode that plants an error and exits non-zero; a twin that does not bite is replaced before grading and
the replacement recorded. RESULT.md closes the lane: status table, lane word, three lines "what Track B would need".
Rows of the ledger checked before each candidate: K083, K335, K356, K224, K372, K165, K343, K389, K376, K818, K843,
K078 (L4), K495 (CFG263), K460 (RT-18), K498 (CFG264), K747, the GB and HE families.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
