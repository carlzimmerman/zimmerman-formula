# KDL1 INVENTORY: what the record already holds on deriving kappa inside form B's action (2026-12-05)

> kappa = 1/2 is FITTED and stays FITTED in the record until the owner decides otherwise, whatever this lane outputs.
> 5.41 is FITTED. Footings never pooled (canonical a0 = 9.3603e-11 m/s^2 against rho_DE; alt a0 = 1.1312e-10 m/s^2
> against rho_crit). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.
> This lane adopts nothing and changes no gate word.

Written before any criterion is frozen and before any derivation script exists. Read-only sources; paths are relative
to the repository root.

## 0. The action and its numbers, as the record states them

From `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` sections 2, 3, 5, 6, 8
(units c = 1, K = 4 pi G):

    S = Int sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P^m A_m - W(K|P|) - gamma_L F(Pi) + lambda n^m P_m } + S_m
    W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)],   F(Pi) = b^2 f(Pi/b), b = rho_DE,   gamma_L = K L*^2/2,   mu_K = 1e9 / Mpc

rho_DE (equivalently Lambda = 8 pi G rho_DE = 2 K rho_DE) enters the action in THREE places, each as an independent
coefficient: (i) Lambda in the Einstein bracket; (ii) a0 = kappa c sqrt(G rho_DE) inside W, kappa FITTED; (iii) b = rho_DE
as the stiffness scale of F, an ADOPTED identification (KAV1 section 2: not derivable). mu_K (P9, chosen after the data)
and L* (25 pc as run; floors 21.7 / 22.9 pc) are separate numbers. AZT1: a0 is a constant of the action (a coefficient,
not a field); Lambda cannot evolve (its stress has divergence -d rho identically and it couples to nothing).

Measured windows (never pooled): CFG493 canonical 0.417 +- 0.095 (2 sigma [0.227, 0.607]), alt 0.345 +- 0.078
([0.189, 0.501]), with a 9.3 % shared-systematics floor; KAP1 (cite as KDR4) Milky Way curve, best 0.580 canonical
(B1 envelope 0.4675-0.7350), 0.4825 alt (0.3875-0.6075). The conventional MOND 1.2e-10 m/s^2 is not a footing of the
record.

## 1. The ledger in counts (CFG894, 848 rows)

551 derivation or selection attempts; none derives kappa = 1/2; 60 determinate values (17 in the 2 sigma window, at the
rate a random draw from record-natural numbers gives); 75 menus; 74 attempts output exactly 1/2 and every one was voided
or left conditional (inserted, posited, tuned, renamed, channel-counted, circular, or an algebra error). Families:
HT 56, HE 42, VM 65, FN 154, PS 59, GB 15, TA 24, QG 29, KS 36, CC 51, NU 30, OB 58, AU 179, LN 16, EX 16.

What each family showed, in one line each (the ledger's own paragraphs, condensed):
- **HT** horizon / thermal: a0 and H only; the pi-parity obstruction (L4, LN5, CFG263): kappa^2 in Q pi^odd, never 1/2.
- **HE** holographic / entropic: the 1/4 of S_BH carries 1/hbar, a0 does not; Verlinde's 0.482 is a menu and its local
  term fails SPARC.
- **VM** vacuum matching: the a0 sector's vacuum constant is a zero mode in every local action (k01 = K205); natural
  kernels give kappa about 1.
- **FN** normalisation of W: four-form gives a free ratio (K208); spectral functionals are probes (RT-12); the gated
  brute force found no survivor; a0-as-field (K665-K668) INCONSISTENT / MISS / MENU / FREE.
- **PS** pi-counting: 32 pi = 8 pi x 4 has no geometric meaning; the free-fall surface gravity gives 1/2 only by
  positing J = 1 (K375, K574); premise engine K848: 2562 premises, CLOSURE OVER THE GRAMMAR.
- **KS** kinetic: CFG893 (K515): the c-free cold-energy system is invariant under S_lambda (x -> lambda x,
  M -> lambda^3 M, a0 -> lambda a0), so any c-free balance makes a0 mass-dependent or holds for every a0.
- **CC** cosmological ties: unimodular, clocks and horizons tie a0 to Lambda without fixing kappa; the particle-horizon
  0.55 is an epoch coincidence; Omega_Lambda selectors are circular.
- **AU / LN**: kappa is independent of every committed premise set (L3, sol61-104).

## 2. The four mechanism classes against the record

### Class 1. Variational / constraint coupling (Lambda or b linked to a0 by an equation, constraint or Noether identity)

Already tested:
- **KAV1** (closure_2026_12_03, word ACTION SUPPLIES NO RULE). R0: the clock sector's vacuum is 0 (W(0) = F(0) = 0, the
  dust's quadratic term is w = +1, 3.9e-27 of rho_DE at P9). R1: J(0) is a free zero mode. R2: a finite-kernel vacuum
  gives kappa 0.984 (RAR kernel, = K205) or 3.545 (exponential carrier), the adopted mu = x/(1+x) diverges. **R3: a0
  first appears at third order (-|A|^3/(3 K a0)); b first appears at Pi^6 with coefficient gamma A_c/(30 b^4); the
  background and every linear equation are blind to both.** Second path by an independent subagent agrees.
- Ledger rows: K205 (zero-mode theorem), K010 / K014 (SLOT W = 4: a condition equal to the target), K532 (multiplier
  constraint F = 4 a0^2 - G c^2 rho_L, imposed not derived), K206 (sequestering, five orders short), K534 (variational
  selection: COUNTEREXAMPLE), K595 (the stiffness term's own FRW vacuum: TRADE kappa ~ c/(L* sqrt(G rho)), L* >= 4.9 Gpc
  needed, EXCLUDED), K208 (four-form promotion: free ratio), K665 (saturated dual polarization: INCONSISTENT, W -> inf).
- **AZT1**: a0 constant; the extensions in which a0 follows rho_DE (E1/A0Z1, E2/C'', CT5, CT12) FAIL G0.
- **DOF1**: the constraint algebra (6 first class, 12 second class, 3 DOF) is the same in every case; nothing in it
  refers to a value of a constant.

What would be NEW here: (a) a statement of the action's additive separability in its constants and of the absence of
any integrability (Bianchi / Noether) condition between them, checked symbolically on the de Sitter background, the
linear sector and the static weak branch, with KAV1's R3 coefficients as known answers; (b) a scaling map under which a0
moves while Lambda, b, mu_K, L* stay fixed and which maps every background and linear solution to a solution; (c) a list
of the terms that WOULD link them, each matched to the ledger row that already tested it.

### Class 2. Hyperbolicity, ghost-freedom, sound-speed, convexity bounds

Already tested:
- K177 (ghost-freedom / unitarity on the Route-E action: kappa is an overall normalisation, CLOSURE), K178 (in-in action
  and aether stability: only an open inequality), K280 (one P(X) for galaxy and vacuum: hyperbolicity lost), K273
  (smooth aether: kinetic sign lost), K143 (a lattice stability threshold: VOID, naming), K694 / K699 (tilt and Gram
  matrix audits: scoped closures).
- DOF1: khronon omega = 0 on Minkowski (weakly hyperbolic), dust branch c_s^2 = (Qbar-1)/Qbar, frequency saturates
  above mu_K; the (N, P) block symbol S > 0. G8 package: no ghost (H1), no gradient instability with limits (H2).
- RMF1: W convex for p < a0 (W'' = 1/(K (1 - p/a0)^2)); the blend is convex; the action's corners.
- AZT1: the ghost threshold appears only under a sign mutation (u = 108.94).

What would be NEW here: the characteristic and positivity conditions of THIS action written as functions of the
dimensionless arguments (u = |A|/a0, q = Pi/b, Qbar, k/mu_K, gamma_L F'), on the screened side, the law side, across
the switch and on de Sitter, with an explicit test of whether any condition mixes two scales (and so bounds kappa).
No ledger row did this for the adopted P9 action with the Pi^6 blend.

### Class 3. Foliation / extrinsic-curvature matching on de Sitter

Already tested (the controls):
- HT rows: K455 (Unruh = Gibbons-Hawking matching, 2.894), K093 (Jacobson chain, menu), K163 (temperature crossovers:
  Z = 1 or 2 pi), K327 (dS surface gravity c^2/2R_dS, 2.894), K392 (Hubble-mass surface gravity, 1.447), K361 (menu of
  2.894, 0.461, 0.482), K024 (khronon universal horizon in SdS: CLOSURE, Lambda cancels), K025 (sonic horizon with a
  finite-speed khronon: VOID, tuned), K110 (Nariai 0.557: radius outside the static patch), K375 / K574 (free-fall
  horizon at c/sqrt(G rho): VOID, posit J = 1), K203 (postulates menu).
- KVR1 R06 / R07 (de Sitter-Unruh, Milgrom 2 c H_L).

What would be NEW here: the acceleration and expansion of the slices computed for the KHRONON OF THIS ACTION (its A
enters W through E2, its P saturates at K|P| = a0), in both slicings of de Sitter, and the law sector's own energy
density J(A) tested for regularity at the static horizon. The HT rows identify a0 with a thermal or kinematic quantity of
a test observer; none asked what the action's own law sector does on the static patch. If that construction only ever
returns a0 = f H with f free, it is an HT row with a new label, and it is graded as such.

### Class 4. Scale symmetry and dimensional reduction

Already tested:
- CFG893 / K515 (S_lambda of the c-free cold-energy system), K086 (dS / conformal dilatation: menu 2.89 / 0.99), K298
  (dilaton / Coleman-Weinberg: needs non-unitary Delta), K755 (two-scalar scale-invariant vacuum: TRADE), K759
  (Lambda-solid scaling symmetry: TRADE), K764 (exact field rescaling of log-KGB: inputs remain), K609 (Horava-Lifshitz:
  Lambda free, no a0 scale), K606 (mimetic: no intrinsic acceleration scale).
- KFP1 G1: L = c/sqrt(lambda G rho), a0 = f c^2/L give kappa = f sqrt(lambda); R1-R7 standard lengths; P2 per steradian.
- KVR1's structural reading: every rule that fixes rho against a length puts one power of pi into kappa^2.
- STR1 / ANU1 / LSR1 and the deposited "Premise A Is a Unit": the per-steradian count is a unit choice.
- ELM1 (elimination to kappa) and KPE1 (K848, 2562 premises): closure over the grammar.

What would be NEW here: the full rescaling group of THIS action's fields and constants (dimension group plus field and
clock rescalings), the complete list of its dimensionless invariants with which are fixed by an equation, by an
adoption, or free; and the pi-content of each invariant in the action's own normalisation K = 4 pi G (the record's
pi-parity results were stated for horizon identifications and for standard lengths, not as a weight carried by the
action's own coefficients).

### The local model's work of today (qwen4_push; read only)

QW4K1 (kappa = f sqrt(lambda), lambda = 1 not forced by any standard length; a unit), QW4K2 (element counts cancel; no
count type is isotropic, unit-free, pi-free and counts the vacuum's source), QW4IDEA (113 ideas; 104 are controls the
ledger already voided; its door B "action structure" is listed as the one open door, and G8 / G9 there list
"variational" and "ghost-freedom" as killed by K534 / AS073 and K177 / K178). This lane does not repeat them; where a
candidate here reduces to one of them it is graded as that row.

## 3. What makes an argument non-novel

An argument is non-novel when, after its words are stripped, it is one of the record's already-graded moves. The common
disguises are: (i) a horizon or thermal coincidence relabelled, i.e. any identification a0 = f H (or a0 = f c^2 / R for a
horizon radius R) with f taken from a temperature, a surface gravity, a period or an equipartition count; these give
kappa = f sqrt(8 pi / 3) and so carry an odd power of pi (HT, KVR1 R06/R07); (ii) an entropic or holographic count that
smuggles hbar and then cancels it, or reads the 1/4 of S_BH as a 1/4 of a0^2; (iii) a normalisation choice, where a
coefficient of W, of the Einstein term or of a multiplier is set to the number that gives 1/2 (SLOT W = 4, K010 / K014;
K532); (iv) a unit choice, where a length, solid angle or count is fixed at "one" of some unit (one steradian, one
element, one Planck area), which is premise A in disguise (STR1, QW4K2); (v) a circular step, where kappa = 1/2 or an
equivalent form (xi = 1, Lambda = 32 pi a0^2 / c^4, G rho_DE = 4 a0^2 / c^2, J = 1) is used in a normalisation upstream.

An argument is genuinely new inside this action only if an equation the action already contains (a field equation, a
constraint, a Noether or Bianchi identity, a hyperbolicity or positivity condition of its principal symbol, a regularity
condition of one of its own solutions) forces a relation between a0 and Lambda (or b) that was not put in, AND that
relation lands on one value rather than on a menu that equally natural choices move to a named decoy (1/sqrt(pi), 0.6,
the Milgrom values, sqrt(2 pi / 3), or 1/2 against the other footing's density). It must also say which density it
fixes kappa against: an action-level relation can only involve Lambda (rho_DE), because rho_crit = rho_DE / Omega_Lambda(t)
is a state of one epoch, not a coefficient of the action (AZT1: a0 is constant). A mechanism that gives 1/2 against
both densities equally is therefore not reading the action.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
