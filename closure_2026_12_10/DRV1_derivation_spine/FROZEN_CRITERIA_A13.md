# DRV1 addendum A13: frozen criteria (the mu_K != 0 static sector of action (A) in Lean)

Carl's decision (2026-12-10). Written and committed alone before any Lean module, script or number. Information only:
adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled. A9's row words
are unchanged; A13's own words, per item: **PROVED (mu_K != 0, inside the well-posed window)**, **WINDOW ONLY** (the
window is a theorem but the item's own operator is not certified inside it), **OPEN** (no theorem).

## 0. The equation and the reading stated before any proof

(A)'s static weak limit (SPINE.md, A7; checked in A12): div[mu(|grad u|/a0) grad u] + mu_K^2 u = 4 pi G rho, the EL of
E(u) = Phi(grad u) - (mu_K^2/2) ||u||^2 + <r, u> (Phi the gradient energy; signs as A12's hand check). Stated now:
form B's mu(x) = x/(1+x) has inf 0 (x -> 0), so form B's gradient energy is convex but not strongly convex near field
nulls; a window mu_K^2 < mu_min lambda_1 with mu_min = inf mu is EMPTY for form B on any region containing a null.
Predicted words: the abstract and constant-mu items PROVED; form B with mu_K != 0, existence and uniqueness, OPEN
(route named, not attempted unless time allows: Rellich compactness of the mass term + SOB1's direct method for
existence at mu_K^2 < lambda_1 in the large-field normalisation; uniqueness has no monotonicity argument at nulls).

## 1. Lean (new module `DRV1/MassShift.lean`, namespace `DRV1.MS`; no lakefile edit needed)

(a) **Window theorem (abstract, any real Hilbert space V, so boxes and lattices alike).** Phi : V -> R continuous and
midpoint strongly convex with modulus mu > 0 (Phi((a+b)/2) <= (Phi a + Phi b)/2 - (mu/8)||a - b||^2) with quadratic
growth Phi a >= (mu/2)||a||^2 - c0; T : V ->L H with Poincare ||T a||^2 <= lambda_1^-1 ||a||^2; m2 = mu_K^2 >= 0. If
m2 < mu lambda_1, then E a = Phi a - (m2/2)||T a||^2 + <r, a> has exactly one minimiser, and if Phi has directional
derivatives D the minimiser solves the weak EL D(u; z) - m2 <T u, T z> + <r, z> = 0 for every z.
(b) **Sharp converse.** With Phi = (mu/2)||.||^2 (the constant-mu, linear flux) and a mode e != 0 attaining Poincare
(lambda_1 <T u, T e> = <u, e> for all u): if m2 > mu lambda_1, E is unbounded below (no minimiser); if
m2 = mu lambda_1 and <r, e> = 0, E(u + t e) = E(u) for all u, t (minimisers, when they exist, are never unique).
(c) **Box instance.** On SOB1's boxes (V = SOB1.Box.V n, T = B.U, lambda_1 = B.lmin = pi^2 sum 1/L_i^2, the first sine
mode e attaining it): (a) and (b) with Phi = (mu/2)||Grad .||^2: the Helmholtz problem -mu Lap u - mu_K^2 u = 4 pi G rho
is well posed iff mu_K^2 < mu lambda_1 (both directions as stated).
(d) **Carry into the closure.** A theorem `DRV1.CC.chain_closure_muK` whose conclusion is `chain_closure`'s plus the
(a)-(c) conjuncts with the window hypothesis as an explicit antecedent; the abstract (a) covers A8-type lattices with a
strongly convex f; A8's own f_B lattice is reported as not covered (modulus 0 at zero).
Every theorem: [propext, Classical.choice, Quot.sound], no sorry. MUTATE twins predicted now: M1 drop the window
hypothesis m2 < mu lambda_1 from (a): must FAIL; M2 flip (b)'s strict inequality to m2 < mu lambda_1: must FAIL.

## 2. Physics (script `drv1_a13_window.py`)

Cube of side L: lambda_1 = 3 pi^2 / L^2, window L < L_max = pi sqrt(3 mu_min) / mu_K. Values of mu_K on record: P9
1e9 / Mpc (adopted), RPS1's BBN floor 8.89e6 / Mpc, RPS1's KiDS-host ceiling 0.063 / Mpc (FPC1_A5.lean); mu_K does not
depend on the footing, so both footings share L_max at a given mu_min; mu_min per row from x = g/a0 at the row's
outer radius with each footing's a0 (canonical 9.360324825027975e-11, alt 1.1312035414413022e-10 m s^-2). Rows:
solar system (to 50 AU), SPARC discs, HUDs, groups, clusters: for each, inside or outside the window at each mu_K.
This is the linear (constant-mu) window applied with mu_min; for form B it is a necessary reading, not a certificate.

## 3. Hygiene

Explicit-path commits, lane-limited replay; `lakefile.toml` not edited (DRV1's library globs cover the new module);
SOB1 / BHS1 / ELV1 files read-only; peak RSS <= 6 GB, LEAN_NUM_THREADS=2; no Carl quotes; verdict first.
