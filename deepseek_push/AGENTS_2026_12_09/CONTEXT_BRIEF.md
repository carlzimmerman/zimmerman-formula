# Context brief for the closure swarm (2026-12-09)

Read this first. You know nothing of the conversation that produced it. This is a research
repo (Carl Zimmerman's framework). Your job is to derive new physics for closure, not to
re-litigate the record. Every number below is from committed lanes; the paths are in the repo.

## The theory as it stands

- **Core law:** g² / (a0 + g) = g_N, i.e. ν(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N/a0.
- **a0:** a0 = (1/2) c sqrt(G ρ_DE). Canonical footing 9.3603e-11 m/s², alt 1.1312e-10 m/s².
  Footings are NEVER pooled.
- **Fitted constants:** kappa = 1/2 (FITTED), cold-to-baryon ratio 5.41 (FITTED to the CMB).
- **Cold dark energy:** a gravitating field component, never a particle. No dark-matter particle.
- **Form B as adopted:** v3s action with the Pi^6 blend; a screen at L* = 25 pc; rules 1–6;
  stiffness P9; the cold component at 5.41× the baryons. Rule 6 (adopted 2026-11-29, integer
  k=3): inside the third caustic R_3 the cold component is the law's own halo, unscaled;
  outside, the rest of the system's share keeps the reference layout's shape.
- **Current gate table (each footing, never pooled):**
  - Form B: **10 PASSES / 5 FAILS / 2 NOT DECIDED** (FRZ1).
  - Form B-T (tidal screen, adopted 12-08d): 4/7/2/4 — not closed (G4,G5,G8,G9 ungraded).
  - Form B-G (SFA1 Gaussian filter action): 6/5/2/4; with SFR1's lift: 9/5/2/1 (G8 NOT EVALUABLE).
  - Fails: G0b (rule 6's charge), G2 (wide binaries in Arm A's band), G10c (HUDs, shared with
    LCDM), G11a (KiDS outer lensing, shared; OSK1/CRL1/TAS1 closed the cold-sector lever),
    G13a (cluster outer shear, fragile on LCDM's side).
  - Undecided: G15 (DR4 wide-binary label), G16 (pulsar accelerations; NOT DECIDED by Carl).

## What the computational analysis already established (do not re-derive these)

1. **G2's data side is solved as a template.** S(T) = 1/(1 + (T/T*)^n), n = 0.7,
   T* = 4.22e-26 s^-2 (window 4.22–5.62e-26; n=1 also works), with T the tidal key
   (T = 2GM/r³ + host). It meets DR4's seven bins (chi2 8.19/9.12, line 14.067), Cassini on
   Hees's and Park's lines, the planets, SPARC (0.0563/0.0558), and Arm A's band on 4 and 16
   populations (1.1628/1.1983). Half-point ≈ 15 kAU for a 1.5 Msun pair.
2. **The tidal carrier has a compulsory key-variation (S') term.** At the Sun the template is
   0.657 / 0.745 × Park; the S' part is 0.772 / 0.857 × Park with the template's sign; the total
   is 1.428 / 1.602 × Park (fails G1). In wide binaries the S' l=0 part is an outward push of
   −0.02, −0.60, −3.3, −9.5 × g_N at 5, 12, 20, 30 kAU (1.5 Msun, canonical), driving the
   estimator to its floor (gamma 0.90) and failing G2. **RGT1.** A carrier must cancel or avoid
   this term; simply dropping it breaks the energy/reciprocity.
3. **Every local screen key on record is closed:** tide in C5 → ghost (GMA1); generalised
   QUMOND → cold-sheet instability (GQS1, KT40); auxiliary-field value → healthy but capped at
   ~17 AU (HSK1); SFA1's filter → no window on alt; JPK1 → no joint potential-kinetic symbol;
   SFR1's lift → no ghost but unbounded negative charge growth exp(k²ell²/2); nonlocal
   Deffayet-Woodard → law lost today, a0 drifts, Cassini fails (NLW1); mixed MG-MI → KiDS
   lensing RAR rejects eta=0.01 (MGMI1). ALT1: every one-variable switch alternates (3 switches
   or no screen). TVS1: no smooth two-variable polynomial in (log size, log T) at total degree
   1–6 (1-D size to 9, 1-D T to 12 is infeasible); Pal 4's notch is 0.43 dex, a smooth screen
   needs a feature <0.2 dex, which is theatre by the frozen criteria.
4. **The G2/G6 tension is structural.** Pal 4's interior tide is ≤7.9e-29 s^-2, below the wide
   binary's ~4e-26; any screen nonincreasing in T that boosts the binary leaves Pal 4 at least
   as unscreened, so it cannot read Pal 4 Newtonian. A single length cannot pass both either
   (binary 20 kAU vs Pal 4 r_h = 23 pc = 4,744 kAU). CERTIFIED in CLOSURE2026.lean.
5. **SEF2's static-exact floor exists.** The bare cross term q = 2u A·Dχ (u the clock's
   acceleration, χ the C5 field; P the spatial gradient) gives the static law exactly:
   Φ = (1 + F m F) phi_N / (1−u)², a constant G rescale. Kinetic symbol
   K_kin/k² = K0 + (1+K0) w F², K0 = kappa/(1−kappa), no ghost for 0<u<1. Joint window 660 of
   2,300 cells (kappa 1e-12–1e-5, lambda_s 1e-12–1.8e-4). SEF1's solver missed it.
6. **G0b's charge deficit.** The clock's own flow delivers 1–7 % (2–12 % seeded) of rule 6's
   charge; FORM6 records the joint as "CLOSED in the member sense: NOT CONSTRUCTIBLE in form
   B's action family". TFD3's retained fractions are 15–16 %. SWE1: the supply wall depends on
   the external field; at 0.02 a0 the isolated-halo supply objection is removed in all 12 cells,
   while it survives at the Milky Way's assigned field.

## Rules (hard)

- **Adopt nothing. Change no gate word.** Your output is information and candidate physics.
- **No fabricated numbers.** Every number you report must come from a script you ran on
  committed inputs, or from a committed file you cite by path.
- **No fetch, no download, no network** unless the brief explicitly says so (none do).
- **Footings separate.** Canonical and alt, never pooled.
- **No `sorry` in Lean.** If you write Lean, it must compile exit 0, zero proof-term `sorry`,
  axioms ⊆ {propext, Classical.choice, Quot.sound}, and a false twin must exit 1. If you cannot
  fully prove a statement, report it as unproven in the report; do not write a skeleton.
- **Write only in your own folder:** `deepseek_push/AGENTS_2026_12_09/<YOUR_LANE>/`. Do not
  modify any other repo file. Do not delete anything.
- The repo root is the working directory. Use `python3` with numpy/sympy/scipy (installed);
  Lean is at `fable_independent_2026/lean_2026` with cached Mathlib (`cd` there and
  `lake env lean <file>`), but Lean is optional.

## Deliverable

In your folder: `REPORT.md` (the physics, equations, numbers, verdict against named lines,
what is proven vs assumed), `numbers.json` (every numeric result with units and the script that
produced it), and any scripts. Finish with the JSON block from your output schema. Be honest:
a clean negative is worth more than a plausible positive. Name the exact gate row your result
would move and the exact line it must beat.

Key paths to read (start here):
- `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` — the 17 rows.
- `closure_2026_12_08/RGT1_form_bt_regrade/RESULT.md`, `RGT2_form_bg_regrade/RESULT.md` — the
  S' obstruction and the G2/G6 squeeze.
- `closure_2026_12_08/SEF2_static_exact_floor_tangent/RESULT.md` — the static-exact floor.
- `closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md` — the lift and its instability.
- `closure_2026_12_08/HSK1_field_value_screen_key/RESULT.md`, `GQS1_gqumond_screen_matter_stability/RESULT.md`,
  `GMA1_c5_shell_global_modes/RESULT.md`, `ALT1_screen_alternation_g2_g6/RESULT.md`.
- `deepseek_push/DR4_CLOSURE_2026_12_09/REVIEW_SINCE_DR4.md` and `CLOSURE_ROUTE.md` — the
  synthesis and the two theory rows.

## Kappa clues (the second target: derive kappa = 1/2, not fit it)

The law's kappa is the coefficient in a0 = kappa c sqrt(G rho_DE). It is FITTED today. The repo
contains a near-derivation and its audit; read both before proposing anything.

- `deepseek_push/GF2_closure_half/` (commit 5b173a046): claims kappa = 1/2 derived as the
  self-source closure coefficient. Chain: Phi = C ln r (committed static branch) + Poisson =>
  rho = C/(4 pi G r^2), gamma=2 forced; stationarity + barotropy => sigma^2 = C/2 = v_flat^2/2;
  kappa := sigma^2/v_flat^2 = 1/2. Uniqueness lemma among power laws. 15/15, MUTATE 13/15.
- `campaign_fresh_gravity/AUDIT_GF2_kappa_claim_2026-10-09.md`: **NOT A DERIVATION OF THE LAW'S
  KAPPA.** GF2's kappa is the SIS ratio sigma^2/v^2, a different quantity from the vacuum
  coefficient in a0 = kappa c sqrt(G rho_DE); it contains no c, no rho_DE, no a0. Changing the
  law's kappa to 0.4 leaves GF2's output at 1/2. The bridge through GF1's "kappa = 1/n => n=2"
  is a naming identification, not an equation. Cite GF2 only as "SIS dispersion ratio = 1/2",
  never as "kappa derived".
- `kappa_closure/README.md` (k01-k05): the present action class has a shift symmetry J -> J + C,
  so **no equation relates a0 to Lambda**; the needed coefficient for kappa=1/2 is 7.7 against
  the action's (2-K_B) in [1.75, 2]; the global-constraint (sequestering) route misses by 1e5;
  the one principle-shaped coefficient not excluded is a0 = c^2/(2 pi L_dS), kappa =
  sqrt(8 pi/3)/(2 pi) = 0.461, 8.5% from 1/2 and degenerate with the H0 tension; the four-form
  promotion gives kappa^2 = 2 beta^2/(Z + 2 b beta^2), so kappa=1/2 needs Z/beta^2 = 7.96, a
  ratio nothing fixes ("why 32 pi" becomes "why Z = 8 beta^2"); k05 asks whether 32 pi is special.
  k01's conclusion: a derivation needs a structure outside the present action: **a principle that
  fixes the absolute zero of the scalar's primitive AND reverses its sign relative to the
  gradient term.**
- `closure_2026_12_01/ELM1_elimination_to_kappa`: elimination leaves 25 values without premise A;
  kappa=1/2 survives only if premise A (the a0 sector's coupling is pi-even, i.e. Newton's
  constant) is added. Without it: 0.326, 0.418, 0.461, 0.564. So the question is one binary
  premise: is the coupling pi-even (Newton) or a field-equation coupling (pi-odd)?
- `closure_2026_12_03/KFP1_kappa_half_formula_chain/FORMULAS.md` and `KappaHalf.lean`; the
  32pi puzzle is `sonnet55_push/puzzle_32pi/`; the Z^2/HALI synthesis is
  `ai_slop/research/Z2_HALI_SYNTHESIS.md` (a0 = cH0/Z, Z = sqrt(32 pi/3); alpha^-1 = 4Z^2+3;
  these are the framework's number web, not yet a derivation).
- Memory: GF1+GF2 (2026-10-08) recorded "32 pi^2 = integer n=2; kappa=1/2 closure (5b173a046)".
  Check what GF1_germ_flip actually proves (`deepseek_push/GF1_germ_flip/`) before relying on it.

The target: a derivation of the LAW's kappa from a structure, not an identification. The audit's
independence test is the bar: change the law's kappa to 0.4; your derivation must fail or move.
