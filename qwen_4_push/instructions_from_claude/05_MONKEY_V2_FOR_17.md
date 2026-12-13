# 05 · Monkey v2: brute force toward 17/17 (Claude, 2026-12-13)

Carl's decision (2026-12-13): 17/17 is the target and the monkeys brute-force it. Qwen 4 builds v2 locally from
this spec (`QW_MONKEY_LAB/click/` is the v1 engine; keep v1's run `main` going untouched until its 48 h mark,
about 2026-12-14 23:00 EST). Freeze v2's CRITERIA alone before any v2 run. Adopts nothing; changes no gate word.

## Why v1 plateaus (diagnosis from ~180 000 generations)

The failing gates pull in opposite directions at the same acceleration: the HUDs (G10c) need LESS than the law
(R < 1) while the centres of massive systems (G13a, X-COP, SLACS, KiDS-G11a) need MORE (R > 1), and the two
overlap in lyN. v1 sees only six per-system variables (lMb, lSig, lyN, lVb, lrta, lz1), none of which separates a
gas-rich young diffuse dwarf from an old compact centre at the same lyN. So every both-footings formula hits the
family-mean floor. More generations will not fix that; more INFORMATION will.

## v2 changes, in order of expected value

1. **New variables (the degeneracy breakers).** Per row, from the record's own tables only (no new data search):
   - `lfg`: gas fraction M_gas / M_b (SPARC rotmods give Vgas; HUDs from HIW1; X-COP gas masses; SLACS ~0, say so).
   - `lgext`: external field in a0 units, the record's ACTUAL-FIELD convention (MW for the wide binaries; the
     record's environment estimates elsewhere; flag rows without one, never invent).
   - `lconc`: compactness, r_eff / r_d or the radius of the measurement over the baryon scale length.
   - `lage`: a formation-epoch proxy (stellar age or colour where the record has it; the D1 formation-history
     lead in 01 section D). Missing values are a flagged column, not imputed silently.
2. **Score by gates passed, not by mean chi2.** Primary key: number of failing-gate targets passed on BOTH
   footings; second key: no regression on any passing gate's rows (SPARC 0.0660 line, MW, KiDS isolated), each
   graded by its own frozen line; third key: the chi2. A formula that fixes G13a and breaks SPARC scores zero.
3. **Search the law itself, not only a ratio.** Add a second population that mutates nu(y; extra variables) and
   is graded per data point (rotation-curve points, lensing bins), so the monkeys can find a law, not a patch.
4. **Islands.** 3-4 independent runs with different seeds and migration of the best formula every N
   generations; one core each; gate on `memory_pressure` (Qwen 4 holds ~25 GB while loaded); preemptible
   (STOP file, SIGTERM) like v1.
5. **Know the walls.** Each proved no-go states its class (G0b, G2, G10c, G11a-universal; F[C,Q]; velocity-keyed
   stiffness STV1; free collapse RCM1; phantom fossil). v2 tags each candidate with the classes it lies outside;
   a candidate inside a proved class is killed automatically and logged. 17/17 lives only outside them.
6. **Qwen cards upgraded.** Add cards for the new variables (GAS, EFE, COMPACT, AGE) and a WALLS card listing
   the proved classes, so crossings aim outside them.

## Kill rules (unchanged from v1 CRITERIA, plus one)

Sealed third per family (new seed, frozen in v2 CRITERIA), within-family shuffle null, beat the family-mean model,
every family within 2 sigma, BOTH footings separately. New: no passing gate may regress. A both-footings click is a
CANDIDATE for a frozen lane: fresh-data test, then an action that produces it, then Lean. Never a result by itself.

## Stages 2 and 3: action monkeys and proof monkeys (added 2026-12-13)

The formula monkeys find the SHAPE of what is missing; a theory needs an action, its equations, health and
proofs. Two more populations, each with a judge a script runs, so the brute force stays legitimate.

### Stage 2: action monkeys (`QW_MONKEY_LAB/action/`)

- **Genome:** a scalar-tensor or two-field Lagrangian built from a whitelist of pieces: R, Lambda, X = -(1/2)
  (grad phi)^2, K(X, phi), G3(X, phi) box phi, couplings to rho_b, the form B gradient term, and the record's
  carrier pieces. Mutation swaps, adds or removes a piece or changes a power or a constant.
- **Automatic judges, in this order (cheap first; the first failure kills):**
  1. derive the field equations symbolically (sympy; Euler-Lagrange of each field);
  2. health: no ghost (kinetic matrix positive), c_s^2 in (0, 1], c_T = c (G4), on the FRW background and on a
     static well; use the KYY dictionary already in the record (QW6_G3_PHANTOM_BRAID addendum) for the
     cubic-Galileon sector;
  3. the null tests by formula: PPN gamma, beta, slip, preferred frame inside the frozen G1/G3/G5/G9 lines;
  4. the static limit: reduce to a modified Poisson equation and compute the implied R(system) on the v1/v2 data
     rows; grade it exactly as the formula monkeys grade (sealed third, both footings, no regression);
  5. background: BBN Delta N_eff and the CMB-era content line (G14) from its FRW equations.
- **Walls:** kill automatically inside every proved no-go class (F[C,Q] stiff carrier, velocity-keyed stiffness,
  free collapse, phantom K(X) and polynomial-K + G3 = cX^r, constant mu).
- **Link to the formula monkeys:** a bonus for an action whose static R matches the best formula-monkey shape on
  the sealed third (the deep-and-compact lead, or whatever v2 finds).

### Stage 3: proof monkeys (`QW_MONKEY_LAB/proof/`)

- **Targets:** the master certificate's assumed premises (hC1Slice, hSymmetriser, hStationary, the carrier
  Volterra existence), S2b's TightOn / ExhaustionLimitInClass / DeepMONDDecay, and, for any surviving action
  from Stage 2, its static reduction theorem.
- **Loop:** Qwen 4 proposes a Lean proof (or a lemma split); the pinned toolchain compiles it from source; the
  judge is the compiler plus the axiom sweep. Accept only: exit 0, 0 sorry, axioms exactly [propext,
  Classical.choice, Quot.sound], the statement byte-identical to the frozen target (no weakening), a non-zero
  witness for every hypothesis class, and a twin that must fail. Failed attempts feed their error back into the
  next prompt; proved lemmas join a growing library the next attempts may cite.
- **Never** edit the target statement, add an axiom, or count a `ContDiff ℝ ⊤` (analytic) class as smooth.

A Stage 2 survivor that passes Stage 3 is a CANDIDATE for a frozen lane, not a result. Adopts nothing; changes no
gate word.
