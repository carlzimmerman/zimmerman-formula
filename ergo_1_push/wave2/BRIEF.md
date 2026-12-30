# ERGO1 wave 2 — shared brief

2026-12-30. Owner instruction: "do it right." This wave starts from the wave-1 boundary,
not from the claim that the truncation is the theory. Information only; adopts nothing; moves
no gate word. `kappa = 1/2`, `5.41`, and `L*` are FITTED. Canonical
(`a0 = 9.3603e-11`) and alternative (`a0 = 1.1312e-10`) footings are always computed and
reported separately, never pooled. Cold dark energy is a field component, never a particle.

## Where to work

- Repository: `<repo>`.
- Each child writes only in its assigned `ergo_1_push/wave2/<lane>/` folder.
- Everything outside that folder is read-only. Do not edit, delete, stage, or commit another
  lane's files. The parent commits the shared brief and the frozen empirical protocol before
  any empirical outcome is read.
- No credentials, no paid services, no external uploads. Network is allowed only where a
  lane's own frozen protocol names the public source and a local cache/manifest.

## The record to use (premises to verify, not scripture)

From `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md`:

```
D = g_c/a0,   g = a0 E(D),   g = g_N + g_c
E = 0                                  below D0
D = max(D0, E/(1+E)) + eps E           above threshold
D0 = 0.0741 H(z)/H0,  eps = 0.003
```

On the usual outer branch this gives

```
g_N = g^2/(a0 + g) - eps g .
```

For a general body the record states
`div[mu(g/a0) g] = -4 pi G rho_ordinary`, `mu(x) = x/(1+x) - eps`; a pointwise algebraic
minimiser is not automatically the static equation for a disc. The action is the preferred-frame
constraint push of FTC2, not a Lorentz-covariant local vector completion. `W` was chosen to
produce the law; `kappa`, the cold share, `D0`, `eps`, `K`, `q`, and `w_b` are inputs.

Required reading before deriving anything:

- `ergo_1_push/redteam_physics/RESULT.md` (R1-R10 and X1-X11)
- `ergo_1_push/NEXT_TARGETS.md`
- `closure_2026_12_28/HFA1_a_smooth_action_with_a_helper_field/`
- `hy_41_flash_push/waves/w1_d04/RESULT.md`
- `closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md`
- `closure_2026_12_26/WPW1_why_the_push_matches_the_weight/RESULT.md`
- `closure_2026_12_28/LCC23_an_exact_halo_around_a_mass/` (existing full-law Lean work)

## Doors already closed — do not re-open by re-labelling

- Mean-field door B is closed (`48f2e4d528`).
- The even clock does not cure HFA1's energy maximum or superluminal extraordinary cone; D04
  N1 makes preservation of `Q` and a subluminal cone incompatible inside that class.
- HFA1's smooth propagating vector is not a viable completion: energy maximum, superluminal
  cone, charge match inserted, and an extraordinarily suppressed derivative term.
- The surviving record structure is a non-propagating constraint push on a preferred foliation.
  Calling it Lorentz covariant is forbidden.
- Form B and the a0-line are published interpolation functions. A relative fit preference is
  not confirmation of the theory.
- The literal thin shell is an extra model; earlier exact static work found no surface layer.
- A failed check stays failed. No hidden rescue, re-fit, or footing pooling.

## Lane deliverables

Every lane writes:

1. `FROZEN.md` — question, exact premises, method, kill conditions, expected failure modes,
   written before any graded result.
2. `RESULT.md` — verdict first, exact scope, numbers with units, negative results, and what
   would change the verdict.
3. `results.json` — machine-readable checks and verdicts.
4. Reproduction script(s), captured output, and source hashes where applicable.
5. For Lean: a build script that compiles from source, captures every theorem's axioms,
   rejects forbidden tokens, and requires deliberately false twins to fail in their own source
   blocks. Standard axioms only: `propext`, `Classical.choice`, `Quot.sound`.

Termination line for every result file:
`Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.`

## Wave-2 lanes

### W2-A `static_reduction` — R3/R8 and the footing identity

Derive the full static spherical reduction with `D0` and `eps`, including the threshold branch
and the exact conditions under which the familiar outer-branch law holds. State precisely where
a calm static solution exists and where the algebraic rotation-curve prescription is invalid.
Separate the spherical one-body reduction from the non-spherical AQUAL PDE; do not claim a
pointwise free energy for discs. Prove the algebraic identities and branch conditions in Lean.
Also prove the explicit footing identity
`a0_canonical = sqrt(Omega_Lambda) * c * H0 / Z` under the flat-Friedmann premise, while the
alternative footing uses `rho_crit`; keep the two footings separate.

Kill conditions: if the full `max(D0, .)` relation cannot be reduced to the claimed branch
conditions, or if the spherical law is presented as the disc equation, the lane fails. A
negative reduction theorem ("P1 is not the full static sector") is a valid result.

### W2-B `covariant_gate` — R1/R7 and the match obstruction

Turn the existing HFA1/D04/NCC1 results into a precise, machine-checked dichotomy for the
recorded class. At minimum certify: the extraordinary cone identity
`c^2 = Q/(s Q')` for a constitutive law, the weak-field consequence of `Equal`, the fact that
HFA1's `Qlaw` gives `c^2 = 1 + s/a0`, and the energy curvature sign on the law branch. State
exactly which hypotheses are needed and which field contents escape the no-go. Separately
analyze the match `charge/mass = 1`: show whether it follows or remains an input. Do not claim
a universal no-go beyond the recorded class. A scoped no-go plus a precise list of escape
hypotheses is success; a fake covariant completion is failure.

Kill conditions: any claimed completion must supply an action, a stable energy minimum, a
subluminal cone, and the match without inserting it. If it cannot, report the obstruction.

### W2-C `empirical_fullrecord` — R9a, protocol first

Design, but do not yet run, a full-record SPARC test. The protocol must:

- use the full `D0`/`eps` static relation from W2-A, with a clearly stated calm-region
  validity rule; do not silently apply the outer-branch law below threshold;
- keep the wave-1 sample as a comparability row, and pre-register a baseline 153-galaxy
  sample (`Q != 3`, `Inc >= 30`) with the parser checks from the SPARC skill;
- include distance and inclination nuisance parameters with catalogue errors, stellar
  mass-to-light nuisance treatment, gas treatment, and an error floor or correlated-noise
  model chosen before outcomes;
- compare against the `eps=0` truncation and a standard MOND baseline on identical rows,
  with a simple LCDM/NFW or acceleration-baseline comparison if computationally feasible;
- report absolute chi-square/dof and residual structure, not only Delta chi-square;
- include mutation/known-answer tests, an independent optimizer, and a second parser;
- preserve both footings separately and state that a relative preference is not confirmation.

Write `FROZEN.md` and the analysis code, run only syntax/known-answer tests that do not read
the graded outcomes, then STOP. The parent will commit the protocol before the fit is run.

Kill conditions: a protocol that applies the calm law outside its validity region, tunes on the
test outcomes, omits absolute-fit diagnostics, or pools footings is not allowed to run.
