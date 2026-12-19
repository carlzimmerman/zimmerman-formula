# CHER1 — FROZEN CRITERIA (written before any script or number)

**Question.** CONE1 (`closure_2026_12_19/CONE1_subluminal_khronon_window`) found a healthy, causal, subluminal window
for the record's A33-covariant Khronon + P realisation: η ≥ γ_L(1 + ~1e-18), β > ~1e-18, candidate η = 1.25 γ_L
(scalar and vector front speed² 0.8). Modes slower than light that couple to matter let ultra-high-energy cosmic rays
lose energy by gravitational Cherenkov radiation. **Does that close the window, narrow it to near-luminal, or leave it
wide?** Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED. Footings computed separately, never
pooled.

## Record and literature checked before freezing

- CONE1 charter, addendum, script, result; C5_health (`covariant_push_2026_10_22/C5_health`).
- `fable_independent_2026/L33_SCALAR_CONE.md` E2–E4: superluminal modes have no emission channel; the record's worst-case
  subluminal estimate, after Milgrom, is D_loss = q c²/a₀ (cosmic-ray energy cancels), with the cutoff where the cone
  crosses c, giving D_loss = 2(c²/a₀)/s_crit = 1.067e22 m (35× a 10 kpc path; fails a 100 Mpc path by 289×). L33 names
  the missing input: the mode–matter vertex normalisation.
- `fable_independent_2026/L54_REPAIR_CONSTRAINTS.md` D7: the same model caps a cone-shortening parameter at ~1.6e-6.
- To be read in full before any number (identifiers checked on reading): Moore & Nelson 2001 (hep-ph/0106220, graviton
  Cherenkov bound); Elliott, Moore & Stoica 2005 (hep-ph/0505211, aether modes); Milgrom 2011 (arXiv:1102.1818, MOND
  nonlinearity and Cherenkov). If any cannot be read, the check that uses it reports NOT EVALUABLE rather than a value
  from memory.

## Checks (fixed now)

Units c = 1, K = 1, L★ = 24 pc, CONE1's candidate and its window edges. Cosmic-ray primaries: protons at 1e19 and
1e20 eV. Paths: 10 kpc (Galactic) and 100 Mpc (extragalactic). Survival criterion: D_loss ≥ path.

- **C1 (reproduction).** (a) L33 E4's control D_loss = 2(c²/a₀)/s_crit = 1.067e22 m from its stated inputs, to rel 1e-3.
  (b) The linear (Moore–Nelson / Elliott–Moore–Stoica) emission rate for a mode of speed v and coupling strength
  α (relative to the graviton's), reproducing one published bound from those papers to a factor 2.
- **C2 (vertex normalisation; L33's missing input).** From CONE1's quadratic matrix plus a point-matter source coupled
  to the physical metric only (T^{μν} into the lapse, shift and h_ij), compute for each of the 5 modes the residue of
  the matter–matter propagator at its pole, relative to a tensor mode, as k → ∞ (extrapolated from kL★ = 1e5 … 1e12) on
  Minkowski and on the Galactic background (u₀ from the record's external-field range x_e = 1.15–2.6). PASS iff the two
  tensor residues equal GR's to rel 1e-9 and every residue is finite.
- **C3 (linear estimate).** For each subluminal mode with residue α_i and speed v_i, the C1(b) rate gives D_loss for each
  primary and path, at the candidate and as a function of η/γ_L. Reported, not the verdict's governing number unless
  C4's premise fails.
- **C4 (nonlinear estimate).** Test Milgrom's premise in this action: within the radius where a cosmic ray's own field
  exceeds a₀, is emission at wavenumber k suppressed (field Newtonian, P response screened)? Compute the suppression
  from the static block (which CONE1 C6 showed is the frozen theory's). If the premise holds, D_loss from Milgrom's
  relation with this action's cutoff and the C2 residues; if it fails, say so and C3 governs.
- **C5 (allowed range).** From the governing estimate, the range of η/γ_L with D_loss ≥ path for every primary and path,
  each footing separately.
- **C6 (window).** Intersect C5 with CONE1's window (η ≥ γ_L(1 + ~1e-18)). Report non-empty or empty, whether the CONE1
  candidate (1.25) survives, and (information) whether η ≥ (32/27) γ_L (all group velocities ≤ c) survives.

## Verdict words

- **CHER1-WIDE-WINDOW-SURVIVES**: the candidate η = 1.25 γ_L survives every primary and path under the governing estimate.
- **CHER1-NEAR-LUMINAL-ONLY**: the window survives only as η/γ_L − 1 ≤ some bound below 0.25; the bound is stated.
- **CHER1-CLOSED**: the governing estimate excludes every η in CONE1's window (only exactly luminal or superluminal remain).
- **CHER1-NOT-EVALUABLE**: C1 fails, a required paper cannot be read, or the C2 residues cannot be determined.

## Mutations (registered now; each must fail the stated check or move the stated number)

- M1: residues forced to 0 — C3 and C4 must give D_loss = ∞ (no emission); the verdict cannot be CLOSED.
- M2: mode speeds forced to 1 — no emission channel; same requirement as M1.
- M3: residues × 1e6 — the C5 upper bound on η/γ_L − 1 must fall by at least 1e3.

## Certificates

Script `cher1_cherenkov.py` (normal and `--mutate M1|M2|M3`), outputs per run. A Lean 4 file certifies the inequality
step from the rate formula to the allowed range (monotonicity of D_loss in 1 − v²), with a negated twin that must fail.
A positive verdict is "the EFT window survives this bound"; it is not a UV completion.
