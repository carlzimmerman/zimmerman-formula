# another_kappa_attempt

Lane `deepseek_push/another_kappa_attempt` (2026-12-16). Information only; adopts nothing;
changes no gate word; **kappa = 1/2, 5.41, L\* FITTED**; footings never pooled.

**Headline (as pre-registered): `CONDITIONAL-NEW-PRINCIPLE, OBSTRUCTION CERTIFIED, kappa = 1/2
still FITTED`.**

- FROZEN_CRITERIA.md (commit `4f0d5f963a`, alone) pre-registers ONE new class not on the closed
  list (horizon geometry, action zero-mode, channel count, formation/fold/capacity, GF one-integer):
  the **statistical-moment class P-G** — the vacuum acceleration field is an isotropic 3D Gaussian
  (max-entropy) whose mean magnitude is the de Sitter thermal acceleration a_T = k_B T_dS c/hbar,
  and whose rms a0 is the MOND scale. Exact landing: a0 = a_T sqrt(3 pi/8) = (1/2)c sqrt(G rho)
  exactly, i.e. kappa = 1/2 with no chosen constant. Only d = 3 spatial dimensions lands on 1/2
  among d-dimensional Gaussians (d=1 0.5774, d=2 0.5198, d=3 0.5, d=4 0.4901, ...).
- New obstruction G4: no rational count N has N sqrt(8 pi/3) = 1/2 (would make pi rational);
  more generally N = alpha pi^m with alpha algebraic forces m = -1/2, alpha = sqrt(6)/8, i.e.
  N = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi)). Every successful algebraic-factor derivation must
  carry a 1/sqrt(pi).
- Honest status: P-G is a named statistical principle, NOT derived from the v3s action. The lane
  does not claim kappa is derived. kappa = 1/2 stays FITTED.
- Script `kappa3_checks.py`: 15/15 checks PASS (exit 0); `KAPPA3_MUTATE=1`: 14/15, C6b fails as
  declared (exit 1). Lean: `AnotherKappa.lean` (12 theorems, zero sorry, axioms subset
  {propext, Classical.choice, Quot.sound}); installed as the lake library `AnotherKappa`.

Files:
- `FROZEN_CRITERIA.md` — charter (committed alone before any script, Lean file or number).
- `RESULT.md` — the note: answer first, exact tables, why new, status, falsifiers, Lean list.
- `kappa3_checks.py`, `kappa3_checks.out`, `kappa3_checks_MUTATE.out`, `kappa3_results.json`,
  `kappa3_results_MUTATE.json` — the checks and outputs (C1–C11).
- `AnotherKappa.lean` — canonical Lean certificate source.
- `build.sh` — reproduction (python normal + MUTATE, lake build, axioms, sorry check).
