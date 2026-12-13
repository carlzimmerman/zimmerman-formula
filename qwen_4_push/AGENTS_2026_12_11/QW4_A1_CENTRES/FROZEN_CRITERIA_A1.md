# QW4_A1_CENTRES · FROZEN CRITERIA ADDENDUM A1 (committed alone, before any script, Lean file or build output exists in this folder)

Addendum to `FROZEN_CRITERIA.md` (commit `50ee7d60ea`). It freezes two things the base criteria left implicit: the
**well-normalised clock ratio** (base M1's generous saturation is not reachable in a potential well, so the physical
normalisation must be printed beside it and carries the verdict if it fails harder), and the **Lean statement list**
for the lane's algebraic no-gos. Nothing in the base criteria is relaxed; no threshold is moved. Information only:
adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## A1.1 M1' — the well-normalised clock ratio (frozen beside M1, and decisive if M1's generous form is not)

In a static spherical well N = 1 + Phi with Phi < 0, the clock factor is Q = 1/N = 1/(1 + Phi) (SRA1 `Q_static`,
exact), so the reachable value of the slot is

  (Q - 1)^2 = Phi^2/(1 + Phi)^2,   rho_clock = mu^2 Phi^2 / (2 K (1 + Phi)^2),

and NOT the saturation value (Q - 1)^2 = 1, which requires Q -> 0 i.e. N -> infinity and no well attains it. Frozen:

- Phi_N = - G Mb_tot/(r_kpc c^2) per point (Newtonian, from the same committed point data as M1); |Phi_N| < 1 checked.
- q_well = (R - 1) * rho_bar_b / (rho_clock_max * (Phi_N/(1+Phi_N))^2), same rho_bar_b and rho_clock_max as M1.
- mu_req,well = mu_198 * sqrt(q_well); printed per anchor set with its median and 16-84 range, both footings.
- **Verdict rule:** the clock class is REFUTED iff q_well > 1 (median) at **every** anchor set on **both** footings.
  If q_well <= 1 at any anchor, the clock class is NOT refuted by this test and the row becomes OPEN, printed as such.
  M1's generous q is printed beside M1' and can only make the class look better, never worse: both must be reported.

## A1.2 The Lean statement list (frozen; namespace `QW4A1`, import `BHS1.Variations`)

All eight statements are about the record's own objects where an object exists (`Lmu`, `Qf`, `Sg`, `det4` from
`BHS1.Variations`, commit pinned in SOURCES.md), and about real arithmetic otherwise. Each must carry a non-vacuity
witness. Statements are frozen verbatim in `QW4A1_STATEMENTS_FROZEN.txt` before any proof is written.

| id | statement (informal) |
|---|---|
| L1 | `clockSlot_nonneg`: 0 < K and 0 < -det4 G => 0 <= Lmu mu K G T |
| L2 | `clockSlot_saturation`: 0 < K, 0 < Sg G, 0 < Qf G T, Qf G T <= 1 => Lmu mu K G T <= Sg G * (mu^2/(2K)) |
| L3 | `clockSlot_well`: 0 < K, 0 < 1+Phi, Qf G T = 1/(1+Phi) => Lmu mu K G T = Sg G * (mu^2 * Phi^2 / (2K (1+Phi)^2)) |
| L4 | `wellFactor`: 1+Phi != 0 => (1/(1+Phi) - 1)^2 = Phi^2/(1+Phi)^2 |
| L5 | `mu_r_monotone`: 0 < mu => Monotone fun r => mu*r |
| L6 | `no_monotone_key`: r1 <= r2 => R2 < R1 => not exists f, Monotone f and f r1 = R1 and f r2 = R2 |
| L7 | `no_antitone_key`: r1 <= r2 => R1 < R2 => not exists f, Antitone f and f r1 = R1 and f r2 = R2 |
| L8 | `clockMass_le`: over a finite set of shells with 0 <= w_i and 0 <= rho_i <= rho_max, sum w_i rho_i <= rho_max sum w_i |

Meaning fixed at the freeze: L1-L3 are the clock-sector bound on the record's own density slot; L4 makes the
normalisation of A1.1 exact; L5+L6 are the algebraic core of the ordering no-go for a key that increases inward-outward
(L7 the same for a key that decreases); L8 is the step from a pointwise density bound to an enclosed-mass bound.
`L6`/`L7` are used only together with numbers from the record (the pair values are supplied by `a1_numbers.py`); the
Lean certifies the logic, the script supplies the measurement, and the report says which is which.

## A1.3 Build, twins, and the words

- Build from source into an empty folder OUTSIDE the repository, the record build folder off the search path, Mathlib
  and its dependencies only (the import closure of `BHS1.Variations` is `BHS1.Covariant` + `BHS1.Variations`, 2 record
  modules); `#print axioms` / the environment walk over every theorem under `QW4A1`; standard axioms only
  [propext, Classical.choice, Quot.sound]; zero sorry/admit; peak child RSS reported; the run ends with
  `QW4A1 BUILD OK` only if everything holds.
- Lean twins (each must FAIL to compile; each control, the twin with its mutation undone, must COMPILE):
  T1 the saturation bound under the false hypothesis `Qf <= 3`; T2 the no-key theorem with the arguments swapped
  (r1 = 1, r2 = 0) so the existence it denies is in fact consistent; T3 `wellFactor` with the denominator cubed.
- Python twins hold as in base M5 (T1 keyed-stiffness row caught by the settled list and by M4; T2 free-coefficient
  row caught by M4; T3 planted monotone/anti-monotone keys).
- The lane's word for the static class is **SCOPED NO-GO** only if base M3's three legs hold and A1.1's rule fires;
  otherwise the clock row is **OPEN (the named step)** and the static-class word may not be claimed.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
