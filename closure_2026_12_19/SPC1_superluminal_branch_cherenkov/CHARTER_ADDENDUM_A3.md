# SPC1 — Charter addendum A3 (one exception path, committed before the second graded rerun)

The graded run of `spc1_branch.py` at 0f890b13b9 **crashed** in the S6 scan at η/γ_L = 0.8. Inside CHER1's `strength`,
`mp.svd_c` raised "no convergence to an eigenvalue after 360 iterations" in the rebound null-vector routine. The exception
was not caught, so no JSON was written.

Before the crash the run had printed the following, which this lane has therefore seen:
- control C0 (PASS, 2.0e-8);
- the candidate grid line: S1 PASS, S2 FAIL, S3 PASS through the loss route, D ≈ 2.4e77 m at 1e20 eV, nothing UNRESOLVED,
  0 unhealthy points;
- the scan lines for η/γ_L = 1 − 1e-12, 1 − 1e-6, 1 − 1e-3, 0.99 and 0.9: each S1 PASS, S2 FAIL, S3 PASS.

The mutation runs on the same script printed:
- M1 bites (S3 fails);
- M2 bites (S1 fails);
- M3 bites (S5 fails: O1 and O4).

An information-only script written after these lines, `spc1_front_info.py`, found the following:
- At y = 1e8 the phase speeds at kL★ = 1e5 and 1e6 are still dominated by field-induced terms: the relative deviation from
  CONE1's closed form is 2e6 and 2e4. From kL★ ≥ 1e18 they match the closed form to < 1e-15, at every η, footing,
  background and angle tried.
- The tensors in the field are faster than light by ~1e-20 (∝ 1/k²).

It is not graded and is reported in the result as information.

## Repair (frozen now)

If CHER1's `strength` (or `ref_R`) raises at the working precision of a point, the strength of that mode is computed at
dps 300 and at dps 800, each with its own re-solve and nearest root:
- agreement to relative 1e-6: the dps-300 value is used, status "validated (120 raised)";
- otherwise, or if either raises: status UNRESOLVED (S = 0 is not assumed; UNRESOLVED blocks the loss route, A1 sec. 5).

The dps-300 validation step of A2 already catches its own exceptions ("unvalidated"); that is unchanged.

## Reruns

Per A1 sec. 6 the graded run is repeated whole, PFT1 outputs included, which are deleted first. Mutations M1, M2 and M3
are also rerun on the repaired script; their earlier outputs are overwritten. Nothing else changes. S2 is graded exactly as
frozen in A1 sec. 5, from kL★ = 1e5 and 1e6, whatever the information script shows.

Frozen v3s κ = 1/2 FITTED; footings never pooled; no gate word moves.
