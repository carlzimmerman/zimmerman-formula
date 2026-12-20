# CUT1 — addendum A2 (committed alone, before the graded run)

Append-only. It fixes implementation details that the charter left open and discloses the pre-run smoke tests. It
changes no check threshold, grid value or verdict word. Frozen v3s κ = 1/2 FITTED; footings never pooled.

## Implementation (fixed now)

1. **Loading, unedited.**
   - CHER1's committed `cher1_cherenkov.py` is executed whole, without calling its `main()`.
   - LVUV1's committed `lvuv1_uv.py` is executed up to `def point(task):`. Its outputs are never opened for writing.
   - Two names are **rebound, not edited**:
     - CHER1's `null_vectors` becomes `null_vectors_scaled` (item 2);
     - CHER1's mode solve becomes LVUV1's `modes_uv`, through CUT1's own `solve`. `solve` keeps CHER1's root
       filtering, de-duplication (1e-12) and strength normalisation S = 0.8·(1 − 0.8)²·R/R_ref, unedited.
2. **Null vectors under a congruence.**
   - The pencil's entries span more than 600 orders, so CHER1's relative threshold (1e-15·σ_max) admits spurious vectors
     at large k. The smoke tests found 5 "null" vectors where there are 2, although CHER1's sums were unchanged.
   - CUT1 instead scales row and column i by sᵢ = (maxⱼ |M0ᵢⱼ| + |rM1ᵢⱼ| + |r²M2ᵢⱼ|)^(−1/2), takes the SVD of the scaled
     matrix with threshold 1e-200·σ_max, and maps back with v = D v′.
   - Scaling by the pencil's terms, not by A itself, is needed because A cancels at the root. LVUV1's A-based scale with
     a 1e-600 floor left the tensor rows' 1e-653 residual looking non-null, so the finder returned no null vector.
   - Checked in smoke tests:
     - reference strengths R_ref equal CHER1's to every printed digit at kL★ = 1e6, 3.75e24 and 3.75e27;
     - the strength of the P mode at kL★ = 1e24 equals CHER1's `S_point` value, 1.30871558516487e-18 at cos θ = 0.5.
3. **Control K0** (added, information-grade check). Without the UV block, the angle-averaged saturated strength must
   return CHER1's S∞ = (8/3)(a₀L★/c²)² to relative 1e-6 on both footings. If K0 fails, no K-word is quoted.
4. **Particle speed.** The particle is a proton (m_p = 938.272 MeV), v_p = 1 − 1/(2γ²).
   - Emission at a computed point uses each p's own v_p.
   - Bisection of emission edges uses v_p(1e19 eV), the slower particle. The two values of v_p differ by 4e-21, far
     below the edge tolerance.
5. **Bisection in k.** Every interval where the number of emitted modes changes between adjacent grid points is
   bisected to relative 1e-3 in k. Strengths are computed at both final bracket points, and those points join the
   integration. Two changes hidden inside one interval would show as one edge; the edge list is printed.
6. **Rule 7, applied strictly.** CUT1 never extrapolates.
   - If emission is still on at the last grid point below p, and that point is not p itself, the loss is **UNRESOLVED**.
   - When p falls inside the k grid, k = p is added as a point, and the integral stops there (the charter's "up to k = p").
7. **The upper end of the Λ grid** is LVUV1's exact value π M_pl,red √(1e-23) = 2.419e16 eV (the charter's "2.4e16").
8. **Edge bisection in Λ.** After the grid, the highest surviving grid Λ and the next grid Λ are bisected in log Λ until
   they differ by at most 0.1 dex. Each step runs all 24 combinations (footing × η × cos θ).
9. **Mutations.**
   - **M1** = LVUV1's own `--mutate M2` operator set (P-sector z = 3 terms dropped), loaded through LVUV1's flag.
   - **M2** subtracts twice the lapse operator's quadratic matrix, which flips its sign.
   - M1 and M2 run on a reduced grid: η = 1.25, cos θ = ½, both footings, all 9 Λ.
   - **M3** reuses the normal run's solves with S × 1e6, then re-bisects the Λ edge with new solves.
   - Exit code: 1 when the mutation bites (its registered check fails), 0 when it does not.
10. **Information only, not graded.** A 41-point dense integral over the emission band at Λ = 1 eV (η = 1.25,
    cos θ = ½, both footings) is printed beside the graded trapezoid, to show the trapezoid's error.

## Smoke tests before the graded run (disclosed; none is a graded number)

All at canonical footing, η = 1.25, cos θ = ½, y = 1e8, Λ = 1 keV.

- **Mode speeds.**
  - At k ≪ Λ: the CONE1 speeds (P modes v² = 0.8, tensors 1), plus LVUV1's heavy lapse mode, which is fast
    (v = 3.2e4 at k = 1e-3 Λ).
  - The heavy mode falls below c at k = 0.178 Λ. It has v = 0.045 at k = Λ, rises again as k², and crosses c at
    k = 5.08 Λ.
  - The P modes cross c at k = 0.707 Λ. Tensors are superluminal from k ≈ 0.18 Λ.
  - Nothing is emitted from 5.09 Λ up to 1e6 Λ. All points were healthy.
- **Strengths.**
  - P modes: 1.31e-18, as CHER1.
  - Heavy mode across its slow band: 5e-4 (k = Λ), 1.06 (2 Λ), 29 (3 Λ), 293 (4 Λ), 1.75e3 (5 Λ), 1.99e3 (5.08 Λ). It is
    smooth and finite at the edge.
  - The heavy mode couples to matter about 1e21 times more strongly than the P modes. It is the lapse, which couples to
    T⁰⁰, made dynamical by the lapse operator, with a small norm.
- **Loss at Λ = 1 keV.** D = 2.1e20 m (1e19 eV) and 2.1e19 m (1e20 eV). Both fall short of 10 kpc = 3.1e20 m. So any
  surviving range must lie at low Λ.
- **Mutation code paths.**
  - M1: the P mode stays at v = 0.894 at k = 100 Λ.
  - M2: the heavy mode changes (v = 4.3e-12 at k = Λ), but no unstable root shows at k = Λ or 100 Λ. Whether M2 bites
    is left to the registered grid and is reported as found.
- **Cost.** One combination took 288 s, including 33 bisection solves.
