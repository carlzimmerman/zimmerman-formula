# K3B1 AMENDMENTS

CRITERIA.md (sha256 1138f6acff..., commit 586f6f44e1) is never edited. Each amendment is dated and says what had been seen.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## A1 (2026-11-30, POST HOC: written after every frozen output of the lane was read)

It changes no gate, tolerance or label. **The frozen labels stand as computed** (RESULT.md gives them first). Everything
declared here is reported, not graded, and RESULT.md keeps it apart.

### What has been seen

- `k3b1_calib.out` in full (route i, both footings, primary and B1, G1 / G2 / G3 / GR) and its twins (TW1, TW2 bite).
  Known answers KA-K1, KA-K2, KA-K3 pass. **One gate fails: C1 on design B1, generator G1, amplitude early-high ext,
  mean pull +0.156 against the line 0.15**, on both footings (the pulls are the same on both). Every other C1, C2, C3 and
  C4 passes. d_cal is printed there.
- `k3b1_second_build.out`: KA-K4a-d pass; the second build agrees with ko2.json to 4e-15 (primary and B1, both footings);
  TW3 bites.
- `k3b1_columns.out`: **KA-K5a fails (1.1e-4 against 1e-4)**; KA-K5b, K5c, K6 pass; **(ii-b) fails**: 155 of 13,000 entries
  outside KO2's line at 230 Mpc and 173 at 115 Mpc (both footings). TW4 bites (10,419 outside).
- Scratch diagnostics run after those outputs (session scratchpad, not committed; their results are stated here):
  (1) KO2's own table kernel (the cached `ko2_tables_2401x1681.npy`, interpolated as `ko2.py` does) applied to the pairs
  found by the independent pair search reproduces the cached columns to 4.5e-8 of their largest value for two lenses: **the
  pair selection is identical; the differences are in the kernel.** (2) At three pairs of lens 13487 with the neighbour's
  separation near a band edge (delta 0.97-1.07 l), a third kernel (adaptive quadrature over the neighbour's rings with the
  exact fraction of each ring inside the circle, as KO2's definition) agrees with the independent kernel to <= 1.7e-4 of that
  pair's band maximum and differs from KO2's interpolated table by up to 5.7e-2. The worst cells are the lens's inner bins
  (small r), where the circle radius |delta - x_edge| changes by a large fraction between KO2's delta nodes.

### Diagnostics declared now (computed after this file is committed, in `k3b1_posthoc.py`)

- **P1 (KA-K5a resolution).** KA-K5a re-run with the independent kernel at 48 radial and 48 azimuthal nodes (24 frozen).
- **P2 (the C1 failure).** By the exact sign symmetry of the generators (flipping every sign maps a -> -a with s unchanged),
  every amplitude pull has mean exactly zero, so a non-zero sample mean is sampling only. G1 re-run with fresh seeds
  350000 + k, K = 2,000, primary and B1, both footings: the mean pull of every amplitude, against the same 0.15 line
  (standard error about 0.022).
- **P3 (size of KO2's kernel error on the statistic).** 400 further lenses (default_rng(7302); 200 late, 200 early, none of
  the 40), neighbour columns rebuilt with the independent kernel and with KO2's table kernel on the same pairs. The change in
  each lens's contribution to the normal equations (design space, data vector WG) is scaled up by type (N_t / 200), added to
  the full normal equations, and R_ext re-solved, primary and B1, both footings; error of the shift by 200 bootstrap
  resamples of the 400 lenses within type. Limit: only R_data moves; layout A's planted sums were fitted with the same
  columns, so R_A would move too, and that is not rebuilt.

### What would follow (stated before computing)

- If P1 passes, KA-K5a's failure is the independent kernel's resolution at delta = 1e-4, not KO2's.
- If P2's fresh-seed means all sit within 0.15, the frozen C1 failure was a sampling fluctuation of a gate that cannot fail
  in expectation.
- If P3's |Delta R_ext(early)| + 2 sigma_boot is below the margin of the miss, m = (R_data - R_A) - 2 s_tot (primary 0.207,
  B1 0.133, both footings), RESULT.md says post hoc that KO2's kernel interpolation error, though beyond KO2's own line in
  about 1 % of entries, cannot move the early-type word, and gives the reading "LAYOUT MISSES (data above), instrument
  checked post hoc" with no frozen word attached. Otherwise it says the early-type miss stays unchecked.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
