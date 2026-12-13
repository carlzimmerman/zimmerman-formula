# QW6_CLUSTER_FILAMENT_WHIM · DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_CLUSTER_FILAMENT_WHIM`, wave 2026-12-12. Frozen criteria `b87d93ebbd`.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

- **D1 — the frozen isotropic-average sentence was wrong, and the measurement says so.**
  FROZEN_CRITERIA §1 (control A2) asserted that the isotropic orientation average of the prolate boost equals 1
  to 1e-3, "the mass-preserving map's exact consequence". It is not a consequence: the map preserves the total
  3D mass (measured: projected total mass recovered to **0.46%**, C3b), not the surface density at fixed R.
  Measured: **1.274 (Sigma) / 1.159 (DeltaSigma)** at q = 1.43 and **1.427 / 1.231** at q = 1.667. The frozen
  check is kept in the capture and marked EXPECTED TO FAIL; the honest values are reported. The word does not
  rest on it: the escape's own orientation (mu = 1) gives 1.016 / 1.131, and the isotropic average is not an
  escape (it is the orientation-averaged triaxial bias, which cancels between measurement and prediction because
  both amplitudes are inferred in the same spherical template).

- **D2 — two readings of the projected boost, one frozen, one reported.**
  FROZEN_CRITERIA §1 defines B(R) = Sigma(R;q,mu)/Sigma(R;q=1) (the Sigma-point reading) as primary. The graded
  amplitude is a shear amplitude, so the aperture reading B_dSig = DeltaSigma_ell/DeltaSigma_sph is computed and
  reported beside it. Both fail the row at mu = 1: 1.0163 and 1.1311 against B_req 1.2472-1.2727. The word uses
  the frozen Sigma reading; the DeltaSigma reading would narrow the shortfall from 1.252x to 1.10x but not
  remove it. If the two readings had disagreed on pass/fail, the REPORT would say so; they do not.

- **D3 — escape (b) changes the counted-once budget, by design.**
  The record's `C_rec` is `X * M_b,census(r_ta)`. Escape (b) sets `M_cold(r_ta) = X * M_b,true(r_ta)` with
  `M_b,true = M_census/(1-f_miss)`. That is a departure from the record's budget and is the point of the
  "open-budget" escape: the 14% missing baryons are counted against the cosmic fraction instead of the census.
  The escape is graded anyway, and it fails on the row, so the departure buys nothing.

- **D4 — escape (c) is graded at the most favourable admissible stiffness, not at its own anchor.**
  The frozen construction fixes lambda once by `mu_eff(rho at 0.9 r_ta) = 0.8/Mpc`. That anchor is **not
  reachable**: positivity of the held state requires `mu_eff^2 < 4 pi G rho/|Phi-Phi_ta|`, which caps mu_eff at
  **0.087/Mpc** over the 24 clusters (max |Phi-Phi_ta| = 1.422e6 (km/s)^2). The lane therefore grades the held
  state at lambda = 0.90 of the positivity bound (lambda = 6.327625e-7), which is the *most favourable*
  admissible N1 state — the one that should help the row most. It does not (M3 +11.75 / +11.05), so the
  stronger statement holds a fortiori.

- **D5 — the base is reproduced, the 144-run scan is not re-run.**
  C1 reproduces ZN4/QW5's base cells to 1e-6 and X-COP to 1e-4, and the alpha = 0 endpoint is the control the
  brief names. QW5_CLUSTER_U_DYN's alpha = 1 (U) endpoint is cited from its own capture, not re-run here. No
  claim is made about the 144-run A5 scan in this lane.

- **D6 — the M-key boost is applied at the band median over the twelve chain clusters.**
  The G-OUT-M3 tercile is the most massive third of the KiDS sample; the boost varies from cluster to cluster
  ([0.963, 1.212] at q = 1.667, mu = 1), and the band median over all twelve is the frozen statistic. The
  tercile-specific median is not computed; the full range is stored in `qw6_geom.json` per cluster and brackets
  the median. The shortfall is 25%, far larger than the cluster-to-cluster spread's effect on the median.

- **D7 — the filament's own mass along the line of sight is not modelled.**
  No filament normalization exists in the record. The physical statement used instead is exact and does not
  need one: a line-of-sight filament is a mass sheet, and a mass sheet produces convergence without tangential
  shear, so it cannot raise a shear amplitude. The escape is therefore confined to the cluster's own elongation.

- **D8 — the escape (b) sensitivity at f_miss = 0.50 is a diagnostic, not an escape.**
  Three and a half times the record's census is outside any physically admissible budget; it is run to show the
  channel is closed (0.019 Z of movement for a 232% budget increase) and to establish that f_miss^req does not
  exist in [0, 0.50]. It is not used to claim a physical escape.

- **D9 — no Lean layer.**
  The lane is numeric/algebraic. The two exact statements (the mass-preserving map, the positivity bound) are
  computed numerically on the chain's own grids and stated as inequalities; the obstruction background is FDP1
  A1's Lean-proved theorems (`shellwise_bound`, `factor_le_one`), quoted, not re-proved.

- **D10 — the pre-registered guess (§7) scored 2/3.**
  Guessed: (a) fails by geometry with B ~ q^{1/3}; (b) probably passes the row and breaks a key (PARTIAL);
  (c) makes the row worse. Correct: (a) and (c). Miss: (b) — the row does not move at all (0.003 Z at the
  record's 14%), because the record's profile parks the fair share in a near-step tail (gamma median -38.5) and
  the missing-baryon shell sits mostly outside the graded band; and the q-scaling at mu = 1 is q^0.026, flatter
  than the guessed q^{1/3}. The REPORT records the miss; the guess is used in no word.

- **D11 — one own-file reset.**
  The lane's own derived capture `qw6_chain.json` from a failed wrapper build (a SyntaxError in the injected
  text) was removed before the successful run. No record file was deleted or rewritten by this lane at any
  point; every record path was opened read-only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
