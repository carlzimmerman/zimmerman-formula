# QW7D_G16_SHAPE · DEPARTURES (D1..D12)

Written after `FROZEN_CRITERIA.md` (commit `c1865ea1a7`, committed alone first) and before the result commit.
Each departure names what was frozen differently from a literal reading of the brief and why, or what a frozen
line did when it ran. None changes a threshold after a number was seen; the two control misses are reported as
they fell and nothing is upgraded on them.

- **D1 — `q_rho` is the density axis ratio, not a force ratio.** Inherited verbatim from QW6's frozen proxy
  (`rho_c(0,R_sun)/rho_c(R_sun,0)` at the first unmasked cells) so the two lanes' numbers are comparable. The
  force-based ratios QW6 printed as diagnostics are not computed here; the lane's question is the shape, and the
  proxy's own grid sensitivity is itself a finding (D4).
- **D2 — C3's comparator missed by 0.05 pp.** C3 froze "S1 reproduces QW6's recomputation (0.0762/0.0741,
  92.39/96.98) to 2 %". It does on `q_rho` (0.02 % / 0.06 %) and on `K_z` for the canonical footing (1.86 %), but
  the alt `K_z` misses at **2.05 %**. Against the record's own printed exact-field values (CFG514 90.0 / 94.8, the
  numbers the G16 row quotes) S1 passes at **+0.75 % / +0.20 %**; QW6's own recomputation is itself 2.6 % / 2.3 %
  above CFG514's print. The frozen line is reported as it fell. No word here rests on a PASS: the lane word is
  G16-OPEN, and every number is printed against the record's own comparators beside the missed one.
- **D3 — S2 has two readings.** The pointwise law's density is `-(1/4piG) div[(nu-1) grad Phi_N]`, which is not
  the divergence of a gradient field. Both readings are reported: **S2a** the algebraic field
  `g = nu(|g_N|) g_N` (the law exact at every point, not a gradient) and **S2-grad** the physical gradient field
  rebuilt by Poisson with the law's monopole BC at the baryon mass (PSR1's own convention). They differ by
  <=0.5 % in `q_rho` and `K_z` and by <=2 % in `V_c(R0)`; the tables use S2-grad and the algebraic rows are printed
  beside. The law residual of the gradient reading is printed (0.66–0.92 % rms, 2.5–4.1 % max) and is the measure
  of how far either completion is from the law pointwise.
- **D4 — C5's `q_rho` missed the 2 % line at 2.23 %.** `K_z` and `V_c(R0)` converge at 0.001 % and 0.004 %; the
  `q_rho` proxy does not, because the frozen definition samples the *first unmasked cell*, whose radius is 0.35 kpc
  on f = 2.0 and 0.467 kpc on f = 1.5 — a different physical point on each grid. The proxy's grid sensitivity is a
  property of the frozen definition (QW6's D3 records the same O(0.1 kpc) offset), not of the model. Reported; no
  verdict moves. It matters for reading QW6's kill too: its M1 `q_rho = 0.6682` is 4.6 % below the 0.70 line while
  the proxy itself carries a 2.2 % grid sensitivity.
- **D5 — C4's "exactly 1" is met analytically, not by the grid sample.** A density that is a function of `s`
  gives `q_rho = 1` exactly when both frozen sample points are at the same `s`; the grid's two cells sit at
  `s = 8.13` and `8.15 kpc` (0.25 % apart), so the grid-sampled values read 0.99–1.00. Both are printed; the gate
  uses the analytic value and the construction, and the grid value is shown beside. C4's second frozen clause (S3's
  `K_z` within 3 % of RKZ3's stored RM-v band on the same census row) is replaced by **C4b**: RKZ3's stored band is
  on its own H1/H2/H3 rows (L/E shapes plus bulge variants), which are not among the census tags PSR1 exposes; the
  like-for-like stored value is KZD1's **sealed** RM-v on `B1_s1 = mcm` (`74.074 / 75.550`), and S3-RMv reproduces
  it to **+0.97 % / +0.90 %**, inside RKZ2's measured law-vs-kernel window (+1.0…+1.5 %). C4b is the stronger
  control of the two and it is the one run.
- **D6 — `A*` is QW6's G3(c) construction, not DW1's own `A*(profile)`.** DW1's `A*` is its fitted profile
  amplitude and DW1c ties it to the rotation-curve amplitude (item 35, 1.254–1.309 canonical); this lane's `A*`
  (inherited from QW6) is a one-amplitude fit of `R V_c^2/G` to DW1's 13 `M_all` points. The two quantities are
  not identical. The clause is graded as QW6 froze it, printed with its own definition, and the record's G12 word
  (LFL1's DR4 curve) is untouched. Open step 4 asks for a re-run under DW1's definition.
- **D7 — the law form is a separate axis from the footings.** LC (the card's `g^2/(a0+g) = g_N`, the form PSR1's
  interpolation `x/(1+x)` evaluates) and LQ (the brief's `g^2 - g_N^2 = a0 g_N`) are both on the record and are
  *different completions* (the sympy cross-check gives `a0^2 x^3/(1+x)^2`). They are reported separately and never
  pooled; the two footings are a separate axis again. Four combinations per shape.
- **D8 — S3's three continuations are constructions, not derivations.** `S3-RMv` is RKZ2's literal round reading
  (`M_c(<r) = r^2 g_law(g_Np(r))/G - M_b(<r)`); `S3-SPH` is the spherical law's enclosed mass
  (`M_c = (nu(GM_b,<s>/s^2)-1) M_b,<s>`); `S3-CLOSE` is the mass that closes the in-plane law exactly
  (`M_c = r^2(g_law(g_Np)-g_Np)/G`). None is derived from a 3D carrier action, because the record has none (U3).
  Their span is the evidence that the off-plane continuation is a choice.
- **D9 — `q_rho` for S3.** The tables set `q_rho = 1` from the construction (a function of `s` alone) and print
  the grid-sampled value beside it; the gate uses the analytic value. The source quadrupole is 0 by construction,
  with the grid-sampled value printed (T3's base quadrupole is the flattened S2-LC density, +0.85832).
- **D10 — the outer boundary.** The S2 Poisson solve uses the law's monopole BC at the baryon mass at ~3000 kpc;
  the phantom mass outside 80 kpc is a boundary artefact (the phantom mass of an isolated MOND system grows with
  radius; QW6's D10 records the same). All gated quantities are inside 80 kpc and the smoothing/solve box is
  3000 kpc, so the far field cannot move them by more than the C5 ladder.
- **D11 — the exact-field comparators differ between two record files.** CFG514 prints `K_z(R0,1.1) = 90.0 / 94.8`;
  QW6's independent recomputation on the same grid reads 92.39 / 96.98 (2.6 % / 2.3 % higher). This lane reads
  90.67 / 94.99, i.e. with CFG514 at +0.75 % / +0.20 %. The difference between QW6's recomputation and the
  record's print is QW6's, not this lane's; stated so the parent can reconcile before reading any `K_z` word.
- **D12 — no absolute repo paths in committed outputs.** The scripts locate the repository from `__file__`; the
  captured `.out` files contain grid/model text only. `_scratch/` (prototypes) is not committed.
- **D13 (recorded, not used) — the dispatch's "AG1 KYY ADM reduction" is the KGB scalar quadratic action.** The
  file that supplies it is `qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/HEALTH_ADDENDUM.md` (`3c67597f53`):
  the KYY dictionary for `A`, `B`, `c_s^2` of a `G2(X)+G3(X)` scalar. It concerns the phantom-braid health rows,
  not the carrier's axisymmetric shape; it was read and is not used here. The record's axisymmetric carrier
  question is answered from `F[C,Q]` (THEORY.md) and the law, not from the KYY dictionary.

- **D14 — the twins live in one script, with their artefacts in `twins/`.** T1-T3 are explicit code paths in
  `scripts/qw7d_twins.py` (each printed with its mutation, its frozen check, its measured value and its control);
  `twins/MUTATE.md` and `twins/controls/README.md` map them. They are not separate per-twin scripts as QW6's lane
  had, because the three mutations are single lines of the same pipeline and one script keeps the control and the
  twin on the same code path — which is what makes a twin's failure attributable to the mutation.

- **D15 — a correction: the enclosed-mass helper was wrong in the first result commit.** The first result commit
  (`d21cbd48d2`) carried the S3 round-continuation numbers computed with `Working.Mb_of_s` reading
  `(Mc * V)` — the cell mass multiplied by the cell volume a second time — so the enclosed baryon mass came out
  ~175x too small. S1 and S2 do not use that helper and were unaffected. The corrected helper reads `Mc` alone;
  the S3 numbers were re-run and replaced (`S3-RMv` now `K_z = 74.79 / 76.23`, reproducing KZD1's sealed RM-v to
  1 %, which is how the error was caught), `C4b` was added, and the corrected REPORT/JSON/`.out` carry no other
  change. The lane word is unchanged (G16-OPEN); the S3 rows moved materially closer to the frozen row and the
  "closest" statement was rewritten accordingly. Nothing is deleted: the earlier commit stays in the history.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
