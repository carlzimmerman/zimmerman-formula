# QW6_DR4_COMPANION · DEPARTURES (D1..D10)

Every departure from the frozen criteria or from a record convention is named here with what it costs. Nothing was
repaired silently. Information only; adopts nothing; changes no gate word.

**D1 — the pair table is present, but it is not sufficient for the registered control.** The stored pair table
`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pairs_dr4.csv` (7,416 rows, sha256 `ee5e2920…`) carries
`sep_kAU, v_perp_kms, M1_msun, M2_msun, d_pc, l_gal, b_gal, pa_deg, source_id1, source_id2, R_chance` in the header but
the values of `l_gal, b_gal, pa_deg` are empty, so the frozen pipeline's anisotropy split **declines**. That declines
two bootstrap draws **before** the alt-footing fit, and the alt line then reads **1.1550 ± 0.0450** instead of the
registered **1.1575 ± 0.0487** (one grid step, 0.0025, and one sigma step, 0.0025). The control is therefore run on the
full primary catalogue `wide_binaries_dr4.csv`, which has the columns and reproduces both registered lines exactly.
Finding, not repaired: the pair table alone cannot reproduce the registered alt statistic. Owner lane: DP3/DP8.

**D2 — DP2's mock triple table is used as the record's only frozen response function.** The companion response
`c(f_t)` is read from `dp2_triples_K300.out` (N_cat 8,600, K = 300), because it is the only place in the record where
the *frozen* estimator has been run on a sky with a known hidden-triple fraction. DP2 is **information only by owner
decision D8** and its own text says no `f_t <= 0.30` in that model reproduces the DR3 NSS-off probe (+0.075) or the
1.205 - 1.075 = +0.13 split. This lane therefore uses it as a *lower bound* on the companion response and prints the
model's structural error against the record's own probes beside the tier numbers (A12). No sigma_sys, band or verdict
is changed by the use (D8 stands).

**D3 — the additive-contamination assumption (A-add).** Subtracting `Delta_c` from the measured gamma-hat treats the
triple contribution as additive and signal-independent, which is DP2's own construction. It is an assumption about
*these* 7,416 pairs, not a measurement on them. The measured, within-catalogue alternative (the RUWE screen, the 19-table
veto, the IPD cut) is printed beside it and is smaller in magnitude than 2 sigma_fit in every case.

**D4 — the RUWE screen carried into Tier 1R is attenuated.** The measured RUWE shift is taken at the registered
companion fraction (0.182); carrying it into Tier 1 at the residual fraction multiplies it by 0.050/0.182 = 0.2747 to
avoid double counting the triples the RUWE cut already removed. The unattentuated value is printed beside it, so the
tier is a bracket, not a point. Both ends of the bracket give the same word.

**D5 — (b) is recomputed with the registered seed-mean entry, not with our own NSS-off single-seed fit.** The
registered `(b)` uses the DP7 seed-mean NSS-off entry (`base + Delta_bar`, K = 50, owner decision 11-05c). This lane
reproduces that arithmetic (A3) and then recomputes the spread with our own base/rung fits and the same `Delta_bar`
(A8). The registered ladder fits in `sigma_sys_dr4.json` sit one grid step above the registered pipeline fit (base
1.1400 vs 1.1375) because `dp3_sigma_sys.py` rebuilds a 1e6-pair master where the pipeline builds 3e6; the difference is
carried, not hidden, and `(b)` reproduces to 5e-5 both ways.

**D6 — A16 is a post hoc what-if and A17 is a table-gap note.** The 250-500 pc shell (`DR4CS1`) is a *registered
secondary* with its own frozen criteria, its own references and its own word (UNDECIDED). Applying the G15 anchor rule
to its stored numbers is information only: that sample is not D15, and the record says any sample built from DR4 data in
hand reads post hoc. Likewise, `PRX1` §2(b) prints the boost-side requirement at the measured value
`(gamma-1)/3 = 0.0458` but not the law-first-side requirement `(anchor-gamma)/3 = 0.00797`; the omission is reported,
not repaired, and the owner lane PRX1 is named.

**D7 — no D15, no DR5, no network.** Nothing here constructs or substitutes for D15. Every tier number is a statement
about the stored DR4 sample, and none of them is a registered label.

**D8 — the external anchors are used as data, not as a conversion.** Devine's `alpha_grav` is not `gamma - 1`; no
conversion between the two is attempted (DLC1 says the same). His collapse factor 0.076/0.367 is applied to our
`gamma - 1` only in A13, explicitly as an imported worst case, and the result still issues no landing at today's
sigma_b or at the 0.020 target.

**D9 — the by-hand guess vs the run (guess, then run; no criteria moved).**
- T1 gamma: guessed 1.1237 / 1.1426 — **run 1.1237 / 1.1426** (Delta_c 0.0138 / 0.0149 -> 0.01377 / 0.01488). Match.
- T1R: guessed "a further 0.002-0.007 down canonical, 0.006-0.020 alt" — **run -0.0021 / -0.0055** (bracket
  1.1162-1.1217 / 1.1226-1.1371). Match.
- T0R alt sigma_b: guessed "about 0.0560" — **run 0.0541** (sigma_fit 0.0450, one grid step below the guess). Minor
  miss, recorded.
- (b) spread: guessed 0.0825 (the registered value) — **our re-fit gives 0.0800 canonical** (the R_chance rung reads
  1.2175, not 1.2225), `(b)` 0.04000 vs 0.04125. Within the frozen 0.005 tolerance; recorded.
- **Differential screen: guessed "about -0.010 per rung, 4x too small" — run gives +0.0150 on the R_chance rung and
  -0.0350 on the 3-20 kAU rung, and `(b)` RISES by +0.0100.** The guess had the sign of the differential effect wrong;
  the run's finding (multiplicity screening widens the spread) is the stronger statement and is what the report uses.
- Everything else in section 8 of the criteria (control PASS, direction AWAY, 0.0515 at the broken floor, 6.5x the
  0.0080, NOT BREAKABLE) reproduced as guessed.

**D10 — thirty checks, two of them assertions of arithmetic rather than gates.** A16 and A17 are `chk(..., True, ...)` by design:
they certify a *printed* fact (a post hoc what-if; an omission in a record table), not a threshold. The twins and
controls in `scripts/qw6_twins.py` are what keep the claim vector honest.

**D11 — the rung values are master-realization dependent.** `sigma_sys_dr4.json` fits the ladder on a 1e6-pair
master; the frozen pipeline builds 3e6. On the same subsets the base moves -0.0025 canonical and the R_chance rung
-0.0050, but the **3-20 kAU rung moves +0.0175 canonical** (1.1675 -> 1.1850) and the NSS-off +0.0100 (A8b). The
spread's driver is reproducible to 0.005, but a rung that is not the driver is not, and it is exactly the rung that
would set the floor if the R_chance rung were removed. Reported, not repaired; owner lanes DP3/DP8.

**D12 — the captures carry no termination line by design.** The eight files in `captures/` are the frozen pipeline's
verbatim stdout, kept unmodified as evidence. The termination line is on every file this lane authored
(`FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `QW6_AUDIT.out`, `QW6_TWINS.out`, and the `meta`
block of the three JSONs); a footer appended to a capture would falsify the record's own output.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.