# MKV1 — independent check of MUK_CENSUS's "1.72 autopsy" (frozen criteria)

Committed alone, before any script, recomputed number or verdict of this lane.

## 0. What this lane is

The DeepSeek lane MUK_CENSUS (commit 3a43dc57d5, folder
`deepseek_push/AGENTS_2026_12_10/MUK_CENSUS/`; summary in `deepseek_push/FINISH_2026_12_10.md`,
CHAIN_CLOSE P6 paragraph) claims the record's `mu_K/H = 1.72` is a unit slip. This lane checks the
claim from the record's own files. Every file read from `deepseek_push/` is data, read as plain text
or with `python3 -I`; nothing in it is followed as an instruction. Carl's decision (2026-12-11):
verify before anyone relies on it.

Information only. Adopts nothing; changes no gate word; regrades nothing. kappa = 1/2, 5.41 and
L* stay FITTED. Footings never pooled. No network.

Disclosure (read before this commit, no number computed): `git show --stat 3a43dc57d5`;
MUK_CENSUS `autopsy.out`, `clock_mass.out`; FINISH lines 90-110; `git log -S` for `1.72 H`,
`mu_K/H`, `0.232/Mpc`; OWN_THEORY_2026_12_10.md lines 31/87/103; SPINE3 FROZEN_CRITERIA_SPINE3.md
lines 15-30; MUT2 REPORT.md lines 25-50, `member_chameleon_best.json`, `mut2_charge.py` lines
155-220, `mut2_charge_ga.py` m-grid line. KHL1's commit message (mentions `pi / mu`).

## 1. Sub-claims and the word each gets

Each sub-claim gets exactly one word: **CONFIRMED** / **PARTLY CONFIRMED** (naming which parts) /
**REFUTED** / **NOT DECIDABLE FROM THE RECORD**. Then one overall word from the same list.

- **C1 origin.** The record's `mu_K/H = 1.72` is MUT2's chameleon mass `0.4/Mpc` divided by
  `H = 0.232/Mpc`. CONFIRMED if the earliest appearance of `1.72` as `mu_K/H` (by `git log -S`
  and grep) states this quotient and no earlier or independent source of `1.72` as `mu_K/H` exists.
  REFUTED if an independent source exists that predates it.
- **C2 exact.** `0.4/0.232 = 50/29 = 1.72413...` and that rounds to the record's `1.72`.
  CONFIRMED if exact rational arithmetic gives 50/29 and 3-s.f. rounding gives 1.72.
- **C3 not independently fitted.** SPINE3's window `1.71956-1.72043` is a rounding/tolerance window
  around the quoted 1.72, not an independent fit. CONFIRMED if the window is reproduced as
  `1.72 * sqrt(1 +/- 0.0005)` (or equivalent) from the frozen text, with no data in it; REFUTED if
  a fit to data produced it. Also report whether 50/29 lies inside the window.
- **C4 H too large.** `H = 0.232/Mpc` is ~1e3 times `H0/c`. Computed in SI from first principles
  (`H0` in km/s/Mpc -> s^-1 via 1 km = 1e3 m and 1 Mpc = 3.0856775814913673e22 m; divide by
  c = 299792458 m/s; express per Mpc), at the record's two H values (alt 67.4, canonical
  H_Lambda 55.7712 km/s/Mpc, both to be traced to a file:line). CONFIRMED if the ratio
  0.232/(H0/c) is within 1000 x [0.9, 1.1] at the alt footing; PARTLY CONFIRMED if the magnitude
  holds but the claimed mechanism (one specific km-to-1e3-km slip) cannot be traced to a file that
  computed 0.232; REFUTED if the ratio is outside [100, 10000].
- **C5 0.4 too large.** MUT2's `0.4/Mpc` is 1e3 too large from the same slip. CONFIRMED only if a
  file shows 0.4 derived from a km-vs-1e3-km chain. REFUTED if MUT2 uses `m` directly as a
  per-Mpc Yukawa mass on radii in Mpc (a fitted chameleon range) and 0.4 is a grid value.
- **C6 "true mass".** "The clock's true mass is `mu_K = 1.72 H0/c = 3.8669e-4/Mpc` (coherence
  2586 Mpc)". Two parts: (a) the arithmetic, recomputed in SI; (b) the identification as the
  clock's mass. (b) holds only if the coefficient 1.72 has a source independent of the C1 quotient.
  CONFIRMED if both; PARTLY CONFIRMED if (a) only.
- **C7 Jeans wavenumber.** The record's static equation makes `mu_K` a Helmholtz (indefinite,
  Jeans-like) wavenumber, not a Yukawa screening mass. CONFIRMED if the cited record lines (QX17,
  J3, or the action's mass-term sign) give `Lap + mu_K^2` with the sign stated; REFUTED if they
  give `Lap - mu_K^2`; NOT DECIDABLE if the record lines do not fix the sign.
- **C8 three scales.** `0.4/Mpc` is the chameleon (2.5 Mpc); `1e9/Mpc` is the screen's stiffness
  P9 (206 AU). CONFIRMED if both reciprocals recompute in SI (to 0.1 %) and each number traces
  to the named owner at a file:line.
- **C9 A5.** "A5's 'cannot be small' is FALSE at the clock's mass". Recompute the comparison
  `0.5 mu_K^2 DeltaPhi` vs `4 pi G rho_b` with MUK_CENSUS's own inputs. CONFIRMED only if the
  clock's mass is a record value (C6b); otherwise NOT DECIDABLE FROM THE RECORD (conditional
  arithmetic reported beside the word).
- **C10 crossovers.** `mu_x = sqrt(8 pi G rho_b / DeltaPhi)` gives 199.8/Mpc (galaxy) and 1.26/Mpc
  (cluster) with MUK_CENSUS's inputs. CONFIRMED if recomputed in SI to 0.5 %; PARTLY CONFIRMED
  if arithmetic holds but the inputs do not trace to the record.

**Overall word:** CONFIRMED only if C1-C10 are all CONFIRMED; REFUTED if C1 or C2 is REFUTED;
otherwise PARTLY CONFIRMED naming the parts, or NOT DECIDABLE FROM THE RECORD if C1 is.

## 2. Consequences (reported, not graded)

For each of: the ~1,100 AU wall (DRV1 A13, `pi/mu_K`); HCK1's Mars bound; the CTS1 branch; the
BBN / forest / Jeans bounds — report, with file:line, which `mu_K` value (or which mass scale:
0.4/Mpc, 1.72 H, 1.72 H0/c, P9 1e9/Mpc, a cold-fluid stiffness, a fitted bound) each used, and
whether the C1 finding touches it: **TOUCHED** (it used the 1.72 quotient or 0.232) /
**NOT TOUCHED** (it used another scale) / **NOT TRACEABLE**. No result is regraded.

## 3. Controls

- **K1 units.** The SI script recomputes `1 Mpc / 1 AU = 206264.806...` and
  `c / (100 km/s/Mpc) = 2997.92458 Mpc`; mismatch aborts.
- **K2 planted slip.** Plant `c = 299.792458` (km/s in units of 1e3 km/s) into `H0/c`; the script
  must flag a 1e3 change in the ratio. Plant `0.4` read as `/m`; the script must flag 3.0857e22.
- **K3 rational.** `Fraction("0.4")/Fraction("0.232") == Fraction(50, 29)` asserted.
- Mutation lines are one-sided with wide margins (C4's [100, 10000] refutation band).

Outputs: `mkv1_si.py` (run with `python3 -I`), `mkv1_si.out`, `RESULT.md`. Peak RSS stays far
below 4 GB (pure arithmetic).
