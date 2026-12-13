# QW8_G2_SCREEN — DEPARTURES (D1-D10)

Every departure from the frozen criteria is listed with the reason, the number that exposed it, and what it does
NOT change. No criterion, threshold, band, line or word rule was changed after `FROZEN_CRITERIA.md` was
committed (`e52124b239`). Fitted constants stay FITTED; footings stay unpooled; nothing is adopted.

## D1 — the K3 control's S4 line was frozen as 1.0; the record's own estimator reads 0.992500

`FROZEN_CRITERIA.md` section 5 fixed K3 (the law-off screen, `S = 0` everywhere) as "`chi2 27.6716` and `S4 1.0`".
The run reads `chi2 27.671553` and `S4 0.992500` on canonical (`1.013125` alt) — bit-identical to form B's own
values, because form B *is* fully screened at binary separations (CQ2: `gamma_v - 1 = 8.1e-6`). The record
documents the same estimator bias elsewhere: CQ2's pipeline reads `gamma_inf = 1.0019 / 1.0100` for Newton, not 1.
**The criterion's content is unchanged**: 0.9925 lies 0.1689 below the canonical band floor 1.1614, so the
law-off twin still fails C1 by the same margin. The control check now asserts the record's own value (0.992500)
and prints the reason. No threshold, band or word moved.

## D2 — the frozen ambient-field gate direction was the anti-EFE one; F8/F9 added after Stage A, before any Stage-B number

`FROZEN_CRITERIA.md` froze every ambient gate as `H_w(v - v0)`, i.e. ON at HIGH ambient field (`F2`, `F3`, `F6`).
Stage A (the exact interval stage, which exists to test exactly this) shows the record's required geometry is the
**EFE direction**: the law must be ON in the low-field SPARC/disc cells and OFF at the Sun's higher field. The two
families `F8` (EFE-AND) and `F9` (EFE-NOTCH) are the same forms with the gate reversed. They were added **after
Stage A and before any Stage-B scan number existed**; every threshold, class, check and word rule is unchanged,
and the frozen families F1-F7 are reported beside them exactly as frozen. The report states the Stage-A verdict
for both directions, so the added families cannot hide a frozen-family pass.

## D3 — a Stage-B2 refinement grid for F9

The frozen parameter grid steps `v0` and `u` by 0.5 dex. Stage A finds the only non-empty window of any family is
`0.087` dex wide in `v0` (F9), which the frozen grid cannot resolve. A refinement box (7 `v0` x 4 `u1` x 5 `u2` x
6 `w` = 720 members) was added and graded with the **same** criteria. Every refined point is a knife-edge
candidate by construction and is reported as such; the ROBUST clause of the word rule is what decides, so a
refinement point can never be promoted to SCREEN-EXISTS.

## D4 — C6a is graded as G10a's content (min S inside LMAX), with the card's `r99` label printed beside

G10a's card path is a lookup on `label_down(r99)`. `r99` is defined as the smallest radius beyond which
`S >= 0.99`; for a **non-monotone** screen (the notch families F6/F9) it returns the FAR edge of the outermost
ON region, which for a notch lies at `1e5-1e6 pc` and has nothing to do with the rotation-curve test. C6a
therefore grades the faithful content — `min S >= 0.99` over `r <= LMAX` for every SPARC mass and both record
fields — and prints `r99`, its label and the card word beside. For monotone members the two readings agree. This
is a grader-parameterisation fix, not a line move.

## D5 — C5's H3 (no caustic in `r`) is printed beside, not gating

The record's own G8 components are G8a (kinetic), G8b(i) (`h' >= 0`), G8b(ii) (screened force monotone in the
law's `y`) and G8c (switch). None tests force-monotonicity in `r`, and the record's own screen (a step at
`L* = 25 pc`) would fail such a test — a step in `S` produces a jump in `g_eff`. H3 is reported as information
because applying it as a gate would have failed the record's own PASSES word, i.e. it would not be the record's
criterion.

## D6 — `GE[WB] = 1.9e-10` and `GE[Sun] = 2.32e-10` are two brackets of the same local Galactic field

C6b (the lane's physical G12 reading) uses `GE[WB]` for the Milky Way disc cell because that is the record's
wide-binary/disc bracket; the Sun's cell uses `GE[Sun]`. Physically the disc and the Solar System sit in the same
field. The 22 % difference between the two brackets is what opens the ONLY non-empty window in the whole lane
(F9's `v0` gate). The report prints the like-for-like reading (one field for both cells), under which the window
is exactly empty. This is stated as the load-bearing convention of the NO-SCREEN word, not buried.

## D7 — item 31's "MW disc `rho_c` ~ 120x higher than outer GCs at 87 kpc" is not reproducible from the record's own MW model

The record's Hernquist model (`M_b = 6e10 Msun`, `a = 3 kpc`, D10's input) gives `rho(8 kpc)/rho(78 kpc) =
3.879e+03`, i.e. 32x the suggestion's figure. Both are printed. It decides nothing here: the density family
F7 fails at the record's `ge = 0` SPARC cell for every `L0, alpha` regardless (Stage A section 5b), and with
`alpha = 1` and `L0 <= 0.1 pc` it does reach the G6/G10a lengths (printed table).

## D8 — the first `qw8_corner.out` capture printed the u1-scan summary line without its numbers

A missing `%` formatting argument in `qw8_corner.py` left the line `no u1 meets the bins line (min %.3f ...)` raw.
The source was fixed and the script re-run; the committed `.out` is the re-run. No number changed. Recorded here
because the first capture is superseded, not because a result moved.

## D9 — the scan stops a member at its first failed check; the ledger reports pass counts, not "not reached"

`qw8_scan.grade` evaluates cheap checks first and stops a member at the first failure (so a failing member is not
credited with later numbers). The ledger (`qw8_ledger.py`) therefore reports, per check, the number of members
that PASS that check on both footings — and prints `0 reached C1` explicitly, meaning no member passed the five
earlier checks. This is why the summary's `noC7`/`noC7noC1` columns are 0 even where C7 or C1 would pass alone.

## D10 — the screen's parameters are footing-identical by construction; a physical-field-scale variant is noted only

The frozen rule is that one screen serves both footings, so `v0` is dimensionless (`x = g_amb/a0`). Because the
two `a0` values differ by 21 %, the same `v0` is a different physical field on each footing, and the
Milky-Way/Sun window shrinks from 22 % (one footing) to 0.69 % (both). A variant keyed on a **physical** field
scale `g0` instead of `g_amb/a0` would keep the 22 % window on both footings — but it adds a fitted scale and it
still fails C1 (the corner's `chi2 = 17.87` against 14.067 and `S4 = 1.1869` against the 1.1814 top) and C7
(`min F^ = -1.08`). It is noted in the report and is not part of the frozen families.

## D11 — F7 (the ambient-density family) is graded in Stage A plus a four-point spot check, not in the Stage-B scan

`FROZEN_CRITERIA.md` section 4 says every grid point of every family is graded in Stage B. F7's 24 grid points
were not swept: its failure is structural and parameter-independent, and Stage A states it (at the record's
`ge = 0` SPARC cell `L_eff = inf`, so `S = 0`, so G10a fails). A four-point spot check confirms it and adds a
second, independent failure — the long screening length turns the boost ON in Pal 4 as well:

| `L0` pc | `alpha` | min S inside LMAX | Pal 4 max S | word |
|---|---|---|---|---|
| 0.05 | 1.0 | 0 | 0.998 | fails C6a and C2a |
| 0.02 | 1.0 | 0 | 0.999 | fails C6a and C2a |
| 0.10 | 0.5 | 0 | 0.995 | fails C6a and C2a |
| 0.50 | 2.0 | 0 | 0.977 | fails C6a and C2a |

A full sweep would report 24/24 members stopping at C6a and adds no information; the four points above are
printed rather than swept so the census cannot be read as "F7 was never graded".

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
