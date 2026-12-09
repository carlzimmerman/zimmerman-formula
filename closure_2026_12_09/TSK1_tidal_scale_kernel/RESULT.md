# TSK1 — RESULT: are the tidal screen's two scales forced constants?

**Information only. Adopts nothing, changes no gate word. Footings and tiers never pooled. No network.**
Lane asked for by Carl in chat ("Both"). Criteria frozen and committed first (`FROZEN_CRITERIA.md`,
commit 87b2d6f890). No departures.

**The object read here is a 4-parameter description adopted by no one.** HALI2's band-pass
S(T) = [1 − exp(−|log10(T/T0)/w|^m)] / [1 + (T2/T)^m] is the only 5/5 screen its search found, and it
fails HALI2's own ≤ 2-parameter bar. Even a certified kernel for T0 and T2 would leave w and m free
and would not make the screen a theory.

## Verdict

| scale | canonical CORE | canonical EXTENDED | alt CORE | alt EXTENDED |
|---|---|---|---|---|
| **T0** (log10 ∈ [−24.76, −24.42]) | NO KERNEL IN THIS GRAMMAR | NO KERNEL IN THIS GRAMMAR | NO KERNEL IN THIS GRAMMAR | NO KERNEL IN THIS GRAMMAR |
| **T2** (log10 ∈ [−28.925, −28.71]) | NO KERNEL IN THIS GRAMMAR | NO KERNEL IN THIS GRAMMAR | NO KERNEL IN THIS GRAMMAR | NO KERNEL IN THIS GRAMMAR |
| **T0/T2** (log10 ∈ [3.95, 4.505]) | NUMEROLOGY-LEVEL, −1.86 bits | NUMEROLOGY-LEVEL, −2.06 bits | NUMEROLOGY-LEVEL, −1.82 bits | NUMEROLOGY-LEVEL, −2.06 bits |

Surplus bits = −log2(p_null × 6), capped at log2(range/width) (caps: T0 5.96, T2 6.62, ratio 3.43).
**Negative bits mean the ratio's interval holds fewer grammar values than a random interval of the
same width.** No row comes near the 10-bit Gate A bar, which the criteria showed before the read
could not be reached at these widths anyway.

## What the numbers say

**1. CORE tier (the a0 alphabet: G, c, H0, ρ_DE, ρ_c, Λ, a0) cannot reach either scale, and this is
structural.** The only dimensionless combinations of these leaves are Gρ/H0², Λc²/H0², a0/(cH0) and
ρ_DE/ρ_c, all between 0.08 and 1. So every s⁻² value the alphabet makes is H0² (10^−35.3) times a
modest number. Within the cap the CORE library (29,211 values) spans log10 T ∈ [−40.1, −31.7]: the
closest value sits **6.9 dex below T0 and 2.8 dex below T2** (`nearest.json`). T0 and T2 are about
10^10.6 and 10^6.4 times H0². No cosmological constant sets them. The same reasoning that makes
a0 ≈ cH0/Z natural puts any cosmology-only tide at about H0², far from these scales.

**2. EXTENDED tier (+ħ, m_p, m_e) spans 170 decades and still has no value inside either window.**
197,415 values; none within 2 dex of T0 (nearest 10^−22.0, 2.4 dex above). T2 has 335 to 347 values within ±2 dex
but none inside its 0.215-dex window. The values come in combs (one skeleton times the decoration
set), so they cluster. The nearest one is **H0²·(m_p/m_e)·Z⁴ = 10^−29.007, 0.082 dex below the
interval**. That is a Dirac-style large-number form. Even inside the window it would have been
numerology: one hit on one scale, with nothing forced to make it appear a second time (Gate C).

**3. The ratio T0/T2 (≈ 10^4.2, no units) is hit, at chance density.** The lowest-complexity hit is
**(m_p/m_e)·Z = 10^4.027** (C = 3, EXTENDED). The lowest CORE hits are at C = 7.5, Z⁴ times
O(1) cosmological invariants, e.g. c²Λ^½/a0·Z⁴. In both tiers the null puts a hit in a random
interval of this width more often than not (bits −1.8 to −2.1). Gate B passes trivially (decorations
are Z, π, 3), but **Gate C fails**: there is no T0 hit and no T2 hit for the ratio to be the
quotient of, and no shared skeleton. A ratio hit alone is a re-description of one number.

## Controls (`controls.json`, all PASS, run before the real read)

* **P1 planted a0** (a0 leaf removed, ±5 %): alt returns **cH0/Z** at C = 3 (tied with the original
  winner c√(Gρ_c)/2, which is the same number after Friedmann). Canonical returns
  **cH0√(ρ_DE/ρ_c)/Z = cH0√Ω_Λ/Z** at C = 4. The machine re-finds the √(8π/3) kernel.
* **P2 planted tide** 4πGρ_DE (T0's width): recovered on both footings. Bits = 5.96 = the cap,
  which shows directly that even a planted exact identity cannot reach 10 bits at this width.
* **S1 scrambled** (20 intervals, T0's width, centres moved 0.5–6 dex): CORE 0/20 with any hit;
  EXTENDED 7/20 with hits, max −1.25 bits. Nothing certified.

## Target widths (`tolerance_scan.json`)

The anchors pin the scales to a profiled 5/5 range (m ∈ {15, 16}, w and the other scale free) of
0.34 dex (T0), 0.215 dex (T2) and 0.555 dex (ratio). The range is identical on both footings, since
the screen depends on T only. At m = 17–24, which fails HALI2's 0.2-dex floor, it widens to
T0 ∈ [−24.90, −24.12] and T2 ∈ [−28.96, −28.675]. Even this widest sensitivity window holds no
forced value in either tier. T0's nearest value stays ≥ 2.1 dex out, and T2's near miss
(10^−29.007) stays 0.047 dex out. The conditional ranges (other numbers held at the winner) are
narrower and were not used.

## Proven vs assumed

* **Proven by exhaustive enumeration** in this grammar (half-integer exponents, Σ|e| ≤ 4, decorations
  {2, 3, π, Z} with Σ|k| ≤ 4): no forced combination lands in T0's or T2's 5/5 window on either
  footing. The CORE no-reach is a dimensional theorem, not a sampling result.
* **Assumed**: ALT1's anchor bands and HALI2's functional form. A different screen shape would move
  the windows. The nearest forced values sit 2.4 dex outside T0's window and 0.08 dex outside T2's.
  A slightly different shape could therefore pull T2's near miss inside. It would still be
  NUMEROLOGY-LEVEL: one scale only, with no second appearance.
* **Not claimed**: that no kernel exists outside this grammar (deeper trees, other leaves such as a
  galaxy or stellar mass, or a density scale); that the screen is physical.

## Reading for Carl

The a0 trick worked because a0's scale *is* cosmological: a0 ≈ cH0 × O(1). The tidal screen's scales
are not. They sit 10^6 to 10^11 above H0² and need a micro mass ratio or an object-class density to
reach them. These are *fitted* numbers that encode where Pal 4, the wide binaries and the dwarfs
happen to sit in T. This supports HALI2's reading: the band-pass describes the anchors and has no
structure of its own.

## Files

`FROZEN_CRITERIA.md`, `tolerance_scan.py/.json/.out`, `tsk1_kernel.py` (`controls`, `real`),
`controls.json/.out`, `real_read.json/.out`, `nearest.py/.json/.out` (information only, run after the
read), `RESULT.md`.
