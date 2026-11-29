kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.

# SLR2a RESULT: K1 (the clock past the fold) and K5 (Pi-gated dust outside CP02's proof), screened (2026-11-20)

Sheet: SLR1 REQUIREMENTS.md, hash checked equal to its SEAL before reading. Criteria sealed before any script
(SEAL.md); three amendments, A1 before K5, A2 and A3 post hoc (below). Untracked; nothing committed. Footings never pooled.

## Verdict

**No candidate survives. Every K1 completion fails. One K5 branch reaches PARTIAL (W1 ONLY), FRAGILE: the clamped flat
gate (F3C). It is the only result here that does not fail, and it is conditional.** Labels are the same on both footings.

| candidate | label (canonical = alt) | deciding wall or row (canonical numbers) |
|---|---|---|
| K1(a1) multi-stream clock, one shared law sector | FAILS AT W1, W2, W3 (H11 kept) | W1: no mu meets H3 (>= 8.89e6) and H9 in a held well (<= 1.00 / 0.765) |
| K1(a2) multi-stream, one action copy per stream | FAILS AT H8, W1, W2, W3 | H8: per-stream charges never merge, law floor x = N - 1, +0.15 dex at N = 2 (O1 K6) |
| K1(b) regularising beta term (X14 C1) | FAILS AT H2, H11, W1, W2, W3 | H2: window needs mu <= 0.2245 / 0.2138; there w(z 3400) = 0.9999 |
| K1(c) dissipative completion (VSH1, QSG4 E2 cited) | FAILS AT H11, W1, W2, W3 | H11: a single-valued viscous clock cannot carry two crossing halos |
| K5-A non-flat, S''(0) > 0 (E1 = exp(-u)) | FAILS AT H12, W2, W3 | FRW ghost: needs log10 xi >= 9.50; the galaxy ceilings need <= 0.1 / 0.2 |
| K5-A' non-flat, FRW-healthy (FERMI = 1 - tanh u) | as frozen: PARTIAL (W1 ONLY), FRAGILE; adopted blend: FAILS AT H12 | blend: the band at small u turns non-coercive |
| K5-B healthy non-coercive branch (P1, PH) | FAILS AT H12, W2, W3 | FRW ghost: needs log10 xi >= 9.65 / 9.43; ceilings need <= -11.9 / -25.8 |
| K5-C clamped flat gate (F3C; on Pi > 0 it is the literal F3) | PARTIAL (W1 ONLY), FRAGILE | passes only if the clock outside the halo falls freely (reading J) |

## K1: why every completion fails (`slr2a_k1.out`)

- **W1 is untouched.** Every completion acts at or behind a fold. Neither side of the constant conflict has a fold: FRW
  is single-stream and a held well is static. The gap stays x8.9e6 / x1.2e7 (BBN line against KiDS). (b) adds its own
  bound: its window needs mu <= 0.22. At mu_B1a, beta_min / beta_max = 7.8e5 / 8.6e5.
- **W2: no completion can deliver the amount.** Charge inside the turnaround radius at z = 0 cannot exceed what turned
  around by then, and pressure or viscosity only lowers it. Computed bound (clock perturbation not self-gravitating,
  TPA1; the law's self-force left out, which can only lower it): **Q_ta / M_b <= 1.121 (1 Gyr ramp), 1.584 (switched on at
  once)**, scale-free (KA3), both footings. The record gives 1.06 with the law (COL1) and 1.4 settled (VSH1). Need 59.49 /
  59.50: short x37.6 at the bound. If the clock self-gravitates (CMB-cold mu), the ceiling is the share 5.41 per retained
  baryon, short x11.0 unless F_b <= 0.0909 (GAS1 excludes that).
- **W3 is untouched.** The cap comes from W's barrier (QSG4 E2): 671 / 814 Msun inside 1 pc. Only (a2) multiplies it,
  by the stream count, and a 1e6 Msun hole needs 1.6e17 / 1.3e17 streams.
- **H11.** (b) and (c) keep the clock single-valued past the fold. In the Bullet the two halos then shock or fold again
  instead of passing through: Mach 5.9-26.8 / 6.3-28.1 against (b)'s c_A; record Mach 5-27. (a) keeps H11.
- **What K1 leaves.** With the law on, the clock falls like test particles onto a fixed mass in an expanding background.
  It gathers about one baryon mass, whatever happens at the fold. A completion of the fold cannot be the second law's
  amount mechanism.

## K5: what CP02's proof leaves, and what the screen finds (`slr2a_k5.out`, `_BLEND.out`, `_check.out`)

**Lemma (L1-L3, checked symbolically).** Take any C2 gate that is positive, nonincreasing and not constant. Either
S''(0) > 0, which gives an FRW linear ghost above k_* = mu xi a^3 sqrt(2/S''(0)). Or there is a band where
0 < S'' < 2 S'^2 / S. In that band a static halo is non-coercive with A_infinity < 0 (CP02's principal symbol) wherever
R^2 S'' > m^2 and R|S'| >> 1. Here R is the ungated static dust over the threshold and m = mu Lstar. The GR-healthy
non-coercive branch needs 1/S concave. A nonconstant gate with 1/S concave from u = 0 has S''(0) >= 2 S'(0)^2 > 0, so it is
FRW-unhealthy (P1, PH). Any FRW-healthy gate reaches that branch only through the band. The exp(-u^p) gates and the
FERMI gate are in the band on their whole convex part.

**Screen** (KiDS / SPARC ceilings as PIK2 proxies; FRW health; CP02's principal test at every point of four halos,
1e9-1e12 Msun, interior and edge shell). The one window is at mu_B1b (8.89e6). log10 xi windows (canonical / alt):

| gate | J0 (exterior clock falls freely) | J10 | J200 | I0 (clock held to infinity) |
|---|---|---|---|---|
| F3C raw stiffness (frozen) | [-2.1, 0.4] / [-2.1, 0.6] | [-1.0, 0.4] / [-1.1, 0.6] | [0.2, 0.4] / [0.2, 0.6] | none / none |
| F3C adopted Pi^6 blend (A3) | [-0.7, 0.4] / [-0.8, 0.6] | [-0.4, 0.4] / [-0.4, 0.6] | none / [0.5, 0.6] | none / none |
| FERMI raw (frozen) | [-2.3, -0.4] / [-2.3, -0.3] | [-1.3, -0.4] / [-1.3, -0.3] | none | none |
| FERMI blend (A3) | none | none | none | none |

- **Why it opens.** At the BBN line the stiffness length (21.7 / 22.9 pc) is about 190 times 1/mu, so m = 193 / 204.
  The halo's edge crosses the band at R = (1 + delta_c)/xi. That crossing is coercive while R <= m / sqrt(max S'')
  (about 135 for F3). Inside, the gate is shut so deep that S'' is negligible. W1 holds: S(0) = 1 keeps H1-H3 exact, and
  at log10 xi = 0 the gated dust is 0 of the KiDS allowance. Post hoc (A2): H5 change <= 2.7e-9 (F3C is invisible at
  linear order); H10 passes (S(u_Sun) underflows). At mu_B1a (m = 4.3e-3) no gate passes on either footing.
- **Why FRAGILE.** It needs the clock offset where the phantom density falls through the band to equal the cosmic value
  to about 135 xi eps_bg = 3.4e-20 xi. The potential depth there is about 1e-7. If the exterior clock is held (I0), R is
  about 1e14 and every threshold fails: 44 unhealthy points at log10 xi = 0 in the independent mpmath check (0 in J0,
  raw and blend).
- **W2, W3: not met.** The gate adds no leafwise flux and conserves the current (PIK1 E3). It leaves W's barrier intact.
  So the amount stays 59.5 needed against 5.41 and about 1. **T1 (reported):** cluster phantom densities (769-1.05e4
  rho_d0) shut the gate too; X-COP passes for no gate (PIK2, best rms 0.39 against 0.10).

**Exact next construction steps for F3C (each could still kill it):**
1. BCS1 O2 for action (A) plus the gate. Find a flow that joins the held interior to a free-falling exterior across a
   finite layer. In that layer, where u crosses 0.87-3, |h - h_bg|/c^2 must stay <= 3.4e-20 xi, and the dust
   overdensity just outside must stay <= 135 xi - 1.
2. A gated collapse at mu = 8.89e6 that reaches that state without entering the band. CP02's compression run did enter
   it, but at m = 0.2. m = 193 is untested.
3. Rows reached and not computed: H4 and H7. A minihalo's phantom density (about 1e6 rho_d0 by hand, at 100 pc around 1e5 Msun) shuts the gate, so QSG2's
   seed channels must be re-run with gated dust. H9 is not graded beyond r_c, where the dust kept out of the halo may
   pile up.
4. Even if steps 1-3 pass, W2 needs a separate amount mechanism. So F3C cannot exceed PARTIAL (W1 ONLY).

## Disclosures

- **A1** (before K5): typo in reading I's exterior mass (60.502 M_b, not 60.002); lower limit 1 kpc; **K1-M1 misses its
  frozen x2 line**: self-gravity moves Q_ta/M_b 1.121 -> 1.727 (x1.54). It sets no label; KA2 certifies the integrator.
- **A2, post hoc:** the frozen edge sweep (down to 1e-12 u(r_c)) never reached the band at small xi. That gave spurious
  passes below log10 xi -12 (kept in `first_run/`). The sweep now continues to u = 1e-10. A2 also added the H5 / H10
  rows. **A3, post hoc:** the adopted Pi^6 blend in place of PIK2's quadratic gamma_L, as a reported bracket.
- CP02's centre coefficients are applied at every point of a static halo, as the local high-k symbol (an extension).
  KA5 reproduces CP02's two examples to <= 1.7e-10 rel. Halos are spherical point masses with the law capped at
  60 r_M. Formation is not solved. No Lean (a screen, not a deposit).
- Checks: all known answers pass (K1 KA1-KA4; K5 KA5-KA7, L1-L3, gate code vs sympy 3e-15). K5-M1, M2 and M3 bite.
  K1-M2 bites; K1-M1 does not meet its line (above).

## Files and compute

Compute from every stage log: K1 0.3 s (x2 runs) + MUTATE 0.3 s (x2); K5 first run 4.6 s, amended 5.8 + 5.9 s, blend
8.7 s, MUTATE 2.2 s, independent check 2.0 s. About 30 s in all (plus a development check of under 5 s in the
scratchpad, not graded). Peak 0.94 GB, one thread, nice 15. Nothing downloaded. `FROZEN_CRITERIA.md`, `SEAL.md`,
`AMENDMENT_A1-A3.md`; `slr2a_k1.py` -> `.out/.json` (+`_MUTATE`); `slr2a_k5.py` -> `.out/.json` (+`_BLEND`, `_MUTATE`);
`slr2a_k5_check.py` -> `.out/.json`; `slr2a_summary.py` -> `slr2a_results.json`; `first_run/` (as frozen, before A2).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.
