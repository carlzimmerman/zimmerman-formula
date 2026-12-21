# DR4LIT6 result: audit of DeepSeek's Khoperskov exclusion (addendum A1)

**Frozen word: AUDIT-EXCLUSION-HOLDS** (control K0 1/1). It holds on every census variant and on both weightings, canonical and alt.

**However, mutation M2 did not bite.** The fitting proxy therefore cannot be trusted to split disc from halo, and its local halo density carries no weight. What the audit does establish rests on the quantity that does not depend on that split; see "What survives".

Information only. Nothing is adopted. No gate word moves. Frozen v3s κ = ½ stays FITTED. The canonical and alt footings are computed separately and never pooled.

## Run record

- Charter 527d6ed6c6 (sections 1–4 withdrawn by A1, not run); addendum A1 f74f6c217d, committed alone.
- Script 4cc9d87d53, committed before the graded run.
- The first graded run stopped after the K0 line on a `KeyError` (`dists` looked up `rho` where `readoff` writes `rho_halo`). No test-A number was printed. The fix was committed as c8ae07f78d before the rerun; it changes no rule, threshold or grid.
- Outputs: `dr4lit6_audit.out` / `.json`, `_MUTATE_M1`, `_MUTATE_M2`.
- **Departure D1, disclosed.** Addendum A1 did not say how g_R and g_z are weighted against each other. The script divides each by the truth's weighted RMS, so the vertical force is not swamped by the much larger radial force.

## Test A: Khoperskov-family proxy fitted to form B's flattened field PD (census s = 1, stellar weights)

Distances are from Khoperskov et al.'s headline values.

| | ρ_halo(8.2, 0) | Σ_disc(R₀) | Σ(\|z\|<1.1) | v_c(8.2) |
|---|---|---|---|---|
| Khoperskov et al. | 0.0117 ± 0.0008 | 30.5 ± 6.1 | 66.0 ± 4.5 | 236.8 ± 2.1 |
| fit to form B PD, canonical | 0.00133 (d 13.0) | 101.9 (d 11.7) | 91.3 (d 5.6) | 211.0 (d 12.3) |
| fit to form B PD, alt | 0.00246 (d 11.6) | 96.3 (d 10.8) | 94.3 (d 6.3) | 216.8 (d 9.5) |

Across the five census variants:
- the fitted ρ_halo runs 0.0013–0.0026 (d 11.3–13.0);
- Σ(1.1) runs 84–101 (d 4.1–7.9);
- uniform weights give ρ_halo 0.0041–0.0051.

The best-fit nodes sit at the grid edge: halo r₋₂ = 30 kpc, thick-disc R_d 4.05–4.4 kpc, h = 1.2 kpc.

## Control and mutations

| Check | Result |
|---|---|
| K0 | **PASS.** A family member is recovered exactly: ρ_halo 0.010000, Σ_disc 30.000, at the true node. |
| M1 (no phantom) | **Bites.** The fitted ρ_halo is ≤ 6.6e-5. Σ_disc comes back 44.9 against the census stellar 47.2. |
| M2 (round RM-φ cold part) | **Does NOT bite.** The fitted ρ_halo is 0.00169 (canonical) and 0.00259 (alt), against DR4LIT8's spherical equivalents 0.00670 and 0.00757: 75 % and 66 % low. |

M2 means that even a literally spherical cold component is mostly absorbed by the free, edge-hitting thick disc. A force-only fit inside 9.2 kpc cannot tell a round halo from a thick, extended disc. Khoperskov et al. tie their discs to the tracers' own density and kinematics, and this proxy does not. Its ρ_halo is therefore **not** a stand-in for theirs. The frozen word stands as computed, but test A's density column decides nothing.

## What survives (post hoc reading; the numbers are the graded run's)

**1. Disc absorption does not rescue form B.** If the flattened phantom goes into the discs, the fitted disc surface density comes out at 85–115 M☉ pc⁻² across the census variants against Khoperskov's 30.5 ± 6.1. If it goes into the halo, DR4LIT8's 6σ applies. Either way the local mass budget is wrong.

**2. The cleanest like-for-like row is the vertical column.**
- Form B's flattened field gives Σ(|z| < 1.1 kpc) = 91.3 (canonical) and 94.3 (alt). That is 5.6σ and 6.3σ above Khoperskov's 66.0 ± 4.5.
- This quantity is set by the vertical force, which the kinematics measure most directly, and does not depend on the halo/disc split.
- It matches CFG553's sealed PD band (84.6–95.5 / 89.2–100.3).
- MWB1 reads P1_Kz11_R0 as NO VERDICT only because the kill bracket also contains the round readings RM-v (68.3–79.9) and RM-φ (64.8–75.8), which Khoperskov's value sits inside.
- So the data favour the round reading of the law's halo near the Sun over the flattened PD field. They do not rule out form B as a whole.

**3. Errors (test B).**

| Added systematic (M☉ pc⁻³) | 0 | 0.001 | 0.002 | 0.003 |
|---|---|---|---|---|
| d from DR4LIT8's spherical equivalent, canonical | 6.25 | 3.90 | 2.32 | 1.61 |
| same, alt | 5.16 | 3.22 | 1.92 | 1.33 |

The local-density exclusion leans on the statistical-only error. A systematic of 0.002 brings it under 3σ. Published local dark densities spread by about that much.

**4. Extrapolation (test C).**
- Khoperskov's V_c(20 kpc) = 224–226 km/s does not qualify: their sample reaches about 9.2 kpc from the Sun. No interval is given for it at 20 kpc, so the script uses a nominal 1 km/s; its distances (20σ canonical, 13σ alt from form B's RM-v band) are only indicative.
- Dillamore et al.'s 214.9 ± 3.5 km/s, which does qualify, sits 2.9σ (canonical) and 0.8σ (alt) from the band.
- Dillamore's value is 3.5σ above the record's self-built DR4 value of 202.5 km/s.
- PHAN1's "nothing fits both curves" leans on the extrapolated number. With the qualifying one, the alt footing's band agrees.

## Reading

- DeepSeek's direction is right: near the Sun, form B's fully flattened field PD puts too much mass in the disc plane for Khoperskov's DR4 fit.
- Its strongest form is the vertical column (5.6–6.3σ, independent of the split), not the local dark density. The density version depends on the split and on statistical-only errors.
- PHAN1's V_c(20 kpc) argument should use Dillamore's qualifying 214.9 km/s, not Khoperskov's extrapolated 225. With 214.9 the alt footing is consistent with the band and the canonical footing is 2.9σ off.
- Whether the round reading (RM-v / RM-φ) or the flattened PD field is form B's prediction near the Sun is the record's own open choice. The sealed bracket carries all three. Carl's call, not this lane's.

## Lean

`AuditWord.lean` builds with exit 0, axioms {propext, Classical.choice, Quot.sound}. It proves four theorems:
- the HOLDS rule excludes DISSOLVES;
- the graded distances give HOLDS;
- the vertical-column tension exceeds 5σ;
- M2's 74.7 % misses the 15 % line.

The false twin `AuditWord_MUTATE.lean` fails (exit 1).
