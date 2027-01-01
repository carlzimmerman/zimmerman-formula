# PRG1 sealed predictions for G16 data still to come

Sealed 2027-01-01 by lane PRG1 (criteria `FROZEN_CRITERIA.md`, committed alone in 092767da36, sha256
`895e441b4f24e486ca5db7fe7804947d553f9d82cac349609aa1aec55ec56c56`). **These files are the predictions that a future G16-P
grade reads, as they stand here.** A file whose sha256 differs from the one below is not the sealed one and does not count.
No measured acceleration, period derivative or vertical-force value of any data set was read to make them.
Canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, never pooled. kappa = 1/2, 5.41 and L* FITTED.

| file | kind | footing | rows | sha256 |
|---|---|---|---|---|
| `PRG1_PULSAR_PREDICTIONS_canonical.csv` | pulsar a_los, every model and row, value at d50 and band | canonical | 16,899 | `155853e027c8fffdf56de503570d50aaaf3b98e1dbb138ffc05ea920c7304fe1` |
| `PRG1_PULSAR_PREDICTIONS_alt.csv` | same | alt | 16,899 | `ddbba66c69b05c3421dbbf53adb1425dbf64cf2f67f01d4267afe4caf0d85ee2` |
| `PRG1_KZ_PREDICTIONS_canonical.csv` | K_z/(2 pi G) and Sigma(<z), R 4 to 16 and R0, 11 heights | canonical | 11,154 | `64ef5463c543374a2057a6dfe2500703a25f91d10ee5e8afa7f32c19364c6580` |
| `PRG1_KZ_PREDICTIONS_alt.csv` | same | alt | 11,154 | `4d47a7b3bb79654471319a56b246a1008433af430b403d84fb589bfc35f90ac6` |
| `PRG1_PULSAR_POWER_canonical.csv` | gaps, band, needed precision, forecast, PL1 flags | canonical | 393 | `5609d54a144ea1abd63bfd56c97a46febafc9c36880b6ffd6cb9ce784ba2ff02` |
| `PRG1_PULSAR_POWER_alt.csv` | same | alt | 393 | `423842cd28dc123f0d077be89acf3c6be4864305070b7accccda49ca5ccd1959` |
| `PRG1_PULSARS_INPUT.csv` | the 393 pulsars: position, distance rule, d16/d50/d84 | both | 393 | `067d9eb0513fb3d2b2c29ffa0d5825b051ceb48a6c49e0a2bb9486d0474a3e61` |
| `PRG1_PULSARS_EXCLUDED.csv` | the 178 dropped rows and why | both | 178 | `8b38c8f3034c0b0b71e36fbce40f193c7ec465cf90dac48f433697f0dcba6f71` |
| `prg1_atnf_input.csv` | the parsed ATNF fetch (listed columns only) | both | 571 | `0de99dde8a4315e21adda40ed93307b4867c26a06d70b38cf0500bbe4b3e7a64` |
| `prg1_odf1_potentials.npz` | ODF1's solved potentials, five rows, both footings, and Newton | both | | `3f50916b30290711cb57068496790f037f6b8a59a8b835f87ed0eb18258cc162` |

**How a grade reads them.** Pulsar: match by `name`; use `alos_d50` of each (model, baryon_row) on the footing graded;
the band `[band_lo, band_hi]` is the spread from the distance alone. If the paper's own distance differs from this
file's d50, the grade re-evaluates the same code (`prg1.py`, unchanged, at this commit) at the paper's distance and says
so; the sealed values are printed beside. Models: `ODF1` (the fixed flattened shape, five rows: `mcm` and the four census
rows), `RMv`, `RMphi`, `EF` (the record's exact field, no eps), `H_M085` to `H_M138` (the predicted halo), `N` (Newton on
baryons, beside), and `*_info` on McMillan (information). K_z: match (R, |z|); `Kz_over_2piG` and `Sigma_lt_z` in Msun/pc^2.
The minimum-power line PL1 to PL3 (criteria section 6) is a proposal until Carl adopts it.
