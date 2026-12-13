# QW6_SLACS_SERSIC_IMF · SOURCES

Record inputs, read-only, as pinned at run time. No network. Every path below is repo-relative; the lane
writes only inside `qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/`.

## The record's theory and machinery

| item | path | use |
|---|---|---|
| `F[C,Q]`, `W(p)`, the fixed-`Q` Dirichlet statement, the second variation | `astra_63_push/THEORY.md` | the functional and its class (§4 of the criteria) |
| the record's law `T = nu(y)`, `nu = 1/2 + sqrt(1/4 + 1/y)` | `astra_63_push/THEORY.md`; `qwen_4_push/AGENTS_2026_11_29/SLX1` (`5ae71b2c0d`) | `T`, `Q`, the point-mass limit |
| the charge `Q_rec`, the shell layout, "the debit starts at 1" | `astra_63_push/compensated_results.json`, `astra_63_push/compensated.json`, `astra_63_push/ONE_SHOT.md` | the cap `X` and the record's conventions |
| the committed node machinery (run unchanged, `mu = 198/Mpc`, `x_ta`, `eta`, `X`) | `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py`, `rgk1_layout.npz` | `node()` per footing and mass |
| the record's charge/carrier construction (`Mph`, the law branch, the cap) | `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/scripts/qw5mvl_common.py` (`19349cbf6b`) | imported READ-ONLY (constants, geometry, `Mph`, `law_profile`, `member_stored`, `slacs_lenses`, the projection cross-check) |
| the point-baryon origin lemma (`q2 = 1` cusp, `c4 < 0`) | `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH` (`0ee9ada7cc`), `QW5_CARRIER_NONHELD` (`68a731632c`) | the no-go this lane tests |
| the member's `f_DM(<R_E)` = 1.0964%/1.1424% and the record-side 10.27%/11.77% | `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS` (`19349cbf6b`) | controls A1/A2 |
| SLX1's registered 25.2/28.0/17.7/20.0% and the frozen data medians | `qwen_4_push/AGENTS_2026_11_29/SLX1` (`5ae71b2c0d`) | control A4 and the targets |
| the N1 `mu_eff^2 ~ rho_c` hypothesis (`p = 3/2`) | `qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT` (`5d342945ed` family) | the N1 arm |
| the ceiling and the G10c row | `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md`, `WAVE5_STATUS.md` | the dispatch context |
| the lane dispatch | `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md`, lane 3 | the frozen question |

## The data (read from the record, never from memory)

| item | path | check |
|---|---|---|
| 70 SLACS lenses (Auger+2009): `z_l`, `z_s`, `R_E` (V), `Re(B/V/I)`, `Mass` (`M_E`), `F_c`, `F_s`, `logMc`, `logMs` | `real_research/data/slacs_auger2009_lenses.tsv` | sha256 `d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d`; N = 70; A6 |
| Auger's cosmology for the arcsec-to-kpc and `Sigma_crit` | inside `qw5mvl_common.slacs_lenses` / `slacs_sigma_crit` | M_E geometry +0.0007 dex, scatter 0.0032 dex (A6) |
| SPARC: the median `R_d` / mass scale for the A8 bound | not read as a table; the bound uses a SPARC-like exponential profile `M_* = 1e10 Msun`, `R_d = 3 kpc`, stated as such | A8, D7 |

## The frozen data values (as frozen; not re-fitted here)

- `f_DM,obs` = 60.5% Chabrier (50.0-67.0), 31.0% Salpeter (10.0-41.0), 70 lenses (SLX1, `5ae71b2c0d`).
- The IMF identity: `1 - (1-0.310)/1.75 = 0.6057142857`, α_IMF = 1.75 (the task's stated premise; the
  table's own `F_s/F_c` median is 1.7664, printed as the empirical diagnostic).
- The record-side and member values used by A1/A2 are QW5_MEMBER_VS_LENS's committed per-variant medians.

## Constants and geometry (the record's, frozen, from `qw5mvl_common`)

`G = 6.674e-11`, `c = 299792458`, `MSUN = 1.989e30`, `KPC = 3.0857e19`, `MPC = 3.0857e22`;
`z_l = 0.3`, `z_s = 1.0`, `D_eff = 0.787842292265392 Gpc` (`DEFF`), `L = 3.405702283363153 Gpc` (`LPATH`);
`a0 = 9.3603e-11` (canonical) / `1.1312e-10` (alt) m/s^2; `mu = 198/Mpc` (MKV1); `kappa_bg = -2.3215000734e-02`
canonical / `-3.3905328634e-02` alt.

## What this lane did NOT read

Any FRIDA / HUD / cluster table (the HUD half of G10c is another lane's); any external catalogue; the
network. The `_scratch/` JSON working files are untracked and not part of the record.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
