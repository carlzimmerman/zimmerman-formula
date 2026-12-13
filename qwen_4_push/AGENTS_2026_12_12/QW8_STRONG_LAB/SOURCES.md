# QW8_STRONG_LAB — SOURCES

Every record file read, with the commit pin obtained from `git log -1 --format=%h -- <path>`
at the time of the run. Nothing was edited. Paths are repo-relative.

## The question and the house rules

| file | pin | what was used |
|---|---|---|
| `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` | `f6b9c00084` | item 28, the lane spec (three tiers) |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house rules: words, footings, commit discipline, deliverables |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave 5 dispatch, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `d30fca686f` | lane list (QW8_STRONG_LAB running), gate numbers |

## Tier (a)

| file | pin | what was used |
|---|---|---|
| `fable_independent_2026/L88_GW_POLARIZATION.md` | `e9b7545525` | the action of the branch; M4b "matter minimally coupled → no scalar charge"; M4c "radiation-zone amplitude ∝ F_Q uncomputed" |
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md` | `a889e7715b` | channel table CH1–CH5 (only the kinematic label flux is non-zero; zero at a material surface); shift-symmetry argument |
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/minterm.out` | `a889e7715b` | part 2: `S_Sigma = int 4 pi x^2 J_s d_x theta`, shift residual `0`; part 4: the seven costs |
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | the action `S = int dtau {F[C,Q] + int dlambda [Xdot^2/2 - (1+lambda)/X]}`, `W(p)`, `C_r = 4 pi r^2 rho/M` |
| `qwen_4_push/AGENTS_2026_12_12/MASTER_CARD_2026_12_12.md` | `a3e316fc83` | P_EX / P_DON are postulates (the minimal term is not in the record's action) |
| `closure_2026_12_10/BHS1_black_hole_solution/RESULT.md` | `5d86eb3910` | 4f: "baryons alone make no charge", `C = 0`; 3f: shadow/photon sphere; 5c: QNM OPEN |
| `covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous.py` | `aa113a5e96` | PSR dict: J0737 `Pb = 0.1022515592973 d`, `M = 2.587052`; B1913 `Pb = 0.322997448911 d`, `M = 2.828378`; `GMSUN = 1.32712440018e20` |
| `covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous_results.json` | `aa113a5e96` | K7: `frac_Pbdot_precision = 6.3e-5` (J0737) and `1.6e-3` (B1913), the reference `a_m`, the `src` strings |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths_tables.out` | `9364cf72fe` | row G3: `gamma - 1 <= 9.8e-14` can / `1.3e-13` alt; `beta - 1 <= 1.1e-12` |
| `fable_independent_2026/L135_ppn_solar_system_gate_pincer.py` | `69a27ca75b` | the LLR Nordtvedt gate `|eta_N| < 3e-4` (`GATE_ETA`) |

## Tier (b)

| file | pin | what was used |
|---|---|---|
| `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.json` | `5d86eb3910` | `SdS: Lambda r_g^2 (M87*) = 1.0045373880144221e-26`; EHT widths `0.17` (M87*) and `-0.08 ± 0.09` (Sgr A*, VLTI) / `-0.04 +0.09/-0.10` (Keck); `r_g` values |
| `fable_independent_2026/lean_2026/BHS1/Horizons.lean` | `5d86eb3910` | `shadow_b`, `shadow_b2`, `photon_sphere`, `killing_horizon`, `sound_horizon` |
| `closure_2026_12_10/BHS1_black_hole_solution/bhs1_axioms.out` | `5d86eb3910` | `BHS1.shadow_b`, `BHS1.shadow_b2` on `[propext, Classical.choice, Quot.sound]` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/QW5B7_Lambda.lean` | `17265a3dda` | `QW5B7L.exists_two_roots`, `kappa_closed`, `fL_eq_record`; `f = 1 - 2M/r - Lambda r^2/3` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/REPORT.md` | `51ff441cfd` | the certified SdS structure: two roots `2M < r_h < 3M < r_c < 3/sqrt(Lambda)`, `kappa_i = |3M - r_i|/r_i^2` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_LEAN_LAGRANGE/REPORT.md` | `54e4f9f8b2` | the carrier Lagrangian formulation and its scope (supporting context for the action) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md` | `599dac6cf8` | the master certificate's 25 conjuncts and 9 premises (context; nothing consumed) |

## Tier (c)

| file | pin | what was used |
|---|---|---|
| `argon_push/ARGON03_haloscope_audit_2026-10-15/haloscope_audit_results.json` | `b67fe1e3bb` | `m_native_eV = 0.002240116040689346`, `lambda_mm = 0.5534722138548095`, `nu_Hz = 5.416576487408699e11`, `G5_margin = 6.249676242527067e3`, `G2_exclusion_factor = 100`, `G5_eps_max_native = 6.249676242527067e-9` |
| `argon_push/ARGON03_haloscope_audit_2026-10-15/REPORT.md` | `b67fe1e3bb` | the E6 kill test: a 0.55 mm line at `eps = 1e-12` ⇒ CFG723 E6 dead ⇒ framework dead; a null bounds `eps < 1e-12` |

## Standing numbers used without recomputation

`a0` footings: canonical `9.360324825027975e-11`, alt `1.1312035414413022e-10` (both from
`bhs1_numbers.json`); `Z = 5.78881` (= `sqrt(32 pi/3)`, used only in control C2);
`GMSUN = 1.32712440018e20`; `G = 6.67430e-11`, `c = 2.99792458e8`, `hbar`, `h`, `e` printed in
`scripts/qw8_common.py`.

## External anchors (PROVISIONAL, stated from memory, no network)

- EHT shadow widths: `0.17` (M87*, EHT 2019 Paper VI / Psaltis et al. 2020) and `0.09`
  (Sgr A*, EHT 2022 Paper VI) — transcribed in `bhs1_numbers.json`, PROVISIONAL there.
- LIGO ringdown frequency precision `0.10` — PROVISIONAL, this lane.
- Sub-mm fifth-force anchors `alpha_EW = 1e-2`, `alpha_Cas = 1e-3` at `lambda ~ 0.55 mm` —
  PROVISIONAL, this lane; no committed record file carries them (DEPARTURES D4).
- Pulsar precisions `6.3e-5` / `1.6e-3` — record transcriptions (Kramer et al. 2021;
  Weisberg & Huang 2016), PROVISIONAL as transcribed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
