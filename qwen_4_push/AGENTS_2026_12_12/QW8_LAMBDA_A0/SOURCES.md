# QW8_LAMBDA_A0 — SOURCES

Every record file read for this lane, with the pin that fixes it. `commit` = the last
commit touching the path at the time of the run (`git log -1 --format=%H -- <path>`);
`sha256` = content hash when the working-tree copy is untracked and no commit pin exists.
Nothing outside this list is an input. No network was used.

| # | path | pin | what the lane used |
|---|---|---|---|
| 1 | `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` | commit `f6b9c00084` | pillar 30, L34-L39: the single-scale de Sitter Born–Infeld / Unruh–Verlinde action, the `Y/(c^2 Lambda)` forcing, the a2/subluminality/caustic cluster, and the kill line ("record it as an explicit single-scale postulate") |
| 2 | `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | commit `393f0a9049` | house rules; the law and the standing line L75 (`a0 = kappa c sqrt(G rho_Lambda)`, kappa = 1/2); deliverable list; commit discipline |
| 3 | `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | commit `6dfecff195` | wave rules and the 2026-12-12 termination line |
| 4 | `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/FROZEN_CRITERIA.md` | commit `94b4657039` | `W(p) = -|p| - ln(1-|p|)`, `W' = p/(1-|p|)`, `W'' = 1/(1-|p|)^2` (L93-L97); the V8 second variation; the eta ladder (citing `QW5_J_FORM` L63); the frozen-criteria format and the words |
| 5 | `argon_push/AG4_law_from_action/IDEA.md` | commit `f111b2d8d6` | Form B `gbar = g^2/(g+a0)` from the frozen S2 action (G2); the capacity family `K W_rem'(u) = u^2/(a0 - n u)` with n = 1 canonical and n = 2 the quadratic a0-line, a DIFFERENT theory (G3, T7); the `Sigma_max` 214/107 split |
| 6 | `deepseek_push/GF1_germ_flip/README.md` | commit `f99dadac6a` | `Z = 2 sqrt(8 pi/3) = 5.788810036...`; `Z^2 = 32 pi/3`; `a0 = c sqrt(G rho)/n`, `kappa = 1/n`, n = 2 committed; the tie an empirical closure; V4 OPEN (a structural origin of n = 2); the registers (`rho_c = 8.533238720309458e-27`) |
| 7 | `deepseek_push/GF2_closure_half/README.md` | commit `5b173a046b` | `sigma^2 = C/2 = v_flat^2/2`, `kappa := sigma^2/v_flat^2 = 1/2` exactly from the log branch + Poisson + stationarity; border 3: the vacuum coupling `a0 <-> rho_Lambda` is OUT of scope |
| 8 | `kappa_closure/README.md` | commit `937cca01bc` | k01 K2 (with Lambda free, no equation of the action relates a0 to Lambda; proven); k03 (`a0 = c^2/(2 pi L_dS)`, kappa = 0.461, "8.5 %"); k05 S1 (every pi in 32pi is Einstein's 8pi; content `1/kappa^2 = 4`), k05 R2 (natural vacuum constructions: 2.894, 1.447, 0.461, 4.19, 8.38; nearest 0.461); "kappa = 1/2 stays FITTED" |
| 9 | `closure_2026_11_12/KAP1_kappa_new_routes/FROZEN_CRITERIA.md` | commit `3116ad793b` | closed-route line 1 (`g_eff = sqrt(a^2+c^2H^2)-cH`, "Taylor 1/2", root `a0 = 2cH_Lambda`, "off by Z"); line 4 (dS surface gravity, ratio 1/Z); `T_lock kappa = sqrt(2/(3 pi)) = 0.4607`; `T_can`; the alt footing L11; the two kernels at L18 (law S `mu = x/(1+x)`, slow tail `mu = 1 - 1/sqrt(1+2x)`) |
| 10 | `STANDING.md` | commit `146b8ca2b9` (working tree also carries unrelated local edits in the header and DR4 blocks; the cited lines are identical in the commit) | L227-L229: reduced GH `a0 = cH_Lambda/2 pi = 8.6257e-11`, `kappa_DE = Z/4 pi = 0.460659`, `2cH_Lambda/a0 = 4 pi`, an EXTERNAL POSTULATE (A75: no hbar/k_B in the classical action; Unruh–DeWitt alone gives `cH_Lambda`, 16.7 sigma out); L375: `a0 = kappa c sqrt(G rho_DE)`, kappa = 1/2 fitted; L537-L545: Milgrom 1999 Eqs. 6-9 fixes `a0 = 2cH_Lambda`, Eq. (9) identically `g_obs^2 = g_bar^2 + a0 g_bar`, "2Z = 11.58x the value in use", the re-normalisation to kappa = 1/2 |
| 11 | `neon_push/sources/STANDING.md` | untracked working-tree copy, sha256 `c0bfa2496fe683ac275b669db87f6bcd62972d278c23c549e7d45b2db62dbd3a` | read first; the cited lines (L227-L229, L537-L545) are identical to the tracked root copy at pin 10 |
| 12 | `neon_push/sources/README.md` | untracked working-tree copy, sha256 `d2e6f829b6eb43b30f20cff7fb2940731a9511e735b496de7a5a58a683e4b82c` | L332-L345 credit/correction block: the same Milgrom/Pikhitsa/Klinkhamer & Kopp statement, "Not a derivation of the law, and not a derivation of its scale" |
| 13 | `qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/REPORT.md` | commit `dcf7e307da` | claim table S24: `a0 = 1/2 c sqrt(G rho_Lambda) = c^2 sqrt(Lambda/32 pi)`, a POSTULATE, kappa FITTED; S03 (the 32pi horizon is a PROVED NO-GO in SdS) |
| 14 | `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/qw5jf_form.py` | commit `84104fe09a` | L63 `ETAS = (10, 100, 1000, 10000)` — the eta ladder used in B3 |
| 15 | `qwen_38_experiment/T012_BETA_STABILITY.md` | commit `358768f02a` | DBI `K(u) = -M^4 + beta M^4[1 - sqrt(1-x^2)]`; `K'' > 0` and `c_s^2 = (1-x^2)/(3-x^2) > 0` for every beta > 0; beta = 1 interior; stability does NOT select beta (the precedent for B-BLIND) |
| 16 | `qwen_38_experiment/runs/t012_beta_stability.py` | commit `b062ad4a25` | the exact derivative and sound-speed formulas behind 15 |
| 17 | `qwen_38_experiment/KAPPA_LEDGER.md` | commit `b062ad4a25` | T001 route catalogue (the forced dS-thermodynamic coefficients, q = 2 / 1/(2 pi) / 2 pi, none in window); T007 GHY/bulk ratios |
| 18 | `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/REPORT.md` | commit `51ff441cfd` | read for the SdS horizon structure (two roots, `kappa_i = |f'|/2`) — CONTEXT ONLY; no number from it enters this lane |
| 19 | commit message of `03dd0463c` (ARGON 01) | commit `03dd0463c` | the kappa-modulus route CLOSED; "kappa stays FITTED"; `16/3 = Z^2/(2 pi)` recorded as a NON-CLAIM |
| 20 | `qwen_4_push/QW_MONKEY_LAB/T012_BETA_STABILITY.md`, `runs/t012_beta_stability.py`, `KAPPA_LEDGER.md` | untracked copies (sha256 `6e286bf6...`, `f2ec0fd4...`, `9c9eff61...`); verified IDENTICAL to the tracked `qwen_38_experiment` files at pins 15-17 | the working copies actually opened; the tracked copies are the pins |

Notes on pin quality:

- `neon_push/sources/` is untracked in this working tree (the same content exists tracked
  elsewhere for STANDING and the kappa_closure README; the `neon_push` copies were the ones
  opened). Where both exist, the tracked root copies were checked line-for-line at the cited
  ranges and are the pins quoted above.
- `qwen_4_push/QW_MONKEY_LAB/` is an untracked copy of `qwen_38_experiment/`; the tracked
  originals are the pins (15-17).
- No file was edited outside this lane's folder. Nothing was deleted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
