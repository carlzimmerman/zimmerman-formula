# DR4LIT7 — word: **DR4LIT7-SCORED**

Lane `deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score`. Information only. No gate word
moves; κ = ½, the share 5.41 and L* stay FITTED; footings never pooled. Charter `FROZEN_CRITERIA.md` inherited
verbatim from `closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/` and committed alone here first (b3bd272a1b).
Nothing is adopted.

## 1. The labels (MWB1's own, unedited scorer, both footings)

| row (value ± σ as read) | canonical | alt |
|---|---|---|
| `P3_rho_dark_Msun_pc3` — 0.0117 ± 0.0008 M⊙ pc⁻³ (Khoperskov et al., abstract) | **EXCLUDED (vertical)** | **NO VERDICT FOR FORM B** |
| `P1_Kz11_R0` — Σ1.1 = 64.5 ± 2.75 M⊙ pc⁻² (Khoperskov et al., Table C.1, slow) | **NO VERDICT FOR FORM B** | **NO VERDICT FOR FORM B** |
| `P2_Vc_R0` — 236.8 ± 2.1 km s⁻¹ (Khoperskov et al., abstract, R_ref = 8.2 kpc) | **NOT DIAGNOSTIC** | **NOT DIAGNOSTIC** |
| `P2_V20` — 214.9 ± 3.5 km s⁻¹ (Dillamore et al., Table 2) | **NOT DIAGNOSTIC** | **NOT DIAGNOSTIC** |

**P3 caveat, printed beside every P3 label (charter §5).** Khoperskov et al. fix the dark halo as a spherical
Einasto profile, axis ratio **q = 1** (Table 1 Notes, p. 5). Under form B the extra field near the Sun comes from a
flattened phantom component (in-plane phantom density about 0.44 ρ_b; DRX1 rank 4). A spherical-halo fit to a
flattened source need not return the in-plane phantom density, so the P3 row may not be like for like. The caveat
does not change the label; the frozen rule applies as it stands. Whether a spherical-halo local density is the
quantity CFG553 sealed is a question for Carl. The shape-independent column is P1_Kz11_R0, same line: NO VERDICT.

Per-solution P3 labels, scored separately as information (not pooled; `dr4lit7_score_solutions.out`):
slow-bar solution 0.0118 ± 0.00065 → EXCLUDED (vertical) / **EXCLUDED (vertical)**;
fast-bar solution 0.0116 ± 0.0007 → EXCLUDED (vertical) / NO VERDICT FOR FORM B.
So on the **alt** footing the P3 label depends on which bar solution is used (primary and fast: NO VERDICT; slow:
EXCLUDED, its 68% interval being tighter). The primary row label is the abstract value's, as the charter requires.

## 2. What was read verbatim and what was inferred

Read verbatim, twice and independently (arXiv PDF text via `pdftotext -layout`, and arXiv HTML v1), with file,
section and table recorded in `VALUES.md`:

- Khoperskov et al., arXiv:2612.26826 (16 Dec 2026): abstract p. 1 (ρ_DM, v_c, R₀ = 8.17 +0.03/−0.05 kpc);
  Table C.1 p. 17 (both solutions: ρ_DM, v_c(R_ref), Σ1.1, R₀, M(<20 kpc)); Table C.2 p. 18 (dvc/dR, ρ(z=0),
  M(<40 kpc)); Table 1 Notes p. 5 (q = 1, R_ref = 8.2 kpc); §2.4 p. 2 (tracers to 9.2 kpc); §4.3 p. 9 (errors
  "do not include systematic errors"); Appendix D p. 17 (curve 232–237 km s⁻¹ at 6–12 kpc, 224–226 at 20 kpc).
- Dillamore et al., arXiv:2612.25297 (15 Dec 2026): abstract p. 1 (Ω_b, M(<20 kpc)); Table 2 p. 8 (v_c(20 kpc) =
  214.9 +3.4/−3.6, v_c(R₀) = 233.7 +5.5/−5.3); §5.1 p. 9–10 (best constrained at R ≈ 15–20 kpc; "unable to
  constrain the local circular speed"; poorly constrained beyond ≈ 20 kpc); §2.1 p. 2 (R₀ = 8.277 kpc).

Transformations only, each declared by charter §3: asymmetric errors symmetrised by their mean; Σ1.1 taken as the
paper defines it (K_z(1.1 kpc)/2πG); σ_sys = 0 where the paper says its errors exclude systematics. No model
summary supplied any number. No unit conversion was needed.

Not scored, and why (full detail in `SCAN.md` Table B):
Khoperskov `P2_V20` (model curve at 20 kpc; sample stops at 9.2 kpc — Q5), `P5_*` (extrapolation), the slopes
(no curve points in the window), `P4_sigz_thin_R0` (no σ_z number), `P3_rho_tot_mid` (ρ(z=0) = 0.105/0.113 with
no error). Dillamore `P2_Vc_R0` (the paper says its posterior returns its prior of 234 ± 6), the slopes, `P5_*`
("an extrapolation of the model beyond the maximum apocentre"), `P1`/`P3`/`P4` (no such value in the paper).

## 3. The scorer

`closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py`, unedited, sha256
`661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd`. Run from its own folder:

- `--selftest` → **SELFTEST ALL PASS**, exit 0 (C1–C6 and C7b; C7 printed "FAILED AS FROZEN (A1: information)" as
  sealed, not setting the exit code).
- `--score mwb1_khoperskov_2612.26826_primary.json mwb1_dillamore_2612.25297.json` → stdout in
  `dr4lit7_score.out`, exit 0. The COMMON line equals the primary labels above.
- Hash gates accepted: sealed CFG553 `f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9`, decision
  `f060081b6fe77b3555539f178026cf4192040d917626525750e2fc86951da667`.
- Mutations, each bit: M1 `MWB1_MUTATE=1` → exit 1 DETECTED (`dr4lit7_M1.out`); M2 planted P3 at the canonical
  RM-v band centre → NO VERDICT FOR FORM B (`dr4lit7_M2.out`); M3 planted 10σ below the bracket → EXCLUDED
  (vertical) (`dr4lit7_M3.out`).
- Lean `DR4LIT7_MW.lean`: exit 0, no warnings (`DR4LIT7_MW.out`); axiom trace only propext, Classical.choice,
  Quot.sound (`DR4LIT7_MW_axioms.out`); the false twin `DR4LIT7_MW_MUTATE.lean` fails at the flipped inequality,
  `⊢ False` (`DR4LIT7_MW_MUTATE.out`).

## 4. What this says for form B

**Yes — one third-party DR4 analysis excludes form B, on one row and one footing only.** Khoperskov et al.'s local
dark-matter density 0.0117 ± 0.0008 M⊙ pc⁻³ sits **3.61σ** above the nearest canonical member band (RM-v
0.008169–0.008815 M⊙ pc⁻³; the next are RM-phi and PD, further still), so `P3_rho_dark_Msun_pc3` reads
**EXCLUDED (vertical) on the canonical footing**. The measured value is about 1.38× the canonical band centre.
On the alt footing the same value sits 2.34σ above the RM-v band (0.009093–0.009830) and the row reads
**NO VERDICT FOR FORM B**. With the slow solution's own 68% interval the exclusion also holds on alt (3.03σ).

Everything else is silent, not favourable. No row reads FRAMEWORK-SUPPORTED, and no row reads SUPPORTED under the
vertical rule by construction. `P2_Vc_R0` (236.8 ± 2.1) and `P2_V20` (214.9 ± 3.5) both sit within 2σ of both the
RM-v and the NFW bands, i.e. NOT DIAGNOSTIC: on the error bars these DR4 analyses publish, the in-plane rows
cannot separate form B from NFW. `P1_Kz11_R0` (Σ1.1 = 64.5 M⊙ pc⁻²) falls inside the union bracket on both
footings → NO VERDICT FOR FORM B. The amplitude of this result is therefore narrow: one kill-direction flag on
the canonical footing's vertical density row, and that flag is exactly the one carrying the q = 1 caveat.

## 5. What is not settled

- **Whether the P3 kill is like for like.** Khoperskov et al. infer ρ_DM inside a q = 1 spherical Einasto halo.
  Form B's near-Sun extra field is flattened. The 3.6σ canonical exclusion is a statement about a spherical-halo
  dark density; whether that is CFG553's sealed quantity is an owner question, not something this lane may decide.
- **The alt-footing bar-solution dependence.** The primary label on alt is NO VERDICT, but the slow solution's own
  interval gives EXCLUDED. The charter's rule (primary = abstract value) is followed; the ambiguity is recorded.
- **The P2 vector row.** Neither paper tabulates a rotation curve with per-point errors that MWB1 can ingest
  (Khoperskov: a model curve described in text and Fig. D.1; Dillamore: Fig. 7 only). The vector row stays
  unscored, so the strongest in-plane test MWB1 has was not exercised on DR4.
- **P4 and P5.** No verbatim σ_z value in either paper; no DR4 halo-tracer V_c(30–60 kpc) in the window that
  qualifies. The halo rows remain untested on DR4 by third parties.
- **Scan completeness.** The scan is the arXiv API `all:"Gaia DR4"` index for 2026-12-08…2026-12-20 (71 papers)
  plus the eight charter topic queries. A paper that never mentions "Gaia DR4" in its metadata would be missed.
- **Not a gate.** No gate word moves. This is information for the card, and κ = ½ stays FITTED.

## Files

`FROZEN_CRITERIA.md` (inherited, committed alone first), `SCAN.md`, `VALUES.md`, the four measurement JSONs
(`mwb1_khoperskov_2612.26826_{primary,slow,fast}.json`, `mwb1_dillamore_2612.25297.json`), the two M-mutation
JSONs, `dr4lit7_score.out`, `dr4lit7_score_solutions.out`, `dr4lit7_M1.out`–`dr4lit7_M3.out`, `DR4LIT7_MW.lean`
/ `_MUTATE.lean` / `_axioms.lean` and their `.out`, this file.
