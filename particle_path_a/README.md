PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# particle_path_a/: the quarantined Path A lanes

This folder holds every Path A file and nothing else. Path A makes the 5.41 x baryon component a **dark medium** with
its own dynamics (for example a two-phase superfluid condensate), with its phonon sector written in the record's
Legendre form P.A - W(K|P|) and the Pi^6 screen. The owner lifted the no-particle rule (NOGO1's H11) for these lanes
only: `closure_2026_11_30/OWNER_DECISION_2026-11-30_PATH_A_PARTICLE_LIFT.md` (commit 7587ff090e).

## How it is kept apart (copied from the owner decision of 2026-11-30)

- Every Path A file lives under `particle_path_a/`, at the repository root, and nowhere else. No Path A file goes into
  `closure_*`, `neon_push/`, `campaign_*` or the briefing pages.
- Every Path A file starts with the banner line: "PATH A, a quarantined lane: the no-particle rule is lifted here only
  (owner decision 2026-11-30). Nothing here is the framework's theory."
- Lane ids carry the prefix PA (PA1, PA2, ...). Commit subjects start "PATH A (quarantined):".
- Inside Path A, the component is called the **dark medium**, never cold dark energy. Outside Path A, the record's
  names and rules are unchanged: cold dark energy is a gravitating field component, never a particle.
- No scorecard row, STANDING.md block, README block, paper or briefing page quotes a Path A number as the framework's.
  A Path A result is reported only as a Path A result.

## What this means for a reader

- A Path A pass is not an adoption. Adoption would need a separate owner decision.
- The adopted theory (v3s, form B, rule 6 as adopted), the scorecard and every frozen criterion are untouched by
  anything in this folder.
- The usual method holds: criteria frozen and committed alone before any number, both footings (canonical
  a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled, known answers, wrong twins, Lean certificates, POST HOC kept
  apart.

## Lanes

| id | folder | question |
|---|---|---|
| PA1 | `PA1_phonon_sector_triage/` | Feasibility triage on paper: can a Legendre + Pi^6 phonon sector of a two-phase dark medium be healthy, give the a0 law, pass Cassini and MICROSCOPE, leave a pressureless medium at z = 1100 and in hot clusters, and say what fixes a0? |
| PA2 | `PA2_local_phase_rule/` | Candidate R in the reverse phase order with a local rule (condensed where T_medium(r) < T_c(rho(r)) of an ideal Bose gas; new constant: the medium's mass m). Does one m pass QX28's ellipticals, X-COP and groups gates together, keep the galaxies on the law, and stay entropy-consistent and dust-like early? |
| PA3 | `PA3_two_phase_day_one_gates/` | As a class, can a two-phase dark medium pass the hot-system gates with one phase rule (rho > C sigma^n, or Newtonian acceleration below g_c) and few constants while unlike baryonic matter, and what do its core's own gravity (P5) and lensing (P6) do? Word: NO RULE IN THIS FAMILY SORTS THEM (both footings) |
| PA4 | `PA4_vacuum_scale_coincidence/` | Postulate that the dark medium's superfluid scale is the dark-energy scale (Lambda_s^4 = rho). With alpha fixed by a0 and m by QX28's K_min, does it reproduce the record's other numbers (v*, L*, the core, the early-universe Jeans line), or contradict them? |
| PA5 | `PA5_pauli_limited_fermion_medium/` | A light fermion dark medium limited only by the Pauli phase-space ceiling: does one m_f keep SPARC on the line, supply X-COP, ellipticals and groups, and match one thermal species' abundance? Word: GALAXIES AND CLUSTERS PULL APART (both footings; gap 1.20 / 1.11 in m_f, the ellipticals binding); abundance mass 11.25 eV outside; Delta N_eff exceeded by 3.33; early universe fails by 70 |
| PA6 | `PA6_action_grammar_kill_cascade/` | A typed action grammar (12 classes, 115 genomes per footing) pushed through a tiered kill cascade with no gate left out; every grader first reproduces the record's own words (form B, PA3, PA5). Word: NOT DECIDED (both footings). 107 genomes fail by computation and 1 by rule only; 7 cold dark-medium genomes have no fail, but their galaxy predictions need a forward halo compiler the record does not have; KiDS beyond 0.5 Mpc, wide binaries and gas-rich LSB discs have no compiler, so no genome could clear Tier 2 and the held-out half was never read. Seed-4 audit: a Weyl-squared infrared operator leaves FLRW untouched but has no acceleration scale; the chi_W scalar is the potential depth times 4 sqrt(3)(1 + ln(r / r_s)). The word speaks only for this grammar and these compilers. |
| PA7 | `PA7_forward_halo_compiler_sparc/` | The forward halo compiler PA6 named as missing: each SPARC galaxy gets a dark-medium halo from frozen published population relations and its baryons alone (no per-galaxy fitting, no use of its own kinematics), graded by the record's SPARC grader on the training half (89 galaxies). Word: D (collisionless cold dark medium, NFW): NO REGISTERED ROW PASSES ON HALF A (8 trusted cells, rms 0.0956 to 0.1268 against 0.0660; 0 of 50 Monte Carlo draws pass in any row); form B law-only on the same galaxies reads 0.0507 / 0.0517 and PASSES. DS (self-interacting): NOT EVALUABLE, its grader NOT TRUSTED (the zero-cross-section check missed its 1e-6 tolerance; information rows 0.0911 to 0.1198). DB, F, S: NOT EVALUABLE (no compiler). Half B unread. Information only, POST HOC: with the halo mass set from the galaxy's own flat velocity the same NFW shapes read 0.0478 to 0.0514; per-galaxy fitted, 0.0249. Relation coefficients PROVISIONAL. PA6 stays NOT DECIDED. A pass or a fail here adopts nothing. |
| PA8 | `PA8_self_interacting_halo_regrade/` | The self-interacting dark medium (DS) re-graded on SPARC half A through one radial path shared with D, on all 91 mass-to-light values, so the zero-cross-section limit returns D by construction (difference 0.0); physics inputs as registered in PA7. Word: DS NOT EVALUABLE (grader not trusted): all 16 rows break the 2 % convergence rule (4.5 to 15.8 % of cases, in baryon-dominated discs at high mass-to-light), and the mock's injected 0.20 dex scatter came back as 0.290 against the registered 0.15 to 0.25. Information only: no DS row reads under 0.0660 (zero-scatter 0.0911 to 0.1251; lowest Monte Carlo 16th percentile 0.0883); form B law-only on the same galaxies 0.0507 / 0.0517. POST HOC: with the halo mass set from the galaxy's own flat velocity the DS rows read 0.0505 to 0.0523. Half B unread. PA6's DS cell stays NOT EVALUABLE and PA6 stays NOT DECIDED. Adopts nothing. |
| PA9 | `PA9_kinetic_polarization_kill_test/` | Kill test of a pasted third-party candidate (the record's law modulated by the dark medium's velocity dispersion, s = sigma_m^2 / v*^2 with v* = 669 km/s, the pasted text's number; corrected by departure D2: it is the record's canonical crossing speed v*(0) = 668.53 km/s, alt 807.93 km/s), in its two simplest zero-parameter forms, on record data only: SPARC discs through the record's grader, 106 gas-rich ultra-diffuse galaxies, 7 X-ray ellipticals, 7 X-COP clusters law-only; s from each system's own model speed; the medium's density set to zero inside bound systems. Word: S1 (a0 -> a0 (1 + s)) KILLED (U, E, C) on both footings; S2 (law excess x (1 + s)) KILLED (U, E, C) canonical, KILLED (U, E) alt. Discs still pass (0.0555 to 0.0563). s is about 0.01 in discs and the faint class, 0.12 in ellipticals, 0.8 to 2.6 in clusters, so only clusters move (canonical +0.467 -> +0.347 / +0.177; alt +0.435 -> +0.302 / +0.089); the faint class stays at -0.61 / -0.65 (any s >= 0 raises the prediction), ellipticals at +0.17 to +0.20. Form-free Part 1 (systems matched in baryon acceleration and size): NOT EVALUABLE (its planted control misbehaves at the 0.2 dex window); information only, discs minus the faint class +0.62 +- 0.04, discs minus ellipticals -0.23 +- 0.10. Data reading at equal strength: the faint class's speeds are line widths with one assumed tilt; the ellipticals are 7 systems on Kroupa masses. Not graded: Solar System, wide binaries, the medium's dynamics. A kill of two simple forms is not a kill of every form. D2 (post result, 2026-12-07): with each footing's own v*(0) the words are KILLED (U, E, C) for S1 and S2 on both footings (alt S2 clusters +0.232, not +0.089, which came from running alt at the canonical speed); the frozen words stand beside. |

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
