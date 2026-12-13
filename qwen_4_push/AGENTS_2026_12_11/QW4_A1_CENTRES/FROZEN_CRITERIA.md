# QW4_A1_CENTRES · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Lane QW4_A1_CENTRES, qwen_4_push wave 2026-12-11. **Claude's ranked question A1**
(`qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md`, commit `2e87fa3096`): *where does the extra mass
in the centres of massive systems come from?* Information only: **adopts nothing, changes no gate word**. kappa = 1/2,
5.41 and L* are FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. No
network; only record inputs on disk; no raw data committed.

## 1. Scope (frozen)

IN:
1. **The exhaustion map.** Every mechanism class *derivable from action (A)'s own fields* — the metric, the clock
   tau (Q, n, A), the polarization P (|P|, Pi), the multiplier lam, and the constants mu, gamma, K — with its exact
   record verdict and its cite. A class with no (A)-origin is listed separately as a new assumption, and says so.
2. **At most two genuinely untried attempts**, each with numbers, decided by the thresholds frozen here:
   - **A1-CLK** — the clock's own velocity/stress sector beyond STV1's keyed form: the saturation bound of the
     clock's density slot and the mu it would require.
   - **A1-TL** — a two-length structure fixed by the action (mu r), tested as the whole **monotone-key family**:
     any mechanism whose amplitude is a monotone function of a variable that is monotone in radius inside one system.
3. **A scoped verdict** — either NEW MECHANISM DERIVED (graded rows) or SCOPED NO-GO for the named class, and the
   named open step.

OUT (named for the next wave): any second-order slip computation (SLP1's open steps); any fit of a new free function
or coefficient; any regrade of a gate; any adoption; any Lean re-proof of SRA1/TPS1/SLP1.

## 2. Read-only inputs (pins in SOURCES.md at run time)

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (393f0a9049); `instructions_from_claude/01_OPEN_QUESTIONS.md` and
  `02_SETTLED_DO_NOT_REDO.md` (2e87fa3096).
- **Anchors:** `closure_2026_12_11/MMR1_missing_mass_ratio/` (RESULT.md, mmr1_main.json, mmr1_clusters.json;
  6e95a92327). `closure_2026_12_11/SLX1_strong_lens_fdm/` (5ae71b2c0d).
- **The action and its static reduction:** `SRA1_static_reduction_from_action/` (1897c6f44e),
  `TPS1_two_potential_static/` (1165c5e576), `SLP1_radial_slip/` (5e1eaeef71), `DRV1_derivation_spine/`
  (d1ed594f3e),  `FPC1_first_principles_chain/`, and the record chain (`fable_independent_2026/lean_2026/`).
- **The settled negatives:** `FXG13_g13a_fix/` + A4/A5/A6 (15b34ad998), `FDP1_field_depletion_cost/` + A1/A2
  (35a2a6c817), `CCC1_core_concentrated_cold/` (97a08d0ad6), `STV1_velocity_keyed_stiffness/` (f5c66c9c72),
  `OSP2_local_density_key_overlap/` (670292cbce), `PJ1_potential_gated_jeans/` (fed6098f3c),
  `CTS1` (3576474ca8), `TKS1` (a208b6d2c0), `FLK1` (83e292fb9b), `EGR1` (c5a205772e), `SHL1` (3aa5594cad),
  `HCK1_held_clock_p18/` (3c9a137423), `LSM1` (ba0e2fa0fd), `SKY1` (6bd557d02d), `NGX1` (da87d56bf2),
  `JCL1_joint_closure_statement/` (05e0721a71), `MKV1_muk_census_verify/` (4db2d43d33).
- **The record's own local system and carrier:** `astra_63_push/CLOSURE.md` (6d19b7f2a9), `THEORY.md`
  (fbb4b0d5be), `Supply.lean` and `compensated_results.json` (74fbabafbb);
  `qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/` (89f8dce588).

## 3. Frozen definitions

**R** is MMR1's: R = M_obs / M_B, M_B the law on the baryons alone, at each set's own radius and estimator, no cold
charge, no cap, no external field. R > 1 is a shortfall of the law, R < 1 an overshoot. The anchors and their
controls, exactly as MMR1 RESULT.md prints them (canonical / alt):

| role | set | R (canonical / alt) |
|---|---|---|
| anchor | SLACS inside R_E, Chabrier | 1.86 / 1.79 |
| anchor | X-COP inside R500 | 1.64 / 1.52 |
| anchor | G13a INNER band (G-IN-Mall) | 2.47 / 2.26 |
| anchor | G13a OUTER M3, top mass tercile, ~2 Mpc | 1.56 / 1.43 |
| control | SPARC outermost | 0.98 / 0.90 |
| control | KiDS-ISO (G100-G300) | 1.05 / 0.96 |
| control | KiDS-G11a (G1M, G3M) | 1.06 / 0.96 |
| control | G13a OUTER M1 / M2 | 0.60 / 0.55 ; 0.91 / 0.83 |

Controls must not get worse for a mechanism to be graded as covering an anchor; a mechanism that covers an anchor by
degrading a control row is stated as such, not as a pass.

**Constants frozen for the arithmetic only** (CODATA 2018): G = 6.67430e-11 m^3 kg^-1 s^-2, K = 4 pi G,
c = 2.99792458e8 m/s, 1 pc = 3.0856775814913673e16 m, 1 Msun = 1.98892e30 kg. The record's own masses and radii come
from MMR1's committed points (`mmr1_main.json`: `set`, `name`, `R`, `sig`, `r_kpc`, `Mb_tot`, `yN`), not from a
re-derivation of the data.

**The clock density slot of (A)**, from `BHS1.A6.Ldens` as reduced by SRA1 (exact, Lean):
rho_clock = mu^2 (Q - 1)^2 / (2 K), with Q = 1/sqrt(-G^ab T_a T_b) the clock factor. Saturation: over every
configuration with 0 < Q <= 1/N_max the slot obeys rho_clock <= mu^2/(2K), attained only as Q -> 0.

**The monotone-key family:** a mechanism class whose extra source is rho_x = A * f(v(r)) with f monotone on the range
of v and v monotone in radius inside one system (v = r, M_encl, mu r, mu K, Phi, |grad Phi|, rho_b, Sigma_b: all of
them, and any other monotone v). Every action-fixed key (mu r, Q, the depth) and every one-stiffness key already
tested is a member, with one direction or the other.

## 4. Checks, thresholds, failure rules (measured value and threshold printed separately)

**C0 control — reading the record.** Per-set median of R from `mmr1_main.json` must equal MMR1 RESULT.md's printed
median to <= 5e-3 (the print has 2-3 decimals). FAIL => the lane stops with FAIL; no downstream number is reported.

**C1 control — the map is complete and cited.** Every row of the frozen class list (section 5) carries: class,
(A)-origin, verdict word, cite (lane + commit). A row with no cite or an unknown verbatim word => FAIL. Count printed.

**M1 — A1-CLK, the clock sector.** Define the per-point requirement q = (R - 1) * rho_bar_b / rho_clock_max with
rho_bar_b = 3 Mb_tot/(4 pi r_kpc^3) and rho_clock_max = mu^2/(2K); report per anchor set the median and 16-84 range
on each footing, and the corresponding mu_req = mu_198 * sqrt(q) (the mu that would make q = 1).
  - **PASS (mechanism viable)** iff the median q <= 1 on at least one anchor set on at least one footing, with
    controls not degraded.
  - **FAIL** otherwise. FAIL forces the row "clock sector" to REFUTED with the printed q and mu_req.
  - Reported beside, not graded: the same ratio at both record mu candidates (mu = 198/Mpc, MKV1's conditional
    benchmark; mu = 1.72 H0/c = 3.8669e-4/Mpc, MKV1 C6 arithmetic). mu_req/mu_198 is printed so the verdict does not
    depend on which mu is adopted.

**M2 — A1-TL, the monotone-key family.** Using each object's own radial points (objects with >= 3 points):
  - (a) a triple (i-1, i, i+1) in radius is **significantly non-monotone** iff log10 R_i lies strictly above both
    neighbours or strictly below both, by more than 2 sqrt(sig_i^2 + max(sig_{i-1}^2, sig_{i+1}^2)) in log10.
    Report the fraction of objects with at least one such triple.
  - (b) the G13a direction test using MMR1's printed stack values: at fixed mass tercile, R must fall from MID to
    OUTER while any key monotone increasing in radius rises there; report the pairs.
  - **PASS (family viable)** iff (a) fraction <= 0.10 AND (b) no contradiction.
  - **FAIL** otherwise; FAIL forces the row "two-length / monotone key" to REFUTED with the printed fractions.
  - Positive control (must pass or the test is declared broken): plant a monotone key R_plant = 1 + eps*exp(-r/r0)
    (monotone in r) on the same points and require fraction <= 0.10 and no G13a-type contradiction.

**M3 — the scoped no-go of the static spherical class.** The claim to be established, and nothing more:
*within the static, spherically symmetric, isotropic-gauge class of (A) with the record's W, any radial P profile p in
W's domain, any multiplier, and the clock tau = t, no configuration supplies a surplus over the law.*
  - **PASS** iff all three legs hold: (i) the P slot is a maximum at p = p* with equality only there (SRA1's
    `lmat_le_lmatstar` / `lmat_eq_iff`, cited); (ii) the multiplier contributes zero under its own constraint
    (SRA1 `E2`, cited); (iii) the clock slot is bounded as in M1 and the bound is below the requirement (this lane's
    M1, FAIL). If M1 were PASS, the class would NOT be closable this way and M3 is NOT ESTABLISHED.
  - Modulo, named: symmetric criticality for the N and B equations at P != 0 (SRA1's own named open item). The word
    must carry it.

**M4 — the no-fitting rule (applies to every row and both attempts).** A mechanism may use only: (i) parameters fixed
by (A) itself (K, gamma = 0 by P14, a0 = kappa c sqrt(G rho_Lambda) with kappa = 1/2), and (ii) the record's fitted set
{kappa = 1/2, the share 5.41, L*, mu benchmark = 198/Mpc}, each stated as fitted. Any other free coefficient,
function shape or threshold => the row is **NOT DERIVABLE** and the mechanism **fails the no-fitting check**, printed.
A fitted-coefficient proposal is caught by this check, not by a data test.

**M5 — twins/MUTATE.** Each twin must FAIL on content; each control must compile/pass:
  - T1 (keyed stiffness) — a fabricated map row proposing S = S(rho_b) with **no** settled-list cite must be caught by
    C1 (missing cite) and by M4; the control (the same row with its OSP2 cite restored) must pass C1.
  - T2 (fitted coefficient) — a fabricated row with a free coefficient alpha must be caught by M4; the control (the
    same row with the coefficient removed, the record's fitted set only) must pass.
  - T3 (monotone key) — a planted monotone key must pass M2; a planted anti-monotone (turning-point) key must fail.
A twin that passes means the criteria were wrong: say so in DEPARTURES.md and the lane FAILS.

## 5. The frozen class list (the map's rows; each must receive a verdict)

Derivable from (A)'s fields: (1) baryon normalisation (the -rho_b Phi coupling, by hand); (2) P-sector shape p != p*;
(3) the clock sector (Q, n, A) incl. its velocity/stress; (4) the multiplier lam; (5) the gamma F(Pi) sector;
(6) anisotropic stress / the metric slip; (7) the mu length (two-length structure, mu r); (8) non-static transient /
carrier fluid / Vlasov; (9) charge transfer / free fall; (10) the gated core component; (11) the uniform-density
(Lambda) floor; (12) rule 6 / the joint; (13) the mirror clock P18M; (14) the screen L*.
Not derivable (new assumptions, listed separately): (15) keyed stiffness of any kind; (16) an aether/vector field;
(17) a second scalar with its own scale; (18) two-halo / miscentring / Sigma_crit / boost / m (data-side);
(19) heavier stellar populations (data-side, partly covering SLACS).

## 6. Words (exactly)

PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE for claims
about the record; PASS/FAIL per check. Lane words, from the priority list:
**EXHAUSTION MAP COMPLETE + <attempt verdicts>** / **NEW MECHANISM DERIVED (graded rows)** / **SCOPED NO-GO (named
class)** / **OPEN (named step)**. The lane ends with the line `QW4_A1_CENTRES COMPLETE: N/M checks PASS` only if C0,
C1, M2's controls and M5 hold; a negative attempt is a deliverable, not a failure.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
