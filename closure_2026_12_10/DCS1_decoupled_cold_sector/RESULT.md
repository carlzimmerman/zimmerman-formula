# DCS1 RESULT: the decoupled cold sector (mu_K = 0 in the clock, the 5.41 share as metric-coupled dust) (2026-12-10)

Spec: `FROZEN_CRITERIA.md` (committed alone first). Departures D1-D6 in `DEPARTURES.md`. Carl's decision
(2026-12-10): open this lane. **Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L*
FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. No network.

## Verdict

- **Theory: WALL REMOVED (Lean).** With mu_K = 0, DRV1 A13's window holds on every box (`window_open_muK_zero`);
  for any mu_K > 0 some cube breaks it (`window_closes_muK_pos`). S2b's box statement at mu_K = 0 is already PROVED
  in SOB1 for form B's own flux:
  - `SOB1.Box.aqual_existsUnique` and `test_mem_H10` (SOB1 A1);
  - a.e. strong form (A2/A3);
  - C^1 modulo Lieberman (A3).
  So the ~1,100 AU wall goes. Nothing else in S2b moves: non-box domains and regularity stay as SOB1 left them.
- **Data, primary reading (the law acts on baryons + dust): DECOUPLED SECTOR EXCLUDED (G10a, G11a, G13a, KiDS
  galaxy lensing), both footings.** It keeps G14 / growth / BBN / forest by construction (READ). It fails every row
  where the dust sits inside a bound system. The reason is a theorem: the law is strictly increasing (`law_strict_mono`),
  so any dust inside a galaxy raises every prediction (`dust_raises_Lall`). In deep MOND the lift tends to
  sqrt(1 + X) = 2.53 (`deep_lift`), +0.40 dex.
- **Secondary reading (the law on baryons only, dust Newtonian): EXCLUDED (G11a, G13a; G10a alt).**
- **Supply reading (JCL1 result 1: the law's phantom lives in the clock's charge, so a chargeless clock has no law):**
  galaxies are then Newton + dust = LCDM's halos. That reading inherits LCDM's card: G10a FAILS 0.1535 (RVL1), G11a
  FAILS, G13a PASSES (FRAGILE) (READ).
- **The split is not new.** It is form C (FMC1, 2026-12-05: "a law-clock with no cosmic charge; a separate cold field:
  P9's pure dust, carrying the 5.41 share"), there with a reflection coupling added precisely to keep the dust out of
  slow systems. DCS1 grades form C's coupling-zero limit, which the record had graded only on KiDS (FMC6 row "law
  everywhere + cold reference everywhere": fail).
  - **New here:** the Lean wall statement; G10a, G11a and G13a with the law on and the dust present; the
    L-bar reading.

## 1. Record check (stage R)

**R1, has this split been tried?** Yes, in pieces.
| lane | what it is | relation to DCS | word on record |
|---|---|---|---|
| FMC1-FMC6 (`closure_2026_12_05/`) | form C: chargeless law-clock + P9 pure dust (5.41) + reflection coupling | DCS = form C with coupling 0 | FMC1/2/3/4 NO VERDICT as frozen; FMC2 "the law never switches on" (law-clock geodesic on the linear web); FMC6 KiDS: "law everywhere + cold reference everywhere" fail (RESULT.md:44) |
| Path A PA7 / PA14 (`particle_path_a/`, quarantined) | collisionless dark medium halos on SPARC, **no law** | the dust alone | NO REGISTERED ROW PASSES (0.0956-0.1403 vs 0.0660) |
| PA22 = CCB1 | the medium's own infall in clusters, law kept in galaxies by rule 6 | dust in clusters with a phase rule | G13a +3.35 / +3.17 FAILS; G11a 285.0 / 272.8 worse |
| PA3 | a phase rule that condenses dust in galaxies, not clusters | what DCS would need to keep rule 6 | NO RULE IN THIS FAMILY SORTS THEM |
| FREECOLD (`deepseek_push/AGENTS_2026_12_10/FREECOLD/`) | NFW free cold, **law off** in groups | dust, no law | G11a FAILS (KRR 958.6 / 968.7) |
| FXG11 A2 Model U | law unscaled to r_ta | the law's reach, no dust | G11a EXCLUDED |

**R2, what mu_K bought the record:**
- **The static side: nothing.**
  - Rule 6 is mu_K = 0 on the region: `L5_cold_iff_muK_zero` (FPC1 A5).
  - The closed chain is the mu_K = 0 chain: `ND_premises_muK_zero` (FPC1 A7).
  - Every PROVED static row of DRV1 is the mu_K = 0 sector (A13).
  - G8b already rests on the mu_K = 0 operator bound (`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md:47`).
  - The held-clock source vanishes at mu_K = 0 (HCK1 D1: P18 consistent and GR there; `held_charge_zero`).
- **The cosmic side: one thing.** The term let the cold share live inside the clock: one field, not a particle (G7's
  letter), and dust-like early. That cost the record three lower bounds:
  - BBN: mu_K >= 8.89e6 / Mpc (KD1 B1b);
  - the forest: mu_K >= 17 / Mpc (FLH1);
  - the Jeans length: Jeans wavenumber = mu_K (JCL1 result 2; FPC1 A12).
  On galaxy scales the term had to vanish (KiDS hosts <= 0.063 / Mpc, EW2). That clash is the one-stiffness seam
  (FPC1 A16).
- **What DCS does to that.** Moving the share to dust removes the three lower bounds (`bbn_dust`, `forest_dust`;
  growth is the cold reference because the clock's cold share m/(k^2 + m) is 0 at m = 0, CTS1 `shares`). It does not
  remove the seam: "cold absent from galaxies" (rule 6) now has to hold for a metric-coupled dust, which falls into
  every well.

## 2. Theory (DCS1.lean, `lake env lean`, no lakefile edit)

12 theorems, standard axioms only (propext, Classical.choice, Quot.sound), zero sorry, exit 0, peak RSS 5.79 GB (D4).
`DCS1_MUTATE.lean` exits 1 on both planted claims (M1: some mu_K > 0 keeps every cube's window open; M2: the law is
not increasing), each at its claim.

| theorem | statement |
|---|---|
| `window_open_muK_zero` | DRV1 A13's mu_K^2 < mu pi^2 sum 1/L_i^2 holds at mu_K = 0, any mu > 0, any box |
| `window_closes_muK_pos` | mu_K > 0, mu > 0: a cube of side sqrt((d+1) mu pi^2 / mu_K^2) violates it |
| `law_strict_mono` | g -> g/2 + sqrt(g^2/4 + a0 g) strictly increasing on [0, inf) |
| `f_ge_sqrt`, `f_le` | sqrt(a0 g) <= f(g) <= g + sqrt(a0 g) |
| `deep_lift` | sqrt(1+X) sqrt(a0 g) <= f((1+X) g) |
| `dust_raises_Lall`, `dust_raises_Lbar` | g_dust > 0 strictly raises the prediction in both readings |
| `bbn_dust`, `forest_dust` | stiff fraction 0 <= 0.067; sound speed 0 <= 13 km/s |
| `held_charge_zero` | 2 k m v A = 0 at m = 0 |
| `dust_share_const` | (rho0 / a^3) a^3 = rho0 (the share is carried, not derived) |

| row | word | basis |
|---|---|---|
| S2b (static, boxes) | **WALL REMOVED (Lean)**; S2b's own word unchanged | T1/T1b here; SOB1 A1-A3 for the continuum statement at mu_K = 0 |
| S12d held vs fallen clock | **no charge to distinguish them** (READ) | `held_charge_zero`; HCK1 D1 (GR at linear order at mu_K = 0); HCK1's Mars ceiling is moot |
| S18 the hole | **UNCHANGED** (READ) | BHS1 A4 `stealth_reduced_EL` holds for every mu_K, 0 included; FPC1 A8 `falling_branch` |
| health G8a-c | **UNCHANGED** (READ) | G8b already rests on the mu_K = 0 bound; the dust is ordinary pressureless matter. The G8 package's D2 note on P9 (the Jeans branch kept out of the Solar System only by rule 6) now applies to the dust, at LCDM's local density |
| switch-on (FMC2 N1) | **inherited, not re-graded** | form C v0's chargeless law-clock is geodesic on the linear web and never switches on |

## 3. Data (both footings; harnesses read-only; reruns in this folder)

Primary halo P: NFW, M_200 = 6.41 M_b, Duffy c, truncated at R_200. In SPARC it puts a median 1.25 M_b of dust inside
the last measured radius (Upsilon 0.5).

| gate | L-all (primary) canonical / alt | L-bar canonical / alt | record / reference | word (primary) |
|---|---|---|---|---|
| **G10a SPARC** (QX8, line 0.0660; K0 0.05409 / 0.05372 = RVL1) | P **0.1051 / 0.1199**; R1 0.2951 / 0.3132 | P 0.0644 PASSES / 0.0720 FAILS; R1 0.2198 / 0.2287 | law only 0.0541 / 0.0537 | **FAILS / FAILS** |
| **KiDS isolated-lens RAR**, 4 mass bins, 60 points (line 94.98) | P chi2 1068.1 / 1539.0 (Delta +799.6 / +1331.2; lift +0.41 dex) | P 208.8 / 186.3 (Delta -59.8 / -21.5) | law only 268.6 / 207.8 (above the line too, D1) | **FAILS / FAILS** (letter and relative part) |
| **G11a** KRR B2_ISO1 (line 73.68); K0 199.1118 / 195.8267 exact | **1831.8 / 2514.5**; logA -0.27 to -0.41 (about 2x too much mass) | 130.7 / 149.1 | record 199.1 / 195.8; bare law 127.0 / 95.1 | **FAILS / FAILS** |
| G11a raw K1000 D7 (line 68.71) | 84.71 / 86.01 | 70.56 / 70.39 | bare law 84.61 / 85.09 | FAILS / FAILS |
| **G13a** G-OUT-M3 Z, h0672 / h0686 (pass \|Z\| <= 2); K0 LCDM -1.0923 = LFX1 | **-19.90 / -19.63** can; **-22.37 / -22.01** alt (both f*) | -8.29 / -8.27 can; -9.08 / -9.03 alt | LCDM halo alone -1.09 / -1.30; bare law on baryons +4.76 / +4.26 | **FAILS / FAILS** |

**Information rows.**
- U (dust uniform inside r_ta, which collisionless dust does not do) leaves SPARC at law-only (0.0541 / 0.0537). The
  SPARC fail therefore comes from the dust concentrating.
- DLU / DBU (the law flat beyond r_ta) move G13a by under 0.1 in Z.
- G13a is independent of f* for the dust modes: the injected function does not use f*.
- G13a's other keys under L-all: G-IN-Mall -4.24 / -4.67, G-OUT-all -17.7 / -19.5; X-COP is not on this path.

**READ rows (no compute).**
- **G14 CMB: PASSES.** The linear content is the cold reference (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`
  row 23); BCS1 has LCDM at 3732.7550 and form B at 3732.7558.
- **Growth / S8: PASSES**, row 23's word. Linear growth is the cold reference (clock share 0 at mu_K = 0). The
  sigma8 information line (KiDS-Legacy 0.788 +- 0.012) is printed beside, as in JLS1.
- **BBN: PASSES** (`bbn_dust`).
- **The forest: PASSES** at the sound-speed line (`forest_dust`). At matter level the dust is the cold reference itself.
- **GL1 CMB lensing:** a0 does not enter (record); PASSES as recorded.
- **G1, G3, G4, G5, G8, G9: carried (PASSES).** The dust sits at LCDM's local density, and LCDM's column passes these
  by inheritance (RVL1, LCG1).
- **G7, no particle (letter):** the multi-stream dust FAILS the letter; the single-stream field reading is NOT
  EVALUABLE (no action for the field written).
- **G2, G6, G10c, G12, G15, G16: NOT EVALUABLE** (not run). By `dust_raises_Lall` every L-all prediction for G12's
  Milky Way curve rises above form B's.

Controls:
- K0: SPARC to 1e-4, G11a four record chi2 exact (rel 0), G13a LCDM primary exact.
- MUTATE (dust x 0 returns law-only exactly) on SPARC, KiDS and G11a: rel 0.
- G13a MUTATE DL0 (bare law) differs from DL, so the dust moves the prediction (D2).
- Lean twins: both mutants fail.

## 4. What this says

Taking mu_K out of the clock does what the suggestion promised for the statics: the elliptic problem is well posed on
every box, and the static rows the record already PROVED (all in the mu_K = 0 sector) become the whole theory. The
cosmology also comes free, because the dust is the record's own cold reference.

The cost is rule 6. A sector coupled only to the metric cannot be told to stay out of galaxies:
- with the law also acting on it, every galaxy-scale row overshoots;
- with the law ignoring it, groups and clusters still overshoot;
- with the law needing the clock's charge, the galaxies are LCDM's.

So the one-stiffness seam is not removed. It moves from the clock's mass term to the question of where the dust is,
which form C's coupling and Path A's phase rules (PA3) were built to answer and did not.

Run: `dcs1_gal.py` (seconds), `dcs1_g11a.py` (270 s, 1.85 GB), `dcs1_g13a.py` (336 s for 8 jobs, 0.64 GB),
`lake env lean DCS1.lean` (5.79 GB). Card unchanged: form B 10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO (Carl's
decision 2026-12-10). Adopts nothing.
