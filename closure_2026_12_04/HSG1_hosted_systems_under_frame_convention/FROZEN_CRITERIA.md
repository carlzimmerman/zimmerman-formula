# HSG1 frozen criteria: the record's hosted-system rows under the PROPOSED frame convention (KFR1 / KFR2)

2026-12-04. Written and committed alone, before any script, run or new number. POST HOC, information only: this lane
changes no gate word, no scorecard word, adopts nothing, and the frame convention stays PROPOSED. kappa = 1/2 and 5.41
FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark
energy is a gravitating field component, never a particle.

**Disclosure before freezing.** While reading for this file I saw numbers already on disk that bear on the answer:
RB2 RESULT.md:11-14 prints, beside form B's class residuals, a "moving host" column for the law alone (XF1's reading,
Newton less log10(1 + eps)); XF1 RESULT.md (closure_2026_11_08) is a TEST lane that ran the moving hosted state for Coma
UDGs and MW classical dwarfs at mu_K = 0 and found the body's own phantom swept away (g_dyn = g_N to 2e-3 dex); rb2.json
holds DF2 / DF4's Newtonian residuals (E_N); RGD1 RESULT.md:39-40 gives host R_3 of 123.9 / 116.2 kpc (MW at RB2's
V_c), 149.4 / 140.1 (M31), 113.9 / 113.8 (NGC 1052). These were read; no number of this lane was computed. The rules
below were not tuned to them.

## 1. The question

KFR2 REVIEW.md S3: read literally, the PROPOSED convention removes the static halo (at linear order, beyond R_A) of
every hosted body without an R_3 of its own inside a host's R_3. Which of the record's rows for hosted systems rest on a
static boost for such a body, and what would they read with no boost beyond R_A?

## 2. Two readings of the convention, both graded

- **(K) KFR2's recommended text** (REVIEW.md section 5, verbatim there): bodies "with no R_3 of its own and no extended
  halo, inside a host's R_3" move through the host's clock; "hosted systems with an extended halo of their own
  (satellite galaxies inside a host's R_3) ... are NOT GRADED".
- **(L) the literal reading** (KFR1 RESULT.md proposal; KFR2 S3): every body with no R_3 of its own inside a host's R_3,
  extended halo or not, moves through the host's clock and carries no static boost beyond R_A = 2 G M_b / w^2.

The question asks for (L); (K) is printed beside it. A satellite galaxy, a dwarf, a UDG, the LMC count as "extended
halo" for (K). A star, a planet, a binary and a globular cluster do not.

## 3. Rows examined (fixed list; every scorecard or gate row whose object orbits inside a host)

| id | row(s) | objects | deciding number's source |
|---|---|---|---|
| H1 | G1, G3, G9, scorecard 2 | the Sun and planets | ARA3 TABLE.md G1 / G3 / G9; KFR2 REVIEW section 5 |
| H2 | G2, G15, scorecard 38 | wide binaries | CQ2 SEALED_PREDICTION.md:13-15; TABLE.md G2 |
| H3 | G6 | outer globulars Pal 4, Pal 14, NGC 2419 (D10's dominant clusters as MVS1 lists them) | D10 README.md:8-9; MVS1 |
| H4 | scorecard 37 (part) | MW classical dwarfs (8) | RB2 class "MW classical"; X1 per-system CSV |
| H5 | scorecard 37 (part) | Coma UDGs (9) | RB2 / SE2 / XF1 |
| H6 | scorecard 35 | MW ultra-faints (31), bright M31 dwarfs (25) | RB2 classes |
| H7 | scorecard 36 / gate-table R36 | DF2, DF4, NGC 147, IC 1613 | RB2 json (df, low_rows), NH2, RGD1 |
| H8 | scorecard 34 | the LMC (reflex) | RFX1 RESULT.md readings R1 / R2 |
| H9 | scorecard 30, 27, 28 | satellites and halo stars as tracers of the Milky Way's field | SAT1, PLT1, RAW1, RRL lanes |
| H10 | G10 (a SPARC, c LSB / HUDs, d X-ray ellipticals), G11 (KiDS lenses), G13 / RB1 (cluster members, the Bullet) | galaxies that may sit in a host | TABLE.md rows |
| H11 | G12 | the Milky Way's own curve (the host itself) | TABLE.md G12 |
| H12 | RB2 individual rows (information): Crater II, Antlia II, Cassiopeia III | | rb2.json |

Anything the inventory finds beyond this list is added to INVENTORY.md and to DEPARTURES.md with a dated line.

## 4. Quantities per object (computed from numbers in the record; no new data, no network)

1. **Speed relative to the host, w.** The record's where it holds one: the Sun 229.8 km/s (V_c, MVS1 FROZEN:36) and
   247.30 km/s (MWD1 RESULT.md:95); wide binaries the same; the LMC 324 km/s (RFX1's pericentre speed, RESULT.md:28).
   Elsewhere a stated bracket, LABELLED AN ASSUMPTION: w in [50, 300] km/s (MVS1's globular bracket) for globulars,
   MW and M31 satellites, DF2 and DF4. Also printed: the speed at which Mach = 1 at mu_K = 0, and the speed at which
   R_A = the object's size.
2. **The clock's phase speed in the host there**, as MVS1 computes it (mvs1.py `Vofk`, `vphase`, `mw_phantom`, copied
   with a provenance line): v = sqrt(rho_ph V(k)), k = 1 / (object's size), L* = 24 pc, the operator's EFE factor
   Mfac in {1, (1 + 1/x_e)^2}, the larger v kept. Host phantom: MVS1's `mw_phantom` (Hernquist baryons, a = 3 kpc) with
   M_b = 6e10 Msun for the Milky Way (MVS1), RGD1's M31 M_b 2.2521e11 / 1.8635e11 and NGC 1052's 1e11 (RB2) (the same
   form; LABELLED AN ASSUMPTION for M31 and NGC 1052). At mu_K = 0 and at P9 (mu_K = 1e9 / Mpc); at P9 a negative V is the
   dust branch: Mach infinite (no propagating mode).
3. **Mach** = w / v, at both bracket ends.
4. **R_A = 2 G M_b / w^2** against the object's size: r_1/2 for dwarfs and UDGs (RB2 / X1), r_h for globulars (MVS1),
   the separation 20 kAU for wide binaries, Mars's orbit 1.524 AU for the Sun, RFX1's LMC baryons 4.07e9 Msun against a
   stated LMC size 5 kpc (assumption). M_b: X1's logMstar (dwarfs), 1.67 L_V (globulars, MVS1), RB2's DF masses.
5. **An R_3 of its own** (JDB1 RESULT.md:75-77's test): R_3(M_b) from JDB1's fit log10 R_3 / kpc = -1.636 + 0.3356
   log10 M_b (canonical), -1.635 (alt) (jdb1.out:36, :78), against the Jacobi radius: RB2's primary r_J for the dwarfs
   (rJ_over_r12['prim'] x r_1/2), RB2's df entry for DF2 / DF4, and otherwise KFR2's baryons-only isothermal formula
   r_J = d (G M_b / (2 V_h^2 d))^(1/3) (kfr2_check.py:313) with V_h 200 (MW), 230 (M31), and the NGC 1052 law speed from
   1e11 Msun. Own R_3 iff R_3 < r_J.
6. **Inside the host's R_3**: d_host (X1's d_host_kpc; DF2 / DF4 projected distances, a lower bound on the 3D distance;
   the globulars' R_GC; the LMC 50 kpc) against the host's R_3: Milky Way **99.49 / 99.45 kpc (JDB1, primary)**, bracket
   123.9 / 116.2 kpc (RGD1, the MW at RB2's V_c); M31 149.4 / 140.1 (RGD1); NGC 1052 113.9 / 113.8 (RGD1). Coma and every
   hot host (rule 5): no slow-system R_3; the convention places no standing clock there.
7. **Whether the row's deciding number used a static boost**: read from the row's source (INVENTORY.md).

## 5. The no-boost value

For an object that, under the reading, moves through the host's clock (inside the host's R_3, no R_3 of its own, size
beyond R_A at the speed considered), the boost is removed: Newton on its baryons, from numbers in the record.
- Dwarfs (H4, H6, NGC 147): X1's `Delta[Newton]`, `sdMC[Newton]` (x1_per_system.csv); per-row uncertainty
  s = hypot(sdMC, 0.15 k) with k = 1 for Newton (RB2's UPS_PRIOR rule).
- DF2 / DF4: rb2.json `E_N`, `e_N` (ln units; dex = / ln 10).
- Coma UDGs: the record's moving value (XF1 C2 / RB2 RESULT.md:13 col 4), as information only (H5 is NOT GRADED: hot host).
- Globulars: Newton (sigma excess 0); D10's "No finite L* beats Newton" is the row's fit.
- Wide binaries: V3S-MOVE gamma_r = 1 (CQ2 :15). The Sun: KFR2 REVIEW section 5's moving numbers.
- The LMC: RFX1's R1 reading (baryonic inertia) in place of R2 (m_L 2.5e10 Msun, the LMC carrying its halo).
- An object outside its host's R_3, with an R_3 of its own, with no host, or with R_A beyond its size keeps the record's
  form-B value.

Class statistics: RB2's `boot_median` (copied, seed 11, 4000 draws) over the class's per-row values, with RB2's label rule
(95 % interval contains 0: B CONSISTENT; lower end > 0: B FAILS HIGH; upper end < 0: B FAILS LOW). LOW rule (RB2): value
+ 2 s < 0. A row's B-side values are RB2's primary-edge ("prim") values from rb2.json.

## 6. Words, per row, per footing, per reading (K) and (L)

- `NO STATIC BOOST USED`: the deciding number used no static boost for a moving hosted body; the convention changes
  nothing.
- `STATIC BOOST USED, WORD WOULD STAND`.
- `STATIC BOOST USED, WORD WOULD CHANGE` (to what).
- `NOT GRADED BY THE CONVENTION`: every object of the row has an extended halo (reading K), or an R_3 of its own, or lies
  outside the host's R_3, or the host is hot / absent.
- `NOT EVALUABLE` (what is missing).
- Suffix `, FRAGILE (which)` if the word differs between the speed-bracket ends or between the MW R_3 values 99.5 and
  124 / 116 kpc.

Row-word rules: scorecard row 37 reads PASSES iff each graded class reads B CONSISTENT (RB2's two classes); under a
reading where Coma UDGs are NOT GRADED, row 37 is decided by MW classical alone, and the word says so. Row 36 reads FAILS
iff at least one of its four objects stays LOW with TIDES CANNOT REACH (the record's rule, RB2 RESULT.md:35). Row 35's
scorecard word (NO POWER) rests on DSB1's blind budget (SCORECARD.md:195), which this lane does not re-run: its scorecard
word reads `NOT EVALUABLE` (DSB1 budget not re-run) with RB2's class labels printed beside. Gate words for G1, G2, G3, G6,
G9 follow KFR2 REVIEW section 4-5 and MVS1, re-checked here only through the known answers.

## 7. Checks (all must pass before any word is printed)

- **KA1 (the Sun):** R_A 0.0336 AU at 229.8 km/s and 0.0290 AU at 247.30 km/s (KFR2 C7); Mach at mu_K = 0, ambient
  0.0447 / 0.0514 Msun/pc^3, L* 24 pc: 275.5 / 256.9; at P9 4.675e6 / 4.360e6 (MVS2 C3). Line 1 %.
- **KA2 (outer globulars):** MVS1's ambient phantom (Pal 4 3.145e-24 / 3.459e-24 kg/m^3; Pal 14 7.211e-24 / 7.933e-24;
  NGC 2419 3.697e-24 / 4.066e-24) and min Mach at 50 km/s (168 / 146, 93.7 / 81.7, 134 / 117). Line 1 %.
- **KA3 (RB2's B class medians from rb2.json's prim values):** MW ultra-faint +0.634 / +0.592, bright M31 +0.273 / +0.231,
  MW classical +0.281 / +0.241 (RB2 RESULT.md:11-14). Line 0.002 dex.
- **KA4 (the record's moving column):** X1 Newton less log10(1 + eps) (XF1's eps) over every row reproduces MW classical
  +1.208 / +1.203 and bright M31 +1.555 / +1.555 (XF1 C2). Line 0.002 dex.
- **KA5 (R_3):** JDB1's fit at log M_b 10.825 gives 99.49 / 99.45 kpc to 0.5 %; KFR2's INFO R_3 / r_J for its four cases
  reproduced to 1 %.
- **Twins (each must change at least one row word; a twin that changes none is reported as NOT BITING):** T1 every
  bracketed speed divided by 100; T2 R_A and the object's size swapped.

## 8. Discipline

One process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB, memory_pressure read first (>= 20 % free). No
network. Departures append-only in DEPARTURES.md. RESULT.md: any WORD WOULD CHANGE first, per footing; then the table;
then what is assumed (linear response; uniform motion; the host's clock standing in the host by rules 4 and 6; the
convention's text); then two readings at equal strength: these are consequences of adopting the convention, and these are
reasons against it.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
