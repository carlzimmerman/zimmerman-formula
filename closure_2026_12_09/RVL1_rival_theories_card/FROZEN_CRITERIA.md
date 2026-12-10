# RVL1 — rival theories on all 17 gates, like for like (2026-12-09)

Frozen criteria, committed ALONE before any RVL1 code or number. Later decisions go in DEPARTURES.md, each saying
whether any RVL1 number had been seen.

**Carl's words (2026-12-09, typed in chat, relayed by the parent session):** "Yes, grade them". The question: can any
theory out there beat form B (10 / 5 / 2) or MUT1's 11 / 4 / 2 member? MUT2's 12 / 3 / 2 / 0 action
(`deepseek_push/AGENTS_2026_12_10/MUT2/`, commit dabc454fd7) landed before this file and is compared too.

**Adopts nothing; changes no gate word.** kappa = 1/2 and 5.41 FITTED where form B is quoted. Footings (canonical a0
9.3603e-11, alt 1.1312e-10 m s^-2) are never pooled; a rival needs no footing and is printed once (its words are the
same on both footings unless a grader is per footing, where both are printed). No network: every rival equation below is
written from memory of the named papers; where memory is unsure it is said here.

## 0. Read before this file

FRZ1 `CLOSURE_SHEET.md` (the 17 rows, their sub-rows and lines); LCG1 RESULT (LCDM on the same gates); LFX1 RESULT and
`lfx1_g11a.py`, `lfx1_g13a.py` (LCDM's like-for-like G11a and G13a chains); LAW2 RESULT and `law2_core.py`,
`law2_rival.py` (the measured-radius G10c rows and LCU1's grade); LCU1 `lcu1.py` (predict / grade); PD1 `pd1.py` and
QX8 `qx8.py` (the G10a SPARC grader, Upsilon refit over QX8's nodes). No RVL1 number exists.

## 1. The rivals (published form, published parameters)

Nothing is fitted per gate. Every rival's constants are the published ones below; **fitted constants in this lane: 0
for every rival**. Published constants are counted beside ("published, not fitted here").

**R1 Superfluid dark matter (SFDM)** — Berezhiani & Khoury 2015 (PRD 92, 103510); Berezhiani, Famaey & Khoury 2018
(JCAP 09, 021). Inside the superfluid core the baryons feel Newton plus the phonon force, a = a_N + sqrt(a0 a_N), i.e.
nu_SF(y) = 1 + y^(-1/2) with y = a_N / a0, and a0 = alpha^3 Lambda^2 / M_pl (reduced Planck mass). Benchmark (BFK 2018,
from memory): alpha = 5.7, Lambda = 0.05 meV, m = 1 eV, which gives a0 ~ 0.87e-10 m s^-2. Outside the core (and in
clusters, mostly normal phase) the dark matter is an ordinary halo. The condensate's own Newtonian pull is **omitted**
on galaxy rows: it only adds attraction, so on G10c it can only lower Delta further (the omission is generous there);
on G10a it is stated as a limit. Published constants: 3 (alpha, Lambda, m).

**R2 Self-interacting dark matter (SIDM)** — Kaplinghat, Tulin & Yu 2016 (PRL 116, 041302); Kaplinghat, Keeley, Linden &
Yu 2014; Ren, Kwa, Kaplinghat & Yu 2019 (PRX 9, 031020). Halo = LCDM's (LCU1's relations R1-R4, Dutton & Maccio c(M)
with 0.11 dex scatter) outside r1; inside r1 an isothermal core rho = rho0 exp(-Phi/sigma0^2), matched to NFW in density
and enclosed mass at r1, where rho_NFW(r1) (sigma/m) <v> t_age = 1, <v> = (4 / sqrt(pi)) sigma0, sigma/m = 3 cm^2/g
(Ren et al. 2019), t_age = 10 Gyr. The smaller matching root (the larger, lower-density core) is taken. Baryons are
**left out of the Jeans solution**: they deepen the potential and raise the inner halo mass, so leaving them out is
generous to SIDM on G10c. Clusters: velocity-dependent cross-section (KTY 2016, ~0.1 cm^2/g at cluster speeds) leaves
the halo at 1-3 Mpc as LCDM's. Published constants: 1 (sigma/m) + t_age convention, plus LCDM's halo relations.

**R3 MOG / scalar-tensor-vector gravity (STVG)** — Moffat 2006 (JCAP 03, 004); Moffat & Rahvar 2013 (MNRAS 436, 1439).
Point mass: g = G M / r^2 [1 + alpha - alpha (1 + mu r) e^(-mu r)], alpha = 8.89, mu = 0.042 kpc^-1 (Moffat & Rahvar 2013,
from memory; the same values used for clusters, said so). Extended mass: spherical shells with the Yukawa shell kernel
(outside a shell of radius s: e^(-mu r) sinh(mu s) / (mu s), inside: e^(-mu s) sinh(mu r) / (mu r)), applied to the
enclosed-mass profile; on discs the boost is the spherical MOG / spherical Newton ratio times the exact g_bar. Lensing uses
the same G_eff (Moffat's statement). Published constants: 2.

**R4 Emergent gravity (EG)** — Verlinde 2017 (SciPost Phys. 2, 016); Brouwer et al. 2017 (MNRAS 466, 2547). Apparent dark
mass M_D(r)^2 = (c H0 r^2 / 6 G) d(M_B r)/dr; point mass: M_D = r sqrt(c H0 M_B / 6 G), i.e. g = g_N + sqrt(a_M g_N),
a_M = c H0 / 6. Stated validity: isolated, spherical, static systems in the low-acceleration (volume-law) regime; no
external-field effect and no high-acceleration transition is specified. H0 = 70 km/s/Mpc (Brouwer) where a grader
fixes none; on G13a the harness's h cell. No covariant action. Published constants: 0.

**R5 (optional) Fuzzy dark matter (FDM)** — Hu, Barkana & Gruzinov 2000; Schive et al. 2014 (Nature Phys. 10, 496).
m = 1e-22 eV. Soliton core r_c = 1.6 kpc (m/1e-22 eV)^-1 (M_h/1e9 Msun)^(-1/3) at z = 0; beyond ~3 r_c the halo is NFW.
On every row graded here (radii >= several r_c) FDM's enclosed mass is LCDM's NFW mass; it is graded through LCDM's NFW
combinations and inherits LCDM's halo words. Published constants: 1 (m).

## 2. Words and how each cell is filled

Words: **PASSES / FAILS / NOT DECIDED / NOT PREDICTED / NOT GRADED.**
- **NOT PREDICTED**: the published theory does not fix the quantity the gate grades (outside its stated validity, or a
  regime its papers leave open). Never a pass.
- **NOT GRADED**: the theory predicts it, but no record grader is run here (and none was run for LCDM either where so
  marked).
- **INHERITED**: a word carried from the record's LCDM grade because the rival's prediction on that row is LCDM's by the
  rival's own construction (said per cell). An inherited word is a word, tagged.
- **Parent rows** read the word of the sub-row the sheet names (G0 via G0b, G10 via G10c, G11 via G11a, G13 via G13a),
  as FRZ1 and MUT2 read them; other sub-rows are printed beside.

Per gate (rivals: SFDM / SIDM / MOG / EG / FDM):

| gate | how filled for the rivals |
|---|---|
| G0 one covariant action (via G0b, derivation of the theory's own rules) | EG: FAILS (no action exists). Others: NOT GRADED (an action exists in the literature; the record never grades an action's derivation for any theory but form B; LCDM is NOT IN THE RECORD) |
| G1 Cassini quadrupole, line 5.2e-27 s^-2 | SIDM, FDM: PASSES INHERITED (GR). MOG: computed — anomalous quadrupole of the Galaxy's field at the Sun (Yukawa-enhanced tide minus Newton's) and the Sun's own Yukawa term. SFDM: NOT PREDICTED (the phonon EFT's behaviour near the Sun is set by higher-order operators the papers leave open). EG: NOT PREDICTED (no high-acceleration transition) |
| G2 wide binaries in Arm A's band | SIDM, FDM, MOG: Newtonian at 20 kAU (MOG computed) -> FAILS (as LCDM). SFDM: NOT PREDICTED (external-field behaviour of the phonon field in the Galaxy not fixed). EG: NOT PREDICTED (not isolated); its as-isolated boost printed beside |
| G3 PPN, planets | SIDM, FDM: PASSES INHERITED. MOG: computed anomalous acceleration at Mars vs Mars's bound as the record uses it, PPN gamma = 1 from the literature. SFDM, EG: NOT PREDICTED |
| G4 c_T = c | SIDM, FDM, SFDM (phonon is a scalar; tensor sector GR), MOG (tensor sector GR): PASSES INHERITED. EG: NOT PREDICTED (no dynamics) |
| G5 lensing slip (solar system) | SIDM, FDM, MOG: PASSES INHERITED. SFDM, EG: NOT PREDICTED |
| G6 Pal 4 Newtonian | SIDM, FDM: PASSES INHERITED (as LCDM). MOG: computed (Yukawa term at Pal 4's radius; PASSES iff the anomaly is below 1 % of g_N, the scale of the record's Newtonian reading). SFDM: NOT PREDICTED. EG: NOT PREDICTED (not isolated), as-isolated reading beside |
| G7 no dark-matter particle (letter) | SFDM, SIDM, FDM: FAILS (particle). MOG, EG: PASSES (fields / emergent, no particle) |
| G8 health, G9 alpha1 = alpha2 = 0 | NOT GRADED for every rival (the record grades neither row for any theory but form B), except EG: NOT PREDICTED (no action) |
| G10 via G10c | **computed** (section 3); G10a computed beside (section 4); G10b, G10d NOT GRADED |
| G11 via G11a | MOG, EG: **computed** on LFX1's chain (section 5). SFDM, SIDM, FDM: INHERITED from LCDM's L0 word (their halos at 0.1-3 Mpc are LCDM's by construction) |
| G12 DR4 Milky Way curve | FDM: PASSES INHERITED (soliton r_c ~ 0.16 kpc). SIDM, SFDM: NOT GRADED (core / superfluid spans the curve). MOG, EG: NOT GRADED |
| G13 via G13a | MOG, EG: **computed** on LFX1's G13a injection (section 6). SFDM, SIDM, FDM: INHERITED from LFX1's LCDM primary word (PASSES, FRAGILE) |
| G14 CMB | SFDM, SIDM, FDM: PASSES INHERITED (CDM-like linear cosmology by construction; FDM m = 1e-22 eV is allowed by the CMB alone). MOG, EG: NOT PREDICTED (no published Planck-likelihood reproduction) |
| G15 registered DR4 label | SIDM, FDM, MOG (Newton): NOT DECIDED (as LCDM). SFDM, EG: NOT PREDICTED |
| G16 MW vertical field, pulsars | NOT GRADED for every rival (as LCDM) |

## 3. G10c, like for like (computed)

Rows: LAW2's measured-radius rows exactly (`law2_core.build()`): the 91 raw HUDs (RAW10), FRIDA's 9, AGC 114905 (RAW_CUBE
C+D, 23.7 km/s at 9.9 kpc), SPARC R5 (LCU1's last three points), with LCU1's per-object s. For each rival:
- law rivals (SFDM, MOG, EG): reference log g = log10 of the rival's g at the row's radius from LAW2's g_bar (point mass
  for the single-radius rows, as LAW2 does for form B); LCU1's `grade` with pred_draws None.
- halo rivals (SIDM, FDM): LCU1's `predict` draws with the rival's enclosed halo mass (SIDM: section 1's core; FDM: NFW),
  relations R1-R4, LCU1's `grade`.
- **Words per sample** from LCU1's `grade`: FITS / FAILS LOW / FAILS HIGH / NO VERDICT. **G10c PASSES iff the raw HUDs and
  FRIDA both FIT and AGC 114905's measured 23.7 km/s lies inside the rival's 2.5-97.5 % band (laws: |Delta| <= 2 s with
  s = LCU1's s for AGC 114905 if listed, else 0.20 dex); FAILS if the HUDs or FRIDA FAIL (LOW or HIGH) in every
  relation used, or AGC 114905 is outside; otherwise NOT DECIDED.** SPARC R5 is printed beside as the control sample.

## 4. G10a (computed beside)

PD1 / QX8's SPARC grader: 175 galaxies, QX8's Upsilon grid (gas 1, disc U, bulge 1.4 U), weights 1 / (eV/V)^2, per-galaxy
best U, pooled weighted rms of log g_obs - log g_pred. Line: **rms <= 0.0660 PASSES**. Laws (form B algebraic, SFDM,
MOG, EG) are applied to g_bar per node; for MOG and EG through the spherical enclosed-mass profile M(<r) = g_bar r^2 / G
(the ratio method of section 1). SIDM and LCDM (twin): halo from R1 (Moster) on M* = 0.5 L[3.6] median draw, c from
Dutton & Maccio median, added to every node. Form B with QX8's exact-field table is the K0 row.

## 5. G11a for MOG and EG (computed)

LFX1's G11a chain (KRR1's harness with ISO1's isolated-sample counts, FBR1 A2's line, corners UNCORRECTED / CENTRAL /
FAVOURABLE / a2) with the LCDM mass function replaced by the rival's M3(r) for the lens and every neighbour, the baryons
being the lens's galaxy mass Mgal (stars + cold gas through the record's gas formula, as form B's lenses). Word as
LFX1's `word_of`: CENTRAL passes -> PASSES; else FAVOURABLE passes -> NOT DECIDED; else FAILS. Both footings run (the
harness's corrections are per footing); the rival is the same on both.

## 6. G13a for MOG and EG (computed)

LFX1's G13a injection (ZN4's grader driven as RTG13, GS4 gas +0.005, f* 0.034 and 0.0615, h cells 0.672 / 0.686) with
the cold-mass function = running max of max(M_eff(r) - M_b(r), 0): MOG M_eff = M_b(<r) [1 + alpha - alpha (1 + mu r)
e^(-mu r)] (enclosed-mass form; at 1-3 Mpc mu r >= 40 so shell corrections vanish); EG M_eff = M_b + M_D with section 1's
formula on the harness's M_b(r) grid, H0 = 100 h km/s/Mpc of the h cell. Line: G-OUT-M3 |Z| <= 2 in both h cells at a
graded f*; PASSES at either f*.

## 7. Tallies, the neutral tally and BEATS

- **Letter tally:** counts of the five words over all 17 rows, per theory: form B, MUT1's member, MUT2's action, LCDM
  (record: LCG1 / LAW2's 7 / 5 / 1 / 4), LCDM updated like for like (LFX1's G13a), and the five rivals.
- **Gates written in form B's language** (said openly): G7 (its letter asks for no particle species: it fails every dark
  matter theory by definition); G2 and G15 (the letter asks for Arm A's boost band / the registered label); G0 via G0b (a
  derivation of form B's own rule 6 from its own clock flow: no rival analogue).
- **Neutral tally:** the 13 rows left (G1, G3, G4, G5, G6, G8, G9, G10, G11, G12, G13, G14, G16).
- **BEATS:** theory T beats R on a tally iff PASSES(T) >= PASSES(R) and FAILS(T) <= FAILS(R) with at least one strict;
  NOT DECIDED, NOT PREDICTED and NOT GRADED count as neither. If T has more passes and more fails (or fewer of both),
  the word is **TRADE**. Ties: **TIES**.
- **Lane word:** for each rival and each target (form B 10/5/2, MUT1 11/4/2, MUT2 12/3/2), BEATS / TIES / TRADE / DOES
  NOT BEAT, on the letter and on the neutral tally. Verdict sentence: does any rival beat form B or the 11 / 4 / 2
  member, on each tally.
- An aside (not a word): LCG1's general-knowledge fill of GR's G0 / G8 / G9 cells, applied to the GR-based rivals,
  printed beside.

## 8. Controls

- **K0** (through RVL1's own driver): form B reproduces 10 / 5 / 2 per footing (record words); LCDM reproduces LAW2's
  7 / 5 / 1 / 4; LCU1's R1+NFW HUD median on LCU1's table -0.661 (+- 0.005); LAW2's raw-HUD form B median -0.507 /
  -0.545; G10a form B with QX8's table reproduces PD1's untruncated L0 rms 0.05605 / alt value in pd1.json (1e-4);
  G11a LCDM L0 CENTRAL chi2 8954.1 (rel 1e-6); G13a injection off reproduces ZN4's committed G-OUT-M3 Z (1e-9) and LCDM
  primary reproduces LFX1's -1.092 (canonical, f* 0.034, h 0.672; 1e-3).
- **K1** (each rival's implementation reproduces one number from its own paper, from memory):
  - SFDM: a0 = alpha^3 Lambda^2 / M_pl with BFK's benchmark gives 0.87e-10 m s^-2 (within 5 %).
  - FDM: Schive's r_c(M_h = 1e9, m22 = 1, z = 0) = 1.6 kpc (by construction; weak).
  - MOG: G_eff(r -> infinity) / G = 1 + alpha = 9.89 and the Yukawa range 1 / mu = 23.8 kpc (Moffat & Rahvar's numbers;
    analytic, weak).
  - EG: the general apparent-mass formula reduces to Brouwer's point-mass M_D = r sqrt(c H0 M_B / 6 G) numerically
    (internal; weak), and a_M = c H0 / 6 = 1.13e-10 m s^-2 at H0 = 70.
  - SIDM: no published number recalled with confidence; the internal check is that the matched isothermal solution has
    rho and M continuous at r1 to 1e-6 and reduces to NFW as sigma/m -> 0.
  The weak or memory-only K1s are departures by this file (D0): stated now, not after.
- **MUTATE:** (a) SFDM with a0 x 0 equals baryons-only Newton on every G10c row and moves the HUD median by > 0.3 dex;
  (b) SIDM with sigma/m -> 0 reproduces LCDM's NFW numbers on the same draws to 1e-6; (c) MOG with alpha = 0 equals
  Newton; (d) a planted Lean tally (one rival's G10 flipped to PASSES) must fail its certificate.
- **Lean:** `RVL1.lean` certifies every tally and BEATS word from the word lists (exit 0); `RVL1_MUTATE.lean` exit 1.

## 9. By-hand guess (before any number)

| theory | letter P / F / ND / NP / NG | neutral P / F / ND / NP / NG |
|---|---|---|
| form B | 10 / 5 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 |
| MUT1 member | 11 / 4 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 |
| MUT2 action | 12 / 3 / 2 / 0 / 0 | 10 / 2 / 1 / 0 / 0 |
| LCDM (record) | 7 / 5 / 1 / 0 / 4 | 7 / 3 / 0 / 0 / 3 |
| SFDM | 3 / 3 / 0 / 6 / 5 | 3 / 2 / 0 / 4 / 4 |
| SIDM | 7 / 4 / 1 / 0 / 5 | 7 / 2 / 0 / 0 / 4 |
| MOG | 6 / 4 / 1 / 1 / 5 | 5 / 3 / 0 / 1 / 4 |
| EG | 1 / 4 / 0 / 10 / 2 | 0 / 3 / 0 / 8 / 2 |
| FDM | 8 / 4 / 1 / 0 / 4 | 8 / 2 / 0 / 0 / 3 |

Guess per computed row: G10c FAILS for every rival (SFDM, EG lift the HUDs more than form B; SIDM and FDM keep LCDM's
~0.5 dex excess; MOG lifts too little at HUD radii, ~0.1 dex, possibly FITS the HUDs but then misses SPARC — G10c itself
might read NOT DECIDED or PASSES for MOG, the one live risk). G10a: SFDM near the line, EG and MOG FAIL. G11a: MOG FAILS,
EG FAILS. G13a: MOG FAILS (over-predicts), EG FAILS.

Guess for the verdict: **no rival beats form B on the letter tally**; on the neutral tally FDM and SIDM **TRADE** with
form B (fewer fails, fewer passes) and nothing beats MUT2.
