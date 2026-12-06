PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA5 result: a light fermion dark medium limited only by the Pauli ceiling

Criteria: CRITERIA.md (sha256 56049dbe...b2df645), frozen 2026-12-06T19:09:52Z, committed alone (802a1a884a). No
departures. POST HOC throughout: information only, no gate word of the framework changes. kappa = 1/2 and 5.41 stay
FITTED. Nothing here is derived. A pass would not be an adoption. Inside this folder the 5.41 x baryon component is
called the dark medium.

The owner's words (2026-12-06, about 19:20 UTC, as relayed): "go go.. i will use reset but use opus 5.5 on medium as
much as you can".

## Lane word

**GALAXIES AND CLUSTERS PULL APART / GALAXIES AND CLUSTERS PULL APART** (canonical / alt). The gap is small: a factor
**1.20 / 1.11 in m_f**, which is 2.1 / 1.5 in the ceiling density, since the ceiling scales as m^4.

- Galaxies: SPARC tolerates a medium filled to the ceiling up to **8.79 / 8.56 eV**.
- Hot systems: X-COP and the groups are supplied from about 4.5 eV. The **X-ray ellipticals** set the lower edge and
  need **10.5 / 9.49 eV**. Without the ellipticals there would be a window of about 4.5-8.8 eV, but the ellipticals
  are part of the frozen gate.
- One thermal species with the cold component's amount needs m_abund = **11.25 eV**. Hot systems are supplied there,
  but it is 1.28 / 1.31 times above what the galaxies tolerate. It also needs Delta N_eff = 1, against a limit of 0.3.
  Its Jeans length at z = 1089 is **70 times** PA2's early-universe line.

Held-out halves: the frozen word is **NOT EVALUABLE** on both footings, because half A has no window. Half B on its own
shows a window ([7.35, 11.6] / [4.29, 11.1] eV). The coordinating session was told of this before this file was
written. The split has 2 and 5 X-COP clusters and 3 and 4 ellipticals, so the halves are thin.

## Words per part

| part | canonical | alt |
|---|---|---|
| P0 ceiling, coefficient 8.0048e-39 kg m^-3 (m/s)^-3 at 11 eV, g 2 | CHECKED | CHECKED |
| P1 SPARC, filled to the ceiling (U, frozen) | **GALAXIES TOLERATE m_f UP TO 8.79** (rms 0.0651, mean -0.004, U 0.57 at the edge) | **UP TO 8.56** (0.0660, -0.008, 0.51) |
| P1 SPARC, King core at the ceiling (D, reported) | up to 9.98 | up to 9.25 |
| P1 dSphs | tolerate the whole grid (median shift 1.3e-5 dex at 30 eV) | same |
| P2 X-COP, law in clusters (i) | **CLUSTERS SUPPLIED FOR m_f AT LEAST 4.52** | **AT LEAST 4.40** |
| P2 X-COP, no law (ii) | at least 5.00 | at least 5.00 |
| P3 ellipticals (i) / (ii) | at least 10.5 / 14.7 | at least 9.49 / 14.7 |
| P3 groups (i) / (ii) | at least 3.59 / 4.88 | at least 3.32 / 4.88 |
| P4 (i, U) | PULL APART, gap 1.20 | PULL APART, gap 1.11 |
| P4 (i, D) / (ii, U) / (ii, D), reported | gap 1.05 / 1.67 / 1.47 | gap 1.03 / 1.71 / 1.58 |
| P4 held-out | NOT EVALUABLE (half A: m_low 12.6 > m_high 8.35) | NOT EVALUABLE (11.9 > 7.93) |
| P5 abundance | **OUTSIDE** (m_abund 11.25 = 1.28 x the galaxies' m_high; the hot systems' m_low is 0.93 x m_abund) | **OUTSIDE** (1.31; 0.84) |
| P5 radiation | **RADIATION LIMIT EXCEEDED BY 3.33** (Delta N_eff = 1) | same |
| P6 early universe, Jeans length at z 10 and 1089 against 0.646 Mpc | **FAILS BY 70** at m_abund (45.4 Mpc at z 1089), 90 at m_high | **FAILS BY 70** / 92 |
| P7 | **MEETS THE CONDITION** | same |

Grid step: 2.6 % in m_f. Under profile D the gaps of 1.05 / 1.03 are about one or two grid steps, so they are marginal.

## Details

**P0.** rho_max = g m^4 sigma^3 / (2 (2 pi)^(3/2) hbar^3). The other conventions multiply the ceiling by F and every
m_f threshold by F^(-1/4):

| convention | F | thresholds multiplied by |
|---|---|---|
| g_f 4 | 2 | 0.841 |
| g_f 1 | 1/2 | 1.189 |
| fully degenerate | 5.947 | 0.640 |
| sigma = V_c / sqrt(3) | 0.544 | 1.164 (checked numerically, C2) |

Each of these moves every threshold by the same factor, so the gap factor does not change. Only the comparison with
m_abund moves.
- If the medium were a fully degenerate relic, the galaxies' edge would fall to about 5.6 eV. That moves it further
  from 11.25 eV.
- With g_f 1 the edge rises to about 10.5 eV. The abundance mass would then also double, so it does not help.

**Milky-Way check.** Take sigma 150 km/s and 11 eV:
- rho_max = 2.70e-23 kg/m^3;
- a medium uniform at the ceiling inside 30 kpc holds 4.51e10 Msun, which is 0.75 M_b. This agrees in order of magnitude with the
  coordinating session's figure of about 0.6.
- The SPARC grader over all 175 galaxies is stricter than that single radius. The large spirals' outer points set the
  edge, near 8.8 eV.

**Hot systems.** The profile there is free up to the ceiling: one shell mass per data point, which is **5 free numbers
per X-COP cluster** (35 in all). With no ceiling it fits X-COP to rms 0.002 (reading i) and 0.000 (reading ii). This is
far easier than PA3's fixed layouts, whose oracle floor was 0.113 / 0.119.
- So "clusters supplied" means only that the ceiling has room for the mass the gate needs. It is not a prediction of
  the profile.
- The ellipticals are the binding hot system. With the law alone their known answer is +0.210 / +0.189, the record's
  G10d line fail, reproduced here.

**Known answers and twins** (all pass, all bite):
- KA1: at m_f = 0, SPARC equals PA3's law-only row, rms 0.056047, to 1e-9. MT1 bites (rms 0.089).
- KA2: the Milky-Way check gives 0.752 M_b. MT2 bites.
- KA3: the unlimited ceiling with reading (ii) gives d = 0 where the needed mass is non-decreasing. MT3 (capacity
  scaling as m^2) moves the X-COP edge from 4.75 to 21.2.
- C1 and twin T0, C2, and C3 (Omega h^2 = 1 at 94.06 eV) with twin T3 all hold or bite as frozen.
- Lean: `PA5.lean` exits 0 (three theorems). `PA5_MUTATE.lean` exits 1 with an error in each of the three.

**P5.**
- One thermal species (g 2, at the neutrino temperature, T_cmb 2.7255 K stated) has 112.0 cm^-3 today.
- Omega h^2 at 11 eV is 0.1169, or 0.1181 with the common 93.14 eV. omega_d 0.1196 needs 11.25 eV (11.29 for 0.120).
- **The pasted identity is verified as written.** Its premise is that the occupancy scales the whole Fermi-Dirac shape.
  Then at fixed abundance rho_max ∝ (Delta N_eff)^-3, and N_f, xi and alpha cancel. This was checked by sympy, by 1000
  random draws (error 1e-15), and in Lean (`dneff_identity`). Its twin, with alpha^2 in the cap, bites.
- Consequence: Delta N_eff <= 0.3 at fixed abundance needs a ceiling-equivalent mass of at least **27.75 eV**. That is
  3.2 times what the galaxies tolerate.
- So meeting the radiation limit and keeping the galaxies quiet pull in opposite directions. A colder relic is heavier,
  and its ceiling is higher.
- The species turns non-relativistic near 1 + z = 2.1e4. At z = 1089 it counts as matter, so the 0.3 limit is read as
  the radiation count at nucleosynthesis.

**Production histories that evade the identity** (on paper, not graded):
1. A momentum distribution that is not a rescaled Fermi-Dirac and is colder at fixed number density, such as resonant
   or other non-thermal production. This lowers Delta N_eff, but the fine-grained cap stays set by the occupancy, so
   the galaxies' problem gets no better. It costs a production mechanism and a coupling, and so new constants.
2. A degenerate relic with a chemical potential. The occupancy can reach 1, which raises the ceiling by up to about
   6 (F above). That moves the galaxies' edge down, the wrong way. It costs a primordial asymmetry.
3. A medium that is only part of the cold component. This undoes the coincidence that motivated the lane. It costs a
   second component, which is the record's own route.
None of these removes the 1.2 gap or the early-universe failure.

**P6.** The Jeans lengths come from PA2's formula and corner. The free-streaming lengths, from the neutrino-temperature
formula, are larger:

| mass | lambda_J at z 10 | lambda_J at z 1089 | lambda_fs at z 10 | lambda_fs at z 1089 |
|---|---|---|---|---|
| 11.25 eV | 4.56 Mpc | 45.4 Mpc | 5.96 Mpc | 59.4 Mpc |
| 27.8 eV, xi 0.74 (the Delta N_eff 0.3 relic) | 1.37 Mpc | 13.6 Mpc | | |

The 27.8 eV relic still FAILS BY 21. A medium this hot erases structure below several Mpc at z = 10. Galaxies would
then have to form by fragmentation of larger structures, which is the known difficulty of hot dark media. Lyman-alpha
limits on thermal relics are at keV masses (from memory, not graded).

**P7.**
- The fermion is not a standard-model baryon and is not in the baryon density. It carries no electromagnetic or strong
  charge, has no atoms or chemistry, and does not cool radiatively, since it is collisionless.
- A thermal history needs a non-electromagnetic, non-strong coupling to the early plasma, which is neutrino-like.
- **MEETS THE CONDITION.**

## What would have to be true for this to be more than a coincidence

1. The X-ray ellipticals' excess would have to come down by about 0.026 / 0.009 dex, so that the galaxies' edge supplies them. At
   8.79 / 8.56 eV their mean offset reads +0.176 / +0.159, against the 0.15 line. Or the
   galaxies would have to hold less than the filled ceiling at about 10.5 eV, for example a King-like core that is
   slightly below the cap. The window then opens, but only on this kind of reading.
2. The medium would have to be cold early, with a Jeans length 70 times smaller at z 1089. That is impossible for a
   thermal relic at about 10 eV; it would need a non-thermal, very cold production whose fine-grained cap is still
   near 10 eV. Item 1 under P5 says such production does not raise the cap, but it would also have to keep Delta
   N_eff <= 0.3.
3. The abundance mass (11.25 eV) and the galaxies' edge (8.6-10 eV under the two profiles) would have to meet. They
   are within 1.3 now, but only under a frozen-occupancy convention that the evading histories above change.

## Notes and corrections

- The criteria's priors line says "QX28's 10 groups (GR0-GR9)". This was a miscount from the names only. QX28 has 20
  groups with 40 points, and the scripts use all of them, as the method section says. It changes no rule.
- The criteria's sketch (b) expected the clusters to be easy. They are: X-COP is supplied from 4.5 eV. The ellipticals
  were not anticipated as the binding system.

## Files and re-runs

- `pa5.py` (P0-P4, P6; 13.6 s, 106 MB) -> `pa5.out` / `pa5.json`.
- `pa5_abund.py` (P5; 0.5 s, reads pa5.json) -> `pa5_abund.out` / `pa5_abund.json`.
- `pa2_lib.py` is a byte-identical copy of PA2's pa2.py (blob 233562a07f). The grader logic is copied from PA3's
  pa3_p56.py (blob 206127e486).
- `PA5.lean`, `PA5_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`, `run_commands.txt`, `run_time*.txt`.

kappa = 1/2 and 5.41 FITTED. A pass is not an adoption. Adopts nothing.
