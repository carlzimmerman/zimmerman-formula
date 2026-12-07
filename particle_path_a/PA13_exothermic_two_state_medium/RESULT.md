PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA13 result: cold-born two-state dark medium with exothermic down-scattering (kick depletion)

## Provenance

- Record check: `RECORD_CHECK.md` (df9b61ef6f).
- Criteria: `FROZEN_CRITERIA.md` (41a42e8aa1), committed alone before any real-table number.
- Departures D1 (26bda19c61) and D2 (4a647aaae3), both POST-RESULT, each committed alone before use.
- Script and outputs: `pa13.py` -> `pa13.out` / `pa13.json` / `pa13_twins.json`. 173 s, one process, `nice -n 15`.
- Earlier runs are kept: `pa13_first_run.*` and `pa13_D1_run.*`.
- Lean: `PA13.lean` exit 0, `PA13_MUTATE.lean` exit 1.
- kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. Adopts nothing.

## Words

**SPARC half A: NOT EVALUABLE (grader not trusted), on both footings, in all three runs.**

| run | K5 (grid) | K7 (planted fail) | what failed |
|---|---|---|---|
| frozen | 286 dex | passes the gate | remaining mass formed by subtraction went <= 0 in 48 galaxies |
| via D1 | 0.115 dex | passes the gate | grid sensitivity at the edge of the evacuated zone |
| via D1 + D2 | 0.00214 dex, against the frozen 0.002 | passes the gate (0.0567, U 0.62) | K5 misses by 7 %; K7 not caught |

Every other trust check passed in every run (K1 to K4 and K6). A FAIL word needs K1 to K6, so the K5 miss blocks it. A
PASS word also needs K7, which failed in every run, as in PA10: the per-galaxy Upsilon absorbs a +0.5 dex halo-mass
error. I stopped at D2. A third grid change chosen to clear K5 would be grid shopping.

The other classes:

| class | canonical | alt | why |
|---|---|---|---|
| ellipticals (QX5, 7 systems, 2 / 4 / 8 Re) | NOT EVALUABLE | NOT EVALUABLE | no forward halo compiler in the record; the medium reduces to D here |
| X-COP clusters (7) | NOT EVALUABLE | NOT EVALUABLE | same; reduces to D |
| groups (20) | NOT EVALUABLE | NOT EVALUABLE | same; reduces to D (depletion at most 1.7 %) |
| Bullet Cluster | NOT EVALUABLE | NOT EVALUABLE | no table in the record |
| faint gas-rich UDGs | NOT EVALUABLE | NOT EVALUABLE | owner's standing rule |

Not graded: Solar System, wide binaries, KiDS, CMB, BBN, relic abundance, and survival of a cold-born chi2 population.

## Information (no word; read through D1 + D2, POST-RESULT)

Half A has 89 galaxies. The line is rms <= 0.0660 with 0.50 <= U <= 0.80. Halo rows use no a0, so they read the same on
both footings. Form B law-only on the same half: 0.050746 / U 0.57 canonical and 0.051658 / U 0.52 alt, both PASS.
Newtonian baryons alone: 0.2418 (PA7).

| B0 row | Z rms / U | MC median rms [16, 84 %] / U | MC draws passing | subset g_b < 0.1 a0 (canonical / alt) |
|---|---|---|---|---|
| M-DM | 0.1811 / 1.20 | 0.1809 [0.1758, 0.1875] / 1.20 | 0 of 20 | 0.3722 / 0.3555 |
| M-Du | 0.1725 / 1.20 | 0.1734 [0.1671, 0.1780] / 1.20 | 0 of 20 | 0.3612 / 0.3435 |
| B-DM | 0.1833 / 1.20 | 0.1820 [0.1755, 0.1910] / 1.20 | 0 of 20 | 0.3683 / 0.3535 |
| B-Du | 0.1752 / 1.20 | 0.1749 [0.1692, 0.1793] / 1.20 | 0 of 20 | 0.3592 / 0.3431 |

**Not a near miss.** Every row reads 2.6 to 2.8 times the line. The median U sits at the top of the grader's grid
(1.20), above the gate's 0.80 ceiling. The B0 M-DM rms is the same to 1e-6 at 400, 800, 1600 and 3200 radial points
(0.181078 to 0.181081), so the K5 miss does not move this number. The rows are also worse than the collisionless medium
D on the same compiler (0.0956 to 0.1180, PA7).

**Why it reads this way.**
- The kick sorts galaxies by escape speed. Where the central escape speed is below roughly u = sqrt(v_kick^2 + (v_rel/2)^2),
  about 450 to 480 km/s, f_esc is 1 and the inner medium is evacuated.
  - 55 of 89 galaxies have f_esc = 1 at 1 kpc.
  - Median k there is 1.2e3. Median v_esc is 287 km/s; median sigma_1D is 54 km/s.
- Where the escape speed is above about 600 km/s, nothing escapes and the halo stays NFW (21 galaxies have no
  depletion at 1 kpc).
- Few galaxies fall in between. Evacuation of M(<1 kpc): median 0.999, range 0 to 0.9997. Evacuation of M(<r_s): median
  0.991.
- So the dark-dominated low-mass discs lose the medium where their curves need it most, and the grader pushes them to
  the largest Upsilon. A smooth diversity of cores would need a gradual sequence. This mechanism gives a step at
  v_esc ~ v_kick.
- Which way the approximations push. Criteria section 2 states that every approximation leaves more inner medium than the
  full dynamics would: fixed potential, retained products kept at their birth radius, no re-expansion. The evacuation
  here is too strong, not too weak, so the approximations make this information reading too kind to the model, not too
  harsh.

**Twins (B0 M-DM Z, base rms 0.1811).**
- v_kick = 50 km/s: 0.1115, -38.4 %. Bites: nothing escapes, and it returns D.
- sigma x 0: 0.1115, -38.4 %. Bites. It is D exactly (K1 difference 0.0).
- w -> infinity: 0.1823, +0.7 %. Does not bite: disc velocities are well below w = 180 km/s, so the high-velocity
  cut-off never acts in discs.

**The outside model's claims, checked.**
- Core evacuation of 94-98 %: the evacuation happens, and it is stronger, 99 % inside r_s for most galaxies. But it is
  close to all-or-nothing across galaxies.
- Residual scatter of 0.005-0.048 dex: not reproduced. The graded pooled rms is 0.17 to 0.18 dex.
- The outside numbers are not results. They stay unverified, and this lane's numbers contradict the scatter claim.

**Hot systems.** Escape speeds from the record's own mass profiles:
- ellipticals 788 to 1854 km/s;
- X-COP clusters 1824 to 4584 km/s;
- groups 653 to 1686 km/s.

Escape is rare there and depletion is at most 0.07 % in clusters and 1.7 % in groups, so the medium is the plain
collisionless D. Whatever these systems need, this mechanism adds nothing to D there.

**Bullet Cluster.** sigma/m at v_rel 3000 / 4700 km/s is 0.0019 / 0.00032 cm^2/g, small. The record holds no Bullet table
to grade it against.

**The cited paper.** It is a real paper, Phys. Rev. D 113, 103015 (2026). Its benchmark kick (Delta m 100 eV, m 40 GeV)
is 21 km/s, between 21 and 22 km/s (Lean `paper_kick`). That sits below this lane's v_kick = 50 twin, which already
returns D. The 450 km/s benchmark needs Delta m of 45 to 46 keV at 40 GeV (Lean `bench_split`). The paper does not
propose this benchmark.

## Known answers and controls (run via D1 + D2)

| check | result |
|---|---|
| K1 sigma x 0 against PA7 D (4 combos) | 0.111473 / 0.095574 / 0.118037 / 0.101242, difference 0.0: PASS |
| K2 closed-form rho_f against RK4 | 8.6e-11: PASS |
| K3 f_esc against 1e6 isotropic kicks | 8.6e-5: PASS |
| K4 Hernquist potential / SIS Jeans | 1.2e-6 / 5.2e-6: PASS |
| K5 grid 3200 against 6400 | 0.00214 dex against 0.002: MISS (frozen run 286 dex; D1 0.115) |
| K6 planted pass | 0.0332, U 0.50: PASS |
| K7 planted fail (+0.5 dex halo mass) | 0.0567, U 0.62, passes the gate: MISS (the per-galaxy Upsilon absorbs it, as in PA10) |

## Verified and inferred

**Verified by computation here.** Every number above: one run, fixed seeds, the PA5 grader imported read-only, the record's
QX5 tables. Also the paper's journal record: INSPIRE and Crossref agree on PRD 113, 103015, DOI 10.1103/lcbj-grg8.

**Inferred, not checked:**
- the SHMR and c(M) coefficients (PROVISIONAL, from PA7);
- that a full dynamical treatment (re-expansion, kicked orbits, potential loss) would evacuate more, not less. That is
  the stated direction of the approximations, not a computation.

## Open

- A trusted grader for this class needs K7 to bite. A planted fail that the per-galaxy Upsilon cannot absorb is a
  grader-design question shared with PA10 and PA12.
- Nothing removes a relic chi2 population before BBN without the paper's EM dipole, which the owner's condition forbids.
- Cosmological conversion with sigma v constant at low v (the physical behaviour of an exothermic s-wave process) was
  not graded. The benchmark's cut-off at v_th is ad hoc for an exothermic process.
- Other benchmarks (v_kick, sigma0) were not scanned: one registered benchmark only.

## Re-grade via D3 (POST-RESULT): PA12's joint gate G*

Requested by the outside model, relayed by the owner through the coordinating session. D3 (d80aac2474) was committed
alone before any new number.
- **G\*.** T2.SPARC (free Upsilon) AND pooled rms at fixed Upsilon 0.5 <= 0.0660. Copied verbatim from PA12
  (origin b5e208a1e3).
- **Not blind.** The half-A rows above, and form B failing G*, were known before D3.
- **Unchanged.** K5 and the 3200-point grid. Half B is unread.
- **Run.** `pa13.py` -> `pa13.out` / `pa13.json`. The D2-run outputs are kept as `pa13_D2_run.*`.
- **Lean.** `PA13_D3.lean` exit 0, `PA13_D3_MUTATE.lean` exit 1.

**Word: SPARC half A NOT EVALUABLE (grader not trusted), canonical and alt, via D1 + D2 + D3.** K7 is now caught, but K5
still misses (0.00214 against 0.002 dex, untouched by G*). No further grid change was made.

| check | via D1 + D2 (T2.SPARC) | via D1 + D2 + D3 (G*) |
|---|---|---|
| K1 sigma x 0 = PA7 D | PASS (difference 0.0) | PASS (difference 0.0) |
| K2 rate equation against RK4 | PASS (8.6e-11) | PASS (8.6e-11) |
| K3 f_esc against Monte Carlo | PASS (8.6e-5) | PASS (8.6e-5) |
| K4 potential / Jeans | PASS (1.2e-6 / 5.2e-6) | PASS (1.2e-6 / 5.2e-6) |
| K5 grid 3200 against 6400 | MISS (0.00214 dex) | MISS (0.00214 dex) |
| K6 planted pass | PASS (0.0332, U 0.50) | PASS (free 0.0332, U 0.50; fixed 0.0340) |
| K7 planted fail (+0.5 dex) | MISS (passes, 0.0567, U 0.62) | PASS: caught (free 0.0567, U 0.62 passes T2; fixed 0.1675 fails G*) |

Information only, under G*. Halo rows use no a0, so they read the same on both footings.

Form B and the PA13 rows, graded by G* like for like: same half, grader and gate, both numbers taken from `pa13.out`.

| row (half A, G*) | Z free rms / U | T2.SPARC part | fixed-Upsilon rms | fixed part (<= 0.0660) | G* | MC median free / U / fixed (draws passing) |
|---|---|---|---|---|---|---|
| form B, canonical | 0.0507 / 0.57 | PASSES | **0.1195** | FAILS | FAILS | - |
| form B, alt | 0.0517 / 0.52 | PASSES | **0.1056** | FAILS | FAILS | - |
| PA13 B0 M-DM | 0.1811 / 1.20 | FAILS | 0.2923 | FAILS | FAILS | 0.1809 / 1.20 / 0.3001 (0 of 20) |
| PA13 B0 M-Du | 0.1725 / 1.20 | FAILS | 0.2773 | FAILS | FAILS | 0.1734 / 1.20 / 0.2836 (0 of 20) |
| PA13 B0 B-DM | 0.1833 / 1.20 | FAILS | 0.3235 | FAILS | FAILS | 0.1820 / 1.20 / 0.3309 (0 of 20) |
| PA13 B0 B-Du | 0.1752 / 1.20 | FAILS | 0.3014 | FAILS | FAILS | 0.1749 / 1.20 / 0.3083 (0 of 20) |

- **G*'s line was not set for this purpose.** The 0.0660 line in G*'s fixed-Upsilon part is reused from T2.SPARC, a gate
  where Upsilon is free. The record's own law fails it: 0.1195 canonical and 0.1056 alt (PA12 `pa12_A.out` lines 13-14,
  and this run). So **the G* FAIL for PA13 is a fail the law shares**, and it carries no word against PA13 relative to
  form B. No new line is set here after seeing these numbers.
- **What can be read like for like** (information, not a word):
  - The PA13 fixed-Upsilon rms is 2.3 to 2.7 times form B's on the canonical footing (0.2773 to 0.3235 against 0.1195),
    and 2.6 to 3.1 times on the alt footing (against 0.1056).
  - The free-Upsilon part separates the two without G*'s fixed part. Form B passes T2.SPARC (0.0507 / 0.0517) and every
    PA13 row fails it (0.172 to 0.183, U at the grid top). That fail is not shared by the law.
- **K7 is a trust check, answered apart from the class word.** Yes, the planted fail is caught under G*. Its free part
  passes T2 (0.0567, U 0.62); its fixed part reads 0.1675 against 0.0660. This answers only whether the grader can see a
  +0.5 dex halo-mass error. It does not make G* a fair word-bearing gate. The class word stays NOT EVALUABLE because K5
  misses.
- Twins, claims and hot-system rows do not depend on the gate, and their numbers are unchanged.

kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. A pass would not be an
adoption. Adopts nothing.
