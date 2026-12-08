PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA18 RESULT: with the ellipticals' measured stellar masses one fermion mass serves galaxies and hot systems, and the early universe stops it

Written 2026-12-08 at about 03:04 UTC (clock read first). Criteria `CRITERIA.md` committed alone before any code
(sha256 f1b1de54...); the build was blind; stage 1 (controls) committed before stage 2; stage 2 ran once. Opened under
Carl's decision 2026-12-08b. kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay
adopted. A pass would not be an adoption. **Changes no gate word. Adopts nothing.**

## The lane's first line

| | canonical | alt |
|---|---|---|
| **W1**, row K (Kroupa, the control) | GALAXIES AND CLUSTERS PULL APART (gap 1.20), PA5's word | PULL APART (gap 1.11), PA5's word |
| **W1**, rows G and C (measured stellar masses) | **A WINDOW EXISTS [4.52, 8.79] eV**; HELD-OUT HOLDS | **A WINDOW EXISTS [4.40, 8.56] eV**; HELD-OUT HOLDS |
| **W2** at the window's top, xi = 1 | BUDGET SUPPLIES (need 3.63, supply 4.23 per baryon) | BUDGET SUPPLIES (3.38, 4.12) |
| **W2** at the window's top, xi_N = 0.74 | **BUDGET SHORT (factor 2.12)** | **BUDGET SHORT (factor 2.02)** |
| **W3** radiation, xi = 1 / xi_N | **EXCEEDED BY 3.33** / met | **EXCEEDED BY 3.33** / met |
| **W3** cold enough early | NOT EVALUABLE (mixed early universe; as if whole: FAILS BY 67 to 175) | NOT EVALUABLE (as if whole: 68 to 180) |
| **W4** non-detection, xi = 1 / xi_N | FAILS AT (a) / REASON STATED; (a) AND (b) CLEAR | the same |
| candidate on the rows graded here | **none** | **none** |

**What stops it:** at the temperature where there is enough of the fermion to fill the clusters, it counts as one
whole extra neutrino species against a limit of 0.3; at the temperature the limit allows, there is half of what the
clusters need. No cell has the budget and the radiation limit together (`PA18.lean`).

As stated before any number, "passes every row" could not be reached here: G11a and G13a are not graded in this lane,
and a dark component only adds pull, so G10c and G2 are not moved by it.

## Controls: READY

K1 row K reproduces PA5's thresholds and word on both footings (pa5.json to 1e-12). K2 the elliptical mean with no
fermion: row K +0.2099 / +0.1887 (PA5 +0.210 / +0.189), row G +0.0836 / +0.0649, row C +0.1422 / +0.1224 (EIM1's
printed stars-only values, within 0.0001). K3 PA5's own checks and twins pass through this lane's import. MUTATE
(Kroupa masses labelled measured) fails K2, as it must. The coordinating session re-ran both and got the builder's
output byte for byte.

## Numbers

**W1 (primary: PA5's profile U, reading (i), the law acting in hot systems).**

| row | footing | X-COP edge | ellipticals' edge | groups' edge | SPARC edge | word |
|---|---|---|---|---|---|---|
| K | canonical / alt | 4.52 / 4.40 | 10.5 / 9.49 | 3.59 / 3.32 | 8.79 / 8.56 | PULL APART |
| G, C | canonical / alt | 4.52 / 4.40 | none (grid floor 3 eV) | 3.59 / 3.32 | 8.79 / 8.56 | A WINDOW EXISTS |

With measured stellar masses the ellipticals already sit inside their gate with no fermion (+0.084 / +0.065 and
+0.142 / +0.122 against 0.15), so they set no lower edge; rows G and C give the same window. Held-out: half A's window
[4.63, 8.35] (canonical) holds on half B.

**Reported beside it, as PA5's rule has it:** under reading (ii) (no law in hot systems) the ellipticals still need
11.3 eV on row G and the word stays PULL APART (gap 1.29, canonical). The window exists only with the law acting in
the hot systems. With PA5's profile D the window is [4.52, 9.98] eV.

**W2.** Need: the fermion mass per baryon mass at the outermost X-COP point, median 3.63 (range 3.39 to 5.68)
canonical, 3.38 (3.13 to 5.51) alt; it is the same at both edges because the ceiling does not bind out there. Supply
for one thermal species, 5.41 m / m_abund(xi):

| | xi = 1 (Delta N_eff 1) | xi_N = 0.74 (Delta N_eff 0.3) |
|---|---|---|
| at m_high 8.79 / 8.56 eV | 4.23 / 4.12 (78 % / 76 % of the cold amount): SUPPLIES | 1.71 / 1.67: SHORT by 2.12 / 2.02 |
| at m_low 4.52 / 4.40 eV | 2.17 / 2.12: SHORT by 1.67 / 1.60 | 0.88 / 0.86: SHORT by 4.13 / 3.94 |

W2 does not depend on the elliptical row. Its row-K numbers were seen by the builder while testing the stage-2 code
on the control row; they are these numbers.

**W4.** (a) radiation: as W3. (b) dwarf spheroidals: PA5's row, shift below 1e-7 against 0.05, clear. (c) laboratory
searches act only through mixing with neutrinos; at zero mixing none applies: that is the stated reason, not a
computed number. (d) a hot share of the matter in structure: NOT EVALUABLE framework-natively; beside it, as
information and not used, the LCDM-processed bound on the summed neutrino mass, 0.12 eV (Planck 2018, quoted from
memory of the published abstract, not fetched), which a species of several eV at 30 % to 80 % of the cold amount
would exceed many times over inside LCDM.

### Arithmetic added after the result, no word, not in the Lean file

PA5's scalings (ceiling proportional to N_f alpha m^4, every threshold moving as that factor to the power -1/4,
number density as N_f alpha xi^3, Delta N_eff as N_f alpha xi^4) give, at the window's top, a supply of
4.23 x (Delta N_eff)^(3/4) per baryon (canonical; 4.12 alt) for any number of species, occupancy and temperature of
a rescaled Fermi-Dirac shape. Filling the clusters then needs Delta N_eff of at least 0.82 / 0.77, against 0.3: a
factor 2.7 / 2.6. So more species or a colder relic do not help; only a momentum distribution that is not a rescaled
Fermi-Dirac one (non-thermal production), or clusters holding more than the cosmic share, would.

## The two readings of this result, at equal strength

**For the candidate.** PA5's only hot-system obstacle is gone. On measured stellar masses one fermion mass between
about 4.5 and 8.8 eV keeps SPARC on the law and supplies X-COP, the groups and the ellipticals, on both footings, and
the window found on half the objects holds on the other half. It has a plain reason for not being seen in a
laboratory: no charge, no strong force, and no mixing is required of it.

**Against.** (1) No (mass, temperature) passes the rows graded here: the budget and the radiation limit exclude each
other by a factor 2.6 to 2.7 in Delta N_eff. (2) The fermion is at most 78 % of the cold amount, so the rest of the
early universe is still form B's cold field, and a mixed early universe has no grader in the record; treated as the
whole cold component it fails the early Jeans line by a factor 67 to 180. (3) The window needs the law to act in the
hot systems; without it the ellipticals still pull apart. (4) Only four of the seven ellipticals have a measured
stellar mass function, and PA5's gate is a mean that does not see the excess at 8 R_e. (5) PA5's best-profile
construction gives every hot system free shell masses up to the ceiling, which fits far more easily than a fixed
layout. (6) It moves neither the discs below the law (G10c) nor the wide binaries against the planets (G2), and it
was not graded on G11a or G13a.

## By-hand expectation: right

The window (about 4.5 to 8.8 eV), BUDGET SUPPLIES at xi = 1 and SHORT at xi_N, the radiation limit exceeded by 3.3 at
xi = 1, and no (m, xi) passing W2 and W3 together were all written in the criteria before the build.

## Limits

- The criteria's limits stand (four of seven measured; free shell masses; one thermal species; not blind in the strict
  sense).
- W2 assumes a cluster holds at most the cosmic share of a species that does not cool, and takes the need at the
  outermost data point with QX28's baryons under reading (i).
- The radiation limit 0.3 is PA5's frozen line.
- The builder's readings of the criteria are listed in `PA18_BUILD_README.md` (ten items); none changes a tolerance.
  The W3 cell "cold enough early" reads NOT EVALUABLE whenever the fermion is less than the whole cold amount, so the
  candidate line could be reached only above the abundance mass, where PA5's Jeans line fails; this follows from the
  criteria as written and was stated by the builder before stage 2.

## Hand-over

`pa18_stage2.json` stores, per X-COP cluster, only the ratio at the outermost point. The cumulative fermion mass at
every data point of every hot host is rebuilt by `pa18.py`'s `host_Mf(P5, h, f, m, reading)` at any mass in the
window. For the lensing shape around isolated galaxies (G11a) there is no host table here: what carries over is the
prescription (PA5's ceiling rho_max(m, sigma) with sigma from the circular speed, filled no further than needed).
Grading on G11a and on the outer cluster shear (G13a) belongs to the session that owns those harnesses and is not
done here.

## Files

`CRITERIA.md`, `pa18.py`, `PA18_BUILD_README.md`, `pa18_stage1.out|json`, `pa18_stage1_MUTATE.out`,
`pa18_stage2.out|json`, `pa18_make_lean.py`, `PA18.lean` (exit 0), `PA18_MUTATE.lean` (planted "budget supplied at the
radiation limit's temperature", exit 1), `PA18_lean.out`, `PA18_MUTATE_lean.out`.
