PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA11 record check: what Path A (and the two named CFG lanes) already tried

Read before any criteria: `particle_path_a/README.md`, the RESULT.md of PA1 to PA10 (head sections), and the path-limited
search `git grep -l -i -E "fugacity|occupation number|two-fluid|normal fraction" -- particle_path_a
'campaign_fresh_gravity/CFG122*' 'campaign_fresh_gravity/CFG38*'`. Hits: `CFG122_FROZEN_CRITERIA.md`,
`CFG122_door4_superfluid/` (README, `cfg122_g2.py`, `cfg122_g6_twofluid.py`, reported rows),
`CFG383_bose_condensate_split/FROZEN_CRITERIA.md`, and `particle_path_a/PA1_phonon_sector_triage/RESULT.md` (a
"two-fluid" scope line only). No file in Path A uses "fugacity" or "occupation number". No lane in Path A has written
the identity nu(y) = 1 + n(sqrt y) or asked for a medium whose response is a Bose occupation number.

## What has been tried, with its words

| lane | what | word (as written there) | bearing on PA11 |
|---|---|---|---|
| PA1 | Phonon sector of a two-phase superfluid medium (Legendre form, Neon's action) | FAILS at G1, G5, G6, both footings. Best case force g_N + sqrt(a0 g_N), i.e. nu = 1 + y^(-1/2), +0.097 dex off at worst | This is M3's pure-phonon row. PA1 compared it with nu = 1/2 + sqrt(1/4 + 1/y) (written there as "the record's law"), not with the exponential nu of this lane; PA11 recomputes M3 against the exponential nu. The time-dependent and finite-temperature two-fluid system was out of PA1's scope |
| PA2 | Local phase rule: condensed where T_medium < T_c(rho) of an ideal Bose gas, one particle mass m | NO SINGLE MASS, both footings | Ideal-Bose LDA used for a phase boundary, never for the shape of the boost |
| PA3 | Two-phase class with one phase rule, hot-system gates | NO RULE IN THIS FAMILY SORTS THEM | Phase layout only |
| PA4 | Superfluid scale = dark-energy scale (Lambda_s^4 = rho) | CONTRADICTED / CONTRADICTED | Gives the BK a0 formula a0 = alpha^3 Lambda_s^2 / M_Pl; no exponential form |
| PA5 | Pauli-limited fermion medium | GALAXIES AND CLUSTERS PULL APART | Fermi statistics, phase-space ceiling; not an occupation-number boost |
| PA6 | Typed action grammar, kill cascade | NOT DECIDED | No genome with a Bose-occupation response is listed in its result head |
| PA7, PA8, PA10 | Forward halo compilers (NFW, self-interacting) on SPARC | NO REGISTERED ROW PASSES / NOT EVALUABLE | Halo shapes, not a response function |
| PA9 | Law modulated by the medium's dispersion (s = sigma^2 / v*^2) | KILLED both footings | Uses a dispersion, not an occupation number |
| CFG122 | BK superfluid door, both branches; G6 finite-T two-fluid EOS at T = m sigma^2 | Scoped no-go; G6 FAIL (0/3600 cells; only the isothermal normal component matches, for x >= 3) | M3's finite-T statement at EOS level was priced there; the shape of nu from a local superfluid fraction was not tested |
| CFG383 | Cold fluid as an ideal Bose gas; is the cluster "unsettled" fraction the normal fraction? | criteria read only (frozen file) | Ideal-Bose condensate fraction 1 - zeta(3/2)/D used for a cluster fraction, not for the boost shape |

## What is new in PA11 (so nothing is repeated)

- The target is the exponential law written as a thermal occupation number, nu - 1 = n(sqrt(g_N / a0)). No earlier
  lane asked which medium gives the 1 / (1 - e^(-x)) form, or tested a fugacity z.
- M1 / M2 (ideal Bose medium in a point-mass potential, both signs, with and without self-gravity) are new as a test of
  the boost's shape. PA2 / CFG383 used the same statistics only for phase fractions.
- M3 re-reads PA1's pure-phonon force against the exponential law and adds a local superfluid fraction from a stated
  (semi-ideal Bose) model, which PA1 and CFG122 did not do.
- M4 (KMS reading, mode frequency sqrt(g_N / l)) and M5 (polarised quantum oscillators) have no precedent in Path A or in
  the two CFG lanes searched. Prior art outside the repository is checked by a separate lane; this lane uses no network.

kappa = 1/2 FITTED. Footings never pooled. Nothing here is the framework's theory. Adopts nothing.
