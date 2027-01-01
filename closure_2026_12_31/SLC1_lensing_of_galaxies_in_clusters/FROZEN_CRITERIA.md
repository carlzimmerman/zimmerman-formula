Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# SLC1, frozen page: does lensing see the halos of cluster galaxies stripped as hard as the "way down" rule strips them?

Alt only (a0 = 1.1312e-10 m/s^2), set P only, because only that was run. Cold dark energy, never a particle. The rival is called "ordinary halo".

## 1. Question

By the rule of [WDS1](../WDS1_the_way_down_to_the_stars/FROZEN_CRITERIA.md) a galaxy in a cluster keeps the mass in its middle and loses much of its halo farther out. Light from behind is bent by everything in a circle on the sky, less the ring around it. Is the loss that the rule gives at 30 and 100 kpc from the galaxy what the published measurements show?

## 2. What lensing would measure, from the stored runs

- Runs of the rule: `_external_data/wds1/runs/P_{3e10,1e11}_{round500,o1000_150}_d{1,2}_way_t{1..5}.npz`. Lone galaxy: `_external_data/lbl1/runs/P_{gal}_alone_d1_orig_t{1..5}.npz`. Older rule: `_external_data/lbl1/runs/P_*_d1_orig_t*.npz`. Second program: its masses on spheres only (`_external_data/lbl3/runs/way_*.json`), as a check.
- From each snapshot, averaged over all directions: mass in a circle of radius R on the sky, surface density in the ring, and their difference DS(R) (Delta Sigma) for R = 12 to 300 kpc. Every bit counts, also those that have left the galaxy.
- The smooth part is taken off, as the papers do with their cluster term: the bits that have left (marks 2 and 3) are put at random places on their own sphere round the cluster's middle, 200 times, and the mean DS of that is subtracted.
- **Weights.** A galaxy at distance r from the cluster's middle is seen at a projected distance between R1 and R2 with the odds sqrt(1-(R1/r)^2) - sqrt(1-(R2/r)^2). Each snapshot of 1 to 5 billion years gets this weight for the bin of the paper. Both orbits count the same, both draws too.
- **Galaxies that no run covers.** In a projected bin a share of the galaxies is farther than 1000 kpc from the middle in space, or is not in the cluster at all. Share beyond 1000 kpc: NFW, concentration 5, scale 320 kpc, out to 3000 kpc. Not in the cluster: 0.15 (range 0 to 0.30). Both are counted as lone galaxies.
- **Star mass.** Between 3e10 and 1e11 Msun straight in the log of the star mass; outside that the nearer galaxy, and said so.
- Error of the rule's number: half the difference of the two orbits, and half the change when the share "not in the cluster" goes from 0 to 0.30, added in squares.

## 3. Papers, radii, statistic

h = 0.7; lengths in kpc as they are at the galaxy (not comoving). Two windows: **"30"** = R from 12 to 60 kpc; **"100"** = R from 60 to 200 kpc, but not beyond half of the mean projected distance of the galaxies from the cluster's middle. 300 kpc is told beside and never votes: there the signal is the cluster's own.

| | paper | galaxies, star mass (Msun) | what is compared | votes |
|---|---|---|---|---|
| A | Kumar, More, Rana 2022 (HSC, year 1), arXiv:2205.00018 | red members of redMaPPer clusters, z 0.1 to 0.33, about 4e10; field galaxies matched in light and colour | log10 of cluster over field, straight from the measured points of its figure 4, four bins of distance | yes |
| B | Kumar, More 2024 (HSC, year 3), arXiv:2409.05795 | the same clusters, three bins of light | log10 of near (0.1 to 0.35 Mpc/h) over far (0.35 to 0.6), points of its figure 3 | yes, but counted with A as one survey |
| C | Wang et al. 2024 (DECaLS), arXiv:2305.13694 | redMaPPer, 5e10 to 2e11 | near over far, table 1 | yes |
| D | UNIONS 2026, arXiv:2607.14207 | redMaPPer, about 8e10 | near over far, table 1, with its second cluster model (table B1) as the model error | yes |
| E | Li et al. 2016 (arXiv:1507.01464), Niemiec et al. 2017 (arXiv:1703.03348), CFHT surveys | redMaPPer, 5e10; 5e10 and 1.5e11 | near over far, their tables | yes, as one survey |
| F | Sifon et al. 2018 (MENeaCS), arXiv:1706.06125 | members of massive near clusters, 1e10 to 1e11 | mass per star mass, near over far; told beside, star masses below the runs | no |
| G | Bergamini et al. 2019 (strong lensing with star speeds, three cluster cores), arXiv:1905.13236 | galaxies within about 300 kpc of the middle | mass in a circle of 30 kpc at star mass 3e10 and 1e11 | only if K3 holds |
| H | Natarajan et al. 2009 (Cl 0024+16), arXiv:0711.4587 | bright early types | near over far, abstract | no, one cluster |

- **From points (A, B):** in each window the one factor f that brings the field galaxies' curve C(R) onto the cluster galaxies' points D less the cluster's own part H: f = sum w (D-H) C / sum w C^2, w = 1/error^2. C is the best fit of an NFW halo and a point mass to the field points of the same bin. **The rule's f is made with the same formula, the same radii and weights** from DS(cluster)/DS(lone). H: off-centre NFW with the paper's cluster mass, once with the middle as given, once with a quarter of the clusters misplaced by 0.2 Mpc (Rayleigh); the mean is used, half the difference is an error.
- **From tables (C, D, E, F, H):** the published masses are fits of a model and not measured. So from each published mass and the paper's own profile DS at 100 kpc (and at 30 kpc only where the paper has points inside 50 kpc) is worked out, divided by (star mass)^0.5, and only then compared between near and far bins. Errors are carried over.
- **Near and far:** far is the paper's outermost bin; near are the bins with mean projected distance below 600 kpc. The rule's far value has the share beyond 1000 kpc in it (section 2).

**q = log10(measured) - log10(the rule's)**, e = all errors in squares. A number **can tell** if e is at or below 0.3 dex.

## 4. Words

- **AGREES:** every survey that can tell has |q| at or below 2 e, and at least two surveys can tell.
- **TAKES TOO MUCH:** at least one survey that can tell has q above 2 e, and none has q below -2 e.
- **TAKES TOO LITTLE:** the same the other way round.
- **CANNOT TELL:** fewer than two surveys can tell, or they contradict each other.

Inside one survey the bins are put together by their errors, for each window by itself (near bins only). The word is given for each window and for both together. The worse of the two counts.

**The rival, by the same lines.** Ordinary halo: NFW with the mass that the same survey finds for its field galaxies (A), else from the field relation of star mass and halo mass used in the paper; cut by the tide: m(<rt)/rt^3 = (3 - dlnM/dlnR) M_cluster(<R)/R^3, R the innermost place reached so far, density times 1/(1+(r/rt)^2). Same cluster, same orbits, same weights. Its error: half the difference to a cut at the present place. Published shares from simulated clusters (TNG, EAGLE) are told beside it.

**Older rule:** the same as the rule, draw 1.

## 5. Known answers, and sabotage

- **K1.** The field points of A, read from the figure and fitted here, give the paper's halo mass within 0.10 dex in each of its four bins. If not, A does not vote.
- **K2.** DS of the lone galaxy at the start, from the law's formula and from the snapshot after 1 billion years: within 5 per cent at 30 and 100 kpc.
- **K3.** Is the rule's lone galaxy the survey's field galaxy? DS at 30 and 100 kpc for the star mass of A's field galaxies, less the measured one: within 0.15 dex. If not, only ratios count and G has no vote.
- **Sabotage.** A galaxy with its stars and nothing else must be refused in both windows by A. If it is not, A cannot tell in that window.

## 6. Odds, written down before any number of the rule was put beside a measured one

The rule: AGREES 0.20, TAKES TOO MUCH 0.45, TAKES TOO LITTLE 0.05, CANNOT TELL 0.30. At 30 kpc alone AGREES 0.45; at 100 kpc alone TAKES TOO MUCH 0.50. Older rule: AGREES 0.25, TAKES TOO MUCH 0.40, CANNOT TELL 0.30. Ordinary halo: AGREES 0.50, CANNOT TELL 0.30. K3 at 30 kpc 0.7, at 100 kpc 0.5.

## 7. What was seen before this page

- The rule's masses on spheres (`wds1_grade.out`): at 30 kpc -0.14 to -0.45 dex, at 100 kpc -0.30 to -0.83, older rule -0.22 to -0.28 and -0.43 to -0.60.
- The papers' tables, abstracts and figures. In A the fitted halo masses, cluster over field, are -0.50 (+0.32, -0.72), -0.13, -0.11, -0.07 dex in the four bins. So both sides were known in the rough. They had not been set against each other in the same quantity, and the rule's DS had not been worked out.
- This is a test after the fact of a rule that was made after failures were seen. It is no blind test.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
