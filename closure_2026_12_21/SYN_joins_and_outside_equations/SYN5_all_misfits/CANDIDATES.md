# SYN5 CANDIDATES: one table of every misfit (rows, variables, covariance, words)

Committed alone, before any fit and before any newly computed row. Spec: `../FROZEN_CRITERIA.md` (99b687b7d8), lane SYN5. Information only; adopts nothing; moves no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10), never pooled.

**Not blind.** Every stored value named below was read from its source first. New here and not yet seen: the rows marked COMPUTED, and every fit.

## Currency

D = log10(g_obs / g_law), law g^2 / (a0 + g) = g_N, baryons only, no cold part, no supply edge, no external field (exceptions stated per row).
The CAG6 ledger (`hunt_2026/u10_ledger.py`) used the kernel 1/(1 - exp(-sqrt y)). Its rows are moved to the law named above by adding
log10(nu_exp(y) / nu(y)). That is a correction of the input, applied to every row taken from the ledger, and to none of the others.

Star masses are on the Chabrier / Kroupa scale in the primary table. **Variant S** raises the stars of every early type by 0.15 dex (Li et al. lenses included).
Common errors of the star scale sit in the covariance, not in the row error.

## Rows (42)

`u10` = ledger row, kernel moved. Error = the row's own error; the 0.07 floor and the common modes come on top. f = hot-gas fraction (hand input, as in CAG6; CAG6's value where CAG6 had the row).
M_tot / M_enc = hand factor from baryons inside the radius to all the system's baryons (used only for the law speed).

| id | source | own error | f | M_tot/M_enc | z |
|---|---|---|---|---|---|
| sparc_in | COMPUTED: `hunt_lib.load_sparc` (0.5 / 0.7), median over galaxies of the mean D at r < 2 R_d | resampling | 0 | M_b of the table | 0 |
| sparc_out | COMPUTED: the same at the last three points | resampling | 0 | M_b of the table | 0 |
| diskmass, mw_kz | u10 (diskmass FRAGILE, -0.011 at another star scale) | 0.05 | 0 | 2, 1.2 | 0 |
| mw_out | GAX1 RESULT line "+10.4 +- 1.8 / +8.7 +- 1.8 km/s", minus 1 km/s for the kernel (SUN1 section 4); D = 2 log10(V / (V - dV)), V 227, r 14.5 kpc | 1.8 and 4.6 km/s (Sun) | 0.02 | 1.1 | 0 |
| rc100 | RCR1: D_abs -0.060 / -0.068 in log V, twice that in g; baryons COMPUTED from its inputs (halo-free) | 0.106 / 0.104 | 0 | 2 | table |
| hud | HCR1, J corner: -0.422 / -0.459 (the friendliest justified corner; central chain -0.647 / -0.686) | 0.055 | 0 | 1.3 | 0.02 |
| agc114905 | HCR1 `agc114905`, central i 31 deg: -0.727 / -0.765. The upper end (+2 s, stars halved) is the 3.55 times the baryons' pull of NWT15 | 0.119 | 0 | 1.2 | 0.018 |
| kids_late, kids_early | ILC1 / HGE1 K2 as in CAG6, plus the record's cold-gas rule (EMR1: gas / stars = 10^(6.63 - 0.69 log M*)) for both | 0.085, 0.015 | 0.15, 0.30 | 1 | 0.25 |
| atlas3d, pne, sluggs_low, sluggs_massive, slacs | u10 | 0.05 | as CAG6 | 2, 1.5, 1.5, 1.2, 2 | 0; slacs 0.2 |
| xray_ell | QX18: +0.210 / +0.189 (replaces the ledger row, same galaxies) | 0.076 | 0.15 | 1.1 | 0 |
| li_200, li_1M | COMPUTED: law alone on Li et al.'s clean1, LIP1's groups 0.15-0.25 and 0.5-1.1 Mpc, masses on the review's scale (-0.010 dex) without the early +0.15; no neighbours, no host term. D = log10 of the group amplitude | fit | 0.25 | 1 | table |
| pairs | u10, no external field | 0.05 | 0.20 | 1 | 0.02 |
| kt_groups | as CAG6 | 0.10 | 0.60 | 1 | 0.01 |
| erass1_groups | u10 | 0.05 | 0.75 | 1 | 0.1 |
| lov2500, lov500 | FLP1 `flp1_a1.json`, medians of E (stars 0.75 of the relation inside R2500) | 0.056, 0.026 | 0.75, 0.80 | M_b(R500), 1 | 0.02 |
| efeds5, efeds20, xxl, hsc, kidscl, pointed | CLD headline residual r against form B's floor (`cld_combine.out`, h 0.672, "with every error" centre): +0.213, +0.059, +0.116, +0.089, +0.012, -0.027 (mean of LoCuSS, CCCP, SPT). COMPUTED: total mass = 6.41 x 10^r x M_b, M_b(R500) from CLD01 T3, R500 from it, D at R500 | lensing only: 0.188, 0.071, 0.057, 0.036, 0.055, 0.030 | 0.80 to 0.88 | 1 | 0.35, 0.35, 0.3, 0.3, 0.25, 0.2 |
| xcop_core, xcop_02 | u10 (50 kpc; 0.2 R500) | 0.05 | 0.60, 0.80 | M_b(R500) | 0.06 |
| xcop_500 | LCR1 K3: median M_obs / M_law 1.618 / 1.492 at R500 | 0.03 | 0.87 | 1 | 0.06 |
| clash, bullet | u10 | 0.05 | 0.70 | 5, 4 | 0.35, 0.3 |
| lg_field, mw_classical, m31_bright, mw_ufd, coma_udg | SE2 posteriors (all measured systematics in), anchor added back | SE2 sd | 0 | 2 | 0, Coma 0.023 |
| df2_df4 | RB2: -0.74 and -0.94 / -0.78 and -0.98, mean | 0.10 | 0 | 2 | 0.005 |
| tdg | u10, no external field | 0.05 | 0 | 1.5 | 0.01 |
| gc_outer | Pal 3, Crater, Pyxis (inner bin), Pal 14 and Pal 4 (SHO31 `sho31.out`): mean of 2 log10(sigma_meas / sigma_law), stars M/L 1.6, Milky Way field in | scatter / sqrt 5 | 0 | 2 | 0 |

Dropped from CAG6: `erass1_cl` (its catalogue masses are themselves set by the shear now read directly in `hsc` and `kidscl`).
Wide binaries, separate line, never fitted: registered DR4 boost 1.1375 +- 0.0629 / 1.1575 +- 0.0572 (README) against the middle of the law's band (1.1714 / 1.2092).

**Rows that share data.** sparc_in with sparc_out; mw_kz with mw_out; hud with agc114905 (same inclination problem); kids_early with kids_late; li_200 with li_1M; sluggs two; lov two;
eFEDS two; X-COP three; hsc with kidscl (eRASS1 gas). They stay separate rows with a shared mode.

## Variables

1. law speed (G M_tot a0)^(1/4); 2. g_bar at the radius; 3. hot-gas fraction, floored at 0.003 for the logarithm; 4. baryon mass inside the radius;
5. tau = dynamical time over the age of the universe at z, with t = sqrt(r / g_law). **The law's own g is used, not g_obs**: with g_obs the misfit would sit in its own variable.
The g_obs version is printed beside it. Age: flat, 0.3153, h 0.674. Speed and baryon mass are the same variable up to M_tot / M_enc, so there are about four independent tries, not five.

Each variable: linear in its logarithm (2 numbers) and a step (3 numbers: two levels and the place, scanned between the rows). Ten tries in all.

## Covariance

C = diag(own^2 + 0.07^2) + sum of outer products of shared errors. e = d log g_law / d log g_N at the row.

| mode | size | acts on |
|---|---|---|
| star mass scale | 0.10 dex | -e x star share, every row except rc100, hud, agc and SE2's (already in their errors) |
| early-type stars beyond that | 0.10 dex | the same, early types only; half for Li |
| hydrostatic masses | 0.04 | lov two, X-COP three, xray_ell |
| shear scale | 0.025 | kids two, li two, slacs, eFEDS two, xxl, hsc, kidscl, pointed, clash, bullet |
| cluster gas scale | 0.03 | -e x f, groups and clusters |
| shared samples | sparc 0.03, Milky Way 0.02, inclination 0.07, kids 0.03, li 0.03, sluggs 0.03, lov 0.04, eFEDS 0.05, X-COP 0.03, eRASS1 0.03, dwarf method 0.10 | the rows named above; dwarf method: SE2's five |

"Independent" = the diagonal of C alone, same total size per row. "CAG6 errors" = own and floor only.

## Words (per footing, on all 42 rows with C)

ONE VARIABLE ORDERS THEM: at least one of the ten has p >= 0.05. Otherwise NONE DOES. Ten looks: the largest of ten p values is printed with 1 - (1 - 0.05)^10 = 0.40 beside it, as the chance that noise alone lifts a false one.
Leave one class out on any pass (classes: cold discs, gas-rich diffuse, early types, field lenses, groups, clusters, hosted dwarfs and globulars).
Printed, setting no word: rows without hosted systems and globulars; variant S; hud at its central chain; CAG6's rows with today's values; the floor that would bring the best description to p 0.05.

**Second currency.** Form B, rule 6 as worded, rule 5 as written. Inside R_3 the pull is the law's, so discs, dwarfs, lov2500 and tau rows keep D. The 200 kpc lenses: D moved by
form B's own ratio on Li's group. li_1M: the review's 1.454 / 1.443. lov500, erass1_groups, kt_groups, pairs: D as an upper value (form B adds only beyond R_3). Clusters: r above against the floor, one-sided, X-COP -0.063.
Rows with only a one-sided reading are tabled and enter a fit only when they lie below the floor. Words are printed for it, no headline.

## Controls

- K1: CAG6's own rows (`cag6_results.json`) through this code give within-P constant 57.1 / 15, H2b 47.66 / 17, H3m 53.35 / 17 (0.01).
- K2: kernel nu(0.5) = 2, nu_exp(0.5) = 1.972654. K3: planted D = 0.1 + 0.2 log x is returned to 1e-9 with C.
- K4: SPARC class mean over all points against GB1's +0.027 / -0.001 (0.03). K5: law projection against v^2 / (4 G R) in the deep limit (1 per cent).
- MUTATE: D replaced by a straight line in log tau plus 0.03 dex of noise. The word must become ONE VARIABLE ORDERS THEM and the run exits 1.

After the frozen fits at most two two-variable descriptions, labelled POST HOC.

## Expected, written now

NONE DOES on both footings (0.93: the diffuse discs and the Coma dwarfs are 1.5 dex apart at the same speed and g_bar). Least bad on all rows: hot-gas fraction (0.5). Without hosted systems: hot gas or tau, still
failing (0.75). tau: groups and diffuse discs have similar tau and opposite signs, so it should fail (0.8). Independent errors: same word (0.95).

Termination line: SYN5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
