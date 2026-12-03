# DR4EA1 phase 1: Gaia DR4 per-source epoch astrometry, an inventory

DRAFT lane, information only. No data file body or any part of one was downloaded: no Parquet bytes, no footer, no
data row, no TAP query, no DataLink call. kappa = 1/2 FITTED; footings never pooled; nothing adopted. Nothing here says
any data confirm, support or rule out a theory.

**Sources.** (a) ESA's DR4 data model on disk (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/datamodel/`,
`vosi_tables.xml` parsed by script; fetched 2026-12-02T11:59:09Z). (b) On-disk bulk records: `closure_2026_12_02/DR4BLK1_bulk_transport/`
(`m1_RESULT.md`, `m1_map.out`, `m1_transport_manifest.json`) and the GaiaSource size listing that W1 saved
(`real_research/data/widebinaries/dr4_extract_bulk/listing/_data_file_sizes.txt`). (c) New today: 28 anonymous HTTPS GETs,
one connection, generic client name, 1.5 MB in all, logged in `fetch_log.tsv` (URL, UTC time, status, bytes, sha256),
made by `ea1_fetch_listing.py` (it refuses any URL that is not a listing, a `_*.txt` size/checksum file or an ESA DR4
documentation page): 8 ESA DR4 documentation pages and 20 bulk-repository listing requests. Saved copies are in
`fetched/` (all under 0.5 MB). The repository answers a missing path with its generic 6,065-byte index page (sha256
e9b4d4d8...); 13 such answers mean "path absent", and their duplicate copies were deleted (one kept as
`fetched/cdn.gea.esac.esa.int__Gaia__gdr4index.html`). The repository's index page lists directories through an object-store
host outside ESA's domain; that host was NOT contacted (the brief allows only ESA hosts), so directory names were found
by asking for `_data_file_sizes.txt` under candidate names. **Everything from a web page is PROVISIONAL**; the parsed
numbers are in `ea1_listing_summary.out` (script `ea1_listing_summary.py`, no network).

---

## 0. The answer in five lines

1. DR4 publishes epoch astrometry for **all** sources of the main astrometric solution (2.79 billion), one row per source
   x field-of-view transit, as the DataLink product `epoch_astrometry` (129,625,750,708 rows, 75 TB). It is **not** a TAP
   table and **not** in the public bulk repository; ESA serves it by DataLink per source_id, or as a whole by SFTP on
   request to the Gaia Helpdesk (ESA documentation section 23.2.3, PROVISIONAL).
2. Pre-computed per-source quantities that use the time series ARE in the bulk repository: `spurious_signal` (an
   astrometric circular-orbit periodogram, `astro_circ_freq_fap`, and scan-angle model fits for nearly all sources,
   179.75 GB), the quality fields of `all_source_astrometry` (RUWE, gof, excess noise, transit counts, scan-direction
   strengths, 604.46 GB), `nss_acceleration_astro` (only the significant 10-parameter solutions, 1.16 GB) and
   `nss_epoch_flags` (19.41 GB). The 10-parameter (acceleration + jerk) solutions were computed for 1.716 billion sources
   but only a selected 14.25 million went to the NSS pipeline; the non-significant values are not published.
3. Epoch data for the 14,832 catalogue stars: about 0.5-0.9 GB in ESA's serialisation (35-58 kB per star), 1-3 GB as
   DataLink output (PROVISIONAL factor). The shell (36,000 stars): 1.2-2.1 GB, 2-6 GB by DataLink. A field calibration
   of 0.2 / 1 / 2 million stars: 7-12 / 35-58 / 69-116 GB (more through DataLink).
4. With DR4's own proper-motion errors, a fit to the epoch data sees: orbits with P of about 0.3-40 yr down to brown-dwarf
   masses at 100-400 pc; accelerations of companions at a = 10-30 AU (P 30-200 yr) of 0.05-0.75 Msun; nothing at
   a >= 100 AU. RUWE < 1.4 already removes most of the first group and little of the second.
5. The companions that bias a wide pair most (0.1-0.5 km/s) sit at a = 30-1000 AU (P = 150-40,000 yr). Epoch
   astrometry cannot see them at these distances unless they are luminous and resolved, which the registered
   `ipd_frac_multi_peak` and 30 kAU neighbour cuts already handle.

---

## 1. Products that carry or use the time series

| product | how served | row = | key columns (unit) | link to source_id |
|---|---|---|---|---|
| `epoch_astrometry` | DataLink only, retrieval type `EPOCH_ASTROMETRY`; not TAP, not in the bulk repository; bulk by SFTP on request (75 TB) | one source x one FoV transit ("any combination of source_id and transit_id occurs exactly once") | `centroid_pos_al`, `centroid_pos_ac` (local plane coordinates w, z, mas; 10-element arrays SM + AF1-AF9); `centroid_pos_error_al/ac` (mas, arrays); `obs_time_tcb` (ns since J2010.0, arrays); `obs_time_bary_corr` (ns); `scan_pos_angle` (deg, arrays); `parallax_factor_al/ac`; `colour_factor_al/ac`; `used_by_agis_al/ac` (bool arrays); `ra0`, `dec0` (deg, reference point = the source's J2017.5 position); `agis_source_excess_noise` (mas, UNscaled); `transit_id` (encodes OBMT time, FoV, CCD row); `multipeak`, `blended`; `ipd_error_al` | `source_id` (copied from `all_source_astrometry`); availability flag `all_source_flags.has_epoch_astrometry` |
| `bright_source_epoch_astrometry` | DataLink | as above | as above | 49 of the 51 brightest stars only; irrelevant here |
| `crowded_field_epoch_astrometry` | DataLink | as above | as above | crowded-field sources only; irrelevant |
| `nss_epoch_flags` | DataLink and bulk `Non-single_stars/NssEpochFlags/` (1,788 files, 19.41 GB) | one NSS source x transit | `transit_id`, `al_ccd_used` (bool[10]), `al_used`, `g_used`, `rv_used`, `solution_type`, `source_id_secondary` | `source_id`; only sources with an NSS solution (about 2.7 billion rows per DR4LIT1, PROVISIONAL); known issue: no flags for about 945,000 resolved-pair DiverseAcceleration / DiverseJerk pairs |
| `spurious_signal` | TAP and bulk `SpuriousSignal/` (1,788 files, 179.75 GB) | one source, "nearly all sources with published photometric and astrometric time series" (about 1.98 billion rows, DR4LIT1, PROVISIONAL) | `astro_n_obs` (selected AL observations; null below 15); `astro_circ_freq` (1/d) and `astro_circ_freq_fap` (log10 FAP) of a circular-orbit GLS periodogram on the AL series with the 5 astrometric parameters fitted jointly (Delisle and Segransan 2022 model); `astro_circ_scanangle_freq_offset/_fap` (same with a K35 scan-angle term); `astro_scanangle_ampl35` (mas), `_sig35`, `_red_chi2`, `_f2` (VET1's V1 uses `_sig35`) | `source_id` |
| `all_source_astrometry` | TAP and bulk `All-source/AllSourceAstrometry/` (2,817 files, 604.46 GB; DR4BLK1's listing hash 5b262f26... matches today's) | one source (2,793,009,568 rows) | `ruwe`, `astrometric_gof_al`, `astrometric_chi2_al`, `astrometric_excess_noise` (mas, rescaled), `astrometric_n_obs_al`, `astrometric_n_good_obs_al`, `astrometric_matched_transits`, `matched_transits`, `visibility_periods_used`, `scan_direction_strength_k1..k4`, `scan_direction_mean_k1..k4` (deg), `ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak`, `astrometric_params` (2015 = a 10p acceleration solution), `pmra/pmdec` and errors (mas/yr), `ref_epoch` (J2017.5) | `source_id` |
| `all_source_flags` | TAP and bulk `All-source/AllSourceFlags/` (1,788 files, 43.57 GB) | one source | `has_epoch_astrometry` (bool), `non_single_star` | `source_id` |
| `nss_acceleration_astro` (+ `_supp`) | TAP and bulk `Non-single_stars/NssAccelerationAstro/` (1,788 files, 1.16 GB) | one source with a validated acceleration / jerk solution (about 3.4 million, DR4LIT1, PROVISIONAL) | acceleration and jerk components and significance (62 columns) | `source_id`; already removed by the registered cut 12 ("every DR4 table") |
| `nss_two_body_orbit` | bulk `Non-single_stars/NssTwoBodyOrbit/` (1,788 files, 2.63 GB) | one orbital solution | orbital elements | `source_id`; already in cut 12 |
| `commanded_scan_law` | TAP and bulk `Auxiliary/CommandedScanLaw/` (9 files, 0.98 GB, partitioned by revolution ranges) | one time step of the commanded attitude over the 66 months | attitude (17 columns) | none; used to compute each star's scan geometry (number of transits, scan-angle spread) for the null's cells without any epoch data |

What is NOT published: the 10-parameter (5 + pseudocolour + acceleration + jerk) solutions for all stars. ESA's
documentation (section 4.4.9, PROVISIONAL) says AGIS computed valid 10p solutions for 1.716 billion sources and delivered
to the NSS team only sources with parallax > 0.5 mas, G < 18, a 3-sigma acceleration or jerk, more than 11 visibility
periods, error-ellipsoid semi-axis < 100 mas and parallax over error > 20 (14,253,041 sources); after validation about 3.4
million are in `nss_acceleration_astro`. A star's acceleration below the delivery cut is therefore available only by
refitting its epoch astrometry. ESA names a Python package (`Gaiasupdate`) that reads epoch astrometry and reproduces the
5-parameter solution.

Not searched: per-CCD photometric or image products (`epoch_image`, 136 TB) are outside this lane.

## 2. Sizes, partition and what must be read

### 2.1 Partition (checked on the listings)

Every source-based bulk product read here sits in `data/region=<code>/sector_<k>/<Product>_<code>_<k>_<part>.parquet`.
`<code>` is one base-pixel character (0-9, A, B) followed by base-4 digits: a nested HEALPix pixel at level 2-6, refined
where the sky is dense (1,788 regions). A star's level-12 nested HEALPix index is `source_id >> 35`, so its region follows
from its id alone: all 14,832 catalogue ids fall in exactly one region (0 unmatched). The same 1,788 regions partition
every product; `all_source_astrometry` and `gaia_source` split large regions into several files (2,817 and 2,813 files).
DR4BLK1 showed for `gaia_source` and `all_source_astrometry` that every row group carries min/max `source_id` statistics,
ranges never overlap, and column- and page-selective HTTP range reads work and give byte-identical results (B2-B4 and
the page audit). The other products were not checked (that needs footer bytes, not allowed here); the same writer
almost certainly produced them, so the same reader should work. Unverified.

### 2.2 epoch_astrometry: per-star size

ESA: 129,625,750,708 rows, 75 TB: **579 bytes per transit row, 46.4 transits and 26.9 kB per source** on average over all
sources (ESA CU9 table 22.4; bulk-download page). A G < 17 star at |b| > 15 deg has about 40-100 transits (ESA's mean
`matched_transits` over all sources is 41.1; planning value 60, PROVISIONAL), so **23-58 kB per star** in ESA's
serialisation. DataLink output (VOTable / ECSV / FITS) is uncompressed text or binary and is assumed 1.5-3 times larger
(PROVISIONAL; not measured).

### 2.3 What must be read

| target | stars | epoch_astrometry by DataLink (the only public route) | epoch_astrometry by SFTP, IF partitioned like `all_source_astrometry` (ASSUMPTION) | `spurious_signal` + `all_source_astrometry` quality columns (bulk) |
|---|---|---|---|---|
| (i) 250 pc catalogue | 14,832 | 0.5-0.9 GB of content; 1-3 GB transferred; 3 requests of <= 5,000 ids if the DR3-era limit still holds (ESA points to "large samples (> 5000 sources)" on its help pages, not read) | the stars sit in 459 regions = 718 files holding about 17.7 TB: whole-file transfer is out of the question | whole regions: 459 + 718 files, 34.8 + 143.0 GB (upper bound); with DR4BLK1's page-selective reader: about 0.1-0.3 MB per star and product, **1.5-9 GB in all** (scaled from DR4BLK1 M1: 47.4 GB of reads for 140,536 ids in two products) |
| (ii) shell 250-500 pc, 36,000 components, \|b\| > 15 deg (uniform-sky planning model) | 36,000 | 1.2-2.1 GB of content; 2-6 GB transferred; 8 requests of 5,000 | 535 regions, 834 files, about 21 TB | whole regions 169 GB (all_source_astrometry); page-selective about 4-20 GB |
| (iii) field calibration, 0.2 / 1 / 2 million stars | 2e5 / 1e6 / 2e6 | 7-12 / 35-58 / 69-116 GB of content; 2-3 times that transferred; 40 / 200 / 400 requests of 5,000 | one average file is 26.6 GB and holds about 1 million sources of all magnitudes, of which roughly 5 % have G < 17 (PROVISIONAL); 1 million G < 17 field stars would need about 20 files, about 0.5 TB, best taken as 20-40 regions spread in ecliptic latitude (the scan law changes with it), never one region | page-selective reads of the ids chosen; or whole files of the chosen regions, 0.3-0.6 GB per region per product |

Choosing the field sample in as few places as possible: by DataLink, the "file" is a request, and the cost is per star,
so the field sample should be chosen for cells, not for files. Its ids can come from data already on disk: the W1 base
extract (`parallax > 3.5 mas`, \|b\| > 10, millions of stars) and DR4PMA1's 3.83 million matched stars
(`real_research/data/widebinaries/dr4_extract_bulk/pma1/pma1_stars.npz`, which already holds G, BP-RP, parallax and RUWE).
For the shell, the field must be at shell distances (a new base extract, DR4CS1's GO line).

**What would be kept on disk.** Raw epoch rows for every pair component (catalogue and shell, 2-8 GB) and for a fixed
random 50,000-star subset of the field (injection set, 2-5 GB); for the rest of the field only the per-star results (the
5p / 7p / 9p fits, D1-D3, transit count, scan-angle spread: about 200 bytes per star, under 0.5 GB for 2 million). Every
DataLink response's sha256 goes in the manifest. The raw field data beyond the injection subset is deleted after the
per-star table is built and hashed (an owner choice; section 8 of the draft).

**Column- or row-group-selective reads.** Possible for the bulk Parquet products (shown by DR4BLK1 for two of them).
Not possible for `epoch_astrometry` by DataLink (whole product per source). Unknown for SFTP.

## 3. What each route can detect

### 3.1 Precision used, and where it comes from

ESA's documentation gives no per-transit AL precision in numbers that survive the page conversion (the CU9 statistics table
of `centroid_pos_error_al` mixes valid and sentinel values). This lane therefore anchors everything on **DR4's own stated
proper-motion errors**: sigma_mu(G) = the frozen pipeline's DR4 table (DR3 Lindegren table x 0.372) x 0.92 (DR4NZ1: real /
table, median, catalogue stars) x 1.15 (ESA: formal errors too small by 1.05-1.3). That gives **sigma_mu = 0.0055 /
0.0063 / 0.0137 mas/yr per component at G = 12 / 14 / 16**. For a 5-parameter fit to N AL transits with random scan
angles over T = 5.5 yr, sigma_mu = sigma_e sqrt(24 / N) / T, so with N = 60 the per-transit AL error is **sigma_e = 0.044 /
0.050 / 0.109 mas** (the engine sets sigma_e per star from its own sampling pattern). Literature cross-check
(PROVISIONAL, from memory): DR3-era per-transit AL scatter of about 0.05-0.1 mas at G < 13 rising to 0.2-0.3 mas at G = 16
(Lindegren et al. 2021; Holl et al. 2023), the same order. Because all three statistics below have noncentralities set by
the same information, the detection limits depend on sigma_mu, not on N; N (60, PROVISIONAL) enters only the number of
degrees of freedom of D3 and RUWE.

### 3.2 Formulas

Photocentre offset of a star with a companion: r_ph = -(B - beta) r_rel, B = m2/(m1 + m2), beta = L2/(L1 + L2) (G band).

(a) **Acceleration over 66 months** (P >> T). Fit x(t) = x0 + mu t + g t^2/2 per axis. For even sampling the curvature error
is sigma_g = sqrt(720) sigma_e / (sqrt(N_axis) T^2) and sigma_mu = sqrt(12) sigma_e / (sqrt(N_axis) T), so
**sigma_g = sqrt(60) sigma_mu / T = 1.41 sigma_mu per yr = 0.0078 / 0.0089 / 0.0194 mas/yr^2 at G 12 / 14 / 16.** The
physical photocentre acceleration is a_ph = (1 - beta/B) G m2 / r^2 = 39.48 (1 - beta/B) m2[Msun] / r[AU]^2 AU/yr^2, and the
angle is g [mas/yr^2] = 1000 a_ph / d[pc]. A 2-dof chi-square threshold at p = 0.33 % (11.4) needs |g| / sigma_g of about
3.4: at 100 pc and G 14 that is a_ph > 3.0e-3 AU/yr^2, i.e. m2 / r^2 > 7.7e-5 (a dark 0.08 Msun at r <= 32 AU; 0.5 Msun at
r <= 80 AU). At 400 pc and G 16 the acceleration limit is 8.8 times higher (0.08 Msun at r <= 11 AU; 0.5 Msun at
r <= 27 AU). These are instantaneous-acceleration limits; the grid below averages over orbit phase and orientation. The jerk term
(D2) adds sensitivity at P about T to 3T.

(b) **First-half against second-half proper-motion difference.** Delta mu = g T/2; each half has sigma = 2 sqrt(2) sigma_mu,
so sigma(Delta mu) = 4 sigma_mu and S/N = g T / (8 sigma_mu), against g T / (7.75 sigma_mu) for (a). **The half split
carries the same information as the acceleration fit (3 % less) and is not used separately.** DR4PMA1's DR3-to-DR4 change
is a nested version of the same contrast (DR3's 34 months inside DR4's 66).

(c) **Orbital residuals** (P < T). After the 9-parameter fit, the residual chi-square has noncentrality lambda3 = sum of the
squared AL-projected orbit residuals / sigma_e^2, about N alpha_ph^2 / 4 for a randomly oriented circular orbit
(alpha_ph = (B - beta) a / d in mas), against a 51-dof threshold of 82.7 at p = 0.33 %. Periodicity is not tested
separately; ESA's `astro_circ_freq_fap` already holds a circular-orbit periodogram for nearly every star (bulk, cheap).

RUWE: RUWE^2 = 1 + V5 / sigma_CCD^2 with V5 the mean square of the orbit signal left by the 5-parameter fit and sigma_CCD
= 3 sigma_e (planning model; RUWE is normalised per CCD).

### 3.3 Detection thresholds (`ea1_sensitivity.py`, output `ea1_sensitivity.out`; circular orbits, 300 random orientations
and phases per cell, detector D1 | D2 | D3 at 1 % per star)

Entries: smallest companion mass (Msun) detected with probability >= 0.5, dark companion / luminous main-sequence companion /
RUWE >= 1.4 alone (dark); then the median bias of the 66-month proper motion from a dark 0.08 Msun companion, in km/s.
">1" = not detected at any mass up to 1 Msun. Rows at the noise level of the star's physical G (all 18 combinations of
primary, distance and G = 12, 14, 16 are in the .out file).

| primary, d, G | a = 0.3 AU | 1 | 3 | 10 | 30 | 100 | 300 | 1000 |
|---|---|---|---|---|---|---|---|---|
| P (yr), 0.5 Msun primary | 0.21 | 1.3 | 6.7 | 41 | 212 | 1,290 | 6,700 | 40,800 |
| 0.5, 100 pc, G 14 | 0.02 / 0.02 / 0.08; 0.02 | 0.01 / 0.01 / 0.02; 0.07 | 0.01 / 0.01 / 0.01; 0.77 | 0.01 / 0.01 / 0.08; 0.85 | 0.08 / 0.20 / 0.75; 0.49 | 1.0 / >1 / >1; 0.27 | >1; 0.16 | >1; 0.09 |
| 0.5, 250 pc, G 16 | 0.08 / 0.20 / 0.75; 0.02 | 0.05 / 0.02 / 0.13; 0.07 | 0.01 / 0.01 / 0.05; 0.75 | 0.05 / 0.13 / 0.50; 0.82 | 0.50 / >1 / >1; 0.48 | >1; 0.27 | >1; 0.16 | >1; 0.08 |
| 0.5, 400 pc, G 16 | 0.20 / 0.30 / >1; 0.03 | 0.05 / 0.05 / 0.20; 0.07 | 0.02 / 0.02 / 0.08; 0.74 | 0.08 / 0.20 / 0.75; 0.84 | 0.75 / >1 / >1; 0.49 | >1; 0.27 | >1; 0.16 | >1; 0.09 |
| 1.0, 100 pc, G 12 | 0.05 / 0.05 / 0.13; 0.01 | 0.01 / 0.01 / 0.05; 0.04 | 0.01 / 0.01 / 0.01; 0.25 | 0.01 / 0.01 / 0.08; 0.61 | 0.08 / 0.08 / 0.75; 0.36 | 0.75 / >1 / >1; 0.20 | >1; 0.11 | >1; 0.06 |
| 1.0, 250 pc, G 12 | 0.08 / 0.08 / 0.30; 0.01 | 0.02 / 0.02 / 0.08; 0.03 | 0.01 / 0.01 / 0.05; 0.25 | 0.02 / 0.05 / 0.20; 0.60 | 0.20 / 0.20 / >1; 0.36 | >1; 0.20 | >1; 0.11 | >1; 0.06 |
| 1.0, 400 pc, G 14 | 0.13 / 0.13 / 0.75; 0.01 | 0.05 / 0.05 / 0.20; 0.04 | 0.01 / 0.01 / 0.05; 0.26 | 0.05 / 0.05 / 0.30; 0.62 | 0.50 / 0.50 / >1; 0.36 | >1; 0.20 | >1; 0.11 | >1; 0.06 |

### 3.4 The region that matters for the wide-binary test, and what is already removed

A companion matters if its pull changes the star's 66-month proper motion by more than about 10 % of the pair's circular
speed, i.e. **|dv| > 0.02-0.07 km/s** (v_circ 0.2-0.7 km/s). From the grid (column m_10% in the .out file): a dark
companion of **0.01-0.05 Msun already matters at every a from 3 to 1,000 AU**; a 0.08 Msun dark companion biases by
0.6-0.85 km/s at 3-10 AU, 0.36-0.49 km/s at 30 AU, 0.2-0.27 at 100 AU, 0.11-0.16 at 300 AU and 0.06-0.09 at 1,000 AU;
luminous companions of 0.3 Msun bias by 2-4 times more where their light does not cancel the motion. Below a = 1 AU
(P < 1 yr) the orbit averages out over 66 months (|dv| < 0.07 km/s), and what remains is the unseen MASS, which raises
the pair's true circular speed by sqrt(M_true / M_est) and which no astrometric screen can remove unless the orbit itself
is detected.

What the registered cuts already remove (planning model, PROVISIONAL): **RUWE < 1.4** removes dark companions of 0.01-0.08
Msun at a = 1-10 AU near 100 pc but needs 0.05-0.75 Msun at 250-400 pc and G 16, and sees nothing beyond a = 30 AU;
**`ipd_frac_multi_peak` <= 2** removes luminous companions at roughly 0.1-1.2 arcsec with Delta G < 4 (10-120 AU at 100 pc,
40-480 AU at 400 pc; threshold values PROVISIONAL); **the multiple-star tables (cut 12)** remove what Gaia's own NSS
pipeline fitted (in this model a large part of the RUWE region, plus RVS spectroscopic binaries at G < 12); **the 30 kAU
neighbour search (cut 13)** removes resolved luminous companions (beyond about 0.7-2 arcsec, G < 20). The new epoch screen
adds, at fixed false-alarm rate: orbits (P 0.3-40 yr) down to 0.01-0.05 Msun where RUWE needed 0.02-0.75 Msun, and
accelerations at a = 10-30 AU (P 30-200 yr) down to 0.05-0.5 Msun at 250 pc, which nothing registered sees.

**Invisible even to epoch astrometry** (at these distances, with 66 months): (1) every companion at a >= 100 AU (P >= 1,000
yr) unless it is luminous enough to be resolved or to trigger IPD multi-peak: dark or faint companions (white dwarfs,
brown dwarfs, M dwarfs with G > 20 or Delta G > 4 at 0.1-1 arcsec) at 30-1,000 AU, which bias by 0.06-0.5 km/s;
(2) at 250-400 pc also most companions at a = 30-100 AU; (3) near-twin luminous companions at any separation (B = beta,
no photocentre motion; they show only as over-luminosity); (4) short-period companions (P < 0.3 yr) of low mass, which bias
little but add unseen mass. DR4PMA1's sensitivity note reached the same picture for its DR3-to-DR4 detector ("blind ...
above a few centuries"; 0.1-0.3 km/s companions at 10^3-10^4 yr invisible).

Phase 2 (`PREREGISTRATION_DRAFT.md`, `ea1_power.py`) turns this into fractions of pairs and of the excess.
