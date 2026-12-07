# MWD1 DEPARTURES (append only)

## Choices made at freezing, chosen without the owner, for his review (2026-12-03)

The draft (PREREG_DRAFT.md design B) left these open. The coordinating session's rule (decision 2026-12-03c) was to
take the more conservative option. Each is written into FROZEN_CRITERIA.md (sha256 44fc61c4...afaf), and each can be
reversed only by the owner, before the data are scored.

- **C1.** Only Zhang+23's parameter files are fetched (14.7 GB), not the covariance files (26 GB): `stellar_params_err`
  gives the parallax error. The draft's 41 GB is the ceiling, not the amount.
- **C2.** The giant colour cut is BP-RP >= 1.0 (the draft said "a colour cut" with no value). It is applied in the
  query and again in the sample.
- **C3.** The query keeps `logg < 3.0 OR logg IS NULL`, so that the Zhang-logg bracket can be built from the same
  rows. The primary cut stays DR4 logg 0-2.2, as the draft says.
- **C4.** The cross-match is positional (DR4 propagated to J2016.0, 0.5 arcsec, nearest unique), not by
  `dr3_neighbourhood`. Two reasons:
  - the draft's GO line says "no other table";
  - Zhang+23 publishes DR3 ra and dec.
- **C5.** Zhang parallax S/N >= 5 (distance errors up to 20 %). The draft set no S/N limit; SB1 had none.
- **C6.** SB1's [alpha/Fe] < 0.12 thin-disc cut is replaced by Zhang [Fe/H] >= -0.6, because DR4 XP has no alpha.
  It admits some thick-disc stars, which have larger dispersions, so the asymmetric-drift correction is larger.
- **C7.** No astrometric quality cut (no RUWE limit), as SB1 Amendment A2.4.
- **C8.** G2 is the weaker mock (a Gaussian velocity ellipsoid with a Jeans-consistent mean), because agama is not
  installed and nothing is installed tonight. Its fixed parameters: sigma_R 35 km/s at R0 with a 20 kpc scale;
  sigma_phi^2 / sigma_R^2 0.5; sigma_z / sigma_R 0.6.
- **C9.** No DR3 data are fetched. The rehearsal is R1, a code-path rehearsal reproducing SB1's DR4 curve from SB1's
  own input.

## D1 (2026-12-03, before any DR4 row of design B was read): gate G2 as frozen fails by construction; the velocity step is HELD for the owner

The run code was rehearsed on a stand-in (SB1's Ou+24 positions and errors; `run/g2_rehearsal.out`). R1 reproduces
`sb1_dr4.json` with difference 0, and T1-T4 pass and bite (`run/twins.out`). **G2 FAILS for all three truths**, so as
frozen design B reads **NO VERDICT (KNOWN ANSWER)**, with the as-computed word printed after it.

The failure is in the criteria, not in the data, for two reasons:
- **The mock contradicts repair 2.** C8's mock ellipsoid has no tilt, so its true cross term is 0, while repair 2
  subtracts the spherical-alignment value. The bias is -0.82 % at 6-10 kpc and -0.59 % at 10-15 kpc (form B truth);
  with T = 0 it is 0.00 % and -0.03 %.
- **The pull test cannot pass on either error.**
  - Divided by the claimed sigma_stat, the pull sd is 0.43-0.54 inside 15 kpc. That sigma carries the bracket
    half-ranges (cross term, wedge, HNU), which the mock does not vary.
  - Divided by the bootstrap half-width alone, the pull sd is 1.33-1.60, above the window. The bootstrap with held
    edges does not capture the mock's distance-error scatter.

**Decision taken here (the conservative option of decision 2026-12-03c: hold until morning).** No amendment is made
without the owner, because any fix that passes would be a gate re-tuned after a rehearsal.
- Everything that reads no velocity runs tonight: the Zhang index, the TAP fetch, the cross-match, G1, G2 on the real
  positions, and the twins on the real positions.
- **`--curve` (the first step that reads a DR4 velocity) is not run until the owner chooses:**
  - **(a) Run as frozen.** The word is NO VERDICT (KNOWN ANSWER), with the as-computed LFL1 word printed after it.
  - **(b) A dated amendment before any velocity is read.** It would tilt the mock to spherical alignment (the
    sample's measured k = 0.93 +- 0.09), test the pulls against the random part only, and widen or recalibrate the
    pull window for the distance-error scatter.
- Either way the as-frozen G2 reading is printed first, always.

## D2 (2026-12-03, about 06:00 UTC): the COUNT exceeds the frozen stop; the DR4 fetch waits for the owner

The release-day session ran criteria 5(b)'s COUNT, logged in, through the DP9 hook. MWD1 never handled the login.
Result: **24,615,914** rows, above the frozen 20,000,000. As frozen, nothing was fetched, and no chunk file exists. The
query log is outside the repo (`mwd1_dr4/mwd1_dr4_fetch.log`).

The owner chooses one of:
- **(i)** raise the stop to 25 M rows (about 3-6 GB; WHERE unchanged);
- **(ii)** a dated amendment tightening the WHERE before any row, for example `logg < 2.5` in place of
  `logg < 3.0 OR logg IS NULL`, which drops the Zhang-logg bracket's null-logg rows;
- **(iii)** stop design B here.

The Zhang+23 download and index continue (capped at 1 MB/s at the coordinating session's request). The velocity step
also stays held for D1.

### D2 resolved (2026-12-03): the owner raised the stop to 25 M rows

The release-day session asked the owner in its chat which D2 option to take. He selected "Raise stop to 25 M
(Recommended)", option (i); that session records it in `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-03j_MWD1_RAISE_STOP_25M.md`
(origin 1db4cf7f9c), committed alone.
- Only the stop changed: 20,000,000 -> 25,000,000 rows. The WHERE, the columns, the chunking and every other criterion
  are unchanged.
- The COUNT already run (24,615,914) is under the new stop.
- The fetch runs in the release-day session under the owner's login (16 chunks, outside the repo). MWD1 never handles
  the login.
- D1 is not resolved: `--curve`, the first step that reads a DR4 velocity, stays held for the owner's choice on G2.

## D3 (2026-12-04): the stand-in rehearsal of G2' (Amendment A1) fails at one bin; nothing changed, as A1 requires

Run after A1 and its code were committed (`run/g2a_rehearsal.out`; SB1's Ou+24 positions, not design B's sample;
50 + 50 realisations per truth; 96-100 s per truth).
- **Tilt.** With the tilt, the cross-term bias is gone. Form B canonical (s = 1) and the 1.17e12 halo (s = 0.895)
  both **PASS**. Every bin is within the bias rule, and the pull sd lies between 0.94 and 1.05 in every zone against
  sigma_rand.
- **The smooth DR4-shape truth FAILS at one bin.** The pull rule passes (sd 0.95-1.05). The bias rule fails only at
  the outermost scored bin, R = 26.18 kpc (about 20 stars per realisation): +1.454 % (+2.59 km/s) against
  sigma_stat / 3 = 1.40 km/s. Where the true curve falls steeply, distance errors carry faster inner stars into the
  last bin and the estimator reads high there. That is a real property of the estimator at the edge of the data, and
  the gate is right to catch it.
- **Not changed.** As A1 requires, nothing is changed before the owner sees this. The real G2' on design B's positions
  still runs and decides. If it fails, the word is NO VERDICT (KNOWN ANSWER), with the as-computed word printed after
  it.

## D4 (2026-12-04, about 11:55 UTC, before any DR4 velocity of design B is read): an information row V_c(R0), at no weight

Asked for by the coordinating session after the fetch finished, for a comparison with the DR4 quasar acceleration
(QAC1). It is not in FROZEN_CRITERIA.md, so it is written here first, before `--curve` runs.
- **Changes nothing frozen.** No gate, cut, bin, error, scorer input or word reads it. It is printed under the word
  as "information, at no weight (D4)".
- **Definition.** V_c(R0) = linear interpolation in R of the scored file's V between the two bins whose mean R
  bracket R0 (bins are SB1's 0.5 kpc steps from 6 kpc). The same weights give:
  - its statistical error, from sigma_rand (Amendment A1.5);
  - each bin-to-bin bracket half-range (cross term, wedge, HNU);
  - each coherent half-range (R0 8.122 / 8.275, v_y +-3 km/s, h 16 / 84 %, distances x 1.02 / 0.98).
  The systematic is the quadrature of the five half-ranges other than R0's, printed one by one.
- **Frames.** It is printed at R0 = 8.178 kpc (the scored frame), and at 8.122 and 8.275 kpc from the coherent R0
  runs already in section 7 (v_y scaled to keep v_y / R0). 8.34 kpc is not built, because no frozen run uses it.
  Each line gives V_c(R0)^2 / R0 in m/s^2, using 1 kpc = 3.0857e19 m.
- **What the data fix and what the frame fixes.** The Galactocentric v_phi of every star carries the frame's solar
  v_y (247.3 km/s at 8.178 kpc, SB1's frame, which rests on the Sgr A* proper motion). The DR4 stars measure only
  V_c(R0) - v_y,sun, that is, minus the Sun's peculiar azimuthal speed. So the row also prints
  v_y,sun - V_c(R0), and states that V_c(R0) itself is not a Gaia-only number: it moves one-for-one with the
  adopted v_y.
- **Assumptions printed with it:** axisymmetry, steady state, and the section 4 asymmetric-drift terms (HNU, h,
  cross term), each bracketed as above.
- It grades no model and changes no label.
- **D4 correction (same hour, still before `--curve`).** "the quadrature of the five half-ranges other than R0's"
  should read **six**: cross term, wedge, HNU, v_y, h and distances. The code (`run/mwd1_vc_r0_info.py`, 7e4300f776)
  uses all six.

## D5 (2026-12-04, about 12:20 UTC, before any DR4 velocity of design B is read): G1 as frozen FAILS, by its own selection; `--curve` is HELD for the owner

**Fetch (transport only; the release-day session's account, nothing in the WHERE or columns changed).**
- The cross-match read **24,615,914** DR4 rows from 29 chunk files with 0 duplicate source_ids, equal to the COUNT.
- Chunk 09 came in eight source_id pieces. Chunk 13 was halved recursively by the row-cap rule.
- Piece 13bb first came back truncated (475,103 of 2,498,656 rows). It was re-fetched in four parts, each kept only
  when its rows equalled ESA's COUNT for that part. The bad file is kept outside the repo as
  `TRUNCATED_mwd1_dr4_chunk_13bb.csv.bad`; the reader's `*.csv` pattern does not match it.
- One rerun went out anonymously by mistake. ESA aborted its COUNT and nothing was fetched.
- The ESA session expired once and the fetch logged in again.
- Per-chunk sha256 and query text: `mwd1_dr4/mwd1_dr4_fetch.log` and `run5_13bb.out` (outside the repo).

**Counts (`run/xmatch.out`).**
- Matched within 0.5 arcsec: 22,791,144. A Zhang star claimed twice keeps the nearer, which drops 1,361 rows, leaving
  22,789,783.
- quality_flags < 8: 13,516,292; Zhang S/N >= 5: 11,724,438.
- DR4 logg 0-2.2: 3,341,883 (BP-RP >= 1.0 removes none).
- Separation median 0.013 arcsec.

**G1 as frozen (`run/g1_dr4.out`): FAIL.**
- The median of (corrected parallax x d) over 1,194,368 stars with corrected parallax / error > 10 is **1.0382**,
  outside [0.97, 1.03].
- So as frozen the word reads **NO VERDICT (DISTANCE SCALE)**, with the as-computed word printed after it.

**Why (information only, `run/g1_info.out`, `run/mwd1_g1_info.py`; read after the FAIL; no velocity is read).**
- The failure sits in the faint, distant stars. By Zhang parallax, the cut set reads:
  - ratio **1.101** at w_Z 0.1-0.2 mas;
  - 1.039 at 0.2-0.3 mas;
  - 1.006-1.014 in every bin from 0.3 to 5 mas.
- **Without G1's cut on the DR4 S/N, the same bins read 0.982, 0.995, 1.000, 1.008, 1.013, 1.013, 1.010 and 1.006.**
  - All are inside [0.97, 1.03].
  - Over all 3,275,995 sample stars with a finite corrected parallax, the median ratio is **1.0007** and the median
    difference +0.1 uas.
  - Only 24.8 % of the 0.1-0.2 mas stars pass the S/N > 10 cut. A cut on the very DR4 parallax being compared keeps
    the stars that scattered high, so the gate's selection biases its own ratio upward where the parallax is small.
- This is the same kind of defect as D1: the gate fails by construction, not on a distance-scale error.
  - The record's distance bracket (x 1.02 / 0.98, a FRAGILE file) spans the 1.0-1.3 % offsets seen at 0.5-2.5 mas.
  - tentative_parallax_bias on these stars has median -59 uas (subtracted, so +59 uas). Without it the median ratio is
    0.81.

**Decision taken here (conservative, decision 2026-12-03c): `--curve` is held until the owner chooses.** G2 (as
frozen, then G2') and the twins keep running on positions, since they read no velocity.
- **(a) Keep G1 as frozen.** The word is "NO VERDICT (DISTANCE SCALE); as computed: <word>", with this diagnosis
  printed as information.
- **(b) Amendment A2 before any velocity is read.** G1' is G1's median over the sample without a cut on the DR4
  parallax it compares (here 1.0007), plus the same window for each Zhang-parallax bin of >= 100 stars. G1 as frozen
  is printed first beside every word.
  - Disclosure: unlike A1, A2 would be written AFTER the G1' numbers above were seen (they pass). It would be
    written before any velocity.

## D6 (2026-12-04, about 12:06 UTC, before any DR4 velocity of design B is read): twins on design B's positions; T3 misses by 0.0009 km/s at the Monte Carlo noise floor

`run/twins_dr4.out`: **T1 PASS, T2 PASS (1.81-1.93 %), T3 FAIL, T4 PASS -> NOT ALL PASS** as frozen.
- **T3.** With repair 1, a 5-star bin injected at R = 60 kpc moves the largest scored bin (R 21.71 kpc, N 74) by
  **0.2009 km/s**, against the frozen 0.2. The frozen SB1 rule moves it by 2.85 km/s (h -> infinity), so the twin
  still bites.
- **Why** (information only, `run/t3_info.out`, `run/mwd1_t3_info.py`; mock velocities, no DR4 velocity):
  - Repair 1's h refitted without the injected bin is identical (9.337742 kpc). The injected bin does not enter the
    h fit.
  - The 0.044 kpc move of h (9.294 -> 9.338) comes from the Monte Carlo error draws. mc_cov draws (nmc, n) arrays
    from one generator, so 5 more stars redraw every star's errors.
  - With no injection and only the seed changed (SEED + 1, + 2, + 3), the largest scored-bin move is 0.144, 0.187
    and 0.112 km/s. T3's 0.2 km/s limit sits at this sample's noise floor.
  - On the stand-in (119 k stars) the same twin moved 0.0195 km/s.
- **Consequence as frozen.** Criteria 6 asks each twin to bite and section 8 reports T1-T4. No section attaches a word
  prefix to a twin. The word is unchanged, and "T3 FAIL (0.2009 against 0.2 km/s; noise floor 0.11-0.19)" is printed
  beside it.
- **Correction to D5's time.** D5 was written at about 12:05 UTC, not 12:20.

## D7 (2026-12-04, about 12:30 UTC, before any DR4 velocity of design B is read): G1' (Amendment A2) FAILS at the bin nobody had looked at; nothing is changed again

`run/g1_dr4.out` (G1', the gate that decides) and `run/g1_dr4_frozen.out` (printed first): **G1 as frozen: FAIL; G1'
(Amendment A2): FAIL.**
- Overall, with no cut on the DR4 parallax, the median is 1.0007 over 3,275,995 stars (in the window).
- Every bin from 0.1 to 5 mas is in the window (0.982-1.013).
- **The bin [0, 0.1) mas, which A2 added without anyone having looked at it (531,288 stars, distances beyond 10 kpc),
  reads 1.0872, outside [0.97, 1.03].** The bin [5, inf) holds 5 stars and is not counted.
- Under A2.5 the word reads **NO VERDICT (DISTANCE SCALE)**, with the as-computed word printed after it. A2 is not
  changed again.

**Where it bites, by Galactocentric radius** (information only, `run/g1a_info.out`, `run/mwd1_g1a_info.py`):
- Positions only, with the positional disc cuts and no |v_z| cut.
- The median (corrected DR4 parallax x d) is 1.00-1.02 for R 6-13 kpc and then rises steadily:

| R (kpc) | 13-14 | 14-15 | 15-16 | 16-17 | 17-18 | 18-19 | 19-20 | 20-21 | 21-22 | 22-23 |
|---|---|---|---|---|---|---|---|---|---|---|
| median ratio | 1.040 | 1.067 | 1.074 | 1.085 | 1.098 | 1.122 | 1.155 | 1.199 | 1.235 | 1.365 |

- Stars with Zhang parallax < 0.1 mas make up 0-7 % of the bins inside 17 kpc, 39 % at 17-18 kpc, and 97-100 % beyond
  18 kpc.

**Two readings, which this lane cannot separate now:**
- **(i) A real scale offset.** Zhang's XP distances run long for distant giants, or DR4's tentative zero point misses
  by a few uas there. In the [0, 0.1) bin, 1.087 is about +6 uas, near the quoted 7-8 uas quasar residual RMS.
- **(ii) Selection on the noisy quantity again.** A2.3 bins on Zhang's own parallax, and the R bins use Zhang's
  distance. Where the counts fall steeply, both collect stars whose Zhang parallax scattered low.
  - This is the mirror image of the defect A2 was written to remove, now on the other side.
  - A2.3 was written that way in this session, and the defect is recorded here rather than mended.
  - G2' (A1) draws true parallaxes so that w_Z scatters about them, so it tests the random part of (ii) inside the
    estimator. It does not test (i).
- Either way, the distance scale beyond R about 13 kpc is not settled to the +-2 % that section 7's distance bracket
  assumes.

**Code.**
- `run/mwd1_run.py` now runs G1 as frozen (written to `g1_dr4_frozen.*`), then G1' (written to `g1_dr4.*`, with
  `as_frozen_word`).
- Every per-footing word line in `--score` carries "G1 as frozen: <word>; G1' (Amendment A2): <word>; G2 as frozen:
  <word>; G2' (Amendment A1): <word>".
- The G2 run that is under way started from the pre-A2 file (mwd1_run.py sha256 c3f30e938b0adc4b). Its G2 and G2'
  code path is unchanged by this edit.

## D8 (2026-12-07, about 23:00 UTC, after the run; information only): D7's time corrected; the outer distance check is ODS1

- **Time.** D7's heading says "about 12:30 UTC". Its commit (cf85bc501c) was made at 12:20 UTC on 2026-12-04, so D7 was
  written at about 12:20 UTC. Nothing else in D7 changes.
- **The open question of D7** (is the 4-23 % excess of Zhang's distances over DR4's corrected parallaxes beyond 13 kpc a
  scale offset or selection?) was taken up as a separate lane, `closure_2026_12_07/ODS1_outer_distance_scale/`, with
  its own frozen criteria. See its RESULT.md. MWD1's word is not changed by it.
