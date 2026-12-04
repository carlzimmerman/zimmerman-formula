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
