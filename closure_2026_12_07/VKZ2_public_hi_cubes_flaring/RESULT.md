# VKZ2 RESULT (stage 1): GATE REACHED, exactly 5 AVAILABLE edge-on public HI cubes (4 HALOGAS + 1 Apertif DR1). Stage 2 CAN BE PROPOSED (not opened)

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. No fit, thickness, sigma or K_z was computed.
Criteria: `VKZ2_STAGE1_CRITERIA.md` (local 9182b5405d, origin 3863ca9aa6), committed alone and pushed before any
archive was queried.

## The word

**N_AVAILABLE = 5, gate 5 -> stage 2 CAN BE PROPOSED.** The count sits exactly on the line, and it is not robust:

- 4 of the 5 come from HALOGAS DR1. The 5th (UGC 1281) is an Apertif DR1 cube, which the archive releases
  UNCLEANED (dirty), with a separate dirty-beam cube.
- **Reading of A6.** The set counted for UGC 1281 is the 2.13 GB image cube plus one dirty-beam channel plane
  (3.5 MB, range read). That plane is enough to deconvolve or forward-model the galaxy's channels. If the whole 8.5 GB
  beam cube is counted as part of the set, A6 fails for UGC 1281, N = 4 and the word is NOT EVALUABLE. Lean
  certifies both counts.
- **The search is a lower bound.** CDS (SIMBAD and VizieR at Strasbourg) and HyperLEDA refused queries today; the CfA
  VizieR mirror worked. WHISP has no confirmed public download route: wow.astron.nl does not answer, and the
  Groningen pages carry no FITS links. Raw VLA, ATCA and MeerKAT visibilities do not count under A1 and were not
  searched for.

## The outside model's claim, checked against the archive's own listing

The HALOGAS DR1 Zenodo record (DOI 10.5281/zenodo.3715549, v2, CC-BY-4.0, 24 galaxies, HR ~15" and LR ~30" cubes
plus moment maps) was read through the Zenodo API, and each cube's header was read by an HTTP range request on its
first 28 800 bytes.

| claimed | in HALOGAS DR1? | counts? | why |
|---|---|---|---|
| NGC 891 | yes, `NGC0891-HR-cube.fits` 789 MB | **yes** | |
| NGC 5023 (= UGC 8286) | yes, 289 MB | **yes** | |
| NGC 4244 | yes, 71 MB | no | not in SPARC; no machine-readable RC + baryon table found (A5) |
| NGC 4565 | yes, 668 MB | no | not in SPARC (A5) |
| NGC 4013 | **NO**, not among the 24 DR1 galaxies | no | no public cube found anywhere searched |

## AVAILABLE table (A1-A6)

b_z is the beam FWHM along the galaxy's minor axis (criteria formula), using the better of HR and LR. The galaxy PA
is the flux-weighted second-moment PA of the HALOGAS HR moment-0 map, because CDS and HyperLEDA could not be
queried. As a control, the measured PAs match the published values: 891 22.9 (lit. 23), IC 2233 171.1 (172),
NGC 5023 28.1 (28), NGC 5229 165.5 (~167), NGC 4244 47.8 (48), NGC 4565 136.3 (135). The "bmaj" column is the
conservative b_z with the full beam major axis. All HALOGAS channels are 4.12 km/s (891: 8.24). Inclination is from
SPARC, or else from Heald+2011 Table 1.

| galaxy (archive) | SPARC | D Mpc | i | beam " (PA) | b_z kpc | bmaj kpc | chan km/s | size | A1 | A2 | A3 | A4 | A5 | A6 | word |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC 891 (HALOGAS HR) | NGC0891 | 9.91 | 90 | 23.4 x 16.0 (12) | 0.78 | 1.12 | 8.24 | 789 MB | Y | Y | Y | Y | Y | Y | **AVAILABLE** |
| IC 2233 (HALOGAS UGC4278 HR) | UGC04278 | 9.51 | 90 | 18.8 x 13.6 (0) | 0.63 | 0.87 | 4.12 | 415 MB | Y | Y | Y | Y | Y | Y | **AVAILABLE** |
| NGC 5023 (HALOGAS HR) | UGC08286 | 6.50 | 90 | 19.1 x 13.4 (0) | 0.45 | 0.60 | 4.12 | 289 MB | Y | Y | Y | Y | Y | Y | **AVAILABLE** |
| NGC 5229 (HALOGAS HR) | UGC08550 | 6.70 | 90 | 18.1 x 13.8 (0) | 0.46 | 0.59 | 4.12 | 247 MB | Y | Y | Y | Y | Y | Y | **AVAILABLE** |
| UGC 1281 (Apertif DR1 cube3, obs 191010042 beam 39) | UGC01281 | 5.27 | 90 | 27.6 x 14.6 (180), measured | <= 0.71 | 0.71 | 2.58 | 2.13 GB + 3.5 MB | Y | Y | Y | Y | Y | Y* | **AVAILABLE** (dirty cube) |
| NGC 4244 (HALOGAS) | - | 4.4 | 90 | 21.1 x 13.5 | 0.35 | 0.45 | 4.12 | 71 MB | Y | Y | Y | Y | N | Y | not counted (A5) |
| NGC 4565 (HALOGAS) | - | 10.8 | 90 | 31.9 x 13.8 | 0.93 | 1.67 | 4.12 | 668 MB | Y | Y | Y | Y | N | Y | not counted (A5) |
| NGC 4631 (HALOGAS) | - | 7.6 | 85 | 33.7 x 23.6 | 1.18 | 1.24 | 4.12 | 600 MB | Y | MARGINAL | Y | Y | N | Y | not counted; interacting |
| UGC 2082 (HALOGAS) | - | 14.4 | 89 | 29.1 x 12.6 | 1.17 | 2.03 | 4.12 | 415 MB | Y | MARGINAL | Y | Y | N | Y | not counted |
| UGC 7774 (HALOGAS) | - | 24.4 | 90 | 20.4 x 13.4 | 2.30 | 2.42 | 4.12 | 103 MB | Y | N | Y | Y | N | Y | not counted |
| NGC 5907 (VizieR J/A+A/582/A18, Allaert+2015) | NGC5907 | 17.3 | 88 | 14.8 x 13.3 | >= 1.12 | 1.24 | 20.6 | 39 MB | Y | MARGINAL | Y | **N** | Y | Y | not counted; its Apertif DR1 cube is MARGINAL too (beam >= 15") |
| NGC 4013 | NGC4013 | 18.0 | 89 | - | - | - | - | - | **N** | - | Y | - | Y | - | not counted (no public cube) |

\* A6 under the reading stated above.

**UGC 1281 row checked as hard as a fail would be.**
- The archive lists 5 good-quality (G) DR1 tracks of beam 39/33 over the galaxy (`apertif_cone.out`). The cube URL
  answers HTTP 200 with Content-Length 2 128 688 640 and Accept-Ranges.
- Header: 661 x 661 x 1218, 6" pixels, 12.207 kHz channels (2.58 km/s), FREQ-OBS 1414.45-1429.32 MHz. There is no
  BMAJ in the header.
- The main lobe, fitted on one range-read plane of the released dirty-beam cube at the galaxy's frequency, is
  27.6" x 14.6", PA 180 (`apertif_psf_plane.out`), as expected for WSRT, 15" x 15"/sin(dec) at dec +32.6. Even with
  the full 27.6" along z, b_z = 0.71 kpc.
- The galaxy is in the data: range-read channel planes show emission at its position with S/N 18.0, 16.8 and 13.7 at
  v_topo 157, 124 and 188 km/s, and S/N 3.7 off the line at 279 km/s. Noise is about 3.5 mJy/beam per 2.58 km/s
  channel (`apertif_channel_check.out`).
- What remains: the cube is uncleaned, a single ~12 h track. Four more DR1 tracks of the same field exist and could be
  stacked.

Other SPARC edge-ons (i >= 85; candidate set 3 of the criteria) have no public cube in HALOGAS DR1, Apertif DR1/DR2
(cone search: 0 rows) or Allaert's VizieR set: NGC 0100, 4010, 4217, 7814, UGC 5986, 6667, 7125, 7151. The rest
(F571-8, IC 4202, UGC 11455, UGC 12506, D = 53-101 Mpc) could not meet A2 with any WSRT or VLA beam. Apertif DR2
holds only 147 spectral cubes (up to 1429.3 MHz, so cube3 exists). None of them cover these positions; DR1 holds
13 457. VKZ1's non-SPARC superthins (UGC 7321, ESO 274-G001, IC 5249 and others) have no image cube in any archive
searched; for these, raw ATCA or VLA visibilities would need imaging.

## Fitting tools (feasibility, nothing installed)

- **3DBarolo 1.8** (2026-06-01): the author's GitHub release carries a prebuilt `BBarolo_MacOS_ARM.zip` (2.4 MB),
  which matches this arm64 machine. This is the lightest route.
- **pyBBarolo 1.8.0** on PyPI is source-only (5.8 MB sdist; numpy, astropy, matplotlib, scipy >= 1.15). It compiles
  BBarolo and needs FFTW, cfitsio and wcslib, none of which are installed here. gcc 15 is present (brew, 3 small
  libraries).
- **TiRiFiC** (GitHub gigjozsa/tirific, releases listed): built from source. It is the standard tool for edge-on
  thickness and flare fits (Allaert+2015 used it).

## Stage 2 proposal (needs its own frozen criteria, committed alone, before any number)

1. **Fit.** For each of the 5 cubes, run TiRiFiC or 3DBarolo with ring-wise h_HI(R) (sech^2 or Gaussian, convention
   frozen) and sigma_HI(R) free, plus V_rot, Sigma_HI(R), i(R) and a warp.
   - NGC 891 also needs a second, lagging extraplanar component (Oosterloo+2007): a known halo of about 30 % of the HI.
   - For UGC 1281, forward-model with the released dirty beam (or Hogbom-clean with that plane), or stack the 5 DR1
     tracks first.
2. **Injection controls.** Mock cubes at each galaxy's beam, channel width and noise, with known h and sigma, must be
   recovered. This matters most where b_z / h ~ 1-2, which is the case for the dwarfs. Recovery fixes the minimum
   resolvable h per galaxy, and rings below it are dropped.
3. **K_z comparison.** Use Neon's guardrails:
   - an effective-sigma nuisance for non-thermal pressure;
   - GR comparison halos fitted to the same SPARC curve, both round and oblate (q = 0.5-0.7), in the power test;
   - the exact AQUAL field for form B's static limit (QMD1 machinery);
   - both footings, never pooled.

   Words: AQUAL PREFERRED / GR HALO PREFERRED / NOT DISTINGUISHED, with MUTATE and Lean.
4. **Data size.** HR cubes 789 + 415 + 289 + 247 MB = 1.74 GB, plus UGC 1281's cube (2.13 GB in full, or about
   0.2 GB as range-read galaxy channels) and dirty-beam planes (3.5 MB each). That is about 2-4 GB in total, kept in a
   cache outside git.
5. **Compute.** A TiRiFiC or 3DBarolo thickness fit on a 1024^2 x 60-190 channel cube runs minutes to about an hour
   per run on one core. 5 galaxies x (fit + 2 model variants) plus about 20 injection mocks per galaxy is roughly
   10-30 CPU-hours. The K_z / hydrostatic grids are minutes per galaxy. The run must be preemptible and must not
   overlap a large simulation run.
6. **Known caveat.** The four dwarfs (IC 2233, NGC 5023, NGC 5229, UGC 1281) are deep-MOND discs, where VKZ1's sizing
   says the AQUAL and halo heights should differ by about a factor of 2. But their HI may be only a few beam-widths
   thick, so the injection controls decide whether the test has power.

## Provenance

Nothing was committed from any archive. A scratch cache outside git (cleared on reboot) holds:
- the Zenodo record JSON;
- 18 HALOGAS cube headers (28.8 kB range reads);
- 9 HALOGAS HR moment-0 maps (1-4 MB each, md5 matching the Zenodo listing);
- Apertif header range reads;
- one dirty-beam plane and four image channel planes (1.7-3.5 MB each).

No cube was downloaded whole. Scripts: `vkz2_audit.py` (HALOGAS table, writes `vkz2_audit.json` and `.out`),
`apertif_cone.py`, `apertif_psf_plane.py`, `apertif_channel_check.py`.
- The criteria's positive control is the Allaert+2015 cube table, which was confirmed on the CfA VizieR mirror
  (4 cubes, beams, channels, rms).
- PA control: published PAs (listed above).
- Lean: `VKZ2.lean` exit 0 (count = 5, gate reached, HALOGAS alone 4, strict-A6 reading 4, NGC 4013 and NGC 5907
  fail). `VKZ2_MUTATE.lean` (claims fewer than 5) exit 1.
