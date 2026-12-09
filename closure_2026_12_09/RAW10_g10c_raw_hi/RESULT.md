# RAW10 RESULT (2026-12-09): G10c rebuilt from raw ALFALFA spectra and raw DR10 images with our own steps

**HUD row: STANDS / STANDS** (canonical / alt). The raw rebuild lifts the HUD low from -0.647 to **-0.507
[-0.569, -0.379]** (canonical) and from -0.686 to **-0.545 [-0.606, -0.416]** (alt). Every frozen sweep end stays
below the -0.10 line; the best is K x1.10 at -0.296 / -0.333. The symmetry gate reads **PIPELINE-BIASED** (SPARC
controls read 0.20 dex low through our chain). The bias is almost all Hubble-flow distances for the nearby SPARC
dwarfs, which the HUDs (30-110 Mpc) do not share. At SPARC's own distances the offset is 0.09 (within 0.15), and
the HUD - SPARC differential is -0.36 [-0.58, -0.23] (post hoc).

**AGC 114905 (optical): REACHES THE LINE** by the frozen rule, **but only because the optical axis ratio cannot
constrain the tilt.** Our q is 0.85 +- 0.15. That gives i_opt 33.8 deg at q0 0.30 (32.8-37.8 over q0 0.2-0.5),
which agrees with the HI-morphology 31 +- 2. At the central tilt the outer ring reads -0.794 / -0.832. Only the
-1 sigma_q end (near face-on, at the 10 deg floor) reaches, at +0.22 / +0.18.

What this lane is:
- TEST lane. Criteria `FROZEN_CRITERIA.md`, committed and pushed before any download or code (origin 91698b097e);
  code committed before its first run (local 41237aaf0d). Not blind.
- Four departures, none made after a grade number was seen (`DEPARTURES.md`).
- Adopts nothing and changes no gate word (that is Carl's decision). Footings never pooled. kappa = 1/2 and 5.41
  FITTED. Cold dark energy is a gravitating field component, never a particle.

## Data (Carl's GO on downloads)

| source | what | n | size |
|---|---|---|---|
| NED (ALFALFA alpha.100, Haynes+2018) | 1-D HI spectra, survey-reduced, baselined (lowest public level) | 138 of 146 | ~4 MB |
| NOIRLab Legacy Surveys DR10 | g, r, z cutouts with invvar and maskbits (none above 0.507"/px), coadd PSFs | 143 of 146 | ~1.2 GB |
| IRSA DUST | E(B-V), recalibrated SFD (EXTERNAL; same for both sides) | 146 | <1 MB |

The total is about 1.2 GB, with no file over 13 MB, kept in the git-ignored `raw/` with sha256 manifests. Nothing was
installed.

AGC 114905's raw VLA visibilities and its reduced cubes were not used:
- Raw visibilities: 20A-095 B config, about 1.04 TB; 17A-210 C and D, about 33 GB. Imaging them needs CASA or
  casacore, which the download rules forbid installing.
- The public Gault+2021 C-array cube sits behind a Cloudflare browser challenge that this lane must not get past.

## Final sample

- **HUDs: 91 of 105** (floor 80), dropped by the frozen quality rules:
  - spectrum S/N below 4: 9;
  - image curve of growth, moments, or S/N/q: 4;
  - AGC 174593: no DR10 coverage (D3).
- **Symmetry set: 14 of 40** SPARC (Q <= 2, i >= 30) galaxies matched to ALFALFA (floor 12):
  - spectrum S/N below 4 or window touching: 17;
  - no a100 spectrum on NED: 8;
  - no cutout or no coverage: 1.
- AGC 114905: spectrum and image usable.
- One HUD frame where 4 a_h exceeds 0.85 of the half-frame: reported, not dropped.

## Controls (all pass)

| check | result |
|---|---|
| K0 twin | the chain fed Leisman's values (i 60) gives -0.6983 against UDP1's -0.6982 |
| K1 planted law | 30 HUDs planted (22 law spectra pass the S/N rule, 30 Newton). Calibrated K = 0.926, so central K = 0.926 by the frozen rule (\|K - 1\| > 0.03). q recovered to a median \|dq\| of 0.014. Canonical planted law -0.007 [-0.069, +0.030] |
| K2 mutant | planted law REACHES (canonical -0.007, alt -0.044, upper ends +0.030 / -0.007); planted Newton STANDS (-0.682 / -0.720, upper ends -0.640 / -0.678). The grader sees a low when there is one |
| K3 | SI by hand on AGC 322019: -0.88026 = module |
| Lean | `RAW10.lean`: 26 theorems, every printed upper end mapped to its word by `decide`, exit 0. `RAW10_MUTATE.lean`: canonical HUD word flipped, exit 1 |

## Which assumption moves the word

From `raw10.out` and `ASSUMPTIONS_LEDGER.md`. HUD medians are canonical; alt runs 0.04 lower throughout.

| inherited ingredient (ledger) | our raw step | effect on the HUD median | moves the word? |
|---|---|---|---|
| B1 W50 (Leisman) | our W50 from the spectra | ours / Leisman = 1.047 | no |
| B2 HI flux | our integral | 1.001 | no |
| B3 inclination (i 60 statistical or SDSS b/a) | our DR10 b/a per galaxy, q0 0.30 | the main lift, about +0.14 dex in all. Our q median is 0.685, and the fraction with q > 0.7 is 0.495, against Durbala SDSS's 0.343 (Hu+2023 re-measured 0.56). Deeper images find rounder HUDs | no: central upper end -0.379 |
| B4 thickness q0 | 0.20 / 0.40 / 0.50 | -0.483 / -0.541 / -0.574 | no |
| B6 distance | v_CMB / H0 67 / 74 | -0.526 / -0.482 | no |
| B7 r_h | our semi-major a_h | a_h / r_h = 0.90 (R drops out in the deep regime) | no |
| B8, B9 photometry, M/L | our g, r; M/L x0.5 / x2 | -0.488 / -0.532 | no |
| B5 conversion K | calibrated 0.926; x0.95 / x1.10 | -0.551 / **-0.424 [.., -0.296]** | no |
| B12 circular orbits | not testable without resolved data | - | - |

Post hoc, information only (`raw10_posthoc.out`): every favourable sweep end at once (q0 0.20, H0 74, M/L x0.5,
K x1.10) gives a HUD median of -0.358 [-0.424, -0.235] canonical and -0.396 [.., -0.273] alt. Still below.

## Symmetry, verified as hard as the HUD row

Through the identical chain, the 14 SPARC galaxies read S_pipe -0.237 [-0.352, -0.129]. On their own SPARC curves
they read S_ref -0.038, so the offset is 0.20 dex and the gate reads PIPELINE-BIASED. By the frozen rule, a REACHES
under this gate would have been NOT EVALUABLE. The HUD word is STANDS, reported with the differential beside it:
HUD - SPARC(pipe) is -0.270 (canonical) and -0.271 (alt).

Where the offset comes from (post hoc, per galaxy):
- Inclination is not the cause. Our tilt runs a median 4.4 deg above SPARC's, and at SPARC's tilt the median moves
  only from -0.237 to -0.212.
- Distance: our v_CMB / H0 distances are 1.19x SPARC's in the median (2.3x for DDO154, 2.9x for UGC07603). SPARC uses
  TRGB and Cepheid distances for these nearby dwarfs. In the deep regime Delta goes as -log D.
- The width-based speed is 0.093 dex below SPARC's last measured speed. This is K and W50 against the outer resolved
  curve, the same sign as HIW1's route E.

With SPARC's own distances put in, S_pipe is -0.130 [-0.207, +0.105], an offset of 0.09 (within 0.15). The
differential is then -0.362 [-0.578, -0.234] on both footings. The bootstrap of the uncorrected differential reaches
-0.085, but that subtraction carries the dwarfs' flow-distance error, which the HUDs do not have.

## Reading (no word change)

- Rebuilding G10c from raw data with only our steps in between does not remove the HUD low. It reduces it by about
  0.14 dex, almost all from per-galaxy axis ratios on deeper images. These show more round (near face-on) HUDs than
  SDSS did, which supports Hu+2023's re-measurement over Durbala+2020.
- What is left, -0.51 / -0.55 with upper ends -0.38 / -0.42, sits further below the line than HCR1's justified
  corner (-0.42 [.., -0.285]). HCR1 also combined rotation-curve-shape and turbulence corrections, which this lane
  only carries through K.
- The data teams' processing (W50, flux, distances, photometry) is not what makes the low: our raw values agree with
  Leisman's to within 5 % in W50 and 0.1 % in flux.
- For AGC 114905, deeper optical imaging neither confirms nor refutes the HI tilt. The central value agrees with it,
  and face-on cannot be excluded at 1 sigma. A raw-cube test needs either the Gault+2021 tar fetched in a browser by
  Carl or a CASA install, both outside this lane's rules. The row's -0.727 / -0.765 is untouched by our numbers.
- G10c's FAILS rests on the HUD row and AGC 114905 together. On raw data with our own steps the HUD part STANDS on
  both footings. The AGC 114905 part reads REACHES only through an uninformative optical axis ratio.

## Files

| file | content |
|---|---|
| `ASSUMPTIONS_LEDGER.md` | inherited ingredients |
| `FROZEN_CRITERIA.md` | the frozen criteria |
| `DEPARTURES.md` | D1-D4 |
| `fetch_raw10.py` | downloads |
| `raw10_measure.py` | S1 and S2 |
| `raw10.py` | grader, run as `nice -n 15 python3 -I -B raw10.py` |
| `raw10.out`, `raw10.json`, `raw10_table.csv`, `raw10_meas.json` | results |
| `raw10_posthoc.py`, `raw10_posthoc.out` | post hoc checks |
| `raw10_lean.py`, `RAW10.lean`, `RAW10_MUTATE.lean` and their `.out` | Lean certificate |

`raw/` is not committed.

kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
