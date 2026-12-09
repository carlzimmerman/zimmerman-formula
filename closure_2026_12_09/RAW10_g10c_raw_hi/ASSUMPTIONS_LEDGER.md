# RAW10 assumptions ledger: what the current G10c grade inherits (2026-12-09)

Lane RAW10. Row G10c (LSB discs) FAILS / FAILS on `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`:
AGC 114905 -0.727 / -0.765 dex; 105 HUDs median -0.647 / -0.686 (canonical / alt). Written before any download.
Adopts nothing; changes no gate word (that is Carl's decision).

Labels:
- **RAW**: taken straight from a telescope product (counts, flux per channel, pixels).
- **OURS**: computed by the record's own code from RAW or from stated physics.
- **EXTERNAL**: a number some team derived with its own model or calibration, entered as given.

## A. AGC 114905 (UD1 `ud1.py`, RTG10 `rtg10_g10c.py`)

| # | ingredient | current source | label | already red-teamed by |
|---|---|---|---|---|
| A1 | rotation curve V(R), 5 rings, and errors | Mancera Pina+2024 figure, read from vector paths | EXTERNAL (their 3D tilted-ring fit, 3DBarolo-type) | RTG10 (via i only) |
| A2 | inclination 31 +- 2 deg | Mancera Pina+2024, from HI total-map morphology in the 3D fit | EXTERNAL | RTG10 (+-1 sigma), HCR1 (29 deg); Lelli 2024's 15 deg read as a fit, not a measurement |
| A3 | intrinsic thickness of the HI disc (enters A2) | thin disc implied by the 3D model | EXTERNAL (implicit) | none |
| A4 | circular orbits, no warp, no radial flow | 3D model assumption | EXTERNAL | none for this object |
| A5 | pressure support / asymmetric drift | authors' correction inside A1 | EXTERNAL | Wave 3 (5d614090f0): estimator axis cannot rescue G10c; not repeated |
| A6 | beam smearing | handled inside the 3D fit | EXTERNAL | Wave 3 (beam +0.002 to +0.045) |
| A7 | distance 78.7 +- 1.5 Mpc | Hubble flow, authors' choice | EXTERNAL | HCR1 (77.2), TRG1 |
| A8 | stellar mass profile, M/L | authors' functional forms, their photometry | EXTERNAL | HCR1 (M/L x0.5) |
| A9 | HI surface density profile | authors' cube | EXTERNAL | none |
| A10 | law, footings a0 | the record | OURS | - |

## B. The 105 HUDs (UDP1 / CDT1 R0, HIW1 central chain, HCR1 corner)

| # | ingredient | current source | label | already red-teamed by |
|---|---|---|---|---|
| B1 | W50 (and channel correction) | Leisman+2017 table (ALFALFA pipeline widths) | EXTERNAL | Wave 3 (channel correction checked) |
| B2 | HI flux SdV -> M_HI | Leisman+2017 table | EXTERNAL | HIW1 (x0.9 / x1.1) |
| B3 | inclination | statistical (i 60 in UDP1; random oblate + selection weights in HIW1 / INC2; Durbala+2020 SDSS b/a per galaxy as an option) | EXTERNAL (SDSS b/a) or ASSUMED (statistics) | RTG10, HIW1, INC2, HCR1 |
| B4 | intrinsic thickness q0 (enters B3 through b/a) | 0.2-0.5 swept in HIW1 | ASSUMED | HIW1 (no effect at beta 0) |
| B5 | width -> V_c conversion (rotation-curve shape, turbulence, asymmetric drift) | HIW1 forward model | OURS (with an EXTERNAL median FRIDA profile) | HIW1, Wave 3 |
| B6 | distance | Leisman's flow-model distance | EXTERNAL | TRG1, HCR1 (H0 67-74) |
| B7 | r_h (half-light radius, sets R = 3 r_h) | Leisman+2017 from SDSS imaging | EXTERNAL | none (not swept) |
| B8 | g-band absolute magnitude, g-r colour, extinction | Leisman+2017 (SDSS), Schlegel-type Ag | EXTERNAL | HIW1 (M/L x0.5 / x2) |
| B9 | stellar M/L from colour | record's choice (0.77 factor in UDP1 SI chain) | ASSUMED | HIW1, HCR1 |
| B10 | baryon geometry (point mass at 3 r_h) | UDP1 | OURS | HCR1 (thin disc lowers it) |
| B11 | helium 1.33 | record | OURS | HIW1 |
| B12 | circular orbits at the HI edge | implicit in any width -> V_c | ASSUMED | HIW1 resolved rows (widths match or exceed resolved speeds) |

## What a raw rebuild can replace with our own step

- **B1, B2**: our own W50 / W20 and integrated flux from the raw ALFALFA spectra, if the archive serves them.
- **B3, B4**: our own per-galaxy axis ratio from raw DESI Legacy Surveys DR10 images (deeper than SDSS; Hu+2023
  found SDSS b/a of these objects noisy), converted with q0 swept over its honest range.
- **B7, B8**: our own half-light radius, total magnitude and colour from the same raw images.
- **B6**: our own distance from the heliocentric velocity, swept over flow models and H0.
- **A2, A3**: our own optical axis ratio of AGC 114905 from the same raw images (independent of the HI morphology);
  A1, A4, A6, A9 only if a reduced cube is public, or if raw visibilities can be imaged with our own steps.

What a raw rebuild cannot replace without new software: calibration and imaging of raw VLA visibilities (CASA or
casacore). The download rules forbid installing executables, so that step is reported, not taken.
