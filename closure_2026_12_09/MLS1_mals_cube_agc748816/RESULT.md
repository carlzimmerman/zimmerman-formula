# MLS1: AGC 748816 graded from the MALS MeerKAT cube — NOT EVALUABLE

2026-12-09. Carl's "Yes, grade it" / "try both?". Information only: adopts nothing, changes no gate word, does not touch
the public HIP1 pre-registration (DOI 10.5281/zenodo.25026671). kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Word

**NOT EVALUABLE.** No MeerKAT HI cube, cubelet or moment map of AGC 748816 (MALS source J012756.78+143008.5, pointing
J012613.24+142013.1) is public. So no FROZEN_CRITERIA.md was written and RHC1's FM v4 was not run: there is nothing to fit.

## Where we looked (2026-12-09, official sources, no account, no login)

| source | what it returned | cube? |
|---|---|---|
| arXiv:2611.35656 abstract + HTML full text (Cao, Gupta, Combes et al., "Massive to Ultra-Diffuse Galaxies in Group and Field Environments with MeerKAT", accepted ApJ) | HTTP 200. No data-availability section. The only data URL is in the acknowledgments and names the MALS processing facility; it does not say that this cube is released. No SARAO proposal or capture-block id given. | no |
| https://mals.iucaa.in/ and /releases (JavaScript app; its `/content.json` read directly, sha256 bb6344f54e7bb3113c34bfa79f178666da886d9e9e400bfe2cd3c82722f43df4, 30,683 B, not kept) | HTTP 200. Releases: DR1 (v2 2023Q3, v3 2024Q1) continuum images + catalogues incl. per-spectral-window continuum images; DR2 wideband continuum catalogue; DR3 Galactic HI 21-cm / OH absorption spectra toward ~20,000 radio sources. The page says future releases will hold HI/OH emission and absorption spectra and catalogues; none released yet. | no |
| https://mals.project.dzastro.de/ (DZA mirror) | HTTP 200, redirects to the same release search app (same releases) | no |

## What would be needed (not done; Carl's call)

1. **The authors' cube** — the SPW-9 (1351–1411 MHz) ROBUST=0 cube (12.1" x 7.2" beam, 0.8 mJy/beam per 5.5 km/s)
   or the SoFiA-2 cubelet + moment maps for J012756.78+143008.5. Corresponding author Tian-Wen Cao (NAOC); MALS PI
   Neeraj Gupta (IUCAA). Not contacted (task rule).
2. **Or the raw visibilities** from the SARAO archive (observed 2020-06-14, 56 min, 59 antennas; likely past any
   proprietary period). The archive needs an account (Carl's credentials), then full calibration and imaging.
3. **Or a later MALS release** with extragalactic HI emission products, if one comes.

## Post hoc (information only): how much of RAW10's -0.65 is inclination

`mls1_posthoc.py` → `mls1_posthoc.out`. RAW10's own chain for this row (W50 78.2 km/s, optical q 0.524 → i 63.2 deg,
same Mb, R and central K = 0.926) with only the inclination replaced by the MALS HI value:

| inclination | Delta canonical | Delta alt |
|---|---|---|
| optical 63.2 deg (RAW10 as recorded; K0 reproduces the table to 3e-4, table rounding) | -0.649 | -0.687 |
| MALS 24 deg (29 - 5) | +0.034 | -0.004 |
| MALS 29 deg | -0.119 | -0.156 |
| MALS 34 deg (29 + 5) | -0.243 | -0.280 |
| 35 deg (HIP1's kinematic grading cut) | -0.265 | -0.302 |

Going from 63 to 29 deg moves the row by +0.53 dex on both footings (2 log of the sine ratio), i.e. about 80 % of
-0.65. The rest (to HRC1's -0.032 / -0.065) is HRC1 using the paper's outer-ring 68 km/s at 9.5 kpc instead of
W50-based 75 km/s at RAW10's 3 a_h = 11.2 kpc. The answer is steep in i: across the +-5 deg bracket the residual runs
from on the line to ~-0.25/-0.28.

Note for the HIP1 subset: at the MALS inclination (29 +- 5 deg) this galaxy sits below HIP1's pre-registered kinematic
cut i >= 35 deg, so if a new resolved observation confirmed it, it would be observed but not graded.

## Record pointers

- HRC1 (`closure_2026_12_07/HRC1_hud_resolved_curves/`): the paper's numbers graded at -0.032 / -0.065 (+- 0.319). Unchanged.
- RAW10 (`closure_2026_12_09/RAW10_g10c_raw_hi/`): -0.649 / -0.686. Unchanged.
- RHC1 (`closure_2026_12_09/RHC1_resolved_hud_kinematics/AVAILABILITY.md`): already listed MALS as "none"; MLS1 confirms it against the MALS release pages.
