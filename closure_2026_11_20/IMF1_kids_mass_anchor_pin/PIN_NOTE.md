# IMF1: the KiDS stellar-mass anchor behind AMW1's census, pinned (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A note, not a frozen lane: it changes no label. AMW1's frozen
label (NO VERDICT) and the deposited closure note (DOI 10.5281/zenodo.24401270, v1.0) stand as they are; folding this in
needs the owner's go for a v1.1. Untracked; nothing committed or pushed.

## What was open
AMW1's census put the cosmic fraction of baryons in galaxies (stars + cold gas) on the record's KiDS mass anchor,
log M* = LePhare MASS_MED + 0.15 dex. It took MASS_MED as Chabrier FROM MEMORY and treated the +0.15 as an offset on top
of Chabrier total masses: f_gal = 0.045 x 10^0.15 + 0.011 = 0.0746. With that, the census admitted form B's count
(Q 0.820) and refused LCDM's fit (Q 1.023 / 0.968; line 0.9085), which put the case outside the frozen labels.

## What the sources say (web reads, PROVISIONAL; quotes checked by an Opus reader)
- **IMF: Chabrier (2003)**, with Bruzual & Charlot (2003) models, exponentially declining histories and Calzetti dust,
  fitted by LePhare to the 9-band GAaP fluxes. Sources: Bilicki et al. 2021 (KiDS DR4 bright sample, arXiv 2101.06010v2,
  sec. 4) and Brouwer et al. 2021 (KiDS-1000 lensing RAR, arXiv 2106.11677, sec. 3.3). The catalogue page names neither.
- **Flux scale:** both papers correct each galaxy from GAaP to total (AUTO) flux:
  log10(fluxscale) = (MAG_GAAP_r - MAG_AUTO)/2.5, added to the mass. Neither states a typical value.
- **KiDS vs GAMA:** KiDS total masses sit below GAMA by -0.056 dex (Brouwer, who renormalised to GAMA) or -0.09 +- 0.18
  dex (Bilicki, median), because GAMA's flux correction reaches beyond the AUTO aperture.

## What the record's own data say (`imf1_fluxscale.py` / `.out`)
CFG922's rebuild, run on the record's 181,477 isolated lenses (`lr_lenses.npz`, all matched, logM = MASS_MED + 0.15 verified):
m_GAaP,r = MAG_ABS_r + DM(z) + K_COR_r (h = 0.7, Omega_m 0.3, as the catalogue states), compared with MAG_AUTO_CALIB.
- **Median fluxscale 0.170 dex** (16-84 %: 0.113-0.234); mass-weighted 0.183. It is flat across mass bins (0.163-0.176).
- So **the record's +0.15 IS the total-flux correction**, low by about 0.02-0.03 dex. It is not an extra offset.
- AMW1's 10^0.15 on the cosmic stellar fraction double-counted it.

## The census on the pinned anchor (`imf1_census.py` / `.out`)
On the anchor: f_gal = 0.045 x 10^(0.15 - fs - dG) + 0.011, with fs 0.170 or 0.183 and dG 0.056 or 0.09.
- **f_gal = 0.045-0.049 (central), 0.054-0.059 (+1 sigma)**, against AMW1's primary 0.0746.
- **Q, form B (Y 59.5):** 0.49-0.54 central, at most 0.65 at +1 sigma.
- **Q, LCDM (Y 74.2 / 70.2):** 0.58-0.67 central, at most 0.81 at +1 sigma.
- **The census allows BOTH sides in all 16 pinned rows** (both footings, central and +1 sigma, both fs, both dG).
- Under AMW1's frozen rule, both sides allowed and delivery short reads **W2 SPLITS**: the arithmetic and census are
  shared with LCDM; delivery is form B's own gap. This matches AMW1's like-for-like brackets, now also in the primary
  pairing.

## Limits
- The fluxscale is rebuilt from LePhare's absolute magnitudes, not read from MAG_GAAP_r (that column is not on disk for
  the bright sample).
- MASS_MED is used where the papers recommend MASS_BEST.
- f_star 0.045 +- 0.012 is Connor+2025's range as AMW1 read it (provisional).
- Lost baryons Q - f_gal are about 0.45-0.62 of all baryons (form B / LCDM). That sits inside the FRB IGM fractions
  (0.59 FLIMFLAM, 0.76 Connor). Reported only.
