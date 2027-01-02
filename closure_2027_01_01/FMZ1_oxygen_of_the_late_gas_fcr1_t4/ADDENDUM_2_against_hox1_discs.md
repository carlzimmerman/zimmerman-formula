# FMZ1, addendum 2: the three against HOX1's gas-rich discs, on one scale

2 January 2027. Committed alone, before anything for it is fetched or written. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled; the oxygen does not depend on the footing.

**Why.** The [page](FROZEN_CRITERIA.md) promised a row shown beside the vote: the three against the relation of HOX1's gas-rich discs. Those are the 45 gas-rich SPARC discs of [HOX1](../HOX1_oxygen_in_the_gas_rich_diffuse_galaxies/RESULT.md), which are born by collapse and so, under FCR1, carry charge bound at first collapse. FCR1 puts the diffuse galaxies' late gas below them too.

HOX1 had measured oxygen for only six of the 45, all by the direct method (Lee and others 2006). The other 39 were read off a relation. Our three are on the N2 scale, and that gap of scales is what stopped HOX1. So the discs here go through **the same pipeline as the diffuse galaxies**: their public SDSS DR17 and DESI DR1 spectra, the lane's own line fit (`fmz1_lines.py`), N2 of Pettini & Pagel 2004, the same cuts, and the same SDSS reference relation. **Shown, not voted. The lane's word stays CANNOT TELL whatever this gives.**

**Known before writing.** The three offsets (UGC 8602 -0.216, AGC 234238 -0.186, UGC 8605 -0.117; median -0.186). The 45 discs' names, star masses (log 6.78 to 9.53) and gas-to-star ratios, as HOX1's program gives them. Lee's six values: DDO 154 7.67, UGC 4305 7.93, NGC 2366 7.91, UGCA 444 7.83, IC 2574 8.15, NGC 3109 8.06. No spectrum of any disc has been looked at.

## The discs' oxygen

- **Places and speeds**: NED's preferred place and redshift, looked up by the SPARC name.
- **Spectra**: every SDSS DR17 and DESI DR1 spectrum within max(1 arcmin, 2 Reff) of the place, Reff from SPARC at SPARC's distance, with its speed within 300 km/s of NED's. No download over 1 GB, no account.
- **A fibre counts** if it lies within 0.5 Reff of the place. This matches the diffuse galaxies' rule of half the optical radius.
- **Lines and cuts**: as on the page (S/N at least 3 in Halpha and [NII]6584; below the Kauffmann line where all four strong lines are seen). One value per disc: the median over its fibres.
- **Delta_disc** = the disc's N2 oxygen minus the SDSS reference relation at its star mass. HOX1's star masses are used, and the relation is read only inside 7.0 to 9.6.

## The row

D = median Delta of the three minus median Delta_disc of the measured discs. Its 95 per cent interval comes from 10,000 bootstrap draws over both sets, each value carrying its error and 0.10 dex.

- **THE DIFFUSE ONES ARE POORER THAN THE DISCS**: at least 5 discs measured, D <= -0.15, and the interval's top end < 0.
- **AS RICH AS THE DISCS**: at least 5 discs measured, and the interval's bottom end > -0.15.
- **CANNOT TELL**: otherwise.

Shown beside it:

- The same with only discs within 0.5 dex of each diffuse galaxy's star mass, and with fibres out to 2 Reff.
- Lee's six direct values against the same discs' own N2, where both exist: the gap of scales, measured.
- The three against HOX1's direct relation (Berg and others 2012, 5.61 + 0.29 log M\*), without and with that measured gap.

## Check and sabotage

- D1: where a disc fibre is an SDSS legacy fibre with MPA-JHU lines, the median N2 oxygen from the table (errors scaled as in DEPARTURES 3) agrees with the lane's fit within 0.05 dex.
- D2 (sabotage, must bite): every disc's oxygen minus 0.3 dex must move D by +0.3 (within 0.01). The reading must flip: POORER to AS RICH, or AS RICH to not AS RICH. If the reading is CANNOT TELL, D2 is run on planted sets: 5 discs at 0 and the three at -0.35 must read POORER, then with the discs at -0.3 must not.

FMZ1 addendum 2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
