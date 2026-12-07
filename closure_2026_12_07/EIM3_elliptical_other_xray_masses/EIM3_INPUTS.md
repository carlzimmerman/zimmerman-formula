# EIM3 inputs (FROZEN; committed alone, before the script is run on them)

`eim3_inputs.json` holds every source. Look-up by two Opus agents (public ar5iv / arXiv pages, nothing downloaded);
the fetch tool they used shortens quotes, so the coordinator re-read the graded numbers on the pages cell by cell in
the built-in browser. Each source carries a `checked` field saying who read it.

- Re-read by the coordinator: Babyk et al. 2018 Tables 1-3 (all seven galaxies), Das et al. 2010 Tables 1-2,
  Humphrey & Buote 2010 Tables 1-2, Zhang et al. 2007 (NFW fit and distance), Khosroshahi et al. 2004 (NFW fit,
  distances, radial range), Paggi et al. 2017 Table 4.
- Read by an agent only: Zhang et al.'s two stated values, Su et al. 2014's numbers, the data ranges of Humphrey et
  al. 2008 / 2009, Paggi et al.'s distance.

## Choices made here, before any script run on the inputs (the lane is NOT BLIND)

Before this commit the coordinator had worked every comparison by hand from the reports while checking them, so the
choices below were made knowing roughly how each reads. None moves a word across the 0.10 line by that hand tally.

1. Babyk et al. radii are in kpc at their angular-diameter distance (D_A); D_A is used as D_S.
2. Paggi et al. 2017 give two models in one cell; the free-abundance value is graded (the paper's text uses it) and
   the fixed-abundance value is printed beside. Their full-sector values are extrapolated from 12 kpc and are not
   used; the south-east sector without truncation reaches 25.5 kpc.
3. Khosroshahi et al. 2004: normalised by the paper's own definition (r200 = 310 kpc at 200 x critical in its
   cosmology, giving 3.5e12) rather than its rounded "about 4e12", which is printed beside.
4. Humphrey & Buote 2010 print no per-object radial range; "at least within ~10 Re" is used for NGC 720 and NGC 4261,
   and 23 kpc for NGC 4649 (the underlying paper says emission is negligible beyond about 5 arcmin).
5. Su et al. 2014's dark-matter-only profile is carried as a lower bound, never as a word.
6. New source found while checking: Humphrey & Buote 2010 also covers NGC 720 (same team, new data). It replaces the
   rebuild of Humphrey et al. 2011, which would have needed inputs the paper does not print.
7. Babyk et al.'s masses are printed to one or two digits (0.09, 0.06 e13): a rounding of up to 0.03 dex.

No stellar-population M*/L_K for a Kroupa-like mass function was found in any source; Humphrey et al. 2011 say their
FITTED 0.54 for NGC 720 is above their stellar-population values, which is the direction of the table's 0.35.
