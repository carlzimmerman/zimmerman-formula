# LNG2 SOURCES (published-fit numbers; provisional, from web reading on 2026-12-02/03)

## FIRE-2 (raw, reduced here)
- Wetzel et al. 2023, ApJS (DR1, arXiv 2202.06969); DR2 arXiv 2508.06608.
- Files: users.flatironinstitute.org/~mgrudic/fire2_public_release/core/<sim>/output/snapshot_600*.
- Byte sizes and sha256 of every file are in `fire2_profiles/SOURCE_LOG.txt`.
- Centre check: the m11i centre agrees with the release's `track/host_coordinates.hdf5` (host.position, snapshot 600)
  to 0.06 kpc.
- K2: m11i M200c is 6.11e10. Mercado+2024 Table 1 gives log M_vir 10.83, so M_vir / 1.2 = 5.6e10: within 10 %.
- Mercado et al. 2024 (arXiv 2307.09507) is the FIRE-2 RAR paper. It quotes no scatter or slope number; its data are
  "available on reasonable request".

## NIHAO (published fit): Dutton, Maccio, Obreja & Buck 2019, NIHAO XVIII, MNRAS 485, 1886, arXiv 1902.06751
- 89 hydro runs, M200 about 1e10-1e12. Midplane circular velocity, from 2 DM softenings to the HI radius. No
  observational errors.
- Intrinsic RAR scatter:
  - 0.036 dex in the highest-mass bin (M* about 10^10.7);
  - about 0.04 dex at M* 10^9-10^11;
  - about 0.10-0.11 dex at M* 10^7-10^9 (abstract and section 6).
  - Total over the sample: 0.079 dex.
- Coded as the per-bin values [0.105, 0.04, 0.036] for M* [< 1e9, 1e9-10^10.3, > 10^10.3].
- Slope: none published ("similar slope and normalization"). NOT SCORED.

## EAGLE / APOSTLE (published fit): Ludlow et al. 2017, PRL 118, 161103, arXiv 1610.07663
- Scatter: about 0.09 dex, as quoted by Lelli et al. and by the literature summary. It is coded as 0.09 in every bin.
- The PRL's own wording was not retrieved verbatim: PROVISIONAL.
- Characteristic acceleration in their fit: about 2.6e-10 m s^-2 (arXiv figure caption, PROVISIONAL), against SPARC's
  1.2e-10. Reported here as information; it is not part of the frozen statistic.

## Not scored
- Auriga: particle release only.
- TNG50: API needs an account.
- Romulus: no public galaxy product.
- EDGE (arXiv 2510.06905): no table, dwarfs below SPARC's mass range.
- MUGS2 (Keller & Wadsley 2017): 0.06 dex, a single number with no mass bins. Listed only.
