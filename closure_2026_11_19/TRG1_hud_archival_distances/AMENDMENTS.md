# TRG1 AMENDMENTS (each dated, written before the result it affects)

## A1 (2026-11-19 20:40 EST): NED "TRGB" entries that the source paper does not measure

Found during S1, before any residual with a looked-up distance was computed: NED-D lists "TRGB 17.0 Mpc"
(2014ApJ...782....4K) for AGC 220901 (= KDG 177 = VCC 1816, one of the Mirashi six). The source paper (arXiv 1312.6769,
Table 1 and text, read from the arXiv source) gives I_TRGB "~27" and D_HST "~17" and states that the measurement is at
the limit of the photometry and that no distance determination is attempted. Rule added: a NED-D entry labelled with a
primary method whose source paper gives no measured value with an uncertainty is class TENTATIVE: reported and graded
only on a separately FLAGGED line, with sigma_T = 20 % of D, never as PRIMARY.

## A2 (2026-11-19 20:40 EST): S3 implementation

The CAOM cone of S3 is run with MAST's `Mast.Caom.Filtered.Position` restricted to obs_collection HST and JWST (the
unfiltered cone returned every mission and ran at about one object per minute). Same 3 arcmin radius, same fields.
No change to what is recorded.

## A3 (2026-11-19 20:40 EST): photometry source for the TRGB depth check

HST SNAP 16758 (field UDGs, WFC3/UVIS, F555W 1000 s and F814W 750 s per target, Jones+2023, arXiv 2211.00651) postdates
the Hubble Source Catalog v3.1 (data to 2019). Its photometry is therefore taken, if needed, from MAST's Hubble Advanced
Products single-visit point-source catalogues (`*_point-cat.ecsv`, a few hundred kB each) in place of the HSC. The
depth used for the frozen TRGB test is the F814W magnitude where the catalogue's source counts turn over (the peak of the
0.1 mag histogram) as a proxy for 50 % completeness, cross-checked against the catalogue's own 5-sigma limit if given.
The frozen requirement (completeness to m_TRGB + 0.5) is unchanged.

## A4 (2026-11-19 20:55 EST): EDD TRGB catalogue route

The VizieR id J/AJ/162/80 used for the Anand+2021 EDD TRGB compilation in S2 returns "Table or Catalog not found" for
every row (logged; the S2 Anand column is therefore a failed service, not a null). Replacement, run before any result
from it is used: each row's PGC number from HyperLEDA (VizieR VII/237, 30 arcsec cone), then EDD's own CMDs/TRGB page
(edd.ifa.hawaii.edu/get_cmd.php?pgc=N), parsed for a TRGB row. Known answer for the route: KDG 215 = PGC 44055 must
return D814 = 4.83 Mpc and DM_tip 28.42 (Karachentsev+2014, Table 1). Rows without a PGC number are logged as "no PGC".

## A5 (2026-11-19 21:05 EST): M2 count base (written after seeing M2 print 100 / 105)

M2 as frozen asked for DISTANCE RESCUES on "every row". Five H rows (AGC 333366, 103857, 219247, 223471, 253921) have a
catalogue residual already >= -0.10, so the frozen word rule correctly returns NO VERDICT (NOT LOW) for them whatever the
distance. M2's rescue half is therefore counted over the rows with Delta_cat < -0.10; the raw 100 / 105 is printed
beside it. This changes a check's denominator, not any graded word; it was written after the M2 print, and says so.

## A6 (2026-11-19 21:05 EST): TRGB attempt on UGC 7983 (Mirashi six) and KDG 177 = AGC 220901, before any photometry is read

S3 found ACS/WFC imaging of UGC 7983 (HST SNAP 15922 "Every Known Nearby Galaxy", F606W 760 s + F814W 760 s) and of
AGC 220901 = KDG 177 (HST 12878, F606W 820 s + F814W 1038 s). EDD has no TRGB entry for either (A4 route). Frozen TRGB
method applied with these substitutions: photometry = HAP single-visit point catalogues (MagAp2, AB -> Vega with
F606W -0.09 and F814W -0.42 mag, approximate ACS/WFC values), F606W and F814W matched within 0.1 arcsec, Flags <= 1 kept
(HAP flag 1 = near another source); galaxy region = ellipse-free circle of radius 1.5 x the NED/LEDA half-light-ish
radius taken as 0.5 x a26/2 from UNGC (UGC 7983 a26 0.81', KDG 177 a26 0.89'), background = sources beyond 3 x that
radius; depth = F814W counts peak (A3). TRGB known answer: the same code on KDG 215 (HST 12878 visit 17, EDD/Karachentsev
TRGB F814W 24.33) must land within 0.15 mag. Outcome words for these two objects: an edge found -> D_T with
sigma_T from the bootstrap and 0.1 mag systematic in quadrature, graded with the frozen per-object rule (FLAGGED, since
the HAP aperture photometry is not a crowded-field PSF reduction); no edge brighter than depth - 0.5 -> a lower limit
D > D(depth - 0.5), reported FLAGGED and compared with the distance the law needs (no graded word).
