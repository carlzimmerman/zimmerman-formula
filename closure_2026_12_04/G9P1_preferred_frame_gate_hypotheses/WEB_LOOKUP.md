# G9P1 part A: web look-up of the published preferred-frame bounds (all values PROVISIONAL)

Date of every read: 2026-12-04 (local; 2026-12-05 UTC by the owner's clock). HTML pages only; nothing was downloaded.
Every read went through a fetch tool that returns a model summary of the page, not the raw page, so **every value
below is PROVISIONAL**. Pages were treated as data; no page instruction was followed. Queries used the papers' own
titles and authors and generic physics wording only.

## N1. alpha-hat1 interval, record: -3.5e-5 < alpha-hat1 < 3.3e-5 (Shao & Wex 2012), record CL: 95 % (DOOR11)

| page | sentence as returned |
|---|---|
| https://arxiv.org/abs/1209.4503 (abstract) | "Our most conservative result, alpha_1 = -0.4^{+3.7}_{-3.1} e-5 (95% CL) from PSR J1738+0333" |
| https://inspirehep.net/api/literature?q=arxiv:1209.4503 (INSPIRE record, JSON, see D1) | same sentence; publication info Class. Quant. Grav. 29 (2012) 215018 |
| https://ar5iv.labs.arxiv.org/html/1209.4503 (HTML full text) | "alpha-hat_1 = -0.4 (+3.7/-3.1) x 10^-5 at 95% confidence level from PSR J1738+0333" |

-0.4 + 3.7 = 3.3 and -0.4 - 3.1 = -3.5: the interval is (-3.5e-5, 3.3e-5) at 95 % CL.
The abstract writes alpha_1 without a hat; the full text writes the hatted (strong-field) parameter.
A NASA ADS abstract page (ui.adsabs.harvard.edu/abs/2012CQGra..29u5018S) returned an empty page and is not counted.
**Word: MATCHES ON TWO PAGES** (arXiv abstract and ar5iv HTML; INSPIRE as a third, JSON) - PROVISIONAL.

## N2. alpha2 bounds

**N2a, record: |alpha2| < 2.4e-7 (weak field, solar spin; Nordtvedt 1987; record CL: none stated).**

| page | sentence as returned |
|---|---|
| https://ar5iv.labs.arxiv.org/html/1209.4503 | Nordtvedt "used the close alignment of the spin axis of the Sun and the total angular momentum vector of the Solar system to limit" \|alpha2\| < 2.4 x 10^-7 (ref. [42], Nordtvedt) |
| https://ar5iv.labs.arxiv.org/html/1307.2552 | "The best limit on alpha2 comes from the alignment of the Sun's spin with the orbital angular momentum of the Solar system" ... "which gives \|alpha2\|<2.4x10^-7." (Nordtvedt, ApJ 1987) |

No confidence level is given on either page. Both pages are by overlapping author groups; neither is Nordtvedt's paper,
which was not read (no HTML page of it was reached).
Normalisation caveat, read on https://ar5iv.labs.arxiv.org/html/1210.3026 (Iorio): Nordtvedt "adopted a nonstandard
normalization: alpha2^Nord = alpha2/2", giving only "an upper bound of the order of 10^-7". If 2.4e-7 bounds
alpha2^Nord, the standard-PPN bound would be 4.8e-7 (looser). Either reading leaves the comparison's direction
unchanged; the row uses the tighter 2.4e-7.
Will's review (https://ar5iv.labs.arxiv.org/html/1403.7377, second part) tabulates for alpha2 only "2 x 10^-9 |
millisecond pulsars", not the solar value.
**Word: MATCHES ON TWO PAGES** (value 2.4e-7; CL not stated anywhere read; normalisation caveat above) - PROVISIONAL.

**N2b, record: |alpha-hat2| < 1.6e-9 (95 %, Shao et al. 2013).**

| page | sentence as returned |
|---|---|
| https://arxiv.org/abs/1307.2552 (abstract) | "we get a limit of \|alpha-hat_2\| < 1.6 x 10^-9 at 95% confidence level" |
| https://ar5iv.labs.arxiv.org/html/1307.2552 | "a combined limit of \|alpha-hat_2\|<1.6x10^-9 at 95% confidence level" |

**Word: MATCHES ON TWO PAGES** - PROVISIONAL.

## N3. LLR alpha1, record: alpha1 = (-0.7 +- 1.8)e-4 (DOOR11: 95 %; GTL2 RESULT calls [-2.5e-4, 1.1e-4] "one-sigma")

| page | sentence as returned |
|---|---|
| https://ar5iv.labs.arxiv.org/html/1209.4503 | "the best limit for alpha1 in the Solar system comes from Lunar Laser Ranging (LLR), that places a 95% confidence limit of" alpha1 = (-0.7 +- 1.8) x 10^-4 (ref. [39]) |
| https://ar5iv.arxiv.org/html/gr-qc/0509114 (Mueller, Williams & Turyshev, LLR review, Table 2, "Determined values for the relativistic quantities and their realistic errors") | "'Preferred frame' parameter alpha1 \| (-7+-9).10^-5" |
| https://ar5iv.labs.arxiv.org/html/1403.7377 (Will's review) | table row "alpha1 \| orbital polarization \| 10^-4 \| Lunar laser ranging" |

The second page gives the same central value (-0.7e-4) with a realistic error 0.9e-4; +-1.8e-4 is twice that, which is
the 95 % reading the first page states. The record's (-0.7 +- 1.8)e-4 therefore appears verbatim on one page only.
**Word: MATCHES ON ONE** (the second page is consistent: same centre, +-1.8 = 2 x 0.9) - PROVISIONAL.
**Label note:** the published wording is a 95 % limit; GTL2 RESULT's "LLR one-sigma interval" is a mislabel. With the
95 % reading the interval [-2.5e-4, 1.1e-4] is unchanged, so no margin changes.

## What follows for G9

No number DIFFERS. Margins (on the record's derived value, residual 3.6e-10): alpha-hat1 nearer edge 3.3e-5 /
3.6e-10 = 9.2e4; LLR nearer edge 1.1e-4 / 3.6e-10 = 3.1e5; |alpha2| < 2.4e-7: 2.4e-7 / 3.6e-10 = 667 (residual) and
C8's leaf-tilt 4.1e-14 at 1.7e-7 of the bound.
