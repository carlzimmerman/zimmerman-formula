# DR4TS2 result: dynamical signatures that could split a gravity boost from hidden companions

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.** kappa = 1/2 and
5.41 FITTED. Footings never pooled (a0 enters only the planted templates; every data statistic is footing-free). Rule 6 and P9
stay ADOPTED. Nothing is adopted. Nothing here says the data confirm, support, rule out, prove, favour or close anything. The
words are about the model readings as built (the registered templates TP6 and BL; DR4TR1's companion populations; thermal
eccentricities), not about gravity.

Commits: inventory 7e46e5c9a3; criteria alone b49e8c18df; code 83aa0255e3; forecasts abde257eb3 (before any data number);
departures D1, D2 alone b060537157, run 3135ad0c7b (information only, words unchanged); the data run, once, c323cd9541. Every
number is in `ts2_forecast.out`, `ts2_extra.out` and `ts2_data.out`. No network.

## The table

24 graded words (6 statistics x 4 boost readings), all reported (criteria section 0: about one in twenty can cross a 2-sigma
line by chance). Readings: boost = template planted with no companions (TP6 / BL, canonical and alt; for S3 and S5 with the
external field at each pair's position); companions = Newton + DR4TR1's central population C (HI, LO printed in
`ts2_data.out`). Data: U (d < 250 pc) and V (250-500 pc), wide pool 2-30 kAU, combined with weights fixed before the data;
errors = bootstrap over pairs (200) with the reference-sky noise.

| test | statistic | forecast separation (TP6c / TP6a / BLc / BLa, in sigma) | word (all four readings unless stated) | data (combined; U; V) | readings: boost (TP6c / TP6a / BLc / BLa); companions C |
|---|---|---|---|---|---|
| S1 mass ratio at matched g_N | T1 = Delta(top q tercile) - Delta(bottom) | 0.58 / 0.58 / 0.25 / 0.56 | **NO POWER** | +0.0185 +- 0.0143; U +0.0660 +- 0.0229; V +0.0003 +- 0.0177 | -0.0006 / -0.0006 / -0.0043 / -0.0008; C -0.0071 |
| S2 escape-speed edge | E (Newton + noise = sqrt 2 = 1.4142) | 11.67 / 11.23 / 0.99 / 5.76 | **NO WORD (check KA3 failed)**; frozen rule alone: TP6c, TP6a BETWEEN (outside both, beyond the companion side); BLc NO POWER; BLa AS A BOOST PREDICTS | 1.5663 +- 0.0097; U 1.5204 +- 0.0147; V 1.5821 +- 0.0120 | 1.4509 / 1.4535 / 1.5263 / 1.5547; C 1.5204 |
| S2 edge shape | K = edge shift / median shift - 1 | 2.93 / 2.20 / 1.46 / 1.68 | TP6c **BETWEEN (outside both, beyond the boost side)** (z_B +2.41, z_C +4.78); TP6a **NO POWER (data error)**; BLc, BLa **NO POWER** | +0.0125 +- 0.0062; U +0.0179 +- 0.0105; V +0.0101 +- 0.0076 | -0.0030 / -0.0067 / -0.0105 / -0.0093; C -0.0179 |
| S3 height \|Z\| | T3 = Delta(high \|Z\|) - Delta(low) | 0.55 / 0.31 / 1.16 / 1.03 (position-field templates) | **NO POWER** | +0.0171 +- 0.0119; U +0.0422 +- 0.0178; V +0.0101 +- 0.0143 | -0.0005 / +0.0013 / -0.0050 / -0.0040; C +0.0035 |
| S4 angle, fast pairs | A4 = mean \|cos psi\| at vt / median in [1.3, 3), minus Newton | 0.36 / 0.64 / 0.18 / 0.23 | **NO POWER** | +0.0036 +- 0.0037; U +0.0133 +- 0.0063; V -0.0010 +- 0.0046 | -0.0008 / +0.0004 / -0.0015 / -0.0013; C -0.0022 |
| S5 Galactocentric R | T5 = Delta(inner) - Delta(outer) | 0.07 / 0.32 / 0.05 / 0.53 (paired field signal D2: 0.05 / 0.06 / 0.23 / 0.28) | **NO WORD (check KA2 failed)**; frozen rule alone: **NO POWER** | -0.0081 +- 0.0127; U -0.0171 +- 0.0190; V +0.0038 +- 0.0155 | -0.0022 / -0.0002 / -0.0032 / +0.0016; C -0.0027 |

Known answers (forecast stage): KA1 (Newton skies read no difference in every split, the edge at sqrt 2 and K at 0) PASSES for
all six statistics (N: E 1.4144 +- 0.0013, T1 -0.0041 +- 0.0024, T3 +0.0020 +- 0.0015, T5 +0.0031 +- 0.0015, K -0.0008 +-
0.0012, A4 -0.0008 +- 0.0008). KA2 (every velocity x 1.10): median excess +0.0991, E / sqrt 2 = 1.0972, K -0.0017, A4 -0.0004,
T1, T3 within error, **T5 -0.0056 +- 0.0020 FAILS** (2.8 SEM). KA3 (a planted boost moves the edge by the forecast amount, split
in halves): BLa passes; **BLc's halves 1.5218 / 1.5308 (SEM 0.0024) FAIL**. Checks K1 (hook, 6/6) and K3 (template nodes, max
difference 0) pass. Data twins: shuffled split labels read +0.0020 / +0.0013 / -0.0006 (T1 / T3 / T5) with SD ratios 0.90-1.08;
random halves of the edge -0.003 +- 0.002 (E), -0.002 +- 0.001 (K); shuffled position angles -0.0008 +- 0.0008 (A4): **all twins
PASS**. Departure D1 (information, words unchanged) added 12 more skies: K10's T5 becomes -0.0033 +- 0.0020 on 24 skies and
BLc's edge halves agree (1.5263 / 1.5253), so both failures look like 12-sky flukes; the frozen gates stand.

## In plain words

**Which tests had power.** Only S2. The edge E separates the slight boost TP6 from the companion model by 11 to 12 sigma and
the alt-footing bare law by 5.8 sigma; the edge's shape K separates TP6 by 2.2 to 2.9 sigma. Everything else (the mass-ratio,
height, angle and Galactocentric splits) sits at 0.05 to 1.2 sigma in the forecast: in the forward model, at these sample
sizes, a boost and companions predict the same split, close to zero. Those words are NO POWER (S5's is NO WORD because a known
answer failed; its frozen reading is also NO POWER).

**What S2 read.** Newtonian pairs end near a scaled velocity of sqrt 2; with Gaia noise the measured edge, calibrated on
Newton + noise skies, reads sqrt 2 = 1.414 by construction. The data's edge sits at 1.566 +- 0.010, 10.7 % beyond it; the
median moves by +9.6 +- 0.6 %. The companion model moves the edge to 1.520 (+7.5 %), the slight boost to 1.451 (+2.6 %),
the bare law to 1.526 (canonical) and 1.555 (alt). So the data's edge is 4.6 sigma beyond the central companion model, 11 to
12 sigma beyond the slight boost, and 1.2 sigma from the alt-footing bare law (4.1 sigma beyond the canonical one). Because
one known answer failed (the BLc split-half check, which D1 shows was most likely a 12-sky fluke), the frozen word for E is NO
WORD; these readings are printed as information. The shape K says the data's edge moved 1.25 +- 0.62 % MORE than the median.
Every modelled reading predicts the opposite or zero: Newton 0, the boosts -0.3 to -1.1 %, the companion populations -1.0 to
-1.8 %. For TP6 (canonical) the frozen word is BETWEEN, outside both, beyond the boost side: the data are 2.4 sigma above
TP6's prediction and 4.8 sigma above the companions'.

**A caution that sits on both S2 numbers.** All mock skies use thermal eccentricities. DR4EC1 measured a more eccentric law
from the same angles (alpha about 1.4). A more eccentric population lowers the Newtonian median and stretches the fast side, so
it would move the data's E and K above every thermal reading, boost or companion alike. This was not modelled; until the
reference skies use the measured eccentricity law, E and K describe the mismatch with thermal Newton + noise as much as with
either reading.

**The mass ratio (S1).** No power: every reading predicts T1 between -0.009 and 0. The data read +0.019 +- 0.014 combined; U
alone reads +0.066 +- 0.023 (2.9 sigma), V +0.000. Printed as information: the middle q tercile reads +0.037 +- 0.013 above
the bottom, and in the close pool (0.3-2 kAU, where no reading has a boost) the sign reverses, -0.042 +- 0.013 (forecast for
every reading -0.009 to +0.001). Neither modelled reading predicts these; with 24 graded words and 7 information statistics,
some 2-3 sigma numbers are expected by chance.

**Height above the plane (S3).** No power. The data read +0.017 +- 0.012 (U +0.042 +- 0.018). The boosts predict about -0.005
to +0.001 (the disc's vertical field adds at most a few per cent to the external field at these heights); the companion model
+0.004 (HI corner +0.012). Not modelled, as frozen: encounter-driven disruption and softening of old pairs' outer orbits, and an
age or metallicity dependence of the inner-companion fraction. Both would make high-|Z| pairs faster in a Newtonian sky; a
positive T3, if it held up, would point to one of them before either modelled reading.

**The angle (S4).** No power: in the forward model the companions barely randomise the directions of the fast pairs (C -0.002
against Newton 0), so a coherent boost and the modelled companions predict the same A4. The data read +0.004 +- 0.004. Printed
as information: among the slowest pairs (vt below 0.7 x median) separation and relative velocity are more aligned than in the
thermal Newton skies, +0.013 +- 0.004, which no reading predicts (all -0.001 to +0.002); the eccentricity law of DR4EC1 bears
on it.

**Galactocentric radius (S5), forecast first.** The lever arm is small. Splitting each sample's wide pairs at its median R, the
mean R0 / R of the halves is 1.009 / 0.991 (U) and 1.022 / 0.981 (V); with the disc's vertical field added, the mean external
field of the inner half is 1.8 % (U) and 4.1 % (V) stronger than the outer half's. The paired, same-seed estimate (D2) of the
signal this gives: the bare law -0.0019 +- 0.0001 (canonical) and -0.0022 +- 0.0002 (alt), inner pairs less boosted, 0.23 and
0.28 of the forecast error 0.0081; the slight boost's declared shape gives +0.0004 / +0.0005, the opposite sign, because that
shape's boost grows with the external field. The word is NO POWER. To reach 2 sigma at this lever arm would take about
1.2-1.8 million wide pairs for the bare law (2.8-4.0 million for 3 sigma) and 23-34 million for TP6; the U + V wide pool has
23,769. A larger volume also lengthens the lever arm (the signal grows roughly with the spread in R), which lowers that number,
but the precision cut (parallax over error at least 40) removes most pairs beyond 1 kpc, so Gaia DR4 does not reach it. The
data read -0.008 +- 0.013.

## Both readings, at equal strength, and what cuts against each

- **A real boost.** For: the data's edge E lies 4.6 sigma beyond the central companion model and within 1.2 sigma of the
  alt-footing bare law; companions in the model move the edge less than they move the median (K -0.018), while the data move
  the edge more. Against: the slight boost TP6 (the size of the registered gamma read) falls 11-12 sigma short of the edge; the
  data's K is beyond every boost reading too (2.4 sigma beyond TP6c); the earlier lanes' patterns (the excess below 2 kAU,
  its dependence on RUWE and on distance) are not what a law predicts; and the thermal reference may carry the whole E and K
  difference.
- **Hidden companions and other contamination.** For: the central companion model already moves the median by +0.096,
  equal to the data's +0.096 +- 0.006, and the edge by 7.5 %; the HI corner moves the edge to 1.664, beyond the data, so the
  companion bracket spans the data's E (LO 1.473 to HI 1.664). Against: the central model's edge falls 4.6 sigma short, and
  every companion population predicts K < 0 where the data read K > 0. The model's companions also give no S1, S3 or S5
  structure where the data's U sample shows 2-3 sigma numbers.
- Neither reading, as modelled, predicts K > 0. The eccentricity law is the first thing to put into the reference.

## S6 feasibility notes (no data run)

**(a) White dwarf + main-sequence pairs.** White dwarfs are in the extract: about 41,000 stars in each extract window (U and
V) lie on the approximate WD locus M_G > 3.25 (BP-RP) + 9.625 with parallax over error at least 40. The pair catalogues keep
very few: 279 pairs in U have a WD-like member (92 of them at 2-30 kAU), 5 in V (2 wide). Their masses are wrong for this
test: the builder's main-sequence rule clips M_G at 11.1, giving 0.23 Msun, where a typical WD weighs about 0.6 Msun, so their
Newtonian reference is off by far more than any boost. A WD mass model is needed (photometric masses from cooling models, or a
published WD catalogue's masses), and the pair search would have to be rerun without the main-sequence mass cut. Forecast error
on the excess at 92 wide pairs, scaling U's wide-pool error (0.0106 at 8,409 pairs) by 1 / sqrt(n): about 0.10, against an
excess of 0.05-0.10. Even all of the extract's WD + MS wide pairs, if a dedicated search found several hundred, would give an
error of order 0.04: no power for the size of question asked here, though such pairs are cleaner of inner companions on the WD
side (a close companion to the WD's progenitor would have interacted).

**(b) Resolved pairs with a measured acceleration.** The 43,599 usable RPC1 pairs sit at 34-329 AU (5-95 %), with internal
Newtonian acceleration g_N / a0 of 272 / 1,508 / 38,012 (5 % / median / 95 %, canonical; 225 / 1,248 / 31,453 alt). Every
reading, the unscreened law included, gives Newton there (RPC1: form B's boost below 0.001). They cannot test the low-
acceleration law. What they can do: calibrate the absolute Newtonian velocity scale that enters every reference (the
photometric mass rule, the vtilde normalisation, the eccentricity mix), independently of any gravity question. RPC1 read
gamma_th = 1.070 +- 0.013 under thermal eccentricities and 0.955 +- 0.012 under flat ones (mix 1.058 +- 0.019); DR4JM1's flat
scale on the wide pairs is k = 1.038 +- 0.005, inside that bracket. A scale that is present at accelerations a thousand times
a0 is a calibration term; if the wide pairs' flat part and the resolved pairs' scale agree once both use the same eccentricity
law, that part of the excess is calibration-like. Caution: the resolved pairs are a different separation range and pass a
different Gaia pipeline, so carrying their scale to 2-30 kAU is an assumption. On disk: `rpc1_dr4_pairs.fits` (44,460 rows:
separations, magnitudes, parallaxes, relative proper motions, and `curvature_relative_motion_significance`). The measured
curvature (acceleration) values themselves are not on disk, and `resolved_pair_orbit` on the sample's ids has one row: a fetch
of the curvature columns would be needed.

**(c) An epoch split of the 66-month astrometry.** Fit each star's proper motion separately in the first and second halves of
the time span: a companion with a period of years changes the motion between halves, a gravity boost does not. It needs: the
per-transit positions and scan angles of both stars (the epoch astrometry, which belongs to another lane's registered screen
and was not read or listed here); a half-span error model (proper-motion errors grow roughly as the span to the power -1.5, so
each half carries about 2.8 times the full-span error); and the same half-span split run through mock skies with and without
companions. DR4PMA1 already reads a catalogue-level proxy, the change of proper motion from DR3 to DR4: its r_b word is EXCESS
FOLLOWS THE MOTION CHANGE (+0.066 +- 0.022, +3.02 sigma, a threshold result), while its gamma words read EXCESS INDEPENDENT OF
THE MOTION CHANGE (canonical) and MIXED (alt).

## Needs the owner's GO

1. A fetch of the DR4 resolved-pair relative-motion curvature values (the measured accelerations), for S6b's calibration.
2. A white-dwarf mass source (a published WD catalogue's masses, or a model grid download) and a WD + MS pair search with no
   main-sequence mass cut, for S6a.
3. The epoch split (S6c) only through the lane that owns the epoch astrometry, after its registered screen.

Not a GO item, but the next step this lane points to: reference skies with DR4EC1's measured eccentricity law (no new data),
so that E and K compare the readings without the thermal assumption.

## Departures, compute, machine

- D1 (information): 12 more skies of K10, BLc, BLa per sample; the failed known answers look like flukes; gates unchanged.
- D2 (information): paired same-seed constant-field skies for the position-field templates, to measure S5's and S3's field
  signal without independent-sky noise; it changes only the printed sample sizes.
- Compute: 488 forecast skies in 124 s wall (219 s CPU in skies), 120 departure skies in 27 s, forecast 13 s, data run 22 s,
  inventory 2 s. Total under 4 minutes of wall time. Two processes at most, `caffeinate -i nice -n 17`.
- Machine rules, disclosed: the loader (fa2_lib.load, which reads the full extract and two orbit pools of 4 million orbits)
  peaks at 2.7-3.4 GB maximum resident set size as `time -l` reports it (peak memory footprint 1.08-1.32 GB), above the 2 GB
  per-process line in resident terms. The first inventory run (2 s, 1.5 GB) started at 18 % free memory, below the 30 % line;
  every later stage started at 34-92 % (the rerun after waiting for 30 %), the sky runs at 57-92 %. Free disk stayed 158-162 GB. work/ holds
  about 0.3 GB.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
