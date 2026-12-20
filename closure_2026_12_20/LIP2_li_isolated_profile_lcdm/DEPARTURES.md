# LIP2 DEPARTURES (append-only; each entry written before the number it affects)

## D1 (2026-12-20, before any run of lip2.py): the three mutation runs go first

Criteria section 8 orders the graded run before the mutations. The mutations are run first instead, M3, then M2, then
M1, so that a fault in the script shows before the one graded run and not during it. No mutation run grades Li's
data: M3 stops after the machinery controls, and M1 and M2 replace the data vector by a model before anything is
graded. They do show how far apart the models are in chi^2 on Li's covariance, which is not a reading of the data.
Nothing else changes. Seen so far beyond the criteria's list: the keys of Li's `fits/halo_models.json` (it holds a
`clean1` entry), the first two rows of `tables/nfwsis.csv` (LOW and MID: slope and fitted log M200c 12.06 and 12.20)
and `tables/samples.csv` (lens counts).

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.

## D2 (2026-12-20, after the graded run, before any number below exists): post hoc red-team of the LCDM lines

The graded run read LIP2-FORM-B-CLOSER-EVERY-LINE on both footings: every frozen LCDM line predicts more signal than
Li's profile shows (standard line L3: data / model 0.447 +- 0.040 at 0.5-1.1 Mpc). That word stands as frozen and is
not re-graded. Before it is reported, the LCDM side is attacked as hard as a fail would be, because three things the
frozen lines do not control could each produce an over-prediction without LCDM being at fault:

1. **The massive tail of the rebuilt population.** Li's lens masses are not published; LIP1 rebuilt the population.
   An NFW stack is carried by its most massive lenses far more than a form B stack is, so a tail that Li's sample does
   not have would hurt only LCDM.
2. **The stellar-mass scale.** Moster et al. calibrated on one catalogue's masses; the DESI group catalogue's may sit
   higher at the massive end, where the inverted relation is steepest.
3. **The veto itself.** A lens is kept only if no galaxy above half its stellar mass lies within 1 Mpc and 1000 km/s.
   At fixed stellar mass that removes rich haloes, so P(M_h given M*, kept) is cut at the top. No frozen line has this.

Script `lip2_posthoc.py` (committed before its run), all POST HOC, none a word of this lane:
- (a) share of the stacked signal carried by lenses above log M* 11.0, 11.2, 11.4, for L3 and for form B;
- (b) L3 and form B re-graded with the population capped at log M* < 11.5, 11.3, 11.0 (both models, same cap);
- (c) L3 with every stellar mass lowered by 0.1, 0.2, 0.3 dex before the halo is assigned;
- (d) a veto-aware line: P(M_h given M*) times exp(-f N_sat), N_sat the expected number of accreted subhaloes whose
  galaxy (same relation, same 0.15 dex scatter) exceeds half the lens's stellar mass, from the unevolved subhalo mass
  function in two published forms; f = 1 counts every accreted subhalo as a surviving companion seen by the survey
  (the most the veto can do in this model), f = 0.5 half of them. f = 0 is L3.
- (e) the single NFW (mass and concentration free) that best matches each LCDM stack, beside Li et al.'s own fit to
  the data (log M200c 12.50, c 4.8), to state the gap in mass.

What I expect: the over-prediction shrinks a lot under (b) and (d), because the excess sits in the few per cent most
massive lenses. If so the honest word for the result is that the simple LCDM lines are not a fair prediction for a
veto-selected sample and a mock with the same veto is needed; if the over-prediction survives (b) to (d), it is
sturdier than that.

Also recorded: the independent check `lip2_verify.py` reproduced the L1 and L2 lens terms to 0.1 % and 0.5 %; its
two-halo line was MISSED at 1.41 Mpc (28 % against a 25 % line, the side expected from the harness's exclusion radius;
within 1 % by 4.5 Mpc). And: the mutation runs, done before the graded run, showed L3 about twice form B in amplitude
(the printed error on A), which with LIP1's known amplitudes told me the sign of the graded result before it ran.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.

## D3 (2026-12-20, after the D2 run, before any number below exists): are the two stellar-mass scales the same?

The D2 run showed that the LCDM line's answer turns on the stellar-mass scale: L3 reads data / model 0.45 at 0.5-1.1
Mpc as frozen, 0.66 with the masses lowered 0.1 dex, 0.99 with 0.2 dex (chi^2 16.2 for 15 bins, below form B's 27.0
and 19.7), 1.46 with 0.3 dex. Two thirds of L3's signal there comes from the 16 % of lenses above log M* 11.2. The
relation was calibrated on SDSS masses; the lenses carry the DESI group catalogue's. Nothing so far says whether the
two scales agree at the massive end, and the reading of this lane depends on it.

One more POST HOC check, script `lip2_abundance.py` (committed before its run), not a word of the lane:
- count the catalogue's central galaxies above log M* 10.8 to 11.7 in 0.05 <= z <= 0.20 (complete at these masses
  for r < 19.5), per comoving volume, with the footprint area taken from the catalogue's own sky occupancy;
- compute the number density of centrals the L3 ingredients themselves imply above the same thresholds (the
  Sheth-Tormen mass function times the relation with 0.15 dex scatter);
- report the stellar-mass offset that makes the two agree at each threshold (abundance matching proper), and grade one
  more line, **L3-AM**: L3 with each lens's stellar mass moved by that offset before the halo is assigned (offset held
  at its 10.8 value below 10.8). L3-AM has no parameter fitted to the lensing data.

What I expect: I do not know. If the offset is near 0.2 dex, L3-AM will fit and the frozen word, though it stands, is
a statement about mismatched mass scales and not about LCDM. If it is near zero, the over-prediction is sturdier.
Limits known now: the footprint area from occupancy is good to roughly 10 %; redshifts assigned from neighbours are
counted (a variant without them is printed); the mass function is not for M200c.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
