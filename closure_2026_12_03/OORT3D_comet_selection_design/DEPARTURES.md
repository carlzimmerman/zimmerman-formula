# OORT3D departures (append-only)

- **D-OORT3D-00 (code fix before any forecast number, recorded for transparency).** The first counts run showed that the
  code pooled a small stratum (fewer than 10 comets) only with itself; the frozen text says such a stratum is replaced by
  its q bin over all eras. The code was corrected to the frozen text before any mock was drawn. Counts unchanged.
- **D-OORT3D-01 (elongation threshold).** Criteria section 3 requires elongation >= 45 deg at a discovery attempt and in the
  H2 reference. One real slot (a small-perihelion comet first observed close to perihelion) can never reach 45 deg as seen
  from Earth, so no mock could fill it. The threshold is lowered, per position, to 0.8 x the largest elongation the comet
  can have when it is inside the Earth's orbit (0.8 asin(r / R)); 45 deg otherwise. The same rule applies in the mocks'
  discovery process and in the H2 / H2m / H3d reference, as a fourth run would apply it.
- **D-OORT3D-02 (forced slots).** Under the strongest hazards (p = 1) a few slots cannot pass in any orientation (for
  example a comet seen a few degrees from the Sun while the Sun sits in the Galactic plane). After 2,000 draws such a slot
  keeps its last draw at its real offset. Counted in the output (`forced slots`); 16 of about 7 million slots in the
  quick test.
- **D-OORT3D-03 (information rows added after a quick test).** A test run of the forecast at 5 % of the mock counts
  (numbers seen, no file kept) showed that no deficit reaches the calibration target, so (a)_ref sits at w = 30 deg,
  p = 1. Added afterwards, as information only (no word uses them): H2's detection rate against small deficits
  (p = 0.1-0.5 at w = 15 deg) beside the V bias those deficits cause (section C2 of the output). No frozen rule, grid,
  threshold or seed was changed. The quick test also showed that check C1 fails for H4a; no rule was changed because of it.
- **D-OORT3D-04 (mock sets shared).** The null N0 is (b)_ref itself (FROZEN_CRITERIA section 6 names it so); its rates
  are read from the 1,000 (b)_ref mocks rather than a separate 500. (b)_ref has no footing dependence (the Newton template
  only), so one set of 1,000 serves both footings.
