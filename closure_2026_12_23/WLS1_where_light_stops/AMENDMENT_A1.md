# WLS1 amendment A1: the rule for "alone" made most of the drop

2026-12-23. Written after the first reading (`wls1_real.out`), committed before the corrected one. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## The fault

The rule for alone has two parts, both taken over from WFI2:

1. no **measured** galaxy with twice the stars within 0.5 Mpc and 1,500 km/s;
2. no target of **unknown** redshift brighter than the lens within 300 kpc **on the sky**.

Part 2 does not only drop company. It picks lines of sight that are clear of bright galaxies at any distance, so all the matter that goes with them is missing from a disc of 300 kpc round the lens. A disc with too little matter bends no light inside its edge and **takes light away outside it**. The random points of the frozen design were not put through the rule, so nothing took this off.

**Seen after the reading, because the light of the lighter and nearer galaxies was below zero there,** which no ending of a halo can do. Test (`wls1_places.py`): empty places near each lens, with no galaxy, that pass the rule with the lens's own redshift, star mass and brightness. Their light over the law's, near and far:

| places pass | new | LSP1's |
|---|---|---|
| nothing | +0.03 +- 0.03, +0.01 +- 0.04 | -0.01 +- 0.03, +0.01 +- 0.03 |
| part 1 | 0.00 +- 0.03, -0.04 +- 0.05 | +0.02 +- 0.03, -0.03 +- 0.04 |
| **part 2** | -0.05 +- 0.03, **-0.36 +- 0.04** | 0.00 +- 0.03, **-0.22 +- 0.04** |
| both | -0.03 +- 0.03, -0.47 +- 0.04 | +0.02 +- 0.03, -0.25 +- 0.04 |

Inside 300 kpc nothing is wrong. **The frozen word for the ordinary halo (FAILS) and LSP1's lead that the light stops are not to be used.**

## The corrected reading

- **Main:** the plain random points are replaced by 24 empty places per lens that pass part 2. Part 1 is already in the light from around, which counts the measured galaxies round each lens; taking it off with the places as well would count it twice. All else as frozen: lenses, b, near and far, words, rows.
- **Row more:** places that pass both parts, nothing taken off for around.
- **Second way, side number:** lenses alone by part 1 only, part 2 dropped, plain random points. Some of these have true company without a redshift, so it can only come out too high.
- The words go by section 4 of the criteria. They carry the mark **REPAIRED AFTER THE READING**, and FRAGILE if a row changes them.
- The blind second program is asked to do the same with places of its own, after it has handed in its frozen reading.

**Not blind:** from the tables, by hand, far for the new galaxies will come out near 0.4 and Q near 0.33, for both samples together near 0.45 and 0.40. So STOPS SHORT is to be expected for the law, and FITS or STRAINED for the ordinary halo.
