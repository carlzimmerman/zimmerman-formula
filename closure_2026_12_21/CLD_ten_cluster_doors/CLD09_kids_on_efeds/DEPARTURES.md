# CLD09 departures

- **D1 (before any number was seen).** Random points: the record drops a cluster when fewer than five of ten tries are accepted. The field is only 5 degrees tall, so tries continue (60 at most) until six are accepted, and no cluster is lost.
- **D2 (before any number was seen).** One sweep added: weights from the lensing efficiency of the sources instead of their measured scatter. In the bins inside 0.4 Mpc a cluster has only a few sources, so its measured scatter is itself noisy; the per-bin list uses the new weights. The graded number keeps the record's weights.
- **D3 (before any number was seen).** The closed form of the NFW profile with a table of concentrations replaces colossus calls (speed). Checked against colossus to 1e-5 (cld09_templates_hsc.out).

After the first graded run (r = -0.032, KIDS CONFIRMS HSC [FRAGILE]; two of the plan's checks failed: source bins at p 0.0005, unbinned route 0.035 against a line of 0.03). None of the entries below changes r, its error, the word or the two FAILs.

- **D4 (after).** Bahar et al.'s gas is published for H0 67.74 and matter 0.3089 (reported by the lead, documented by lanes CLD03 and CLD07). My first run used it as if for 70. It is now multiplied by the distance ratio to the power 2.5 (about 0.93). This raises lensing over form B and over standard cosmology in section 4 of the output; KiDS / HSC, the rows and shifts.json do not use this gas.
- **D5 (after).** Three diagnostics of the failed source-bin check: the same bins with KiDS-1000's shapes; the same bins around bright galaxies in the same field (cld09_bins.py); the word if KiDS's error is stretched by sqrt(chi-square / 2). The check stays a FAIL.
- **D6 (after).** One diagnostic of the failed unbinned route: both routes without random points. The check stays a FAIL.
- **D7 (after).** The joint fit with KiDS alone now carries KiDS's larger error (first run: no extra error), and the variant with shared-out scale terms now also carries the smaller combined error. shifts.json is unchanged.
