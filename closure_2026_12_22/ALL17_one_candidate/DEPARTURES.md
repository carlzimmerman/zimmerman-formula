# ALL17 departures

- **D1 (after the first run was seen; goes against the candidate).** NWT33's Milky Way row holds the four published measurements of 21 December. Brooks et al.'s mass inside 50 kpc
  (three ways of removing the Sagittarius stream, `closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/swp1_brooks_cut*.json`) was entered on 22 December, moved the alt word of G12 to FAILS and is part of the
  gate's rule now, so it is added (`all17_fit2.py`). The first run's canonical choice (F4, s0 0.9, ks 0.75, p0 3.5) had been picked without it.
- **D2 (after the first run was seen).** On alt the grid of form F5 stopped at 74.3 against 73.68. Its steps were coarse, so F4 and F5 are searched again without a grid (Nelder-Mead from 60 starts). No new form.
- **D3.** No form meets all six rows, so "the footing's candidate" of section 2 does not exist. The card is given for the curve with the least G11a on each footing (it has the most passes). Beside it stands the canonical curve
  that keeps G12 off FAILS and misses G11a.
- **D4.** The floor of section 2 was run again here (`all17_floor.py`), with the gate's group condition and with the Milky Way's share held to what G12 allows. NWT33's floors come back to 0.01.
- **D5.** The edge-on discs were run with the first live halo only, as section 3 says; the program's rigid halo was run on the control alone.
- **D6 (after the independent review, `review/REVIEW.md`).** Changed on its word: G14 from PASS to NOT DECIDED on both footings (the CMB was never run for this reading, so by section 4 it is NOT SHOWN); the edge-on discs are read in the
  case kindest to the theory, as SYN14's rule says (canonical STRAIN, not REJECT); the headline no longer says "one set of equations", because the carried words come from several actions; 12 is called a reading.
