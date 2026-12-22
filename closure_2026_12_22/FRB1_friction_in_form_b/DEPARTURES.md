# FRB1 departures from the frozen criteria (7a8ed84bea)

All were made after the numbers named in them had been seen.

- **D1. World L times 0.66, and check K8.** K8 failed at first (`frb1_model_first.out`: factors 0.59, 0.52, 0.66 for L, H, S). Two causes. My cluster was blurred over 5 pc, SSC1's simulations over 70 pc: K8 now uses 70 pc. H and S then passed (1.19, 1.16), L did not (0.62), because SSC1's formula with factor 1 is too strong for L; its own fitted factor is 0.66. World L carries 0.66 everywhere here. The criteria said factor 1. K8 for L therefore passes with SSC1's own calibration, not independently.
- **D2. The main number is first order in the cluster's mass**, patterns l = 1 to 12, the stars moving as one body for l = 1 and their hot wake added by the usual formula. For the elongated orbit a tail falling as 1/l is added up to r/b0. The l = 0 pattern is left out (it takes no spin; on an elongated orbit it could take some energy).
- **D3. Runs beyond first order were added** (`frb1_elements`, rows ii+ and iii+) after the first-order circle had come out nearly without friction. They were not in the criteria. They change no graded word; the same lines are applied to them and shown beside.
- **D4. Checks of the element runs were mended while running.** The spin was first read from the wrong quantity (the tether's share was missing). E1 is read from the energy, because the spin of a light cluster drowns in sampling noise. In the same edit E1's cluster went from 1e3 to 1e4 Msun and its inner limit from 0.2 to 0.3 kpc; from the energy the old set-up passed too (-0.028). E2 failed at first (0.58): the modes had a point cluster and l to 12, the elements a blurred one. With the same blur in both: 0.97, 0.96.
- **D5. Firmness runs** (`frb1_extra`, `frb1_extra_step`) and the stiffness and folding numbers (`frb1_limits`) are reported, not graded.
- **D6. R and A-stiff have no cells of their own.** The three readings of the rules are worlds L, S and H, so their differences are those worlds' differences.
- **D7. The symbolic program was rewritten once for speed** (one space dimension plus time for the variation; the stress identity in three dimensions at rational points). Same statements.
- **D8.** The Mac's matrix library raises false "divide by zero" flags; they are silenced in `frb1_global.py` and finiteness is asserted instead.
