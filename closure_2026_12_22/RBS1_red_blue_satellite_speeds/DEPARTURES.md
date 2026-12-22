# RBS1 departures (append only)

- **D1, before any speed was read.** A host enters the fit only if it has at least one pair in the window; the weights that match red hosts to blue ones in mass and redshift are counted on those hosts, not on all lone hosts. The bootstrap draws these hosts.
- **D2, before any speed was read.** Speeds below the floor's normalisation are treated exactly: the Gaussian is cut at the window's edge. The law's speed is averaged over the pairs' own radii with weight (host weight) x (1 - floor share of the ring).
