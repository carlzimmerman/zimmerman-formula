# WFI12 departures

1. The criteria commit 4f830aa4ed was meant to hold the criteria alone. The program `wfi12.py`, written while the commit waited for its turn, went in with it. It had not been run.
2. The lone rule for sky hosts is WFI4's (no measured galaxy above the host's mass less 0.15 dex within 1 Mpc and 1500 km/s, no brighter unmeasured target within 300 kpc), applied without a companion limit, so that hosts at every redshift are treated alike.
3. Neighbours in the box are thinned at random to 80 per cent, DESI's measured share. w does not depend on it.
