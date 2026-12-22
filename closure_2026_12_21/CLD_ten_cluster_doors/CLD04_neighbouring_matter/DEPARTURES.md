# CLD04 departures from PLAN.md
1. KA1 did not say at which h. The stored values belong to h 0.7 (RT20, CAG4) and 0.675 (DR6); it is read at h 0.7. At h 0.672 the rival's own function gives 10.1 to 10.4 % less than DR6, because JCF1's cosmology keeps a matter share of 0.30 at that h. Decided AFTER the number was seen.
2. M1 and gate-card inputs: one grader run each stores both terms per cluster, and cld04_read.py sums them, in place of one run per treatment (machine load, token budget). Canonical footing only; the base inputs were run through the grader in both footings, and the stored-term route is checked against them. Decided AFTER the base keys were seen, before the M1 and gate numbers.
3. Sweeps: sigma8 0.826, DR6's bias and the record's gas were run on HSC only; the bin average for KiDS was not run (token budget). Decided AFTER the HSC rows were seen.
4. Rival with the exclusion: the mean density added out to 30 Mpc is taken off analytically (a uniform sheet does not lens). BEFORE its number was seen.
5. Script names: the plan's cld04_check.py became cld04_second.py (second route) and cld04_zone.py (sections 3 to 5); cld04_rival_kids.py was added. BEFORE their numbers were seen.
6. The mutation did not bite as frozen. No other mutation is offered in its place. AFTER the number was seen.
7. After the last run the scratch folder became an environment variable (CLD04_SCRATCH) and the per-cluster terms were copied to kids_terms.npz; cld04_read.py then gave the same output byte for byte. The other scripts were not rerun after that edit.
