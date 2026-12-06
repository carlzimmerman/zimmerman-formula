# One Postulate for the Galaxy Acceleration Scale: the archive

A postulate and its consequences. Not a derivation: the one half was first found by fitting, and it stays FITTED.

The note (`EQN1_one_postulate_and_the_32pi_2026.pdf`, deposited beside this archive) writes one equation,

    a0 = (1/2) c sqrt(G rho_Lambda) = c^2 sqrt(Lambda / (32 pi)),

states the postulate behind it (the galaxy acceleration scale is the acceleration whose horizon, c^2 / a0, lies at twice
the vacuum length L = c / sqrt(G rho_Lambda)), and shows how Einstein's 8 pi becomes 32 pi = 2^2 x 8 pi. It gives the
numbers on the record's two density footings (canonical rho_Lambda, alt rho_crit; never pooled), the measured
coefficients on record, what would count against the postulate, and what is not established: the postulate is not
derived; by the record's own count (by the author's decision) the framework it belongs to passes 10 of 16 gates, fails 5
and leaves 1 NOT DECIDED (graded by the light cone, 9 / 6 / 1); no registered prediction has come true; its Gaia DR4
wide-binary label is UNDECIDED, and its separate wide-binary band gate FAILS.

## What is here

| file | what it is |
|---|---|
| `EQN1_reader.py` | about 30 lines, Python 3 standard library only: `python3 EQN1_reader.py` reproduces every number in the note's table and the 32 pi chain from c, G, H0 = 67.4 km/s/Mpc and Omega_Lambda = 0.6847. Its output is `EQN1_reader.out`. |
| `EQN1.lean`, `EQN1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt` | a Lean 4 (Mathlib) check of the algebra: for positive c, G, rho, L with a0 = c^2/(2L), G rho L^2 = c^2 and Lambda = 8 pi G rho / c^2, it follows that a0^2 = c^2 G rho / 4 and Lambda = 32 pi a0^2 / c^4. The mutated copy (c^2/L, 16 pi, 2 x 8 pi planted) fails on every theorem. It checks algebra, not physics. |
| `EQN1_one_postulate_and_the_32pi_2026.tex`, `EQN1_facts_macros.tex` | the note's source; every number and quoted word is a macro with its source path, line and the origin commit it was read at |
| `EQN1_facts.json` | the same facts with verbatim excerpts, and the derived SI values |
| `EQN1_sources.py`, `EQN1_build.py`, `EQN1_audit.py` | the scripts that read the facts from the research record (they need the record's git history), build the PDF and archive, and audit every fact and number |

## What to keep in mind

- The coefficient one half is FITTED. Measurements on record put 0.5 inside their ranges except one (the combined galaxy
  routes on the alt footing, 0.345 +- 0.078, where 0.5 lies 1.63 sigma away on the record's own error; the record's
  verdict is CONSISTENT BUT NOT DISCRIMINATING on both footings); the note says which.
- If the postulate holds, a0 is not independent of Lambda on the canonical footing; this counts as one constant fewer
  only once the postulate has a reason, and it has none yet.
- The relatives table's abstract column was read by the project's coordinating session on 2026-12-06; it is not a full
  literature search.
- On the alt footing the quantity 8 pi G rho / c^2 is 3 H0^2 / c^2, not the cosmological constant.
- The arXiv relatives in the note's table are given as quoted in search summaries and the record's ledger, not re-derived.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
