# Outside audit of MUT2 (Astra, 2026-12-09), copied verbatim

Carl pasted this audit into chat on 2026-12-09 and said "Yes, do both" (commit it as an erratum, open the joint
lensing lane). The scripts and outputs below are copied byte for byte from the auditor's temporary folders; only the
folder names changed. Every script reads only committed files of this repo. The two `.log` files are force-added
(`.gitignore` ignores `*.log`).

| folder | what it checks | key output |
|---|---|---|
| `g2_replay/` | MUT2's best member through MUT1's G2 grader, both footings | bins chi2 10.418 / 11.277, every distance <= 1: **the G2 pass replays** |
| `cluster_conformal/` | the first-order null potential of a conformally coupled scalar, then G13a without the direct fifth-force term | null potential = phi + psi exactly; OUTER Z +0.52 / +0.38 with the term, **+4.41 / +4.07 without** (the record's ZN4 value) |
| `cluster_stress/` | an upper bound on the scalar's own stress-energy as a lensing mass, even fully unscreened | relative shift <= 6e-6 (outer) and <= 2e-5 (mid) against 0.25-0.27 needed; Z stays 4.41 / 4.07 |
| `kids_pair_regrade/` | RAW11's KiDS stack with the lens sample's actual neighbour counts and pair weights | the 1.3-2.7 Mpc miss clears; 0.5-1.1 Mpc still needs 0.07-0.13 dex (information; not yet re-run on record) |

Run from the repo root, e.g. `python3 -B deepseek_push/AGENTS_2026_12_10/MUT2/audit_astra_2026_12_09/cluster_conformal/check_cluster.py`
(the replay and stress scripts take the repo path as their last argument).
