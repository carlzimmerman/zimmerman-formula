# KTP1 departures from the frozen criteria

- **D1.** Check (a) first failed: the program had softened the pull that limits the held halo, MGP1 does not. Mended to the criteria's words before any world was run (d0fc165d56). The remaining tail of the check at coarse steps belongs to pairs that pass through each other; at a step of 0.00025 Gyr 100 of 100 agree.
- **D2.** Checks (b) and (e) failed with the first program: amendment A1.
- **D3.** Check (c) failed on single runs: amendment A2.
- **D4.** Section 6: the made-up samples are drawn from all kicked worlds of a kind, not from one; the error of the comparison sky is that of one sky, as in MGP1. Changed before any score was computed.
- **D5.** The time step of the box runs is 0.02 Gyr. The criteria name none.
- **D6.** Extra kicks keep their speeds and pair tables only, not the full sky, to save space.
- **D7.** Check (c) failed again with A2's averages: the step of D5 was too long for close pairs. Amendment A3, new mover `ktp1_move2.c`; `ktp1_move.c` stays for the record. D1's last sentence said it: pairs that pass through each other were not followed well at coarse steps. The box runs should not have been started at 0.02 Gyr.
- **D8.** The error of a P whose kicks number only two or three is itself rough; check (c) is read with the same kick seeds on both sides.
- **D9.** Row R4 used the wrong escape speed in both of my movers; the first grade (`ktp1_grade_R4_first.out`) said FLOOR GONE through that row alone. Amendment A4, made after seeing it.
- **D10.** The box runs of the attack reader (`ATTACK.md`) and of the blind program are their own; none of them enters this lane's grade.
- **D11.** `ktp1_mended.py` (2026-12-23) is a count after the fact: made after OPR12 and LHL1 had printed their own numbers for the mended sky, with no criteria of its own and no blind repeat. It has no vote and changes no word.
