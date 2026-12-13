# QW9_G10C_HI_READING · DEPARTURES

Every departure from the frozen text or from the intended procedure, in order, with what it costs. None was made
after seeing a graded number; where one was made *before* a run it says so. Information only: adopts nothing,
changes no gate word.

**D1 — K1's per-row line was 1e-9 in the frozen criteria; the achievable line is 1e-4.**
`hcr1_table.csv` prints Δ to 4 decimal places, so a row-by-row comparison against it cannot be exact. The script
uses 1e-4 and prints both the measured maximum (`5.0e-5`) and the reason. It does not weaken the test: the
medians and both 95 % ends reproduce `hcr1.json` to < 1e-4 (they are printed at full precision there).

**D2 — K4's line was 1e-9; the FMX1 CSV prints i and V to 1 decimal.**
The CSV-vs-JSONL identity check therefore lands at `4.8e-2` and the line is 5e-2, printed with the reason. This
is a transcription check (does the table say what the run said), not a numerical tolerance.

**D3 — R_t is measured for all ten strict objects, so the frozen "R_T NOT MEASURED" fallback never fired for
them.** The fallback is used exactly once, for the permissive row AGC 748816 (one node, no curve), which holds
R_t at the J value 0.7146. Frozen §4's branch is therefore exercised, but not by a strict object.

**D4 — the permissive count double-counted five objects in the first version of the script.**
MP2019/MP2020's five rows are the same objects as five Gault cube rows (different reductions), so counting rows
gave 16 instead of 11. Caught before the word was written, by printing both counts from distinct names. The
counts in the report are distinct objects; the inventory still prints one row per source, because the two
reductions are different evidence for the same object. This is a defect of my code, disclosed rather than
silently fixed.

**D5 — R2 (the permissive set) moves the 105-row median by 0.0000.**
AGC 748816's substituted row does not cross the median, so adding it changes the 5th/95th ends by <= 0.002 and
nothing else. Reported so the parent does not read R2 as an independent reading; it is R1 plus one row.

**D6 — "measured distance" is read strictly: a flow distance is not a measured distance.**
TRG1's rule is used verbatim ("no PRIMARY (TRGB/Cepheid/SBF/SN/maser) distance for any row"). AGC 114905's
78.7 Mpc is a flow value. If the owner read a flow distance as "measured", the clause would read PRESENT — and
the count alone would still close NO-DATA (11 < 12 on the permissive reading, 10 strict). Both readings are
printed in `qw9_audit.out` §8.

**D7 — R3's upper end REACHES the line, and it is the one number in this lane that could be quoted as a reach.**
The ten-object subset alone, through D10c's frozen statistic, reads −0.2527 [−0.5311, +0.1229] canonical. D10c
§5(b) labels the subset "information only", so it does not enter the word. Two biases make it the *high* end of
the plausible range: the width-based chain over-states V_c by the record's own 1.19 width/resolved ratio
(≈ +0.15 dex), and the substitute tilts are themselves uncertain by 10–15° with the kinematic fit biased high at
low tilt (TLT1). The direct measured-V numbers sit 0.23–0.44 dex lower (R5).

**D8 — R1 and R3 are the width-based chain, not the measured curves.**
D10c's frozen text keeps `hcr1.py` and replaces only i and R_t; it does not replace W50 with the measured V. So R1
is *not* the same statistic as FMX1's or RHC1's (which use the 3-D fit's V directly). Both are printed, labelled,
and neither is the gate word. No hybrid number is invented.

**D9 — AGC 748816's radius is inferred, not measured.**
HRC1 records `R_out = 9.51 kpc` as "22.5 arcsec inferred from the ring spacing", and MLS1 shows the MALS cube is
not public. That is why the object is permissive-only and does not enter the strict count.

**D10 — QW4_A4_HUD_JOIN's partition is used as the membership source.**
The six-party arithmetic `115 = 105 HUD + 9 FRIDA + AGC 114905` is taken from that lane's committed report
(`10b1fea78a`). Its own as-frozen T5 defect (two FRD1 objects excluded by inclination) does not affect
membership and is not re-litigated here.

**D11 — FMX1's twelfth row is a second reduction of AGC 114905 (the record's own C+D cube).**
It is listed as `AGC 114905 C+D`, not as an object; A1 strips it (not one of the 105) in any case. The companion's
measured i is reported from four independent reductions in §4 of the report.

**D12 — FRIDA's rows for AGC 114905 and AGC 242019 are deduplicated against the richer classes.**
Without the dedupe the same object appeared twice in the inventory (once as a Σ_HI profile, once as a resolved
row). Cosmetic; no count changes.

**D13 — the ordering of the words, if the datum had been present.**
Frozen §5 lists NO-DATA / PASS / D10C-READS-STANDS. On this record only NO-DATA is reachable; the other two
branches are printed by the script for completeness and neither was taken. No branch was re-ordered after a
number was seen.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.

**D14 (post-commit note, no number or word changed) — shared-index display artifact and its pathspec-only repair.**
The criteria and result commits were written through a private `GIT_INDEX_FILE` (`write-tree` / `commit-tree` /
`update-ref` CAS), which leaves the shared `.git/index` untouched. `git status` therefore listed the eleven
committed files as staged deletions while `HEAD` (`f7480c52f6` criteria, `e250085f7e` result) contains every
deliverable. Every blob was verified byte-identical to the worktree before the repair (`git rev-parse HEAD:<path>`
= `git hash-object <path>`, 11/11 OK), and the shared index was then repaired path-by-path inside this lane only
(`git update-index --add -- <this lane's committed paths>`), touching no sibling's staged content. One untracked
file remains by design: `scripts/qw9_audit.out`, a superseded copy written by the first run of the script before
its output path was fixed to the lane root; it is not committed and is byte-identical to `qw9_audit.out` except
for the absent termination line. Nothing was deleted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
