# DR4UX1 departures (append-only)

## D-UX1-01 (about 15:54 UTC): the pre-declared R_chance fallback was taken

The shell's stage-F route for R_chance outside 2-30 kAU (31,232 candidate pairs passing the non-velocity pre-cuts at 0.3-2
or 30-100 kAU, plus 200 KR check pairs) ran from about 15:20 UTC. The candidate density took 123 s; the chance density ran at
76-87 s per shift realisation for the first 12 and then slowed to about 155 s per realisation (machine contention). With 16 of
30 realisations left at 15:53, the projected finish (about 16:35) was past the criteria's 16:05 deadline, so the job was stopped
(its checkpoint of 14 realisations stays in the session scratch, unused) and **the criteria's section 1 fallback was taken:
R_chance < 0.01 is NOT APPLIED outside 2-30 kAU in sample V** (R set to 0 for those rows; the CSV column `R_new` = 1 marks
them). R_chance < 0.01 IS applied to V's 2-30 kAU part (stage F's R). The KR check was therefore not run. Sample U (250 pc)
keeps R_chance at every separation, so the two samples differ in this cut outside 2-30 kAU; for the close pool the expected
chance-pair share is small at 250 pc (sum R under 0.1 per close bin) but was not measured for the shell. No number of the
shell outside 2-30 kAU had been formed when this was decided.
