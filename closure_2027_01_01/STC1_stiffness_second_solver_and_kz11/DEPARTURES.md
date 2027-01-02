# STC1 departures from the frozen page (9e2e21f1e5)

**D0 (seen before the graded run, declared).** While program 2 was being written, two development runs of it were seen
(canonical only): l = 0 on RSV1's (2.15, 1.0, 2.0) layout (Phi400 343.75, v_c(R0) 232.80) and candidate M on
(2.15, 1.15, 1.0) (Phi400 298.91, KZ0.35 44.11, v_c 228.13, K_z(1.1)/2piG 79.10). After them the GMRES settings were
changed for speed only (relative tolerance 1e-3 per Newton step, 3 restart cycles of 40, in place of 1e-7 and 20 cycles
of 60; the Newton stopping rule of the page is unchanged) and runtime warnings were silenced. Program 1's read-outs
(`stc1_p1.py`, STF1B's solver unchanged) were also run and seen before program 2's graded run. No line, window or word
was changed.

**D1 (bug in a known answer's arithmetic, found on the first full run; the line is unchanged).** Known answer C6 printed
2 pi G x 1 Msun/pc^2 = 0.000 and FAILED, because the check multiplied by a stray `/ 1e12 * 1e6`. The conversion used
by every read-out (TWOPIG x PC2) was right all along (K_z values of the first run equal those of the final run). The
check's arithmetic was corrected to `TWOPIG * PC2`; the line (27.02 within 0.1 %) is as frozen. All outputs were then
deleted and every job rerun with the final program. POST_HOC in the sense that C6 was fixed after it was seen to fail;
it can turn no word by itself, and the record of the failed first print stays here.

**D2 (operational).** Sabotage SB3 (wrong sign of the gradient term) makes the Helmholtz operator indefinite; on the
first run its first layout had not ended after 40 Newton steps at about 15 s each. Those processes were stopped (own
pids). For SB3 only the Newton loop is capped at 10 steps; by the frozen SB3 line a solve that does not converge counts
as biting, as does one that converges and misses the agreement line. No other run is affected.

**D3 (clerical).** Section 2 of the frozen page has a garbled parenthesis in the information-only tight line
("1/3 of Widmark's 6.0 and of Bienayme's lower 2.9 sigma... rounded"); the numbers used are the ones printed there:
2.0 km^2/s^2 and 0.9 Msun/pc^2. Information only.
