# LDR3 departures

- **D1, before any real speed.** A first design with separate sizes had little power and was replaced by the one-line fit (`ldr3_first_design.py`, `ldr3_judge_first.py`).
- **D2.** The criteria give C's pairs as 809; the count file has 876, which includes its lightest bin, not used in the fit.
- **D3.** The second look (B, C and D) was added after the first word was read. Its rule was written before the new companions were read (A1).
- **D4, after the second look was read.** `ldr3_attack.py`, `ldr3_count.py`, `ldr3_fair.py` and `ldr3_level.py` are post hoc for B, C and D. The first run of `ldr3_count.py` forgot to divide by the ten placings of each simulated host and gave nonsense; it was stopped and corrected. No number of it is used.
- **D5.** `ldr3_attack.py number` compares different mass cuts in the light bins and in D; only `ldr3_count.py` is fair there.
- **D6.** The halo relations were gathered by a helper that saw no real result. The final rule (A2, A3) was then made stricter against the law, never easier.
- **D7.** The forecast in the criteria (wrong word in 0.3 per cent or less) holds only if real halos are UniverseMachine's. With the flattest relations it is 2 to 10 per cent.
- **D8.** The row at 0.7 dex uses simulated samples made anew by the real rule for unmeasured neighbours. LDR2's own rows at 0.7 and 1.0 dex had used a stricter one (LDR2, D9).
- **D9, programs of the final look, written before sample E was on disk.** `ldr3_rest.py` (sample E, and all samples again with the drift row), `ldr3_real3.py` (fits), `ldr3_final.py` (the rule of A2 to A4). On B, C and D the judge gives A3's numbers back. While testing it a slip in `ldr3_fair.py` was mended: with halos at 0.1 dex alone it took the slope shift of 0 dex. No number printed before used that case.
- **D10, fetch and builder, before sample E was whole.** The computer restarted during the fetch; `ldr3_fetch.py` took it up again from the slices on disk (62 of 180) and checks rows and sums at the end. The builder was tried on the first 27 slices (counts only): A, B, D and both moved copies of D come out as on disk; its check now compares pairs in any order, since only their order had differed. No speed of sample E was read.
