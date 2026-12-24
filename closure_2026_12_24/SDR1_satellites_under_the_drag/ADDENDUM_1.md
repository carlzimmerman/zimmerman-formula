# SDR1 addendum 1: a fault in the satellite program. The word stays, with more doubt; the finding on the host's push stays

2026-12-24, after the result was public. [`RESULT.md`](RESULT.md) is not changed but for a pointer. **Information only; adopts nothing; moves no gate word.** Footings canonical / alt, never pooled.

**The fault.** `sdr1_sim.c` pulls the charge about the middle of the stars and the stars about the middle of the charge. The two do not add up to zero, so a satellite with many stars for its charge pushes itself along. Found by another lane ([OBY1](../OBY1_each_halo_is_one_body/DEPARTURES.md), D1); [HOP1](../HOP1_each_halo_its_own_push/DEPARTURES.md), D7, mends it in its own copy. The page's control (known answer 5) was run on four satellites only and did not see it.

**The control that was missing** ([`sdr1_empty.out`](sdr1_empty.out)): every satellite of the vote with nothing around it, same body, same time. On each footing 22 of 26 hold still: size within 5 per cent, middle at rest within 0.3 km/s. **Four do not: Fornax, Leo I, Leo II, Sculptor** (run off at 5 to 34 km/s). Leo I breaks alone on both footings, Fornax on canonical. Those four carry no word here any more.

**Counted again without the four** ([`sdr1_recount.out`](sdr1_recount.out)):

| | first count | without the four | word |
|---|---|---|---|
| vote, canonical | 4 of 26 | **3 of 22** (Hercules, Ursa Major I, Willman 1) | **STRAIN**, as before |
| vote, alt | 5 of 26 | **4 of 22** (Bootes I, Carina II, Hercules, Willman 1) | **STRAIN**, as before |
| the host's push, measured weight | 21 of 21 / 20 of 20 | **20 of 20 / 19 of 19** | beside the vote, as before |
| the host's push, theory's own weight | 20 / 19 | 19 / 18 | the same |

- **The word is more fragile than first said.** Without the four, more rows fall to 1 or 0 broken, where early arrivals would decide between ALLOW and STRAIN, and those were not run for them: Galaxy of 5e10 (1 / 1), K 333 (1 / 1), stars that started at half their size (0 / 0), and the finer run on canonical (1 of 21). A Galaxy of 8e10 (8 / 8) and the theory's own weight (18 / 18) still read BREAK.
- **The host's push does not hang on the fault.** The satellites that stand still alone lose half the charge within their half-light radius in 0.2 Gyr at most once the push is on. That the push on a small body is its charge times the host's push was shown without this program.
- Leaving four satellites out after the fact is a choice made with the numbers in view. The rule for it, "does not hold still with nothing around it", does not look at the host.

Not done: the vote with a mended program. HOP1's mended copy is there for it.

Termination line: SDR1, addendum 1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
