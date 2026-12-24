# WBM8 departures from FROZEN_CRITERIA.md

1. **Before any real direction or speed was read.** The first run of the checks (`wbm8_checks_first.out`, 12 lists) failed two lines: corner 2 came back at 1.451 for 1.4 (3.3 errors of the mean), and planted
   pairs with the law on alt gave a share of 0.881 +- 0.040 with mean distance -0.78. The tables of made-up directions were made larger (48 in place of 16 draws per pair) and joined by a
   smooth curve in place of straight lines. All of C2 and C3 was run again with new seeds and 24 lists. C3 then passes on all four. C2 still fails its line, by little: 1.372 for 1.4, 2.2 errors of the mean, 0.4 errors of one list.
   Both runs are kept. No further repair was tried.
2. WBM2's voting row "masses from a second relation" was left out of my criteria and was not run: the rules do not say which relation.
3. The candidate lists still held pairs that fail the dust cut; they were taken out by repeating the cut.
4. Rows named "shown" in `wbm8_gamma.out` that the criteria do not list: one shape 1.35; published shapes with no, 0.373 and slow hidden stars; published shapes "at given separation". They carry no vote.
5. **After the directions and counts were read, before any gamma.** Published shapes are given for orbits with random phase and view; my skies also weight orbits by the size law at the pair's separation, which lowers mean cos 2 psi. A shown row
   (no vote) uses the published shapes translated into this program's meaning. One near bin of separation was left out of the size fit because WBM3's rule says so.
6. The scale of the shifted skies (far pairs beyond 30 kAU) comes from one bin (19 to 26 kAU), the only one wholly inside 15 to 30. The chance share there is 2 to 3 per cent, so this hardly matters.
7. The sampler of slow hidden stars was rewritten to test the period first (same distribution, faster); all other draws of hidden stars changed only in their random numbers.
8. **A fault of my own, found after the directions and counts were read and before any gamma of the repaired pairs.** The sampler accepted orbital phases with probability w / (1 + e), w = 1 - e cos E, in place of w / 2. Eccentric orbits came out too rarely.
   The planted checks could not see it, because planted lists and reference skies shared it. It was found because thermal orbits gave mean cos 2 psi = -0.04 where it must be 0. Items 1 and 5 to 6 were done with the fault in. Repaired; all checks, shapes and sizes were run again
   with the same seeds; old outputs are in `faulty_sampler/`. Two outside checks (C0) were added: thermal orbits give 0, and thermal Newton skies without hidden stars give the values printed in WBJ1's rules.
9. The far thermal Newton skies read 0.02 above the values in WBJ1's rules (check C0, two lines of six fail). No single ingredient explains it (`wbm8_far_skies.out`; the noise of the distances is worth 0.01). Not repaired; its effect on the word is in `wbm8_after.out`.
10. Machine rule from the lead during the work: one process, low priority. Nothing was cut.
