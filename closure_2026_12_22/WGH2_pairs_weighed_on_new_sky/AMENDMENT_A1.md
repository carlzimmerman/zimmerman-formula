# WGH2, amendment A1: ten times more random points, and what the known answer has to show

2026-12-22, 23:14 EST. Committed with the programs, before any shear of a pair on DECADE was printed. Seen so far: the check of the program on KiDS, the cross shear and the noise on DECADE. Information only; adopts nothing. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.

**What happened.** The known answer (check e) came back 0.848 instead of 0.876, outside the 0.02 I had asked for. Cause found: the random points. WGH1 took 10 to 20 per galaxy; its own two halves give 0.900 and 0.853, so its 0.876 carries a noise of 0.024 from them alone (it is inside WGH1's error). With WGH1's random points this program gives 0.874, with WGH1's sums as well 0.8765. The program is right; my line of 0.02 forgot this noise, and my own 20 points would have carried it too.

**Changes:**
1. **200 random points per member instead of 20,** on both skies.
2. **Check (e)** is judged with WGH1's own random points (line 0.02 as before). The KiDS weight with 200 points is printed beside it.
3. **One more row that may turn a word:** the KiDS weight with 200 random points, in place of 0.876, in the join.
4. **Rows for information:** without source bin 2, 3 or 4 (asked for by the session that fetches this sky).
5. **Two slips in the grading program mended:** its counter of failed checks did not count, and a source bin that holds almost no pair (bin 1 of the middle group) gave undefined errors.

6. **How the two skies are joined, written out** (`wgh2_words.py`): the recipe part of each error is taken off before weighting and its weighted mean added back in full. The row "each galaxy its own mass" is joined with KiDS's own row for that model; every other row changes DECADE alone.
7. **Known answers of the word program:** with WGH1's weight alone it gives back KWH1's 3.36 / 4.09, KTP1's 5.54 / 5.73, OFC2's 6.61 / 7.23 and the page's closing words (`wgh2_words_known.out`).

Nothing else changes. The outputs of the checks on DECADE are kept back until the session that fetches this sky has committed its own early reading; they are in the folder now and are committed with the result.

Termination line: WGH2 amendment A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
