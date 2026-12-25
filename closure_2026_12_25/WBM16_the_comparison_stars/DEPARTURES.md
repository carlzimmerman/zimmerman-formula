# WBM16: how the programs fill in what the rules leave open, and what went wrong on the way

2026-12-25, written before any comparison star was read. Information only; adopts nothing; no gate word moves.

## The lock

`wbm16_lib.need_open()` lets no program open a position of a field star, control or late pair before the fetch says DONE **and** its record holds every star asked for. The only way around it is a dry run on a folder of lists that may name stars of WBM15 alone; it checks that.

**Eleven field stars and five controls were already in WBM15's visit tables** (its reader took every file on disk, the first twenty field stars among them; the five controls are stars of our pairs). WBM15 fitted them but never counted, printed or looked at them. No test here uses them.

## Choices, all made before the reading

1. **Halves:** the rules' six steps of D. Whole stars need 20 visits, each half 15; if one half has fewer, the star drops out of part 1, as in WBM15.
2. **k** is the summed z of planted cases over (cases with the hidden star less cases of the same stars and the same noise without it). So chance cases among the planted ones do not lower it. A step with fewer than 5 planted cases takes the k of the higher steps together.
3. **The noise under the planted bends is lifted to the loudness of the real halves.** Turned left-overs are about a fifth too quiet, because the nine numbers took part of the noise out. Without the lift k came out too low and c with it: about 30 of 65 cases on rough noise. Found on made-up stars, corrected there.
4. **The two recipes go through the same sum as the stars** (1 - z / k for each case), not just a count. MATCHED adds a bend that both halves share, and such a bend cannot be told from a real one in the stars either. The plain numbers of cases are printed beside.
5. **The share on no list and c need each other** (the share thins the planted stars, c gives the chance taken off the share). They are worked out in turn, eight rounds.
6. **Link between bend and RUWE:** WBM15's second program took the middle of (RUWE^2 less the usual) / misfit over all stars above 13.8. On made-up stars that comes out 1 to 15 per cent low. Here: stars above 30, the likelihood of each star's RUWE with our cut at 1.4 in it, the noise's own share of the misfit taken off and its blur put in. Four known answers of five numbers each: 18 of 20 come back within 2 errors, the worst is 3.2 errors (9 per cent) low.
7. **G4 and the link** read the field with the finder of WBM15's second program, the same that reads the skies. All other parts use the first program's finder.
8. **Teachers:** orbits seen in positions of any length are one kind. The two halves of brightness split at G 15.1. If a kind has no teacher in one half, both halves share one number.
9. **H** is quoted for the record's mix; the three others give its error. **U** takes the largest r of the five spans, read from the new skies.
10. **Row "four twins":** the slow pairs' share is multiplied by (twins' share / share of all slow pairs) of WBM15's kept pairs.
11. **Which files to read** comes from the fetch's own record. It never asks twice for a star, so the five controls above lie in old files. My first reader would have missed them.
12. The recipes and planted stars use a quicker way to find each star's extra error; it gives the same D within 0.0003 of (D + 1) on all 14,211 stars of WBM15. The real stars are read the slow way.

## Tests

| what | file | result |
|---|---|---|
| finder, many stars at once, against WBM15's | `wbm16_lib.out` | same D, bend and smallest D to 0.0003 |
| reader against both of WBM15's tables, 296 stars | `wbm16_split_test.out` | no difference |
| skies against WBM15's stored ones with its old link (record's mix, sky 0; HI, sky 8) | no file kept | no difference in any number |
| link, four known answers | `wbm16_link_test.out` | see point 6 |
| chance, known answers (G5), 18 made-up skies on WBM15's visits | `wbm16_lean.out`, two of them in full in `wbm16_known.out` | all within 1 error. White noise (chance 0.0010 a star, 11 half-stars): c is 4.2 +- 1.7 too high on average. Rough noise (0.0035 to 0.005, 63 half-stars): 3.2 +- 2.0 too low. The quoted error is 10 to 13. Six more on the 9,000 stars of the dry run: worst 1.5 errors |
| q and H, known answers, 40 made-up skies | `wbm16_many.out` | field like the pairs: q off by +0.01 +- 0.02, H by -0.02 +- 0.03. Field with fewer hidden stars (true q 1.57): +0.05 +- 0.03, +0.01 +- 0.02. 150 fast pairs that hide nothing (true H about 0.65): +0.02 +- 0.02, +0.01 +- 0.02. Errors of one reading: q 0.07 to 0.14, H 0.09 to 0.13 |
| part 1 on WBM15's own stars (read before; shown, no vote; lists' shares assumed) | `wbm16_half_wbm15.out` | c = 48.8 +- 10.0 half-stars; TURNS 63.3, MATCHED 44.6: CANNOT TELL |
| the whole reading on WBM15's stars as if they were the field | `wbm16_dry.out` | every step runs; its numbers mean nothing, since those stars were cleaned with Gaia's lists and the lists were made up |

**What the tests say about the reading to come:** part 1 will most likely end as CANNOT TELL. The two recipes lie 1.5 to 2 errors apart on 14,205 stars, and the field has 19,642 on no list. The number c, with its error, is what the reading is for.

**To run it:** `bash wbm16_run.sh`, once, after the fetch says DONE. It stops by itself at a failed G1 or G2. A failed G3, G4 or G5 is printed; the word it takes away has to be struck by hand.

**The start is left to a waiter** (`wbm16_wait.sh`, started 2026-12-25 on Carl's word to run the reading at DONE). It reads the fetch's one-word state every five minutes. At DONE it asks the lock, checks 28 files (rules, programs, lists, WBM15's tables) against `wbm16_programs.sha256`, and starts `wbm16_run.sh` once; a folder `READING_STARTED` keeps it from ever starting twice. If the fetch and its watchdog are both gone, or the record is not complete, or a file has changed, it ends and opens nothing. Eight cases tried on stand-in files, all as wanted. A restart of the Mac ends it together with the fetch.
