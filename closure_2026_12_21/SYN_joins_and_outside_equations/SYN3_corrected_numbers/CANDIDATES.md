# SYN3 candidates: who still uses a number that was corrected (committed alone, before the search)

Read so far: the SYN criteria, and commit subjects from 2026-12-10 that contain a correction word. No file has been searched for an old value yet.

## Corrections to look for

| id | old | right (source) | search terms, rounded forms included |
|---|---|---|---|
| C1 | LIP1: data / form B 1.004 / 0.994 | 1.20 / 1.19 +- 0.11 (NWT12R, c065eb29a3) | 1.004, 0.994, "1.00 ", LIP1 near isolated lenses; the 0.140 dex shift as a constant |
| C2 | OCR1: 240.28 km/s | 226 to 227.4 (OCR1C, e00bf5533a) | 240.28, 240.3, 240.2, 240 near Cepheid or V(R0) |
| C3 | growth of lambda 1.4 per cent | 0.56 to 0.71 (NWT26R) | 0.014, 1.4 per cent, 1.3e-3 near lambda |
| C4 | JCF1 p 0.17 / 0.25, LCDM 0.04 / 0.07 | 0.16 / 0.27, 0.09 / 0.14 (7f0c441314) | the p values, chi-squares, TENSION at 0.672 |
| C5 | GDC1 raw eRASS1 gas +0.130 dex high; the G13a pass | NOT DECIDED (3119a0be6b) | 0.130, G13a PASS, gas route constants |
| C6 | XXL posterior masses | low by 0.075 dex (CLD03) | 0.075, XXL mass tables loaded by a script |
| C7 | MWD1 giants: distances beyond 30 deg, density length 3 kpc | GAX1 1/h 0.851; GDL1 about 1.5 kpc | MWD1, 3.0 kpc, giants agree with canonical |
| C8 | NCM1 1.05 kpc | 2.3 to 2.7 kpc | 1.05 kpc |
| C9 | 262 list, 98 list | 259, 87 | 262, 98 near candidates |
| C10 | 455x / 226x no-go | misattributed, withdrawn | 455, 226 near Blanchet or no-go |
| C11 | 5.11 meV floor | 12.2 meV (CUT2) | 5.11, 5.1 meV |
| C12 | kappa 0.505, 0.613, 0.494 as support; SHO8's "at most 15"; Chae 6.9 sigma | never cite | the values near kappa; 6.9 sigma |
| C13 | card 11/4/2, 10/4/3; maximum 14/17, 13/17 | 9/4/4; 12/17 adopted, 11/17 present theory | the counts and "14/17", "14 of 17" |
| C14 | supply need 8.97 / 9.90 | 7.88 / 8.70 (SHO17) | 8.97, 9.90, 9.0, 9.9 |
| C15 | cluster shortcut: 5.41 times HELD baryons as the prediction | times baryons that fell in (ba96ff6f2e) | cluster rows printed as PASS |
| C16 | RM-v in-plane speed taken as the law | 4 to 6 per cent faster at 5 to 12 kpc (SHO36, 68fb39b13d) | RM-v, KAP1 kappa |
| C17 | NWT9's first growth line, NWT6's band pass, NWT4, NWT16, NWT1 | their blind reviews | lanes that cite them before the correction |
| C18 on | whatever else the logs, RESULT, DEPARTURES, REVIEW, *R_blind_review and CARLS_DECISION files show | | added in the output with source |

Every old value is searched to its rounded forms, in *.md, *.py, *.json, *.tex, *.tsv, *.csv at HEAD with git grep.

## What counts as live

Live: README.md, STANDING*.md, the theory specification, the gate card and gate scripts, CARLS_DECISION files that are in force, RESULT.md words not marked withdrawn, constants or files that another lane loads, the newest paper
sources, and deposit folders whose record is the newest version. Not live: frozen criteria, departures, logs, run outputs kept as history, the corrected lane's own account of its error, any text that states the old value AND the right one or a dated correction next to it.

## Labels

INHERITS AND CHANGES: a word moves when the right number is put in. INHERITS, NO CHANGE: recomputed, or the margin shown by arithmetic, and the word stays. INHERITS, NOT RECOMPUTED: with the reason.
A text that only quotes an old value is TEXT ONLY: it needs an edit, no word hangs on it. "A word changes" is counted only for a word that is still printed as in force and moves in a rerun or by the file's own rule.
A recomputation counts only if the unmodified copy first reproduces the stored word.

## Expected, written now

At least one live word changes 0.5. A gate word on the card changes 0.05. Most likely places: scripts that load LIP1's or MWD1's outputs, and SHO30's limit on lambda. Most inheritors expected to be TEXT ONLY.
