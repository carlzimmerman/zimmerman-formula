# GTL5 DEPARTURES (append-only; each committed alone before it is used)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. A certificate checks
the step from the quoted numbers to the word; it does not check the numbers, the physics, the data or the code.

## D1 (2026-12-05 UTC): the alt counterpart of TABLE.md's HUD number

FROZEN_CRITERIA.md section 4 names the alt counterpart of TABLE.md's "-0.65" as "-0.686 (hiw1.out) / -0.68 (CDT1
RESULT)". The second is wrong: CDT1 RESULT.md's "-0.68 (alt)" (line 16) is the median of the 101 HUDs with matched
SPARC rows (cdt1.out:61, -0.676), a different number. The counterpart of the canonical 105-HUD central median -0.647 is
-0.686, printed in hiw1.out:11 and cdt1.out:30 ("HUD (105, HIW1 central)"). The certificate `G10c_HUD_table_number`
uses those two lines only. No line, word or rule changes.

## D2 (2026-12-05 UTC, after the run, before any use of its numbers): the record format of item 2

RGK1's committed `rgk1_one1.out` was not written by `rgk1_one1.py` but by RGK1's `rgk1_one1_frozen_record.py`, which
prints the frozen run's checkpoint in a fixed format and applies the frozen label rule (NO VERDICT where KA-N failed,
NOT COMPLETED where the run did not reach). The resumed `rgk1_one1.py` writes its own longer format into F. So check (i)
of section 3 (canonical lines equal, character for character) is made this way: a byte-identical copy of
`rgk1_one1_frozen_record.py` (sha256 checked against the pin) and of the updated checkpoint are placed in `F/work/`
(the record script resolves only its own folder) and run there unchanged
(`cd F/work && python3 -I -B rgk1_one1_frozen_record.py`), writing `F/work/rgk1_one1.out` / `.json`; its canonical
lines are compared with RGK1's committed `rgk1_one1.out`, and the alt facts are read from that file. The long output of
the resumed run (`F/rgk1_one1.out`) is kept and also compared, for the alt KA-O1 / KA-O2 lines. No line, word or rule
changes.
