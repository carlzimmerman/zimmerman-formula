# CAG3 amendments (each logged before the result it affects)

## A1 (2026-11-19, after the HSC key ran, before any KiDS number existed)
`cag3_kids.py` is SHP20's driver with four text substitutions (CAG3's rules file, its config, its log name). The first launch stopped at
import with an IndentationError: one substitution removed the leading whitespace of the next line (`return G5 + x`). The indentation was
restored; no rule, key, config or threshold changed. The frozen files (CANDIDATES_FROZEN.md, cag3_rules.py, cag3_lib.py) are untouched;
cag3_kids.py is not in FROZEN_SHA256.txt (it is a copy of SHP20's driver).

## A2 (2026-11-19, same time as A1; reporting only, changes no word)
Part 2 (X-COP against ESH1's gas fractions, `cag3_xcop.py`) was written after the HSC key ran. It is a read-only diagnostic and grades
no candidate. Its per-cluster correlation between form B / LCDM-cat and the catalogue f_gas is largely built in (form B scales with the
gas mass, LCDM-cat with M500cat), and is reported as such.

## A3 (2026-11-19, read-out bug, found on the first read-out; a correction to the frozen text, not a change of it)
CANDIDATES_FROZEN.md applies the budget check to K3 / K4 / K5 only ("K3 / K4 / K5 must not exceed the patch charge at r_ta").
The first `cag3_read.py` applied it to every candidate and measured against the native X M_b,tot. K1 raises X to 5.41 and so
raises its own patch charge by 5.41 / 5.2715 = 1.026; that is its rule, not an overdraw, and the first read-out turned K1 into
NO VERDICT on that ground. The read-out now applies the check as frozen (K3, K4, K5; K1 and K2 report the ratio only).
K1's frozen word therefore reads on its HSC move (-0.011 dex) and keys. Disclosed: the first read-out's K1 line was seen.
