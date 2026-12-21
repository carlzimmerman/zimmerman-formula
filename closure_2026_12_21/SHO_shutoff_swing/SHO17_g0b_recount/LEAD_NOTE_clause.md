# Lead note (2026-12-21): which wording of gate G0b is in force

RESULT.md section 2 grades against the wordings of older lanes (QW4, QW5, QW11). The adopted text is different:

- PRX1, line 293: "G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's own clock flow (the sheet's
  'single thing'); then Carl decides the word. No data row."
- Carl's decision of 2026-12-10: 5.41 is a free initial condition, and G0b is recorded as NO-GO (PROVEN) in the conserved-charge class, with
  "on the letter, FAILS / FAILS" printed beside.

So the package wording "5.41/(C_law/M_b) >= 1" is a lane's line, not a gate clause, and must not be quoted as one. What this lane adds does not depend on it:
1. the need at log M_b 10.75, z 0.3 is 7.88 (canonical) and 8.70 (alt), not 8.97 and 9.90, because the older script interpolated in a straight line between
   z = 0 and z = 2.2 (`qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/g0bf_cosmo.py`, lines 157 to 172; read by the lead);
2. the action's own clock equation delivers 1.5 to 11 per cent of the need, in line with the 1 to 7 per cent of the 2026-12-10 decision;
3. what arrives depends on initial data.
No gate word moves.
