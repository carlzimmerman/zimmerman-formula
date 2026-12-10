# SOC1 departures from FROZEN_CRITERIA.md (local e65c94d597, origin c66cc99e30)

**D1 (K0's G10a reference number; found after the first run, before any word was read as final).** Section 4 froze
K0's G10a reference as "rms 0.0563 / 0.0558 within 5e-4". That is the record's exact-field row (PD1 P2: form B's AQUAL
correction T added). The grader the criteria name (KLP2's g10a() logic on QX8's loader) is the **algebraic** mode,
whose form-B value on record is 0.054087 / 0.053718 (KLP2 FROZEN_CRITERIA line 98, RESULT line 69: QX8 KA1). soc1.py
returns 0.054087 / 0.053718 at f_g = 1, so the copy is faithful; the frozen reference number was the wrong one of the
record's two. Repair (soc1_post.py): K0 is read against the algebraic value (match to 1e-6), and the exact-field
reading is added beside it with form B's T at every f_g (f_g = 1: 0.05605 / 0.05583 against the record's 0.0563 /
0.0558, within 5e-4). For f_g < 1 the T of form B is an approximation (T exists on record for form B's kernel only).
The G10a word is PASSES at every grid f_g in both modes, so D1 changes no word.

**D2 (HI-enclosed root).** Section 5's exponential HI disc has two scale lengths with Sigma(R_HI) = 1 Msun pc^-2. The
code takes the larger (h >= R_HI / 2: the more extended disc, more gas outside R), the choice generous to the
"gas overcounted" alternative. Written into soc1.py before its first run.

No other departure. Post hoc diagnostics in soc1_post.py (fixed U = 0.50, HUD M* sweep, f_g = 0 with enclosed HI)
were added after the main grid was seen; they set no word.
