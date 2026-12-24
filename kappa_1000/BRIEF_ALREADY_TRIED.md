# Has it been tried? Brief for the readers who compare with the record

The new list must be 1,000 routes **on top of** every earlier attempt. You answer one question for each new row: is it already on the record?

Read `BRIEF_FOR_WRITERS.md` for the notation, then `RECORD_SHORT.txt` and `RECORD_EXTRA.txt` completely and with care (about 1,040 earlier attempts, one line each; many are terse: think what each stands for). Then your part, `tried/partN.txt`: each new row with title, premise and start of the chain, and below it the three record rows nearest by wording (a help only; most repeats are worded differently).

For each row one word:
- **SAME**: a record row has the same premise and ties a0 to the vacuum energy in the same way, so that somebody who did the record row would say "we did that". Another shape, dimension, number or name for the same thing is still SAME. Name the record row.
- **NEAR**: the record holds the same premise used otherwise, or the same tie from another premise. Name the row.
- **NEW**: neither.

Be strict in both directions: the same field of physics, or one shared word (horizon, percolation, four-form), is not SAME; a new wrapping for an old idea is not NEW. If you are unsure between SAME and NEAR, open the earlier lane or register row (`../campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv` has the path of each K row) for the few cases where it matters.

Write `tried/partN.json`: {"FIELD-NNN": ["SAME" or "NEAR" or "NEW", "K123" or ""], ...}, every row of your part once. Change nothing else, commit nothing, no web calls, scripts in your own scratch subfolder.
