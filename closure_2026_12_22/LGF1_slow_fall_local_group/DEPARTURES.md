# LGF1 departures

Criteria: `FROZEN_CRITERIA.md` (eef0418bd6), committed alone before any script. No line of it was moved, although the word "always soft" misses the line by 0.02.

- **D1. A muddled bracket in section 5** ("one third of it above 1e11 ...") has no clear meaning. Used: 0.1 dex on all ordinary mass, nothing more.
- **D2. Cases without an orbit.** With light halos and the measured sideways speed no orbit has its first closest approach at time 0. The first solver returned 0 km/s there, because the age jumps when the pair stands at closest approach. Found by check (c); such a jump is no longer taken for an answer and the case prints "nan". The graded number (lambda) always exists and was not touched. Check (c) and (e) now use heavier halos and a small sideways speed, where an orbit exists.
- **D3. The sabotage** (push turned round) cannot change a word that is already the mildest one. Blind by the letter; the number is given in RESULT.md.
- **D4. The search over halo mass** takes nine steps and nine finer ones, so the best value of s is good to about 4 per cent. For the always-soft clock the best s is the end of the range, which is exact.
- **D5. A row added after the fact**, following the blind reader's attack on halos too heavy to be held (`lgf1_posthoc.py`). It votes in nothing. It lowers the always-soft figure from 4.98 to 4.18 (canonical) and 4.31 (alt).
- **D6. Orbits with a second closest approach** are not searched for: the criteria ask for the first one at time 0. The blind reader found one (set B, mu_K 0, soft since redshift 0.5, +4.77 km/s). It touches the reported speeds, not lambda or the words.
