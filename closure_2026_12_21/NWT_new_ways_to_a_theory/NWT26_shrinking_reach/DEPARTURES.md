# NWT26 DEPARTURES (after CANDIDATES.md, f077c2ba95)

- **D1, wave check redone at 50 digits.** The first scan used the reviewer's double-precision matrices. With E^(n-2) up to 1e30 they returned
  nonsense (growth up to 1e15). The constraints are now eliminated by hand and the roots taken at 50 digits, with a direct sign check of the kinetic
  form; 30 cases per pair. Every pair above its background bound now gives at most 0.998 of clumping. No word depended on it.
- **D2, section 3b added after the scan was seen.** It asks how sharp the word is: powers between the frozen ones, and lambda's own growth
  recomputed. **It finds that the stored 1.4 per cent comes from a run that has matter only and lets clumping start at a = 1.6e-8.** The frozen
  file orders that number ("as in NWT9R"), so the word uses it. The result says what changes without it.
- **D3, a guess corrected.** The script's expected word was set to growth before the scan; the scan gave discs.
- **D4.** A bug before any result: the source was read beyond the end of the solution. Clipped to zero there.
- Reaches for 1e10 and 1e12 Msun, start at a = 1/3000, web field changes and lambda 1.3e-3 were run on n = 8 and 10 or on the nearest pair,
  although nothing passed, because the miss is so small.
- n below 12 but not even (6.25 and so on) is information only and outside the frozen grid.
