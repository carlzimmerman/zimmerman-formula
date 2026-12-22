# NWT2 DEPARTURES

- **D1. Inputs CANDIDATES did not state** (set before the graded run, after smoke tests of the code): Hernquist bodies with
  a = 0.695 R_d, R_d 2, 3, 5 kpc; the halo's charge inside 3 kpc held fixed to the galaxy (it biases the 10 kpc number toward
  keeping, by at most the 0.11 to 0.20 the no-hold runs end on); wind box 300 kpc, drawn without the clock's mean density
  counted twice; multipoles to l = 4; b averaged over the last 2 Gyr.
- **D2. KA3's radius.** CANDIDATES asked for 5 % "at r >> R_A"; my first script graded it from 20 R_A, where it read 12 % and
  failed. The error falls as R_A / r, as a second-order term must, so it is now graded at 60 and 200 R_A with the 20 R_A value
  printed. Made after seeing the number. It touches no word.
- **D3. A bug, fixed after the first full run.** Wind-start runs at whole-number speeds held integers in the velocity array and
  returned "nan". Only model HW was affected, and no word: its graded speeds were not whole numbers. All runs were repeated.
- **D4. The own-halo number.** One draft of the word rule also asked the halo's own elements to stay at 0.9. It was removed
  before the first graded output because the frozen definition of b counts all the charge inside r, and because at w = 0 own
  elements trade places with infalling ones while the total stays put. Smoke numbers had been seen. The own-halo column is printed.
- **D5. Model D-form fails its own convergence check** (three choices of the multipole cut differ by up to several times). As frozen, the
  word with rule 6 needs both models, so it is reported as NOT EARNED instead of using H alone.
- **D6. D-form details.** Uncollapsed baryons weigh with the clock outside half the turnaround radius, collapsed ones sit at the
  centre; the outside drive falls to zero toward the galaxy inside the turnaround radius; patch cut at 0.1 and 5 R_L.
- **D7. MUTATE skips D-form**, which cannot enter its word.
- **D8. Not run:** groups and infalling galaxies (S-SAT, S-INF) get speeds and existing results only; XF1 already solved them.
