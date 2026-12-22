# NWT8 DEPARTURES

- **D1, solver for the rescue, two versions discarded.** The first was too slow and was stopped before it printed a rescue number. The second
  (iteration with numerical derivatives) did not settle: changes of order 1 to 1e4 per step, shares jumping between 0.1 and 70. Its printout
  read "no reach keeps the law". That was wrong and was not kept. The third solves the two coupled equations by Newton's method, settles to 1e-8, returns the
  law at a reach of 3000 Mpc to 1e-4 and the Yukawa form within 0.2 per cent. The change helps the rescue: reaches of 2 and 3 Mpc now pass.
- **D2, two MUTATE runs.** The frozen MUTATE (law off on the web) makes growth pass and changes the printed word, but the first failing step is
  still (iii), through its second clause (G10a). MUTATE2 also keeps the cold component out of galaxies by hand and then reads KEEPS THE LAW,
  so the grader can give the favourable word. Both exit 1.
- **D3, added after the first numbers:** the rescue without a cold component.
- **D4.** Step (ii)'s galaxy share for T2 is not a simulation. The static law is exact, and the script prints the size of every other
  term. The case of a galaxy in an otherwise empty sphere is printed beside; it goes under 0.9 for 1e9 Msun at z = 0.5 and 100 kpc
  (0.66), as for any law fed by the density contrast. No real galaxy sits in such a sphere, so it is not graded.
- **D5.** alpha1 and alpha2 were not derived for T2; NWT3's form is quoted. Information only.

Tried: 4 members (T0 to T3); 7 reaches x 2 ways of following time x 2 footings; 6 starting contrasts without a cold component.
