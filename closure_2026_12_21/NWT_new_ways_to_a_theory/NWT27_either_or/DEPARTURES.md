# NWT27 DEPARTURES

- **D1. Told of NWT14 mid-lane.** After CANDIDATES.md (2af96c56e0), the lead passed on NWT14's result (`../NWT14_inverse_profile`, 7fecefcb40 / 2aa472e006, **unreviewed**, being rerun):
  for a baryon-only law with at most 5.41 M_b inside turnaround, no smooth cold profile reaches G11a's 73.68 on canonical (floors 84.0 / 78.6 / 77.2 at 0.30 / 0.15 / 0.05 dex); on
  alt one reaches 73.54; that reading wants the full share in galaxies at 50 to 310 kpc; its best profiles miss raw D7 (68.71).
  - *Already computed and seen by me then:* `nwt27_hot.py` in full (G10a, X-COP, groups, the jump, ellipticals), including the groups' miss at +0.132 dex.
  - *Running, numbers not seen:* `nwt27_g11a.py` (all arms) and `nwt27_g13a.py` (three arms). Both scripts were written before the message; raw D7 was already stored by the first.
  - *Changed because of it:* only the layout of RESULT.md's main table (raw D7 stands beside G11a). Grid, bars, readings and words are untouched.
- **D2. G11a run restarted.** The first run gave the v_c = 0 control the same label as grid point v_c = 250, so it would have overwritten it. It was stopped about half way (after its `none` and part of its
  `core30` arms had been read) and rerun with the label fixed. No arm changed.
- **D3. Step 2a solver.** CANDIDATES.md said shooting. A steep V makes shooting unstable (tiny errors grow exponentially), so the static equation is solved as a boundary-value problem by Newton's method on a log
  grid from 3 kpc to 30 Mpc. NWT26's shooting value is the control.
- **D4. MUTATE cannot change the graded word.** The word is NO SPEC already, and with the sides of v_c swapped it stays NO SPEC. What the swap does change is reading H's word (PARTLY to NO SPEC, both
  footings) and every row (G10a 0.116, G11a 965.7). It exits 1. So the frozen "must change the word" is **met only on the information reading**.
- **D5. G13a arms not run one by one.** The graded key uses the 109 heaviest clusters, all above 700 km/s, so v_c and the cold below it cannot reach it. Checked with arms at 353 / 372 and 500 km/s
  (change 0.0000); the other grid points take the v_c = 0 value. The swapped arm was run without cold only.
- **D6. Uncapped control.** "v_c = 0 with the law on" (DCS1) was not rerun in G11a; NWT7's stored run of it is quoted. The G13a one was rerun (-1.0923, reproduced).
- **D7. Added after the word was known, information only:** the scan of the cold share in `nwt27.py` (its G13a column is a straight line between two runs), and the static solutions of step 2a.
- **D8. Step 2a runs.** The first run of the solver failed its own control (0.984 against 0.900, not converged) and its output was discarded; the solver was rewritten as an energy minimisation and now gives
  0.8999. Each eta_* is scanned on the heaviest galaxy and the cluster, in steps of 0.5 then 0.25 dex; all six sources are solved at the best value.
- **D9. Not done:** the optional finer scan of v_c (no pair is near a line that v_c moves), the Bullet row, X-COP at R2500 itself (its 0.3 and 0.5 R500 points stand on either side), step 2b.
- **D10. Told of NWT28 mid-lane** (8f2a31ce6f, unreviewed; its own word BETWEEN / BUDGET TOO LARGE): if cold gathers as it does in the standard count, the lump around a galaxy is about 29 to 36 M_b, not 6.41, and
  most of it must be missing. By then the grid, the word, MUTATE, Lean and most of step 2a were done; step 2b had not been run, because the word is NO SPEC. Added on request, post hoc, **no word**:
  `nwt27_kick.py`, one kick on the counted lump and on 6.41 M_b. The word uses 5.41 M_b as frozen.
- **D11. Shared scratch folder.** Another lane also used a scratch log called g11a.log. No number here comes from a console log: `nwt27.py` reads this folder's own JSON files, written by this lane's scripts, and the
  G11a run's eight stored controls agree to 1e-9.
