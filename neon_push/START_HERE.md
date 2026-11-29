# Start here: finish the puzzle

A working folder for an outside model with no prior context. Made on 2026-11-29 from the research repository at commit
`2d8652e04d`. Everything needed to start is in this folder, once `sources/` is present (in a clone of the repository,
run `bash neon_push/make_sources.sh` first; see `SOURCES.md`).

## The puzzle in six lines

1. Galaxies follow one acceleration law, g^2 / (a0 + g) = g_Newton, with a0 tied to the dark energy:
   a0 = (1/2) c sqrt(G rho_DE). The one half is fitted.
2. An action exists (one clock field with a conserved charge, plus a polarization) that gives this law where the
   clock stands still around baryons, and gives cold pressureless dust where the clock falls with the cosmic flow. The
   record calls the cold component cold dark energy. It is a field, never a particle.
3. The halo of a galaxy is that conserved charge, counted once: 59.5 baryon masses per galaxy, 5.41 per baryon in the
   universe (fitted to the CMB).
4. **Nothing in the action turns the falling state into the standing one.** That missing piece is rule 6, "the
   joint". On 2026-11-29 it was adopted as a postulate: the law holds, unscaled, inside the third caustic of the
   clock's infall in systems slower than a speed v*(z).
5. A fortnight of work tried to derive it and ended in a no-go: within Newtonian order and spherical symmetry, the law
   cannot be the counted-once halo of a conserved cold field, and every door that no-go left open was then run and
   shut. The record's word: the joint is NOT CONSTRUCTIBLE in this action family, in the sense that every member
   written down failed. It is not a theorem about every term that could be written.
6. **Your task: derive the joint, or prove it cannot be derived, or compute one of the things nobody has computed.**
   `03_THE_OPEN_PUZZLE.md` says exactly what each of those means and what an answer is graded on.

## Read in this order

| file | what it is |
|---|---|
| `01_THEORY.md` | The theory from scratch: the law, the action and its field equations, the six rules, every number and its status, the record's vocabulary |
| `02_RULED_OUT.md` | **Everything already tried and closed.** Read it before proposing anything. Two companion pages hold the long tables, one row per lane with file and line: `02a_RULED_OUT_JOINT_LANES_11_19_TO_11_23.md` and `02b_RULED_OUT_BEFORE_11_19.md` |
| `03_THE_OPEN_PUZZLE.md` | The joint: what the action does today, the walls, the rows an answer must keep, the requirement sheet, the no-go's hypotheses, the nearest miss, what nobody has computed, the gates, and what counts as finishing |
| `04_OTHER_OPEN_PROBLEMS.md` | The other unsolved parts (kappa, the share 5.41, clusters, dwarfs, large-radius lensing, the Milky Way, predictions) with what was tried on each, and the scorecard |
| `SOURCES.md` | What is copied under `sources/` and how to resolve a path |
| `work/README.md` | Where your work goes and the method the record expects |

## Ground rules

- **No dark-matter particle** and no second cold carrier. The cold component is the clock's own charge.
- **No LCDM-processed numbers used as raw data.** Use measurements, or numbers re-derived in the framework.
- **Two footings, always both, never pooled:** canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2.
- **Prefer fewer constants.** kappa = 1/2 and the share 5.41 are fitted, and the integer 3 of rule 6 was chosen by
  looking. An answer that derives one of them is wanted. An answer that adds a constant must say so first.
- **Check a failure as hard as a success.** Freeze the criteria before the numbers; include a known answer and a
  wrong twin; mark anything decided afterwards POST HOC.
- **Do not reuse a closed door** without naming the hypothesis of its closure that you drop.
- **Say it straight.** The record does not claim the data favour the framework. Its own scorecard says no registered
  prediction has come true. A clear "this cannot work, because ..." is as useful as a proposal.

## What is not part of the puzzle

- Gaia DR4 is due on 2026-12-02. The record's predictions for it are sealed and scored as frozen. Do not re-tune them.
- Anything outside this folder.

kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not theory closed.
