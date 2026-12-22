# SHO39 part 2: brief for the equation lanes (2026-12-21)

Read first: `../ADDENDUM_A12.md` (rules, families, words). This page adds what is known since, the tools and the working rules.

## 1. Goal
Find a field equation, from an action, whose prediction for discs fits set A better than both the round relation and the adopted action's own disc field (AQUAL with mu = x/(1+x)); or show that a whole class cannot do it.
Both outcomes count. Information only: no gate word moves, kappa = 1/2 stays FITTED, nothing is adopted.

Notation. g_N: Newton's pull of gas and stars in the plane. Round relation: g = nu(g_N/a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y). T = ln(g_action / g_round). "Size" A: A = 0 round relation, A = 1 the action's true disc field. a0 1e-10 m/s^2 units; footings 0.93603 and 1.1312 are never pooled.

## 2. What the data ask for (set A, thick gas layer and random gas motion in the prediction, ripple factor free)
| sample | galaxies | size of T on top of the round relation | round over action in -2 ln L |
|---|---|---|---|
| clean: beyond 2 disc lengths, and inside for discs up to 65 degrees | 56 | -0.21 +- 0.29 | 61 |
| clean inside | 34 | +0.25 +- 0.45 | 7 |
| beyond 2 disc lengths | 54 | -0.91 +- 0.26 | 51 |

So: discs look like the round relation, not like the action's field; beyond two lengths they lean to the other side of it (speeds fall 3 to 4 per cent between 2 and 5 lengths relative to the round relation; the action's rise about 3).
The older statement that discs act like the action's field inside two lengths comes from discs seen above 65 degrees only (+1.6 +- 0.3 there, against +0.1 +- 0.45 below), which is how dust and line-of-sight blending look. Do not chase it.
Size of the action's effect in ln V for an exponential disc at GM/(Rd^2 a0) = 0.3: -0.148, -0.085, -0.052, -0.032, -0.009, +0.007 at 0.5, 1, 1.5, 2, 3, 5 disc lengths.

## 3. Two walls already found (use them, look for the holes, do not rediscover them)
- **Kuzmin disc.** Above a Kuzmin disc Newton's potential is that of a point mass at depth b below the plane. So every theory that is local in potentials and their derivatives, with the same round law, has the same field there: g_R = nu(|g_N|/a0) g_N,R with |g_N| the FULL
  Newtonian pull. That is always below the round relation: -1/8 ln(1 + b^2/R^2) in ln V at low acceleration. Holes: terms living only inside the matter layer, laws with a length, non-local laws, a real extra component, inertia-type laws, discs that are not Kuzmin.
- **Virial theorem** (Milgrom, arXiv:1311.2579): in every scale-invariant modified gravity the mass-weighted V^2 at low acceleration is (2/3) sqrt(G M a0); the round relation gives 0.7154 for an exponential disc. a0 is free in the fits, so what matters is shape: a deficit spread evenly to 5 lengths would do.
- Members of the family from quasi-linear to AQUAL to Newton plus scalar agree within 0.003 in ln V beyond one disc length (`s39_ideal.py`).
- Tried as shapes already, none removes the -0.9 beyond two lengths: a sharper law, the RAR papers' law, external fields of 0.01 and 0.03 a0, extra gas mass, gas beyond the last point, thickness as in SPARC's stars.

## 4. What counts as an equation
(1) follows from an action, static and weak-field; (2) mu = x/(1+x) outside a point mass; (3) at most one new constant, the same for all galaxies, never a galaxy's own disc length; (4) well posed: no ghost, no gradient instability, a unique solution.
Say also what light feels (lensing of isolated galaxies follows the round law from 30 kpc to about 1 Mpc), what the Solar System feels, and what the vertical pull of a disc becomes, at least to order of magnitude.

## 5. Tools (run from this folder)
- `s39_try.py`: `import s39_try as Y`. `tab=Y.tables("NAME", eq, procs=2)` solves `eq(grid, M, a0) -> potential on the grid` (or `dict(pull=array at the galaxy's radii)`) in SHO23's mass model of every set-A galaxy on 25 nodes (mass-to-light x a0) and stores it in `cache/`.
  `Y.score("NAME", tab, "FAMILY", constants="...", log="LANE", procs=2)` refits a0, the ripple factor and four nuisances per galaxy for the round relation, the action and the candidate, prints four samples and appends rows to `parts/trials_LANE.tsv`. A table function may also be written by hand:
  `s39_vars.tabf(lambda x,i,j: ...)` returns ln(g/g_round) at the radii `x["R"]`; `s39_vars.yb(x,i,j)` gives (g_N/a0, g_N, a0). Extra options: `gam=0.` (mass-to-light gradient, default .03 dex per disc length), `blur=False`.
- Solver: `../SHO23_disc_field_kappa/sho23_solver.py` (`Grid`, `mass`, `newton`, `grads`, `op(mr,mt)` = finite-volume div(mu grad), `aqual`, `qumond`, `gplane`). `Y.model(name)` returns the mass model. `s39_ideal.py`: ideal exponential and Kuzmin-like discs and the family solver.
- Test on ideal discs first (a second each), then set A.
- How to read `score`: "better than round" and "than the action's field" must both be at least +9 to matter; "leftover T" should be within 2 errors of 0 inside and beyond; "size if free" near 1.

## 6. Working rules
1. **Set A only.** Never read, fit or plot speeds of set B or X galaxies (`SPLIT.tsv`). Set B is opened once, at the end, by the lead.
2. **Log every equation you score**, misses included, with its constant and where the constant comes from. Do not tune a constant on more than five values; say how many you tried.
3. One new constant at most, never per galaxy. State what fixes it. If only the data fix it, write FITTED.
4. A gain must survive: without the three galaxies that gain most (`score(...)["clean"]["each"]`), with `gam=0.`, and in both zones.
5. Write only inside your own sub-folder of this lane, plus `cache/` and `parts/trials_LANE.tsv`. Do not edit shared files; if one is wrong, say so in your note. No git commits, no pushes, no deposits.
6. The machine is shared and busy: one process at a time (`procs=1`; a second only for jobs under 30 seconds), one thread each; scripts should finish in about a minute, split longer ones. Never use `pkill`. Delete nothing you did not create.
7. No home paths, personal names or addresses in files. Say cold dark energy, never cold dark matter or a particle. Plain short sentences.
8. Facts from the literature: open the paper and give its arXiv number; do not cite from memory.

## 7. Deliverable
`NOTE.md` in your folder, at most 80 lines: the verdict in the first two lines; a table of everything tried with its numbers; the best candidate as an equation with its constant, or the proof that the class cannot do it, with its assumptions listed; what the class predicts for light, the Solar System and the vertical pull; what would change the verdict.
Keep the scripts that made each number in your folder with a one-line command to rerun them. Final message to the lead: at most 15 lines, verdict first. A miss told straight is worth more than a hit that breaks on the held-back half.
