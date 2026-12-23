**LABEL: canonical FAILS AT F2, alt FAILS AT F2.** The push that holds a halo on the law is strongest when all its directions agree, so agreeing costs the most energy; the halo's own push turns the directions apart and the halo loses its hold.

2026-12-22. Rules: `../FROZEN_CRITERIA.md`, `../BRIEF.md`; plan on `../board/LABEL.md` before any number. Not blind: this sign was found by hand first. One author, no second program. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

## 1. The action (slow motion, on the slices of the cold frame)

    L = - |grad Phi|^2/(8 pi G) - rho_b Phi - rho [ chi_t + |grad chi|^2/2 + Phi + n . Y ] + (1/2) rho I |Dn/dt|^2 + H(|grad Y|)/(4 pi G),
    |n| = 1,   H = a0^2 [ x - ln(1+x) ],   x = |grad Y|/a0

| varied | gives |
|---|---|
| Phi | lap Phi = 4 pi G (rho_b + rho): all matter pulls |
| chi, rho | rho is conserved; du/dt = - grad Phi - grad(n . Y), n held fixed in the last term, plus terms with I that vanish while n rests |
| Y | div[ grad Y/(1+x) ] = - 4 pi G rho n |
| n | I Dn/dt twice = - (the part of Y across n) - I (Dn/dt)^2 n |

One halo with one direction: Y = -Xi n, and SYN25's push comes back exactly, so g^2/(a0+g) = g_b at rest. I, the inertia of n (a length squared), is a new free number.

## 2. The first failure

- **Lean (`LABEL.lean`, exit 0, standard axioms):** for every response that does not fall with the gradient (form B's is proved to be one), every restoring energy and any number of components, the push energy with directions all agreeing is at least that of any other set of directions. The altered statement is disproved. Proved on a finite lattice.
- **Numbers (`label_modes.py`, both footings; 1e9, 2e10, 1e11 Msun; halo ending at 50, 100, 200 kpc):** 18 of 18 halos scramble. Every pattern except the turn of the whole halo lowers the energy.

| edge 100 kpc | canonical 1e9 / 2e10 / 1e11 | alt |
|---|---|---|
| push energy to be lost, erg | 5e57 / 1e59 / 4e59 | 7e57 / 1e59 / 5e59 |
| fastest scrambling rate times sqrt(I), km/s | 148 / 306 / 464 | 154 / 318 / 478 |
| least stiffness that stops it, sqrt(K), km/s kpc | 2,240 / 4,680 / 6,930 | 2,350 / 4,910 / 7,270 |

- **By how much:** all of it. The end state has no net push, where F2 allows 5 per cent. An inner disturbance grows e-fold in 0.2 Gyr for I = (100 kpc)^2 in the largest galaxy.
- **A heavy n does not help.** To stay lined up for 10 Gyr sqrt(I) must be above about 1.5 Mpc (3 e-folds). Then nothing in the action turns n in that time either, so it can never have lined up. That is HEQ2's fixed direction.
- **Control:** push turned round (like attracts like): 0 of 18 scramble (exit 1).
- **F1 comes before F2 and is met by its letter** in this form: the rate stays finite at short lengths, the push energy is not below zero, Y sends no waves. But a version in which Y is a light-speed field with form B's response of E^2 - B^2 alone has waves at c sqrt(1 + g/a0), faster than light. It then needs a second function by hand.
- **Ordinary halos** pass: they have nothing to line up.

## 3. The smallest change, and what it meets (rows beside the frozen one; estimates unless a program is named)

| row | what is added | outcome |
|---|---|---|
| **STIFF** | gradient energy (1/2) rho K (grad n)^2, K at least 0.13 to 0.14 (v R)^2 | Holds the halo and leaves the law alone. **By hand:** a new number, set by the largest halo to be held. Fails later, below |
| CONTACT | like directions attract at contact, - (1/2) g rho^2 | Cannot stop slow twists: at each point the directions still agree. It also adds a sound speed squared of - g rho: collapse without bound at short lengths, FAILS AT F1 |
| NO INERTIA | I = 0 | Lined up is then a solution that nothing in the equations disturbs, but two halos can only agree or oppose, never stand at random. Agreeing everywhere is form B's one clock again |
| COLOUR | n precesses, as a non-abelian charge does | No scrambling without friction, but the summed direction of a lone halo is conserved: it cannot line up either |
| FIXED n | N conserved charges | HEQ2's question; not judged here |

**STIFF, F3 (pairs).** `label_pairs.py`: WGH1's score with the push between the halos times s = n1 . n2, clock stiffness 0.

| s = n1 . n2 | speed over speed without push, four rings (canonical) | canonical: main / weakest row | alt |
|---|---|---|---|
| 1, agreeing (form B's one clock) | 0.56 0.61 0.74 0.87 | 7.0 / **6.2 RULED OUT** | 7.2 / **6.6 RULED OUT** |
| 0.5 | 0.81 0.78 0.83 0.88 | 3.7 / 3.4 STRAINED | 3.7 / 3.3 STRAINED |
| 0.25 | 0.90 0.90 0.91 0.92 | 2.4 / 2.2 | 2.4 / 2.3 |
| 0, many components (as ordinary halos) | 1 | 1.6 / 1.3 | 1.6 / 1.3 |
| random, N = 1 / 2 / 3 (spread of s 1.0 / 0.70 / 0.58) | 0.91 to 1.08 | 1.8 / 1.9 / 1.7 main | 1.7 / 1.8 / 1.6 main |
| -1, opposed | 1.28 1.34 1.30 1.24 | 2.6 / 2.1 | 2.7 / 2.2 |

All but the first two are ALLOWED. The control (s = 1) gives WGH1's published 6.22 / 6.59 and 6.57 / 6.92 to 0.01.
- **So the pairs would let this idea through:** with random directions the mean slowing is gone, and the extra scatter moves the width by at most 9 per cent in any ring, too little for this score to see at any N. The score reads widths only, not the shape of the spread. Light was not joined.

- **Random directions do not stay.** The push energy of a pair is lowest when opposed. At the least K the pair turns in 0.38 Gyr x (100 km/s / c_n), where c_n is the speed of waves of n; a halo of 100 kpc lines up in no less than 0.98 Gyr x (100 km/s / c_n). So a pair 200 kpc apart opposes some 2.6 times sooner than its halos line up, whatever c_n is.
- **In contact.** With K some 15 times larger the bridge between two halos 200 kpc apart wins, and they agree. Then the whole slow fall is back.

**STIFF, F5 (early).** This row fails here.
- If n is the same everywhere, all cold charge pushes all other and nothing grows (HEQ2's T3 by hand: growth power p^2 + p/3 = (2/3)(1 - f^2), zero at f = 1).
- If n differs from patch to patch, each patch pushes itself apart. `label_early.py` (N = 3): the density contrast at the patch size reaches 1.0 when the universe has grown by 3. To keep the extra contrast below 0.1 at redshift 3 and k = 5 per Mpc, patches from redshift 3000 on must be smaller than about 19 kpc comoving (96 at k = 1).
- With K as needed, patches of 100 kpc comoving at redshift 3000 carry 0.24 (canonical) / 0.26 (alt) of the rest energy in their gradients, and 19 kpc about 7. To be under 1 per cent they must be larger than about 0.5 Mpc. The two demands miss each other by a factor of about 25 in length (5 at k = 1).
- A term that switches on only in dense places would avoid this. That is a rule by hand, and it is SYN25's own first rule again.

## 4. How each halo would get its direction

Not from the action. Patches small enough to leave the early medium smooth hold at most 1e6 (k = 5) to 1e8 Msun (k = 1). A halo of 3.5e11 Msun then gathers from thousands to hundreds of thousands of them, with a net share of about 0.02 to 0.002, and the push works against lining them up.
**Walls today** weigh nothing that light could see: gradient energy over rest energy is below 1e-6 for K as above over 0.1 Mpc.

## 5. F1 to F7

| | frozen premises | STIFF |
|---|---|---|
| F1 | met by its letter (section 2) | same, with waves of n at c_n below c |
| **F2** | **FAILS** | met for small turns, by a term put in by hand |
| F3 | not reached | pairs met at the least K (random or opposed, at most 2.7), not met if K is large enough to make neighbours agree; light not joined |
| F4 | not reached | with one flow u: CXC2's problem unchanged. With many streams clusters pass; the push between them is at most that of form B |
| F5 | not reached | FAILS, factor 5 to 25 in patch length |
| F6 | not reached | silent where directions are mixed below the scale looked at |
| F7 | by hand | by hand. Any amount of lined-up charge rests on the law, in clusters too, where the law alone is too weak |

**SYN25's second rule does not follow either.** Two streams of one halo with the same n at one place feel the same push, so their difference in speed never shrinks there. The action has no friction and no place for the 1e57 to 6e59 erg a hot halo must lose. Lining up directions is not lining up speeds.

So of the two rules put in by hand, this route derives **neither**.

## 6. Not shown, and the weakest step

- **Weakest step:** the word rests on n having some inertia or friction. Without any (row NO INERTIA) the lined-up halo is a solution that does not decay by itself; that row is turned down by the early medium and, where halos agree, by the pairs, not by F2.
- Scrambling is computed for small turns at fixed density; the end state is read from the energy, not run in time. Halos are round, ordinary mass has a simple profile, the halo ends sharply.
- The bridge between two halos, the turning time of a pair and all of STIFF's F5 are estimates. The early medium is linear, with a weak pull.
- Halos of clusters were not computed.

**Nearest rows:** HEQ2 (direction conserved; this row lets it turn), SYN25, OPR10 (one clock), WGH1 (pairs), CXC2.
**Files:** `label_modes.py/.out` (`_mutate`), `label_pairs.py/.out`, `parts/`, `label_early.py/.out`, `LABEL.lean`, `compile.txt`, `run.sh`, `compile.sh`.

## After review (added by the lead)

`../BREAKER/LABEL.md`: UPHELD WITH CORRECTIONS. The word stays on both footings. What changes:
- The word holds for directions that can turn. Directions that cannot turn are the case of HEQ2 (`../../HEQ2_charge_of_two_signs`), which is SHUT; this page did not cite it as the judge of that row.
- "Loses all of its hold" is read from the energy, not shown. The right words are "leaves the law".
- The gap of "5 to 25 times in length" in the early universe holds only for a weak pull. With push and stiffness on since redshift 3000 it is about 3e4.
- One rescue is not refuted: directions, softness and stiffness that all start late (redshift 10 to 20). It needs two switches in time and the stiffness by hand, and LATE's blow-up stands before it.

Termination line: CKP1 LABEL; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
