# 03 — Lean roadmap: what a certified theory needs

## Already certified (do not redo)

| Lane | What | Price |
|---|---|---|
| LCC1, LCC8, LCC12 | Law from the action at rest; expansion; ripples | Slow limit only |
| LCC22 | Exact lone body, working push | Lambda = 0, fitted matter |
| LCC23 | Exact halo, law in it | Lambda = 0, core ratio 2 |
| NCC1 | Law ⇔ s − Q(s) = s²/a0 | `Equal` is the law |
| HFA1 | Smooth helper action gives law at rest | Energy maximum, speed > c |
| ERGO1 | Ceiling ⇒ b = 1 ⇒ law | Premises P1–P4 are laws |
| Spine | 28/35 PROVED (form B) | S12d, S14b, S18 OPEN |

## The certified-theory chain (each link a Lean file, zero sorry)

1. **MG1 — Maximality of the law** (D14): among monotone g_N with
   g_N ≤ g and weak-field rate g²/a0, the law is maximal. *Cheap.*
2. **MG2 — The joining field**: β-field equation from Φ-extrema
   (D1); belonging is a theorem of the potential, not a label.
3. **MG3 — The meeting law from an action**: K, q, w_b as the unique
   values where charge + momentum + energy are kept at every meeting
   (GWP14's law, but derived).
4. **MG4 — kappa**: a0 = c²/R_H × 1/2 from the two-sided horizon (D6)
   or from the edge (D20). *This is the hard one; everything else is
   algebra.*
5. **MG5 — 5.41**: the share from the two-state Boltzmann weight (D7).
6. **MG6 — Stability**: the even-clock action has no ripple of its own
   (OWH14, numeric) → proved for all patches, not 192.
7. **MG7 — The three failures**: satellites, Milky Way, galaxies in
   clusters as *theorems* from MG2 + MG3 + MG4, both footings.

## Order of attack

MG1 first (one afternoon, one file). Then MG2 (the physics). MG4 last
(it is the only one that can fail by a factor of 2).

## Skeleton

`lean/MG1_Statement.lean` states MG1's two theorems. It is a skeleton:
statements only, no proofs, `sorry` in the proof bodies.
