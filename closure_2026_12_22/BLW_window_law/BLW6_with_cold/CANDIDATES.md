# BLW6 CANDIDATES: the window law joined with a full cold halo

Committed alone, before the lane's first number. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy is a field component, never a particle.
Rules: `../FROZEN_CRITERIA.md` (BLW6) and section 4 of the NWT criteria. Known before this file: the coordinator's quick looks, OVL1's RESULT.md, NWT31R's library, and the hand derivations written below (no script run).

## 1. Notation

U = -Int dR Int d3z (G / (pi R^5)) w(b, c; R), b and c = ordinary and cold mass in the ball of radius R at z, n = b + c.
Newton: w = n^2 / 2. The law alone: dw/db = h(b) = b H(u), u = G b / (a0 R^2). e(b) = h(b) - b is the law's extra. By hand e rises as sqrt(b), has one top, and falls to 0 for large u.
Pull on ordinary matter and light: (G/pi) Int dR/R^3 Int dOmega n w_b; on cold dark energy the same with w_c. All forces come from one U that depends on relative places only, so momentum, angular momentum and energy are conserved in every candidate; what differs is who carries the reaction.

## 2. The joined energies

| | w | ordinary matter and light, w_b | cold dark energy, w_c | who carries the reaction |
|---|---|---|---|---|
| **A** plain sum | n^2/2 + Int_0^b e(m) dm | n + e(b) | n (Newton of everything) | ordinary matter alone: the extra is between ordinary matter and ordinary matter |
| **B** the stronger pull wins, per ball | n^2/2 + Int_0^b [e(m) - c]_+ dm | max(h(b), b + c) | n - length of {m < b : e(m) > c}; between c and b + c | the cold part in the ball loses exactly part of the pull of the ordinary matter there |
| **C** the lower energy wins, per ball | max(n^2/2, Int_0^b h dm) | h(b) or n | 0 in a law ball, n in a Newton ball | in a law ball the cold part is not seen at all, not even by itself |

B is not a choice among many: w_b = max(h(b), b + c) at every b and c, with w = c^2/2 where there is no ordinary matter, fixes w. (OVL1 has the same for its local energy.)
**Switch T(D), an option for each:** the extra part counts only where the mean density of ordinary matter in the ball is above D times the cosmic mean at that time: inside the integrals m runs only over m > b_D(R) = D (4 pi/3) rho_b(z) R^3 (for C: h -> m below b_D). The energy is continuous; the pull jumps. One D for every row. Tried: none, 6, 20, 60, 200.
**The cosmic mean** is mass in the balls and is counted (the frozen text says "mass inside the ball"); lone systems without it ("island") are printed beside where it matters.
That is 3 x 5 = 15 candidates, all counted. No other form will be added without a line in DEPARTURES.md.

## 3. What is asked, with the lines

1. **Trade-off.** Does "well mixed matter silent, galaxy outskirts at the same total Newton pull feel the law" exist? By hand: ball for ball, at the same R and the same n, OVL1's proof goes through for any convex w. Point for point it need not, because the same pull can come from a small dense ball or a big thin one. Proof of both halves in Lean, numbers for a real galaxy and a real web.
2. **Lone galaxies**, 1e9 to 1e11 Msun with counted halos: curve against max(law(b), b + c) by hand. Reported in dex, no line.
3. **Rows.** G10a <= 0.0660 (rms). KRR <= 73.68. Li et al. <= 30.58. X-COP |mean| <= 0.05 dex. Groups at R2500: word FOLLOW. Growth: total matter at k 0.05 and 0.2 per Mpc within 2 per cent at z 2 and 0. Discs (SYN14): push of ordinary matter against its halo from a neighbour, at most 0.12 of the push SYN14's laws forecast (its 95 per cent limit, hardest mix), over the distances that carry its weight.
   Halos counted as in NWT28 / NWT33, cold share 5.41/6.41, normal concentration, answer to the galaxy by OVL1's formula with the cold part's own pull from this theory. Beside them: the same halos without the law.
   KRR and Li use harnesses that sum over galaxies; the window law is not such a sum. The lone-lens reading is graded here and said to be that; the full reading is BLW4's.
4. **Soundness.** (a) one field for every arrangement (the force is an explicit integral: yes by construction; the convexity of w is checked anyway); (b) does a halo hold together where the law wins: shells moving under w_c for 20 crossing times at 10 kpc, mass inside 10 and 30 kpc within 15 per cent (OVL1's D4 line), Newton twin beside it; (c) does a galaxy stay in its halo: pull back against 3e-12 m/s^2 (OVL1's D3 line).

## 4. The word, per footing

- **JOINS**: some candidate with one D (or none) is sound (4a to 4c) and passes every row graded.
- **JOINS BUT FOR (rows)**: some candidate is sound and passes G10a and growth; its failed rows are listed. The one with the fewest failed rows is named; on a tie the one without a switch, then the smaller D.
- **DOES NOT JOIN**: no candidate is sound and passes G10a and growth together.

A row that could not be graded is listed as such and counts as neither. MUTATE: the deep constant 3/4 of H put to 1/2; a control must trip or the word change, exit 1.

## 5. Written down now

A fails G10a (it adds both). C loses its halo inside. B: G10a passes; growth fails without the switch; KRR fails for every D. By hand the law wins in balls beyond about 190 kpc round 2e10 Msun, and D = 60 to 200 closes balls beyond about 160 to 230 kpc, so the switch that quiets the discs also takes away what the lenses want: the trade-off is gone as a theorem and may come back as numbers.
Odds: JOINS 0.03, JOINS BUT FOR 0.75, DOES NOT JOIN 0.22.

Termination line: BLW6; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
