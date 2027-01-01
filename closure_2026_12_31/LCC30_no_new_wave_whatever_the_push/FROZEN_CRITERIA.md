Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# LCC30, frozen page: the push brings no wave of its own, whatever its law and however many halos there are. To be settled in Lean

2027-01-01. Written before any proof of this lane. The exact form of every target is in `LCC30_Statement.lean` (one slice) and `LCC30_StatementRipples.lean` (ripples); both are frozen with this page, and both compile. The cold field is meant as cold dark energy. No data are read. Seen on paper and by numbers before: `by_numbers.py`, `by_numbers.out` (an example of its own, two dimensions, three kinds, a law W without symmetry).

## 1. The question

Each halo of calm cold charge has a push of its own. In the action each kind i of charge (0 loose, the others one for each halo) has a potential chi_i, whose slope is the pull of that charge, and a push y_i; one local energy W of all the pulls at a place ties them together. Could these fields ring by themselves? For one push with a free flux the answer is no (LCC11). Here: for any W and any number of kinds.

## 2. Setting, as I choose it

- **Slice:** a box of side L with opposite faces one; its shape h_mn any smooth positive one; the clock's rate N any smooth positive one. Kinds: any finite set.
- **W(x; p_0, ..., p_n):** reads the place x and the pulls there. Asked of it: once differentiable in the pulls, with a slope that has no jump. Nothing else: not convex, not round, not the same for all kinds.
- **Action of one slice:** Int { N sqrt(h) [ Sum_i ( D^m chi_i (D_m y_i + y_i a_m) + nu_i y_i ) - W(D chi) ] - Sum_i rho_i N y_i }, a_m = D_m ln N; rho_i is the charge per coordinate volume, which couples to y_i by its own clock. No change in time of chi or y stands in it: that is why slices can be taken one by one.
- **Answer:** the action does not change to first order when y, chi (smooth changes that fit the box) and the numbers nu are changed.

## 3. Targets, in words

- **T1.** nu_i is the mean of the charge. What serves with one N, W and y serves with every other. Two answers for the same charges on the same slice have the same nu and the same slopes of every chi_i, each with an N, a W and a y of its own.
- **T2.** With the chi_i so fixed the push part and the coupling together are - Int sqrt(h) N W(D chi): no y in it, and additive in N.
- **T3.** Given N, the slopes of every Y_i = N y_i are fixed, for every such W; with the nu-equation (mean of each y_i nil) the y_i themselves.
- **T4.** Small and short ripples in LCC11's box, for the ripples' action: LCC11's `soft` (gravity, even clock, helper, matter, its flux out of use) plus Sum_i <D z_i, D u_i> - f a B(D z) - H(D z, D z)/2; z_i, u_i the ripples of chi_i, Y_i; B, H first and second slope of W at the state, any. If it is allowed: clock's rate, helper's spreading, slopes of every z_i and u_i have no ripple; the bending obeys the wave equation at light's pace; matter keeps its speed. **T4w:** two shapes for each direction, no others for a plane wave, and every start of such waves is there.
- **T5**, the law of the programs, W = U(|D_0|) + Sum_k [U(|D_0 + D_k|) - U(|D_0|) - b S(|D_k|)] in LCC1's units (`lawR`). **a** It is one of these W. **b** A bit (a smooth lump, as small as you like) moved by s d: F changes as m times the slope of y_i along d over the lump, for every W and every kind. **c** A bit that goes from kind j to kind k: F changes as m (y_k - y_j) over the lump. **d** Empty kinds change neither F nor any push. **e** One round halo alone in open space: g_N = g^2/(a0 + g) - eps g, where its charge rests, past the door and past the edge.
- **T6.** Altered statements, to be proved false. F1: T1 for a free flux in place of D chi. F2: T1 without the term y_i a_m. F3: T1 for a chi that does not close. F4: T1 without the mean taken off. F5: T2 with W not multiplied by N. F6: T3 for two clock's rates. F7: T5c as handed over. F8: T4 without the box for the potentials. F9: LCC11's own (free flux with the clock before this one).

## 4. Where the targets as handed over were false or loose, seen on paper before this page

- **T5, a bit that changes its kind, is FALSE as handed over.** The equations fix only the slopes of the y_i; a constant added to y_k costs nothing and changes m (y_k - y_j). Repair: the mean of every y_i is nil, which is the nu_i-equation of the same action. The false form is F7, for the law of the programs itself.
- T2 to the letter says "- Int N W plus the coupling" and "no y left". Both cannot be: the coupling holds the y. Exact: push part and coupling TOGETHER are - Int N W.
- T3 asks W to be once differentiable. Taken: with a slope that has no jump, so that the slope can be added up over the slice.
- The law of the programs is not twice differentiable at its edges (pull at the threshold, |D_k| at half the door and at the door). T4 says nothing at a state that sits exactly there. T1 to T3 do not need it.
- A bit without size has an energy of its own without end; hence lumps.
- An empty kind's own y_i has a slope, although it has no charge. It pushes nobody.

## 5. What is by hand from the start

- That the second order of the push part is Sum_i <D z_i, D u_i> - f a B(D z) - H(D z, D z)/2 in the limit of short ripples. For gravity, clock, helper and matter the same step is proved (LCC11, S2). Checked by numbers here at three paces. If time is left it is tried in Lean; then it goes to DEPARTURES.md with a statement of its own.
- That there is an answer at all for every charge in a curved slice (known theory of such equations; not proved here). T1 and T3 say: at most one.

## 6. Words

**PROVED:** the frozen statement is in Lean, on `propext`, `Classical.choice`, `Quot.sound` only, no `sorry`, no new axiom. **WEAKENED:** more asked or less concluded, said how. **NOT DONE:** anything else. Altered copies of the proofs (MUTATE list in `build.py`): each must be refused by Lean.

## 7. Odds before the first proof

T1 0.97, T2 0.97, T3 0.95, T4 0.85, T4w 0.85, T5a 0.97, b 0.85, c 0.9, d 0.85, e 0.85, all of T6 0.85. The step of section 5, first point, in Lean: 0.3.

## 8. Not said, whatever comes out

That the theory is stable; what ripples as long as a galaxy do; black holes; what happens at the law's edges; that nature has labels on halos. Lean checks mathematics only.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
