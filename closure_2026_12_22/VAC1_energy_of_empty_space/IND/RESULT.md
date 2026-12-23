**Canonical: NO SELECTION. Alt: NO SELECTION.** The listed equations of the adopted theory hold together for every kappa > 0, so kappa cannot follow from them. It has to be measured, or something new added.

2026-12-22. Route IND of VAC1. Not reviewed. Information only; kappa = 1/2, 5.41 and L* stay FITTED. Premises: `PREMISES.md`, written before the proofs.

## The theorem

The action's equations (QX17, QX17D) are one Lean structure, `Theory`, with a0 = kappa c sqrt(G rho) wherever a0 stands in the action, also where it drops out later.

**`every_kappa`:** take any constants, any round ordinary matter of finite mass, any ripple. ONE expanding universe and ONE growing ripple belong, for both footings and every kappa > 0, to a world in which all the equations hold.

- `no_consequence`: whatever follows from the theory about kappa alone is true for all kappa > 0.
- `half_undecided`: 1/2 can be neither proved nor refuted.

## What it covers, and in which regime

| part | regime |
|---|---|
| expansion: Friedmann, acceleration, conservation of matter, clock charge and total | **exact**, for even space; closed form with ordinary matter, cold part, dark energy |
| growth of ordinary matter and cold part | **linear only**, slow, inside the horizon |
| field of a body of any given round matter, centre included | **static, weak field only**; no stiffness, no push of the vacuum, no cold matter near the body |
| the same for any shape (`IND_FEX.lean`, rests on FEX2) | as above, equation in the weak sense |
| stiffness switched on | static, weak field; shown for **some** flat sheet at each kappa, **not** for given matter |
| light: equal potentials, bending | **weak field only**, round bodies |
| health: convex energies, slope, SHO18's angle formula, sound slower than light | the law at all field strengths; sound for linear ripples |

**Not covered:** the full equations for a general metric, strong static fields, nonlinear growth, structure acting back on the expansion, the clock's dust term near a body, rules 5 and 6. A galaxy inside de Sitter space at full strength is route **GAP**.

## It is not empty

- Worlds exist (`not_vacuous`: kappa = 1/2 and 7).
- A galaxy field with its extra pull belongs to **one** kappa only (`one_world_one_kappa`).
- One extra statement makes kappa unique: V = 32 pi gives 1/2 (`with_V`), a0 = c H/6 gives 0.4824 (`with_H`).
- Five altered copies are proved false. One: had the law kept an energy s a0^2 at zero pull, one universe could not serve two values of a0 (`altered_offset`).

## What could fix kappa

A statement about a0, c, G and the density that does not depend on units
- must name all four, or it holds for every kappa or for none (`must_name_all_four`);
- if it leaves one value, **is** the sentence a0 = that number x c sqrt(G rho) (`same_as_the_answer`). New can only be a reason to believe it.
- with a further length, links kappa to a second number.

Scale rules that leave one of the four out, health conditions that see only field over a0, and an even universe with small ripples cannot do it.

## How kappa can be seen

Only where galaxies are, and only with the mass known by another way. Changing kappa is the same as changing the masses (SHO32). Any pull can be had at a smaller kappa with more unseen matter (`hide_by_matter`), but not always at a larger one. So pulls without masses give at most an upper limit.

## The two offers from sister routes (`CRITICS.md`, 5 and 6)

- **SBV, "relax to balance or be shifted": not a theorem.** A third kind of rule cancels every added constant at any kappa (`third_kind`). The dilemma needs the extra premise of zero total pressure.
- **REL, "only order one in c H/a0": no clean statement.** An even background marks no value at all (`no_trigger`). Beyond that nothing is forced: the action already holds very large and small numbers.

## Critics

`CRITICS.md`: nonlinear structure and its back-reaction make kappa visible, not fixed; quantum corrections bring a second number; a deeper theory could fix it; strong fields are the open piece.

## Walls, prediction, change of the word

No value is given, so no wall applies; no new prediction. The word changes if a part not covered allows one kappa only.

**Lane closure:** this meets the IND half of CLOSED AS A CONSTANT for the parts listed, not for "everything the theory says".

## Checks

- `IND.lean`: 37 theorems, no sorry, standard axioms only (`compile.txt`).
- `IND_FEX.lean`: accepted on top of the FEX chain, same axioms (`compile_fex.txt`; its steps were run one by one, `build_fex.sh` as a whole was not).
- `ind.py`: expansion, growth, body, light and sheet by plain numerics, all pass on both footings. The control (energy left at zero pull) fails, exit 1.
- **Numbers tried for kappa: none.** The two in the altered copies were given.

**Nearest rows:** K077 (named premises only), K136 (not compiled), K267 (even universe and second order, on paper), K612 (one family of actions). Parts used: SHO32 (scaling), SHO33 (expansion blind), SHO18 (health), FEX2 (one field), KDL1 C1, C2, C4. CWJ1 is another model that selects nothing. New: these sectors in one certified structure, and the form of a statement that could fix kappa.

---

## Corrections after review, 2026-12-22

The text above stays as handed in. Where the two differ, this section rules. Review: `../REVIEW_D/REVIEW.md`. Verdict: UPHELD WITH CORRECTIONS; NO SELECTION stands.

1. **"The action's equations are one Lean structure" is too much.** The galaxy and the sheet lack the term -mu_K^2 (Phi - Phi_0) that a clock at rest gets from the action. The same structure keeps mu_K > 0 for the expansion and the ripples. At the adopted mu_K the missing term is about 1e13 times the local matter. So the galaxy part is the action **with mu_K set to zero there by hand** (BHS1, FPC1 A5). The reviewer solved the round case with the term: a solution for every kappa tried (30 of 30, mu_K 0.5 to 50 per Mpc), but at large mu_K it is no galaxy.
2. **It is not one world but four problems with the same constants**: expansion, ripples, a body, a sheet. Read: *each listed limit has a solution for every kappa, with the same constants, expansion and ripples.* Route FRE, added after this review was asked for, treats one world with one mu_K everywhere, at full strength; there the law is silent.
3. **Ripples and sound hold for Q - 1 much smaller than 1.** The formula for the speed of sound lacks a factor Q, and a term of size 3 H (Q - 1) is dropped. Today Q - 1 is about 2e-26, so no number moves.
4. **"Exact" is exact without radiation**, which is missing from the expansion. FRE includes it.
5. **Stiffness:** the sheet is chosen after kappa. For given matter the reviewer solved a ball at five kappas from 0.05 to 30: numerical, not proved.
6. Of the five altered copies only `altered_offset` tests the theorem. Two fail by definition, two are about units and hiding.
7. `with_H`: H is the rate of the footing's density alone, not today's rate, on canonical.
8. `must_name_all_four` is about a0, c, G and one density. The action also has mu_K and L*.
9. Nearest rows also: K136 has theorems named `every_kappa` and `half_not_derivable`, on algebraic premises.
10. `altered_offset` holds Lambda fixed. While the bare Lambda is free, an energy kept at zero pull only shifts it, and one universe still serves every a0 (review E, for the same statement in FRE).
