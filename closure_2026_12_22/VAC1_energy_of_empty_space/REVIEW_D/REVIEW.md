# Review D: IND is **UPHELD WITH CORRECTIONS**. The word NO SELECTION stands on both footings; "one theory, one structure" does not

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED. Programs: `revd_derive.py`, `revd_repair.py`; each control exits 1.

## Corrections, by weight

1. **The galaxy is not a solution of the action that carries the universe.** With the clock at rest the action gives (QX17 section 3; my derivation agrees)
   div(g - q) = 4 pi G rho_b **- mu_K^2 (Phi - Phi_0)**. `GalEqs` and `SheetEqs` lack the last term, yet `Theory` holds one constant `C.mu` > 0, used in expansion, growth and sound. RESULT lists the omission, not its size. At the adopted mu_K = 1e9/Mpc (`ind.py` uses it) the term is about **1e13 times** the local matter term. The record knows this: a held clock needs mu_K = 0 (BHS1 4c, FPC1 A5); at the adopted value the action does not hold up halos (CLF1). So `Theory` has **mu_K > 0 in the sky and mu_K = 0 in galaxies, by hand**, as review C found for GAP.
   *Repair:* a round solution with the term also exists for every kappa tried (30 of 30; mu_K 0.5, 5, 50 per Mpc; kappa 0.01 to 1000). Numerical; the adopted 1e9 was not run. NO SELECTION survives for the listed equations.
2. **A "world" is four separate problems joined by "and".** They share constants only. The body does not sit in the expanding space; its matter is not the background's. "ONE world in which all the equations hold" should read "each listed limit has a solution, with the same constants (but see 1)".
3. **Growth and sound hold only for Q - 1 << 1; this is not said.** `GrEqs.charge` equates `charge * dn` with mu^2 Q^2 th + div q. That is the energy ripple, Q times the charge ripple, but `dn` then moves as a charge. A flux term of size 3H(Q-1) is dropped too. `cs2` is short by a factor Q: at long waves it gives (Q-1)/Q^2, the record (DOF1) (Q-1)/Q. Yet the structure asks for all t > 0. Today Q - 1 is about 2e-26, so no number moves. The true speed is also below c, and the action's quadratic part contains no a0 (KDL1 C1), so growth stays blind to kappa.
4. **Radiation is missing** from `BgEqs` and from "Not covered". "Exact" means exact for matter, cold part and vacuum.
5. **Stiffness:** the sheet is picked after kappa, matter included, so that part is weak. *Repair:* for given round matter the equation is the minimum condition of a convex functional. I solved a given ball at kappa 0.05, 0.456, 0.5, 3 and 30 (stiffness up to 0.7 of the peak pull; residual below 1e-11). Numerical, not proved; without the mu_K term.
6. **"Five altered copies are proved false":** only `altered_offset` tests the theorem. `altered_zero` and `altered_matter` fail by definition.
7. **`with_H`:** H is the rate of the footing's density alone, not today's rate, on canonical.
8. **Nearest rows:** K136 (`KAPPA_LOGIC_2026_10_20.lean`) already has theorems named `every_kappa` and `half_not_derivable`, on algebraic premises.

## Transcription

Confirmed term by term: `charge`, `rhoQ`, `pQ`, `Wen`, `resp`, `rhoLaw`; Friedmann, acceleration, conservation; signs of the push on the cold part; Poisson without term 1; light. `pLaw` uses QX17D's corrected stress; it lacks P.DF'/3, which is zero in even space.

## Meaning

- `every_kappa`, `no_consequence`, `half_undecided`, `one_world_one_kappa`, `with_V`, `must_name_all_four`, `same_as_the_answer` say what the text says, **with "the theory" read as the Lean structure**.
- No premise is empty or too strong. `Consts` forces mu > 0, which causes correction 1.
- Cold part near the galaxy: any given round cold density can be added to rho, so the theorem survives. What holds it there is not in the equations.

## Compilation

- **`IND.lean`: compiled by me** from a byte-identical copy (`compile.txt`): exit 0, 37 axiom lines, each only propext, Classical.choice, Quot.sound; no sorry.
- **`IND_FEX.lean`: not confirmed by me.** I stopped `build_fex.sh` after 2 of 23 files (both exit 0), too slow; a direct compile was lost in a restart. What stands is the author's log (23 steps, exit 0, same axioms, run one by one) and the FEX1 lane's own log for `FEX2.oneField` and `FEX2.equation`. Read by eye, the file only puts a0 = kappa c sqrt(G rho) into those two.

## Words

**Too strong:** "hold together"; "The action's equations are one Lean structure"; "a world in which all the equations hold"; "exact" without "no radiation".

**Strongest supported closing sentence:** *Each of these limits of the adopted action (even expansion without radiation; slow small ripples; the weak static field of any given round body, with the clock's constant mu_K set to zero there by hand and no stiffness) has solutions for every kappa > 0, on both footings, with the same expansion and the same ripples. So none of them, nor all together, fixes kappa: within them it must be measured.*

This supports CLOSED AS A CONSTANT **for the listed limits** only.

**First point of attack:** "Your galaxy and your universe use two values of mu_K. A free constant is free in four separate problems, not in one theory." Route FRE answers the part about the full equations, but only where the law is silent. A galaxy at work, inside an expanding space, with one mu_K, stays open for every kappa, 1/2 included.
