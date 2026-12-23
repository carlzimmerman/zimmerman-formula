# Review E: FRE **UPHELD WITH CORRECTIONS**. Closing word: **EARNED WITH THESE LIMITS**

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED. NO SELECTION stands on canonical and on alt. FRE.lean read, not compiled by me.

## 1. Transcription: no error found

All named terms agree with QX17 (sections 1, 2) and QX17D's R2: signs, factors, index places, Pi F'(Pi) h_mn.

- **Zero over zero.** At P = 0 Lean sets P-hat to 0. The true limit agrees: K W' P-hat = K a0 P/(a0 - K|P|) goes to 0, and so does its stress.

## 2. Corrections, by weight

1. **The lumpy world has no cold part in the clock.** Q = 1 means zero clock charge. `pull_off` allows other Q but assumes a solution. With P = 0, (E2) makes Q even on each moment, and (E3) then makes the expansion rate even (mu_K not 0). Raychaudhuri's equation then demands that shear squared + 4 pi G (rho + 3p) be even. Ordinary lumps break this. So "all in this one world" holds without the cold part, or with cold matter put in by hand. With both, there is only an estimate, for contrast 1; contrast 1e5 on 10 kpc gives a push of about 0.16 a0 at 5050 pc.
2. **"A law that kept an energy at zero pull would tie a0 to the vacuum" is too strong.** That energy only shifts Lambda to Lambda + 2 s a0^2 (c = 1). With the bare Lambda free, every a0 fits the same metric again (wall 4). `altered_offset` is true because it holds Lambda fixed. So with IND's twin.
3. **`flat_example` has Lambda = 0**, where canonical a0 is zero. With dark energy the example is numerical or on paper, not in Lean.
4. **`fre.py`:** stiffness is not computed; the control sets (E3) to zero uncomputed and uses mu_K = 0 only, though its printed line says otherwise. It still bites through (E4).

## 3. Meaning

Apart from the above, the theorems say what RESULT.md says. `no_consequence_full` is valid: one world for each a0 shows that the equations imply no value. But it is **weak**: any theory whose coupling drops out of a quiet solution passes. It does not exclude "if a galaxy follows the law, then kappa = ...".

**Is the clock allowed?** By the action, yes; FINAL_THEORY has no rule against it. By the later hand-added rules, not around galaxies: P16 and rule 6 want the law at work there.

**Stability.** The record calls this clock marginal: speed exactly 0, no ghost (HLT1, BHS1). The logic is untouched, but this is no guide to worlds where the law acts.

## 4. My own test (`rev_e.py`)

Kerr, spin 0.7, in free-fall coordinates, outside and inside the horizon; and a strong gravitational wave. a0 = 0.01 and 1, mu_K = 0 and 30, stiffness off.

- Free fall: non-Einstein stress at most 3e-23, (E2) and (E3) met to 4e-29.
- Control, Kerr with a clock at rest: stress 0.0135 to 1.6e3, changing with a0. Fails. (E3) is not graded there.

## 5. Is the closing word earned?

**Strongest case against.** The criterion says *IND proves* it for *the theory's own statements*. IND does not: it is four separate limits, with mu_K set to zero by hand in its galaxy. FRE is full strength only where the law is silent. No theorem covers a galaxy on the law in the full equations with one mu_K. A condition for such galaxies to exist could still pick kappa.

**Why it stands.** The question is whether the statements force kappa. For the action, FRE shows they do not. The missing galaxy is missing at every kappa, 1/2 included: a gap of the theory, not a hint of a value. Where the law acts, IND, GAP and their reviews found no selection. I did not re-check the other routes.

**Limits:**
- it rests on IND **and** FRE; state this as a departure from the frozen wording;
- the action only; rules 5, 6 and P16 are outside;
- where the law acts: weak or round static fields, mu_K off by hand, partly numerical;
- lumps in the clock's own cold part: estimate only;
- classical equations only.

**The sentence I would sign:**

> CLOSED AS A CONSTANT, on both footings: no route tried gives kappa, and the classical equations of the adopted action do not fix it, because for every kappa > 0 they have a solution at full strength, one in which the law is silent; where the law is at work the same was found only in weak or round static fields with the clock's constant switched off by hand; so kappa has to be measured unless something new is added.
