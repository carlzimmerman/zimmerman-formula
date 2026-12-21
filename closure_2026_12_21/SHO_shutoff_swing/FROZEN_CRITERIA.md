# SHO: where does the law end? Frozen criteria for five lanes (2026-12-21)

Lanes opened on Carl's request (2026-12-21), with full derivations and Lean certificates required. Information only.
Adopts nothing, moves no gate word. kappa = 1/2 is FITTED, 5.41 is FITTED. Footings (canonical, alt) are never pooled.
No dark-matter particle. This file is committed alone, before any lane script, certificate or lane number.

## 1. The question

Reading under test ("offset reading", on record as K090, K205, K247, K816, K817, K847 and KAV1 R2):

- P1 (new postulate, NOT in the adopted action): the a0 sector carries zero energy where gravity is Newtonian.
- P2: its energy at zero field is then the dark energy (Lambda is not a separate constant).
- Consequence: kappa^2 = 8 pi / Delta, Delta = 2 Int_0^inf x (1 - mu(x)) dx, x = g/a0.

The adopted function mu = x/(1+x), J(Y) = Lambda - 2 a_geo^2 [u - ln(1+u)], makes Delta infinite. With a sharp end at
x = X, Delta = 2 [X - ln(1+X)]. The swing asks one thing: **does anything fix X (or Delta) without using kappa?**

## 2. What was already known when this was frozen (not blind)

Scratch numbers of 2026-12-21, before this file: kappa = 1/2 needs Delta = 32 pi, X = 54.278 (sharp end, simple
function); softer ends 1/(1+x) exp(-(x/X)^n) give X = 53.8, 61.1, 59.8 for n = 1, 2, 4; RAR kernel Delta = 4 pi^4/15,
kappa = 0.984; mu = 1 - e^-x gives Delta = 2, kappa = 3.545. Measured kappa 0.59 +- 0.12 (systematic), so the window is
kappa 0.47 to 0.71, Delta 49.9 to 113.8, X 28.3 to 61.0.

Earlier results that bind every lane:
- K247: every Delta has a cutoff that gives it. K251 to K256: five ways of making the cutoff dynamical failed.
- K090: no data on record reach the tail (SPARC to 62 a0 but insensitive, Solar System from 5.7e5 a0).
- K847 (W4-24): if the law ends by a phase change and the dark energy sits in the law-on phase, the law is off BELOW
  53.8 a0 (in g_N) at kappa = 1/2, the wrong direction.
- k01 / KAV1 R1: the constant of J is a zero mode; no field equation except the metric one sees it.

## 3. Lanes

| lane | question |
|---|---|
| SHO1 | the full derivation action -> field equation -> vacuum energy -> kappa(Delta) -> X, certified in Lean |
| SHO2 | do the action's own conditions (health, convexity, causality, phase balance, positivity) fix X? derive X or prove they cannot |
| SHO3 | target-blind: does a principle outside the action give the end of the law as a pure number? candidates frozen before any kappa is computed |
| SHO4 | can data see an end of the law between 28 and 61 a0? sensitivity on data already on disk, plus the precision needed |
| SHO5 | literature: prior art for the offset reading and known principles for the high-acceleration tail |

## 4. Words

- **DERIVED**: X or Delta follows from premises stated in advance, with no free number and no choice made after seeing the
  target, no premise equivalent to kappa = 1/2 or to X, AND kappa lands in the window, AND the same premises give one
  further prediction that could fail.
- **CONDITIONAL**: X follows once one named extra premise is granted. The premise is named in the first line.
- **NO-SELECTION**: the premises admit a continuous family of X (or Delta), shown by an explicit family or a proof.
- **MISS**: a fixed value outside the window. **WRONG-SIGN**: the law ends in the wrong direction.
- **NOT EVALUABLE**: with the reason.

Every candidate tried is counted, misses included. A closed form lands in the kappa window about 1 time in 7 by chance,
so a hit without a second prediction is reported as a hit by chance level, never as evidence.

## 5. Lean rule

- One certificate per lane with algebra or analysis in it (SHO1, SHO2, SHO3; SHO4 for its closed forms if any; SHO5 none).
- The derivation is written out in full in the lane's RESULT.md, step by step from numbered premises. Each step names its
  theorem, or says "not certified" and why.
- Physical premises (the action, the Einstein equation, P1, P2) appear in Lean as explicit definitions or hypotheses with
  a comment naming them. A premise is never hidden in a definition. No theorem's conclusion may be one of its hypotheses.
- No `sorry`, no `native_decide`, no added `axiom`; `#print axioms` for every theorem, allowed set propext,
  Classical.choice, Quot.sound.
- A mutated twin (`*_MUTATE.lean`: a wrong factor, sign or inequality in each main theorem) must fail for each of them.
- Lean certifies that the conclusion follows from the premises. It does not certify the premises. RESULT.md says so.

## 6. Conduct

Python checks print PASS/FAIL and exit non-zero on failure, with at least one mutation that must fail. Departures go in
the lane's DEPARTURES.md. Single process, under 2 GB, no repo-wide greps over binaries, no downloads of data files.
Files stay inside the lane folder. No home paths, personal names or chat wording in any file.
