# PAPER72 version 1.9, final: the kit that brings the paper up to 27 December 2026

2026-12-27. Not a lane: it grades nothing and moves no word. It carries out
[Carl's decision of 27 December](CARLS_DECISION_2026-12-27_PAPER72_V1_9_ZENODO.md) to publish version 1.9 as a new version of Zenodo record
24667539 (version 1.8).

**Deposited on 27 December 2026: DOI [10.5281/zenodo.25695419](https://doi.org/10.5281/zenodo.25695419)**, record created 18:57:40 UTC, open access.
The public record was read back: PDF 418295 bytes (md5 23e99fd145448c16028e2f97a2d48bef) and supplement 164735977 bytes (md5
001a0d6940f02078e69a4146a77b842e), both equal to the files committed here (public commit 2b81d1b957). The supplement holds this page as it stood
before the deposit.

PAPER72 is "The a0 Law with Cold Dark Energy Counted Once: the Form the Record Closes On, Its Gates, and What Stays Open". Version 1.8 is of
29 November. A draft of version 1.9 of 8 December ([its kit](../../closure_2026_12_08/paper72_v1_9/README.md)) was never deposited and is
replaced here.

## What is in this folder

| file | what it is |
|---|---|
| `section15_v1_9.tex` | the new Section 15 as a whole |
| `apply_v1_9_final.py` | writes every edit into the paper, its audit, its supplement list and its Zenodo page; refuses to run twice |
| `audit_block_v1_9_final.py.txt` | the audit's entries for version 1.9: each names a piece of the text, a committed file and the words that must stand there |
| `PAPER72_v1_9_final.lean`, `..._MUTATE.lean`, two `.out` files | 23 theorems on the step from the quoted numbers to the words and counts, and 23 false variants that are all refused. Arithmetic, not physics |
| `build_and_verify.sh`, `BUILD_VERIFY.out` | builds the PDF and the supplement, then runs the audit, its sabotaged twin and the publish script's gates. It publishes nothing |

## Rules of the edit

- Text that was deposited with version 1.8 stays word for word. Where one of its sentences no longer holds, a dated sentence beginning
  "Version 1.9:" follows it.
- Text of the undeposited draft may be rewritten. That is Section 15, the note on what changed, one paragraph of the abstract, the last
  sentence of Section 14.7 and one paragraph of the Method.

## What is new since version 1.8, in both directions (canonical / alt, never pooled)

**Against the form**

- The dust stiffness the form had until 3 December gives no cold component. So the cosmology rows of versions 1.0 to 1.8, computed for cold dust,
  did not hold for the form as it then stood. The stiffness was raised that day, after the data, and since then the law in galaxies comes from two
  written rules and not from the action.
- Gate G12: published Gaia DR4 measurements of the Milky Way count against it on both footings. Fragile: one paper each.
- Row 35: the faintest satellites fail again, +1.178 / +1.177 dex, once the short-range stiffness of the form's own action is counted.
- Row 37: Coma's diffuse galaxies and the Milky Way's classical dwarfs are no longer a pass. Their test had no power.
- Gate G11a: the lensing of isolated galaxies fails by corrected numbers, at every radius beyond 0.5 Mpc.
- No measured disc reaches beyond the radius where the form stops being the law. So the lag of gas-rich discs does test it, and goes against it.
- Gate G0b has a second, harder word beside its FAILS: "NO-GO (PROVEN)". Whether the list of conditions behind it is complete has not been audited.
- The passes of G3 and G9 leave out the cold dark energy that a moving Sun could gather, and the law for bodies in motion is open.
- About twenty lanes found no equation for the form's halos.
- On the same card ordinary halos fail four of the same five gates and, as counted, pass one gate more, which waits for a sign-off. Neither is a
  clear winner.

**In its favour, or less against it than the draft said**

- Gate G13a, the outer cluster shear: NOT DECIDED (the draft had FAILS). The scorecard's row 20 has not been read again and keeps FAILS.
- Near the Sun its prediction is now the round reading of its halo, which takes away one miss. That choice was made after the data were seen.
- Clusters count neither for it nor against it. That is a weaker claim, not a better fit.
- With the new stiffness the cosmology rows are rows of the form itself. They hold, except the weak-lensing amplitude and, on alt, the older forest gate.
- Gate G10c: by the gate's own recipe the class lies 0.42 / 0.46 dex low and AGC 114905 0.66 / 0.70; the draft's 0.65 to 0.77 came from an older
  recipe. It still fails.
- How isolated the lenses of gate G11a are is in doubt: 85 per cent of those with an exact distance have a neighbour. It still fails.

**The counts.** Gates: 9 PASSES / 5 FAILS / 3 NOT DECIDED on each footing (the draft had 10 / 5 / 2). Scorecard of 45 rows, 29 November to
27 December: PASSES 5 / 3 to 4 / 2, FAILS 3 / 4 to 4 / 5, NO POWER 9 / 10 both times.

**No complete theory is on record** since 24 December.

## Faults found while this was made

- The draft gave the lensing of isolated galaxies with one sample's neighbour counts set against another sample's stack (corrected on record on
  10 December).
- A first text of the new section called the old limit on clusters a ceiling and the new one a floor, as if they were two. They are one limit
  seen from two sides.
- A first text left out four decisions: G0b's harder word (10 December), the round reading near the Sun and the erratum on the sealed speeds
  (21 December), and where the paper on kappa stands. They were found by listing every dated decision since 8 December.
- **Two fresh readers went through the first full text on 27 December and found about 33 faults, in both directions.** Each was checked at its source
  and taken in. The heaviest: the text did not say that the old stiffness gives no cold component; it gave the gas-rich ultra-diffuse galaxies the
  numbers of the older recipe; it called the lenses of G11a isolated without saying that this is in doubt; it said nothing of motion, nothing of the
  search for an equation, and nothing of how ordinary halos do on the same card.
- The mended text said that the card favours neither form B nor ordinary halos. As counted it leans to the halos, and the text says so now.
- **Two more readers read the mended text cold, half each, and found 26 more:** no wrong number, one wrong statement (which census one lane had used), and
  the rest incomplete, most of them too kind to form B. Checking what they could not verify turned up one more wrong statement: a lane said to have
  finished after the draft had only been left out of it. Among the incomplete ones: the worst calibrated reading of the cluster gate was left out;
  the pulsar rule was made after a set of pulsars had been graded on which every model fails; the page on the teams' errors does not favour form B;
  two lanes' words were given without saying that they are post hoc or cannot tell. All taken in.

## Run

```
python3 apply_v1_9_final.py        # once, on the draft's files
bash build_and_verify.sh           # after committing
```

kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; cold dark energy, never a particle; nothing here says the data favour the framework.
