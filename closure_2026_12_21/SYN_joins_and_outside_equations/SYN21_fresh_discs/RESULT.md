# SYN21 RESULT: the peaks law's disc pull on 616 discs outside SPARC. By the frozen words it repeats, and the evidence is weak

| | word |
|---|---|
| V1 (as SHO41) | REPEATS: size P +1.37 +- 0.50 |
| V2 (star scale free by 0.1 dex) | REPEATS: +0.89 +- 0.33 |
| **the lane's word** | **REPEATS [FRAGILE]** |
| canonical a0, star scale free | CANNOT TELL: +0.59 +- 0.49 (this makes the word fragile) |
| alt a0, star scale free | REPEATS: +0.85 +- 0.39 |
| second noise setting | REPEATS: +1.33 +- 0.43 |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN21.md` (338ce3bafc, alone, first). kappa = 1/2, 5.41 and L* FITTED. Footings graded apart, never pooled.
P = size of this law's own disc effect left free: 0 = the round relation, 1 = this law. **The real speeds were run twice:** the first run had a fault in my program and does not count (`DEPARTURES.md` D1). Its words were the same.

## In plain words

SYN20's law says a disc pulls slightly differently from the simple formula, by 1 to 3 per cent in speed. In SPARC that helped. Here it was asked of galaxies this law had never met.
The effect is there again with the right sign and the right size. But the law beats the simple formula by only 5 in 2 ln L (1.2 errors), about what the simulated samples promised (+4), so this is a nod, not a proof.

**What speaks for it**
- Simulated samples: with this law true the word comes out REPEATS in 6 of 8 copies; with the round relation or the action's field true, in 0 of 16.
- It is each galaxy's own predicted shape that the speeds like, not one shape for all: own part +1.74 +- 0.52 (V2 +1.01 +- 0.36). Dealt to the wrong galaxies it is +0.09, spread 0.40, in 12 deals.
- SHO41's second, separately written fit finds the same sign, stronger: size +1.87 +- 0.34, gain +24.5. That is also 2.6 errors *more* than the law predicts.
- Over the action's own field the gain is +40.5 (4.5 errors), V2 +27.3 (2.2).

**What speaks against leaning on it**
- **All the evidence sits in the innermost half disc length.** Without those bins P is +0.07 +- 1.16: nothing can be said. That is where the star model is weakest.
- **It moves with the central light:** +1.22 (in the disc), +1.83 (a ball), +3.19 (a ball 1.4 times heavier).
- **The average shape goes the wrong way:** -1.16 +- 0.98 (V2 -1.56 +- 0.87) where the law says +1. That is 2.2 and 2.9 errors.
- **The error is larger than printed if the stars differ between weak-pull and strong-pull galaxies**, as SHO41 found they do. Simulated so with the round relation true, P scatters by 0.94 around +0.17 and passes 2 errors in 1 of 8 copies. Against that scatter the measured +1.37 is about 1.3 errors.
  With the two groups' stars fitted apart the mean is +1.29 +- 0.37 (weak pull +1.56 +- 0.41; strong pull -0.03 +- 0.89).
- 0.10 was my chance for REPEATS before any number. The sample had been opened by SHO41, for other laws.

## The same split in SPARC (after SYN20's frozen rows, decides nothing)

- Own part +1.15 +- 0.18, average part +1.30 +- 0.44; own parts dealt to the wrong galaxies +0.04, spread 0.22. The full law beats its own average shape by 49 (3.2 errors). It holds beyond two disc lengths too (own part +1.10 +- 0.21), where the central light matters little. `../SYN20_peaks/syn20_own.out`
- **The settling rule of SHO39 is not explained away.** It has one fitted number and no action, and gains the same (+64 each). With both sizes free the fit takes +0.41 +- 0.36 of this law and +1.54 +- 0.57 of the settling rule, and gains 25 more than either.
  Beyond two lengths: +0.82 +- 0.46 and +0.51 +- 0.82. Their shapes agree within a galaxy at +0.72. So the two see much of the same thing, and neither is shown to be the whole of it. `../SYN20_peaks/syn20_rival.out`
- Nothing of the action's own field is left once this law is in (+0.05 +- 0.20).

## What it means

This law comes from an energy and does better than the round relation in real discs, and fresh galaxies do not contradict it. They do not prove it either.
A real test needs discs whose star mass is known in the centre without the rotation curve, or curves reaching past two disc lengths with gas.

Files: `syn21.py`, `syn21.out`, `syn21_mocks.out`, `syn21_shape.out`; after the run: `syn21_after.py`, `syn21_own.py`, `syn21_second.py` with their `.out`; `parts/`; `first_run_with_fault/`; `DEPARTURES.md`.
