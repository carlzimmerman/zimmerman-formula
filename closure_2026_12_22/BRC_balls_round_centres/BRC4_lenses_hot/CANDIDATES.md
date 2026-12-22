# BRC4 CANDIDATES: lenses, groups and clusters under "balls round the centre"

Committed alone, before this lane's first number. Rules: `../FROZEN_CRITERIA.md`. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.
**Not blind.** I had read the coordinator's `../quick_look/` (NOTE.md, lens2.py and its numbers: KRR 133 / 119, Li et al. 22.9 / 28.9 at sigma 0.05), BLW6, PKW5, NWT31 and NWT31R.

## 1. The model graded

Round systems. Mb, C = ordinary and cold matter inside r; M = Mb + C; N = G M/r^2.

- **T1:** V1 = Int_0^Mb [H(m,r) - G C/r^2]_+ dm. X = 100, reads ordinary matter.
- **T2:** V2 = Int_0^M K2(m,r) dm, K2 = [H2 - G m/r^2]_+. X = 1, reads all matter. sigma = 0.05.
- **Both added**, on top of Newton of everything. Light feels what ordinary matter feels. The cold part feels Newton, T2 and T1's reaction, -D1 G (Mb - m1)/r^2 with H(m1) = G C/r^2.
- **D for a round system.** With s = r^2/3, A = blurred density at the centre, B = -s times its second derivative per axis: D = (B/(A + X rho_mean))^(3/2). A point has B = A.
- **D's push** on matter at x: (1/2) Int dr V D n0 e^(-t/2) (2x/s) [a/2 + b - b t/2], t = x^2/s, n0 = (2 pi s)^(-3/2), b = 1/B, a = 3/B - 3/(A + X rho_mean). T1's push acts on ordinary matter and light, T2's on everything.
- **H and H2** are solved for a lone point mass with X = 0, so that pull plus push is law(b) - b, and [law(sigma N) - N]_+. K2 may not go below zero, as the frozen bracket says. Where no such K2 exists (inside the radius where T2 switches on) the leftover pull is printed.

**Readings fixed now, because the frozen text leaves them open:**

| point | decides the word | printed beside |
|---|---|---|
| rho_mean | physical mean at the system's redshift | today's mean (as the quick look) |
| rho_s in D | less the mean, as M and C (quick look's form) | mean inside rho_s, so X becomes X + 1 |
| terms | added | only the larger of the two |
| K2 | not below zero | any sign |

## 2. Halos and graders

Halos counted and shaped as BLW6 (`blw6_lib.py`: counted mass, normal concentration, cut at R200), answering by OVL1's formula with the cold part's own pull. Lens galaxies are points. Graders read only: `nwt33_lib.py` (KRR, X-COP, groups), `step3lib.py` of NWT31R (Li et al., edges, surroundings, scatter), G13a's harness through NWT31R's loader. KRR and Li are sums over lone lenses; the energy is not such a sum. Said, not cured.

## 3. Rows and word, per footing, at sigma = 0.05

Lines: KRR 73.68; Li et al. 30.58; X-COP |mean| 0.05 dex; groups at R2500 word FOLLOW; G13a |Z| 2 in both h cells at f* 0.034.
- **JOINS:** all five pass.
- **DOES NOT JOIN:** the energy fails a row that the same halos pass without any law, or it fails both lens rows.
- **JOINS BUT FOR (named):** otherwise.

If a printed-beside reading changes the word, RESULT.md says so in its first lines.

## 4. Questions

1. The five rows, added and larger-only; what the push and the solved H, H2 change against the quick look, step by step.
2. sigma 0.02 to 0.16 in steps of 0.005. Range passing Li; lowest KRR; one sigma for both rows and both footings or not. sigma set on Li alone (its lowest chi2) and KRR read as a forecast, and the other way round.
3. **Is a law needed?** Arms: no law, T1 alone, T2 alone, both. Set-ups: (A) BLW6's; (B) concentration 0.8; (C) halo on to 4 R200; (D) soft edge; (E) soft edge with simulated surroundings added; (F) the same with scatter in halo mass; (G) surroundings put inside the balls. Per set-up:
   - NEEDED: the halos alone fail a row that the energy passes, and are worse by 9 or more in KRR.
   - NOT NEEDED: they pass every row the energy passes and are not worse by 9.
   - UNDECIDED: otherwise.
   Overall NEEDED or NOT NEEDED only if the same in all set-ups. **sigma counted as fitted:** the halos alone then get one free number too (all halo masses times one factor, 0.6 to 1.6), and the same rule is read again.
4. Residuals of KRR by mass bin and radius. **Would another far law cure it?** With halos held, T2's pull is linear in K2. K2 is replaced by a free function of N (about 12 knots, not below zero; then any sign) and KRR is brought to its least. If the least stays over 73.68, no far law of this kind cures it. Repeated with all lens masses moved by -0.2 to +0.2 dex. The gate and its masses are not changed.
5. Pull added by T2 in groups and clusters at R2500, R500, R200, 2 R200; G13a at several sigma.

## 5. Checks

Law alone (T1, no cold, X = 0): KRR 127.03 / 95.08, Li 74.0 / 58.7. Halos alone: 433.2, 101.7, X-COP +0.022, groups -0.111 +- 0.055. Quick look's 133.4 / 119.2 and 22.9 / 28.9 with its own simplifications in my code. A lone point gives the law. Pulls equal differences of the energy. MUTATE: a0 times 2; the law-alone control must fail, exit 1.
Not re-tuned: the power 1/2, the blur s = r^2/3, X = 100 and 1, L = 30 pc.

## 6. Odds, now

KRR passes 0.02; Li passes 0.55 / 0.45; X-COP 0.9; groups FOLLOW 0.3; G13a 0.85. JOINS 0.01, JOINS BUT FOR 0.7, DOES NOT JOIN 0.29. Law needed: NEEDED 0.15, UNDECIDED 0.7, NOT NEEDED 0.15. A free far law passes KRR at the gate's masses 0.25.

Termination line: BRC4; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
