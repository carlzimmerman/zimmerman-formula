# TSD1: the action's threshold as a surface density of stars. Does it sort the bodies that hold their charge from those that do not?

Frozen before any run that counts. Not blind: before this page was written, the stellar central surface densities of SPARC's discs and of HRC1's 15 resolved gas-rich ultra-diffuse galaxies were looked at, and McQuinn et al. 2022's 25 faint rotators were looked at roughly (speeds against the law, sizes from the Local Volume Database). What was seen: every SPARC disc lies above the line, most of the 15 lie below it, and several faint rotators with dense stars are slow. This page is written knowing that.

## The rule (one rule, no class set by hand)

FCR1's rule: cold charge is bound only at a body's first collapse, as 5.41 times the ordinary matter that came in with it; gas that joins later brings none. FCR1 left one step set by hand: which gas-rich bodies got their gas without charge. This page puts in the action's own threshold in place of that step:

*A body binds its patch's charge at first collapse only if the stars it made there pulled past the threshold of the action: 2 pi G Sigma0\* >= g_thr, where D0 = 0.08/1.08 and g_thr = D0/(1 - D0) a0 = 0.08 a0.*

- Sigma_thr = 0.08 a0 / (2 pi G): **10.34 Msun/pc^2 on alt, 8.55 on canonical.** No number is fitted; D0 is CAN1's, set by hand in December.
- **Lit** (Sigma0\* >= Sigma_thr): the body holds its patch's amount (PAM1: 14 to 33 times its ordinary matter), which is more than the law needs at any measured radius, so it is on **the law**.
- **Unlit** (Sigma0\* < Sigma_thr): it holds only FCR1's amount for these bodies, **Q = 5.41 M\***, law-shaped out to where it runs out (FCR1's `v_capped`). This part comes unchanged from FCR1's T2.

Sigma0\* is the central surface density of the stellar disc:
- SPARC: 0.5 times SBdisk (3.6 micron, Lelli 2016).
- HRC1: M\* / (2 pi R_d^2), using HRC1's own M\* and R_d.
- McQuinn 2022: M\* (3.6 micron, their Table 1) times 0.448 / r_half^2 (the exponential disc: R_d = r_half / 1.678), with r_half from the Local Volume Database (`real_research/data/dsph/`), matched by name or by listed alias. Bodies with no r_half are left out of T1 and T2 by name.

## Samples

- **S**: SPARC discs with Vflat > 0, R_HI > 0, Q < 3 and i >= 30. V = Vflat at R = R_HI; M_b = 0.5 L + 1.33 M_HI.
- **H**: HRC1's resolved gas-rich ultra-diffuse galaxies (`closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv`) with R_d. V, R, M\*, M_HI and i are HRC1's.
- **M**: McQuinn 2022's faint rotators that have an r_half. V = V_cor at R = R_max (their Table 2); M_b = M\* + 1.33 M_HI (their Table 1). Bodies also in S are kept in both samples and named.

## Tests and words (on each footing; footings never pooled)

**T1 (the sort).** A body is *seen lit* if V / V_law >= 0.80 at its R, and *seen unlit* otherwise. It is *called lit* if Sigma0\* >= Sigma_thr. Pool S, H and M.
- **SORTS:** at least 85 per cent of the seen-lit and at least 85 per cent of the seen-unlit are called right.
- **HALF SORTS:** at least 70 per cent of each.
- **DOES NOT SORT:** otherwise.
The same shares are also printed for each sample alone (no vote).

**T2 (the one rule against the law).** Chi-square on log V for each sample, with the rule, the law and Newton. The error is FCR1's: speed, tilt, and a floor of 0.04 dex. For SPARC the tilt error is eInc; for M it is e_i of McQuinn's Table 2.
- **ONE RULE HOLDS:** all three hold at once:
  - on S, rule <= 1.1 x law;
  - on H, rule <= law / 2;
  - on M, rule <= law.
- **ONE RULE BREAKS ON (list):** otherwise, naming each sample that fails its line.

## FRAGILE rows (a word that turns in any row is FRAGILE)

1. Stellar mass-to-light at 3.6 micron of 0.35 and 0.65 in place of 0.5. This applies to SPARC's Sigma0\* and M_b, and scales McQuinn's M\* by the same ratio to 0.5.
2. HRC1's M\* halved and doubled (Sigma0\* and M_b).
3. The seen-lit line at 0.70 and 0.90 in place of 0.80 (T1 only).
4. Sample M left out (T1 and T2 on S and H alone).

## Checks

- **K1:** Sigma_thr computed in SI (a0 in m/s^2, G, pc, Msun) agrees with the program's value to 1e-6.
- **K2:** FCR1's `v_capped` gives Newton at Q = 0 and the law at an unbounded Q.
- **K3:** the SPARC cut gives the 121 discs seen before this page.

## Sabotage (must bite)

- **X1:** Sigma_thr times 3. T1's word must turn on both footings.

## Departures

A fault of the program found after a run goes into DEPARTURES.md before any rerun, and every line that moves is shown.

Not blind. At rest. One program. Stellar masses come from two methods (3.6 micron for S and M, optical for H); FRAGILE rows 1 and 2 stand for that. Satellites and dwarf spheroidals are not tested here: their stars are old and their first collapse was early, so present Sigma0\* is at most a lower bound of what their first body had.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
