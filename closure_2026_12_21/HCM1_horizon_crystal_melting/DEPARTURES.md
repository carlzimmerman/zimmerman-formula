# HCM1: departures from the frozen criteria (3ecf03fbe6)

## Before the audit

1. **First run failed two of its own checks** (exit 1). The search for the shortest lattice step tried only a few combinations, so thin cells gave a false 0.593; it now uses exact lattice reduction. The melting test stopped the flow at a stiffness set by hand and so returned that number; it now finds the transition only from whether defects
   take over and reads the settled stiffness just above it. No line was moved.
2. **D5** first used a looser line; it now uses the frozen 1e-10. The controls "8 pi G" and "motion energy counted" are now real checks. The dark-energy share is 0.6847, as in the campaign's other lanes.
3. **P1 against K3.** The criteria state the limit on sound without saying at which pull. While writing the Lean file it became clear that P1 breaks it for every pull above 0.155 a0 at kappa = 1/2. The criteria missed this. It is in Lean and in RESULT.md, section 3.
4. **Heat.** Weakness 5 of the criteria ("K4 is a classical result") was far too mild: at the horizon's own temperature the classical heat law fails for every wave of the sheet, the longest included (about 9 k T), and with it form B itself.
5. **K3 was called textbook.** It also takes T s as the whole inertia of the sheet, which leaves out a separate cost per site.
6. **`hcm1_after.py`** (pull, heat, loose grains, time) is not in the criteria. Its results carry no frozen word.
7. **Lean, added beyond the list:** `every_smaller_value`, `no_ceiling_without_sound`, `no_ceiling_without_melting`, `sites_per_cell`, `full_chain`, and sections 10 to 12 (pull, loose grains, time).

## After the audit (AUDIT.md: CONFIRMED WITH CORRECTIONS, theory word VOID)

The audit read the drafts as they stood; its numbers refer to corrections in its own list.

8. **Theory word VOID** (1). The draft had a placeholder there. The frozen rule asks for no broken step, and three are broken: P1 against K3; heat against quanta; "any plane lattice".
9. **"Any plane lattice" in the criteria is wrong** (2, 12). It holds for one site per cell and two motions per site. Honeycomb gives 0.760, and n sites per cell raise the ceiling by sqrt n. The exact 1/2 needs a square lattice tuned to be equally stiff in every direction. `sites_per_cell` was added to the Lean file.
10. **Heat** (3, 4). Item 4 above said "all but the longest waves" in the draft; that was wrong and is corrected. The draft also called the grains "no more classical than the sheet"; in fact the grains miss by a factor of order one, the sheet by 1e61.
11. **Time** (5, 6). The draft gave the flat-layer times as if they held for galaxies. They do not. Round infall that sticks takes 2.4 to 4.0 Gyr at g = a0, not 12 to 14. "Whatever the mechanism" is gone from the Lean comment, and NWT1 is now called a bound in the same spirit, not a wider case.
12. **Section 9** (7, 8) no longer speaks of actions without a cold component: NWT8 and NWT9 both have one. Section 8 of the criteria has the same slip. NWT8's "about five times" is with cold dark energy; both numbers are now given, with the limits and the UNREVIEWED marks of each lane.
13. **Loose grains** (9, 14). "No pull touches K3" was an assumption, not a result; it now says so, with the clash above x = 840 if the grains' own heat counts. The fine tuning of the edge and the pull a0 left over with no matter near are now part of the price.
14. **"Every galaxy pulls harder than that"** (10) was too strong. Outskirts, the lensing range and faint wide dwarfs lie below 0.155 a0.
15. **16 pi** (11): one physical input in three calculations, not three independent checks.
16. **Lean** (13): nothing links the springs' energy to the stiffnesses B and mu. The header, the comment on `full_chain` and RESULT.md, section 7, now say so.
17. **Alt** (15): T S = rho V with T = H/2 pi is textbook for empty de Sitter space, not for today's Hubble sphere. Also, the criteria say that a0 at the ceiling lies between the two footings' values. That is true for canonical only (1.006e-10); on alt it is 1.216e-10, above both.
18. **Small wording** (16): "not melted" in the table, "taken off by hand" in plain words, and the definitions behind 0.450, 0.543 and 1.447 in section 8.
19. **`hcm1_after.py`** now also prints the numbers these corrections need (counting, the longest wave, the changing horizon, tuning, round infall). They were worked out here again and agree with `audit_hcm1.out`. No earlier number changed.
20. After the corrections the three Lean files were compiled again (36 theorems). The audit had seen 35.
