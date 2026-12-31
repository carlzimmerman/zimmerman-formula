# LSS1 frozen criteria: small satellites under the rules of LTF1, with nothing changed. It is the fourth version of the joining rule, and one known answer of LTF1 was asked twice

2026-12-31. Follows [Carl's decision](../../closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it/FINAL_CHECK_DECISION.md) and [the brief J2](../../local_agent_instructions_from_fable/02_BRIEF_satellites_then_mergers.md). Committed alone, before any program of sections 2 and 3 exists and before any run in motion. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. **Alt only** (a0 1.1312e-10 m/s^2 = 3490.54 (km/s)^2/kpc). Cold dark energy, never a particle. No download.

**The question in one sentence:** under [the rules that passed LTF1](../../closure_2026_12_29/LTF1_the_final_check/RULES.md) (sha256 9546ce39...), with no rule changed, do the small satellites of the Milky Way have the weight that is measured, and do they keep it while they move through the Galaxy?

**Earlier askings.** Satellites were asked six times under earlier forms (SDR1, HPS1, FWT1, HOP1, SPS6, DSB2). Under these rules: never. This is the first.

## 0. What was seen before this page

- **Not blind for question 1.** To choose the bodies I worked out, from section 5 of the rules alone, which of the 26 satellites get cold charge. By that rough sum 12 get none, and most of the others get so little that their stars would move far slower than is measured. Question 1 is therefore asked with the lines of [FWT1](../../closure_2026_12_24/FWT1_threshold_weighs_faint_satellites/FROZEN_CRITERIA.md) of 24 December, not moved.
- FWT1's own outcome is on record: with a supply of cold charge without end the threshold gives most of the weight (measured over predicted 1.13, FRAGILE).
- **Blind for question 2.** No run in motion of any satellite under these rules has been made.
- Step 0 of the brief (two reported faults in the programs) is being counted ([program](step0_caps.py)). **If it changes LTF1's grade, this lane stops and reports that first.**

## 1. The bodies

- **Satellites:** the 26 of [SDR1's list](../../closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_list.out) (sha256 f1bcf7e0...), chosen by that lane's rule before its runs: half-light radius Rh, measured spread of star speeds with its error, stars in Msun, inner and outer radius of the orbit.
- **Host:** a galaxy by the recipe of section 5 of the rules, held still: 6.6e10 Msun, Hernquist sphere of scale 3 kpc (SDR1's host). Its cold charge lies at rest on the law out to its own edge (about 117 kpc) and there is none beyond. All of it is settled (in meetings the partner is always of kind C, with no speed, so it never "moves"). No loose charge (D_0 = 0), no other galaxies, nothing broken.
- **Three bodies for a satellite:**
  - **L, the letter (votes).** Section 5 of the rules as written: stars a Hernquist sphere, a = Rh/1.8153, cut at 60 a; cold charge at rest on the law, out to where the pull of the stars falls to E1 - D(E1). Where the stars' pull is below that everywhere, there is no cold charge.
  - **S, the same supply (beside).** The galaxies of the rules page hold (D0 + eps E1)/(E1 - D0 - eps E1) = 13.07 times the stars inside their edge. Body S has 13.07 times its stars in cold charge, laid out by the page's own formula D = max(D0, E/(1+E)) + eps E from the middle outward until that much is used.
  - **F, supply without end (beside).** FWT1's body, on record.

## 2. Question 1: the weight at rest

The spread of star speeds along the line of sight inside the half-light radius, speeds equal in all directions, from the whole pull at rest. FWT1's reading, error and count, by [its program](../../closure_2026_12_24/FWT1_threshold_weighs_faint_satellites/fwt1_weight.py) (sha256 800ff749..., read only): error = the measured one and 10 per cent of the prediction, in quadrature; G = middle of log10(measured / predicted); N3 = satellites 3 errors or more off.

- **THE RECIPE GIVES THE WEIGHT:** |G| at most 0.10 dex and N3 at most 3 (FWT1's line).
- **TOO LIGHT:** not that, and G above 0. **TOO HEAVY:** not that, and G below 0.

The word of body L is the word of question 1. Rows: stars a Plummer ball as in FWT1; speeds lower by one error; the classical nine and the faint seventeen apart. FRAGILE, with the name, if one of the first two rows gives another word.

**Known answers.** (1) FWT1's four checks pass in its program as stored. (2) Body F through this lane's driver gives FWT1's stored numbers for alt back (G within 0.005, the same N3). (3) For the galaxy "3e10" of the rules the driver's cold mass is that of LTF1's second program within 1 part in 1,000. **Sabotage, each with its own output:** the measured spreads doubled must turn a body that has the weight into TOO LIGHT; halved, into TOO HEAVY; D0 ten times larger must not give THE RECIPE GIVES THE WEIGHT for body F.

## 3. Question 2: do they keep it in motion?

**The rule:** RULES.md of LTF1, word for word, by its sha256. Nothing added. **The program:** LTF1's [second program](../../closure_2026_12_29/LTF1_the_final_check/second.py) (sha256 f011f30d...), read only. A copy in memory differs in this and nothing else, each item named in the program:
- the cluster's tables are replaced by the host's of section 1, and the cut at R = 3200 kpc, which belongs to the cluster, is taken out;
- lengths are counted in units of Rh/3, so that every satellite has the size of the rules' smaller galaxy. The numbers of the method (softening 0.3, the 10 that defines the middle, "never finer than 0.3", the shells) then shrink with the body. The numbers of the law do not change: D0, eps, b, k, 0.85, 375, 750 and 30 km/s, a sixth, 0.2, a0, G;
- the body's mass and the orbit are those of this page.

Sets P and J, each on its own. 80,000 cold bits, 8,000 stars. 5 billion years.

**Who votes.** A satellite votes if body L gives it cold charge out to at least half its half-light radius, and inside 4/3 Rh at least as much cold charge as stars. The list falls out of question 1's program before any run in motion.

**Orbits.** The orbit in this host that has the list's inner and outer radius. It starts at the outer radius, sideways; if that is beyond 300 kpc, at 300 kpc on the way in. Two draws each, and the satellite alone with the same draws.

**Reading, as in LTF1:** all mass inside 4/3 Rh, in the host less alone with the same draw, dex, mean of the last five outputs.

**Ordinary control, through the same program:** the same body with its cold bits as ordinary matter (gravity only, speeds from Eddington's formula in the whole pull), no meetings. Same orbits, same reading. **A satellite whose ordinary control falls outside the lines below is torn by the tide; it is named and does not vote.**

**The lines are LTF1's, not moved.** For each set:
- **CARRIED:** the known answers hold; on each voting satellite the mean of its draws lies from -0.035 to +0.045; at most one voting run is below -0.095 or above +0.105; set J: the shape energy a guard throws away is below 1 per cent of the push's energy at the start.
- **NOT CARRIED:** the known answers hold and that is not met.
- **NOT EVALUABLE:** a known answer or the tearing control fails, or fewer than four satellites are left to vote.

**Known answers.** K1: each voting satellite alone keeps its inner mass (mean of the draws within 0.02 dex at every output, no draw beyond 0.04); a satellite that does not is named and does not vote. K2: the copy, given the cluster's tables back and the unit 1, reproduces a graded run of LTF1 in every number over 0.2 billion years. K3: the number of own meetings in a step agrees within 5 per cent with the rule's rate worked out in kpc, Msun and km/s (this checks the change of units). K4: the middle of each satellite reaches the list's inner radius within 2 per cent. **Tearing control, which can fail:** Sculptor's body on an orbit from 80 kpc to 3 kpc must lose more than 0.1 dex, in the ordinary control and in both sets; if it does not, the program cannot see a satellite torn. **Sabotage, each with its own output:** (a) the host's settled charge counted as loose, which is one shared push as in HPS1, on Draco; (b) every bit told that the satellite does not hold it, on Sculptor; (c) the tearing orbit above. (a) and (b) must not come out as kept.

**Rows, no vote:** body F out to 3 Rh for Draco, Ursa Minor, Reticulum II and Segue 1 (the bodies the measured speeds ask for, which the recipe does not supply); the host's charge given random speeds from its pull (Jeans), so that it can "move"; twice the bits on one satellite.

## 4. The page's word, and what it may say

- **THE RULES CARRY THE SMALL SATELLITES** only if question 1 gives THE RECIPE GIVES THE WEIGHT and the set is CARRIED. Then it is a tie with ordinary halos and no win.
- **BY ITS OWN RECIPE THEY ARE TOO LIGHT** if question 1 says TOO LIGHT, whatever the motion says. That speaks against the recipe for how much cold charge a body holds, which is the same for sets P and J. It does not speak against the joining rule. The word of question 2 is then given beside, for the bodies that have charge.
- **By the brief's kill line,** a set that is NOT CARRIED here and in a blind second program is closed for bodies in motion, and no fifth version of the rule is written.
- Whether a word closes anything is Carl's to say.

**A blind second program** is owed for question 2 before its word counts ([J2B](../../local_agent_instructions_from_fable/02B_BRIEF_blind_second_program.md)). Until it is graded, no commit message of this lane carries a verdict word or a number about question 2.

**Expected.** Question 1, body L: TOO LIGHT 0.97. Question 2: P CARRIED 0.55, J CARRIED 0.45, NOT EVALUABLE 0.25.

Termination line: LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
