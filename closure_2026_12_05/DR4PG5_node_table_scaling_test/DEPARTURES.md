# DR4PG5 departures (append-only; each entry committed alone before it is used)

POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (compute; before any table of this lane was built and before any bias was read)

**Seen:** only the node-histogram jobs' timing: with 6 processes beside another lane's 6-process search and a 40 GB local
model, a 4,096-sky histogram job takes about 8-10 minutes, so the 16 groups to 65,536 skies need about 5 hours before any
fit. **Change:** the ladder stops at K = 32,768 (histogram groups 0-7, sets 0 and 1); the disjoint 16,384-sky check of the
scatter scaling is not run (s(K) = s(4,096) sqrt(4,096 / K), as frozen); the words use K = 32,768 in place of 65,536
exactly as section 2's last paragraph freezes (FALLS THROUGH THE MARK: |b(32,768)| <= 0.1 + s(32,768); LEVELS OFF: both
doublings 8,192 -> 16,384 -> 32,768 change b by less than s; STILL FALLING: the last doubling lowers |b| by at least
s(16,384)). Histogram jobs beyond group 7 are stopped when sets 0 and 1 are complete.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (compute; the coordinating session's budget change, committed before use)

The ladder stays at K = 32,768 as D1 set it (no further cut). Wall budget extended from 5 to 9 hours from the first new
table. If another lane's processes finish and cores free up, up to 8 processes may run under the same floors (memory free
>= 40 %, each <= 1.5 GB resident, disk >= 156 GB decimal). Nothing else changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (after the known answer was read; before any ladder table beyond 4,096 was built)

**Seen:** the known-answer step. The 2,048- and 4,096-sky tables equal DR4PG3's / DR4PG4's bit for bit and the mutation twin
fails as it must, but the biases differ from DR4PG4's printed ones by 0.002-0.04 sigma-bar (P_TP6c +0.726 / +0.517 /
+0.363 against +0.716 / +0.514 / +0.362; K8f_TP6c +1.398 / +0.820 / +0.473 against +1.361 / +0.815 / +0.471), so the
frozen known answer read FAIL and the step stopped.

**Cause, found:** the per-sky fits of this lane are deterministic (two runs identical), and with c = 1 they equal DR4PG4's
stage-B fits exactly (max |difference| 0 on the first sky chunk). DR4PG4's stage-B script passed no companion-shift
factor, so its stage B ran at c = 1, not at its frozen c = 0.75 (`pg4_run.py` lines 276-277; the planted skies carry no
companions, so the difference is small but not zero; one K8f sky at 1,024 skies moves by 0.43 in A between the two).
This is reported to the coordinating session as a DR4PG4 finding; DR4PG4's folder is not edited.

**Change:** the known answer is read as DR4PG4 actually ran it: the 1,024 / 2,048 / 4,096 fits are redone at c = 1 and
must equal DR4PG4's stage-B fit files sky by sky (max |difference| 0) and its printed biases. The ladder, the blocks and
the words use c = 0.75 as section 1 freezes; the c = 0.75 biases at 1,024 / 2,048 / 4,096 already computed are its first
points, and both sets are printed side by side.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D4 (information line I2, added by the coordinating session after the stage-1 word was read; committed before any new sky or fit; information only, it changes no word, and no stage 2 follows in this lane whatever it shows)

**Why:** the mean over the 100 planted skies has a sampling error of about 0.11 sigma-bar, common to every K, so a level
near 0.2 is only about two of those errors from zero; the ladder alone cannot tell a table-independent bias from the luck
of those 100 skies.

**Skies (no data velocity):** 300 more planted skies per family, indices k = 100-399, with the same generators and their
natural next seeds: P_TP6c by DR4PG2's `pg2_lib.make_sky` (seed 41,000,000,000 + 3 x 10,000,000 + sample x 1,000,000 + k;
population TW0, TP6c at A = 1), K8f_TP6c by DR4PG3's `pg3_lib.make_sky3` (seed 42,000,000,000 + 5 x 10,000,000 +
sample x 1,000,000 + k; TW0, A = 2.226). Twin: 100 P_TP6c skies with seeds k = 400-499 of the same rule but the template
planted at A = 1.2 (an offset of +0.2 in A), fitted as if the truth were 1.

**Fits:** K = 32,768 and K = 4,096 TP6c tables (rebuilt from the node histograms, which this lane had deleted after the
ladder as regenerable: groups 0-7 are regenerated from the same seeds), tau = 0.001, c = 0.75, LC, as the ladder.

**Reported, per family and K:** the bias on the original 100, on the new 300 and on all 400, each with its standard error
(per-sky SD / sqrt(n)), in the 2,048-sky sigma-bar units of the ladder.

**Read in advance (per family, at K = 32,768, on the new 300 alone):** "the new 300 alone read within 2 standard errors of
zero" if |b| <= 2 SE; "the new 300 alone reproduce a positive level more than 2 standard errors from zero" if b > 2 SE;
"the new 300 alone read a negative level more than 2 standard errors from zero" if b < -2 SE. Which holds is printed; no
lane word is attached. **Twin (must show the offset):** the A = 1.2 skies, fitted at K = 32,768, must read the positive
level more than 2 SE from zero, and their mean A-hat must lie within 2 SE of 1.2 plus the new-300 P_TP6c bias in A.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
