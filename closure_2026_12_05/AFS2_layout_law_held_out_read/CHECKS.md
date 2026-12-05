# AFS2 checks: the incumbent against the record, and the known answers

> A formula that holds out is a description of these data, not a theory and not a replacement of rules 5 and 6; the adopted rules change only by the owner's dated decision. POST HOC in design (criteria written after AFS1's real read was seen). G0, G1, G4, G5, G8, G9, G14 are NOT COMPUTABLE FROM A FORMULA. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing.

## canonical

Known answer (a): incumbent (AFS1) 0.2178, bare law 0.1737 against (0.2178, 0.1737) -> PASS

| class | record | AFS1's incumbent | reproduced | action |
|---|---|---|---|---|
| SPARC | {"record": 0.054087} | {"afs1": 0.054087474136463115} | True | kept |
| XCOP | {"record": 0.0185} | {"afs1": 0.15535967820740684} | False | EXCLUDED from the incumbent comparison |
| LT | {"record": -0.02515} | {"afs1": -0.025202408210827414} | True | kept |
| DSPH | {} | {"median_abs_diff": 0.009469891436840856, "mean_diff": 0.06458948694754232} | True | kept |
| KIDS | {"record_mean_sh": -0.133, "record_worst": -0.635, "pd1_mean_sh_on_its_59": -0.13316262590253672, "pd1_worst_on_its_59": -0.6345386948807843, "pd1_mean_sh_on_afs1_rows": -0.13316262590253672} | {"afs1_mean_sh": -0.5443440740878013, "afs1_worst": -1.4121485271351641} | False | PD1 kids() per point (its z = 0 share table), reproduces the record |
| HUD | {"record": -0.647} | {"afs1": -0.6465717644655535} | True | kept |
| ELL | {"record": 0.21} | {"afs1": 0.20988799714333115} | True | kept |

Incumbent's held-out loss, all seven classes: AFS1's 0.2178 -> as used here 0.1570 (bare law 0.1737); per class as used: {"SPARC": 0.0318, "XCOP": 0.0728, "LT": 0.0724, "DSPH": 0.3283, "KIDS": 0.1518, "HUD": 0.4284, "ELL": 0.0136}

Known answer (b), planted E = 0.2 sw(2 (lm + 1)) on synthetic held-out targets against the bare law: D -0.0109, bootstrap 97.5 % -0.0046, G 0.0109 vs permutation 97.5 % W 0.0119 / X 0.0082 -> NOT DETECTED
Known answer (c), noise twin: D -0.0049, bootstrap 97.5 % +0.0066, G 0.0049 vs W 0.0049 / X 0.0049 -> DOES NOT HOLD OUT (as required)

## alt

Known answer (a): incumbent (AFS1) 0.2178, bare law 0.1681 against (0.2178, 0.1681) -> PASS

| class | record | AFS1's incumbent | reproduced | action |
|---|---|---|---|---|
| SPARC | {"record": 0.053718} | {"afs1": 0.05371797229149055} | True | kept |
| XCOP | {"record": 0.0096} | {"afs1": 0.14651585255899885} | False | EXCLUDED from the incumbent comparison |
| LT | {"record": -0.06403} | {"afs1": -0.06407586494432047} | True | kept |
| DSPH | {} | {"median_abs_diff": 0.012610980214016632, "mean_diff": 0.06522774818176194} | True | kept |
| KIDS | {"record_mean_sh": -0.15, "record_worst": -0.675, "pd1_mean_sh_on_its_59": -0.14977261870946926, "pd1_worst_on_its_59": -0.6754681475409885, "pd1_mean_sh_on_afs1_rows": -0.14977261870946926} | {"afs1_mean_sh": -0.5767615608885335, "afs1_worst": -1.4532365554167246} | False | PD1 kids() per point (its z = 0 share table), reproduces the record |
| HUD | {"record": -0.686} | {"afs1": -0.6861338928709138} | True | kept |
| ELL | {"record": 0.189} | {"afs1": 0.18876291230457215} | True | kept |

Incumbent's held-out loss, all seven classes: AFS1's 0.2178 -> as used here 0.1564 (bare law 0.1681); per class as used: {"SPARC": 0.0322, "XCOP": 0.0688, "LT": 0.0642, "DSPH": 0.2974, "KIDS": 0.1479, "HUD": 0.4744, "ELL": 0.0099}

Known answer (b), planted E = 0.2 sw(2 (lm + 1)) on synthetic held-out targets against the bare law: D -0.0092, bootstrap 97.5 % -0.0037, G 0.0092 vs permutation 97.5 % W 0.0100 / X 0.0072 -> NOT DETECTED
Known answer (c), noise twin: D -0.0039, bootstrap 97.5 % +0.0069, G 0.0039 vs W 0.0039 / X 0.0039 -> DOES NOT HOLD OUT (as required)

**Known answers: SOME FAIL.**

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
