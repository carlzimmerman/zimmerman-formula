# DR4UG1 result: one combined gamma from all Gaia DR4 pairs, with an empirical error

**Headline (POST HOC, information only; never a registered result).** Combination (iv): random effects over 8 equal-count
Galactic sky regions of all 20,527 pairs, each region against its own conditioned Newton reference, with the largest
extra scatter found in any split family added to every region.

| footing | Delta = gamma-hat - Newton ref | gamma-equivalent | from Newton | from slight-boost ceiling | from registered 250 pc | from bare-law band | word |
|---|---|---|---|---|---|---|---|
| canonical | **+0.109 +- 0.047** | 1.109 | +2.32 sigma | +0.77 sigma (0.0725) | -0.66 sigma (0.140) | -1.13 sigma (0.161-0.181) | **UNDECIDED** |
| alt | **+0.102 +- 0.037** | 1.102 | +2.75 sigma | +0.33 sigma (0.0900) | -1.52 sigma (0.159) | -2.40 sigma (0.192-0.227) | **UNDECIDED** |

These words change no registered word. The 250 pc labels stay UNDECIDED and DR4CS1 stays UNDECIDED on both footings.
Nothing is adopted. kappa = 1/2 FITTED. Footings never pooled. Criteria `FROZEN_CRITERIA.md` (5de71d8a84, committed alone
before any script or number). Departures `DEPARTURES.md` (D-UG1-01). All numbers are in `ug1_data.out` and
`ug1_result.json`; mocks in `ug1_mocks.py` (e6432f718f).
ABOVE NEWTON needed at least 3 sigma. CONSISTENT WITH NEWTON needed less than 2 sigma from Newton and at least 2 sigma
below the registered 250 pc value. Neither is reached on either footing. The targets are shown in Delta space as target
minus 1. Planted mocks recover them almost unchanged (ceiling 0.072 / 0.088, 250 pc size 0.137 / 0.158), so the sigma
distances barely move on the recovered scale.

## Plain-language summary

Taking every DR4 pair at once, the wide binaries move about 10 % faster than the Newton mocks predict, on both footings.
The honest error on that number is about 0.04-0.05, not the 0.024 a single fit on all pairs reports. Sub-samples cut by
distance and by magnitude scatter more than their own errors allow, by about 0.1 in gamma (canonical) or 0.07 (alt). So
the combined value sits 2.3-2.8 sigma above Newton. It sits within 1 sigma of the slight-boost ceiling. It sits below the
registered 250 pc value by 0.7-1.5 sigma. It sits below the bare law's band by 1.1-2.4 sigma. That is not enough to
choose between Newton, the slight boost and the 250 pc size, so the word is UNDECIDED. No single sky region or distance
slice drives the number. The mocks hold no hidden companions or chance pairs, so the Newton reference leaves out the
population earlier lanes tied to RUWE. Part of the excess above Newton may come from that population rather than from
gravity. This lane cannot separate the two.

## 1. Extra scatter between sub-samples (frozen fit, each subset against its own conditioned reference, R = 64)

| family | canonical chi2 / dof (p; mock-null p) | tau | word | alt chi2 / dof (p; mock-null p) | tau | word |
|---|---|---|---|---|---|---|
| D distance (7 slices) | 20.3 / 6 (0.003; 0.000) | 0.107 | SCATTER EXCEEDS ERRORS | 11.8 / 6 (0.066; 0.047) | 0.068 | SCATTER WITHIN ERRORS |
| S sky (8 regions) | 5.2 / 7 (0.63; 0.56) | 0 | SCATTER WITHIN ERRORS | 6.3 / 7 (0.50; 0.38) | 0 | SCATTER WITHIN ERRORS |
| G fainter-star G (3) | 12.3 / 2 (0.002; 0.000) | 0.102 | SCATTER EXCEEDS ERRORS | 7.9 / 2 (0.020; 0.016) | 0.073 | SCATTER EXCEEDS ERRORS |
| W RUWE (3) | 5.4 / 2 (0.067; 0.016) | 0.059 | SCATTER WITHIN ERRORS | 4.0 / 2 (0.14; 0.062) | 0.044 | SCATTER WITHIN ERRORS |
| A angular separation (3) | 0.9 / 2 (0.64; 0.67) | 0 | SCATTER WITHIN ERRORS | 1.5 / 2 (0.48; 0.45) | 0 | SCATTER WITHIN ERRORS |

tau_emp = 0.107 canonical (distance) and 0.073 alt (magnitude). Pattern: the middle magnitude tercile is high (+0.22 /
+0.19) and the other two sit near +0.0-0.07. The top RUWE tercile is high (+0.20 / +0.20) against +0.05-0.09 for the two
lower terciles. The distance slices reproduce DR4NF1's up-and-down pattern. The sky regions agree with each other within
their errors. The distance family was seen before freezing (disclosed), and it sets the canonical tau_emp.

## 2. The four combinations (Delta, per footing)

| combination | canonical | alt |
|---|---|---|
| (i) two registered samples, registered total errors | +0.090 +- 0.032 | +0.097 +- 0.033 |
| (ii) (i) + tau_emp^2 on each sample | +0.103 +- 0.083 | +0.108 +- 0.062 |
| (iii) one fit on the union (statistical) | +0.092 +- 0.024 (gamma-hat 1.0750, ref 0.9834) | +0.095 +- 0.024 (1.0800, ref 0.9847) |
| **(iv) headline: random effects, 8 sky regions, tau_emp** | **+0.109 +- 0.047** | **+0.102 +- 0.037** |
| (iv-DL) the same with the sky family's own tau (= 0) | +0.102 +- 0.027 (HK 0.023) | +0.097 +- 0.027 (HK 0.025) |

Inputs to (i): Delta_250 = +0.140 / +0.159 (registered 1.1375 / 1.1575 minus this lane's 250 pc reference 0.998 / 0.999);
Delta_shell = +0.073 / +0.066 (DR4CS1's registered values). Every central value lies between +0.09 and +0.11, so the
choice of error carries the whole difference. With the sky family's own scatter (zero), (iv-DL) would sit 3.8 / 3.7 sigma
above Newton. The frozen headline adds the larger distance and magnitude scatter instead, and that keeps it at 2.3 / 2.8
sigma. Which error is right depends on whether the distance and magnitude scatter is a random effect that also acts
between sky regions (headline) or a structure that sky regions average over (iv-DL). This lane does not settle that.

## 3. Leave-one-out

- Headline without each sky region: +0.091 to +0.119 canonical, +0.088 to +0.118 alt. No region moves it by more than
  sigma / 2. Region 0 (north, lowest l) is the highest (+0.28 / +0.25) and the one whose removal lowers the headline most.
- (iii) without each distance slice: +0.070 to +0.124 canonical, +0.077 to +0.127 alt (full +0.092 / +0.095). Three or
  four slices each move it by more than sigma_iii / 2: removing 250-310 pc lowers it, and removing 375-440 pc raises it.

## 4. Power

The model is sigma^2 = s1^2 / N + tau_emp^2 / K, with s1 = 3.7 / 3.8 per region, tau not shrinking, and the target
sigma = ceiling / 3 = 0.024 / 0.030:
- Canonical: with 8 sky regions no N separates Newton from the ceiling at 3 sigma. It needs K >= 20 independent
  sub-samples. N = 61,000 pairs at K = 32 and 28,000 at K = 128.
- Alt: N = 61,000 at K = 8, 20,000 at K = 32 and 17,000 at K = 128.
- Statistics only (no extra scatter): N = 19,800 / 12,900. The present 20,527 pairs would already be enough, so the
  sub-sample scatter, not the pair count, is what stops a decision.
- Context: the DR5 pre-registration expects about 15,000-20,000 clean pairs and calls for sigma_sys under control. These
  numbers say that DR5 decides only if the cause of the distance and magnitude scatter is found and removed, or if it
  shrinks with the cleaner subset.

## Twins and second path

- T1 planted uniform boost (1.1375 / 1.1575): sky family EXCEEDS in 3.1 % (canonical) and 10.9 % (alt). Mean (iv) vs
  (iii): +0.133 vs +0.137 and +0.153 vs +0.158. PASS canonical. **FAIL alt**: 10.9 % against the frozen <= 10 %, by one
  realisation in 64. Recovery is unbiased on both.
- T2 Newton sky: |z| < 2 in 100 %, ABOVE NEWTON in 0 %, mean z -0.03 / -0.04. PASS both.
- T3 sky-dependent systematic (1.25 on half the sky): EXCEEDS in 96.9 % on both footings. PASS both.
- T4 mutated region (1.40 in region 0): caught in 92.2 % / 89.1 % (mean z 5.0). PASS both.
- Second path: the frozen pipeline CLI on copies of each region and of the union gives the headline at +0.110 / +0.099,
  against +0.109 / +0.102 on the fast path. PASS both. CLI union 1.0775 / 1.0825 against fast 1.0750 / 1.0800.

## Caveats

- POST HOC. The distance scatter was known before freezing, and it sets the canonical error. The headline choice and
  tau_emp rule were fixed before any combined number.
- tau_emp is the largest family tau, applied without shrinking: deliberately conservative. With 3 terciles a DL tau is
  itself very uncertain.
- The mock Newton references contain no hidden companions, chance pairs or the population that makes r_b high. So Delta
  measures "above companion-free Newton mocks", not "above Newton plus a realistic contaminant population". Earlier lanes
  tie the excess level to RUWE and motion change, and the top RUWE tercile is high here too.
- Identity off by 1-3 grid steps from the bootstrap rng order (D-UG1-01). The terciles are not independent across
  families (each family re-partitions the same pairs). Footings are never pooled; statistical and empirical scatter only.
- No line here says the data confirm, support, rule out or close anything.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
