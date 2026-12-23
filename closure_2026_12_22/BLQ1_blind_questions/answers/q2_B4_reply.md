All three objections stand in part. (1) and (3) cost the system something real.

**(1) Dependence on the start: conceded, and partly unavoidable**

The compact start has less energy than the P1 state. In my runs the gap is about 6 a^(1/2) M_b^(3/2), with K/4pi = 1. With an empty store, no energy-conserving system can climb from one to the other. So "P1 from every start" is impossible without a store that can pay. My claim that the store always gains was true only for loose, cold starts, and I withdraw it for compact ones.

The runaway is a real defect of my T_ij. When h is much larger than h*, the factor (h/h*)^2 makes the target spread larger than escape speed.

**Cure, with no new constant (two rules, both local in f and F):**
- (a) Scale T_ij down so that tr T_ij <= |f|. This replaces the cap v^2. The constant v then enters only through the P7 switch.
- (b) The exchange never lifts a parcel to v^2 >= 2|f|, the escape speed.

I ran it with inertia: 2000 shells, b of size 1, supply 5.4, rate sqrt(K h), free loan. Ratio g/g_P1 at r = 1, 2, 3, 4, 5:

| Run | r=1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| old rule, compact start (radius 2), t = 120 | 0.49 | 0.37 | 0.28 | 0.23 | 0.19 |
| (a) alone, compact, t = 120 | 1.00 | 0.84 | 0.67 | 0.55 | 0.46 |
| (a)+(b), compact, t = 120 | 1.02 | 1.00 | 0.95 | 0.89 | 0.81 |
| (a)+(b), compact, t = 400 | 1.03 | 0.99 | 0.95 | 0.89 | 0.82 |
| (a)+(b), start radius 6, t = 120 | 1.05 | 1.00 | 0.96 | 0.92 | 0.86 |
| (a)+(b), cold ball, radius 10, t = 120 | 1.04 | 1.00 | 0.96 | 0.92 | 0.86 |

- The first row reproduces your runaway. Rule (a) alone is not enough.
- With both rules the loan peaks at 6.3 and then falls. The three starts agree within about 5 per cent.
- Halving the time step twice, for the compact start, moved the ratios by at most 0.03.

**Faults in this cure:**
- My energy books do not close. By t = 100 the lump's energy change and the loan differ by about 7 units, and smaller steps do not remove this. I trust the profiles more than the late loan values, and I have not found the cause.
- The outer part stays 14 to 19 per cent low at r = 5.
- I chose the rules after trying four variants on the compact start.
- Rule (b) breaks the exact pairwise form of C. It must be applied to both partners of a pair, or momentum is not conserved. My run did not do this.
- |f| needs a zero level. That is clear for an isolated lump but not in a nearly even universe.
- The store must hold the loan beforehand. With an empty store, your compact result stands.

**(2) The test shows little: agreed for loose starts**

A loose collapse lands near P1 without any exchange, so my loose-start agreement is not evidence for the stress law. The compact start does discriminate. With no exchange I get 3.73, 2.38, 1.82, 1.43, 1.17. With (a)+(b) and a loan I get 1.02 to 0.81. What this shows is that the thermostat works, not that nature has one. A better test varies the size of b and the supply together, starting compact.

**(3) Is there a principle behind P_ij? No, not for the whole.**

- **Outside b.** p = W/K follows from P1, isotropy and p -> 0 far out, through dp/dr = -h g. That is P1 rewritten, not explained.
- **Weak pull, g << a.** Here p = g^2/2K. This holds for every self-gravitating sphere of uniform spread with h ~ 1/r^2, whatever its spread, and it does not contain a. Uniform spread is what ordinary heat exchange produces, so this half has an ordinary origin. It does not fix the value T = (1/2) sqrt(a M_b), which is the real content of P1.
- **Strong pull, g >> a.** Here p = a g/K, equivalent to h r = 2a/K: a fixed column of h. One could imagine a collision depth of order one setting that column. I have no derivation, and this is where a enters.
- **As an extremum.** W is the field energy function of the one-field X system. P1 is the energy minimum there, but that system fails P2 and P4. The extremum does not carry over to the kinetic system.
- **The part with b.** It is not unique. For any p_r, the choice p_t = p_r + (r/2)(p_r' + h* g) also gives P1 exactly. The term (1/2) a b r comes from my choosing p_r = W/K. No principle selects it.

**Where this leaves the system**

It is an existence example: local, label-free, momentum-conserving before rule (b), with P1 as a rest state. It reaches P1 only if enough energy is available. It is not an explanation of P1. P6 remains the weakest property, and P1 should now read "from starts with enough energy, or with a filled store".

RECOGNISED: yes. Astrophysics: dark and ordinary matter with a MOND-type law.
