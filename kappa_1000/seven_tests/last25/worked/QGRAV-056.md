# QGRAV-056, Anomalous charge fixes its own vacuum energy: DEAD
A plain U(1) force never saturates, so there is no "saturation pull" to compare with the induced vacuum energy; and the induced term is not a constant.

**The chain, written out** (hbar = c = 1, M_P^2 = 1/(8 pi G))
1. Charge sum TrQ not zero. The induced term is xi = TrQ M_P^2/(192 pi^2), in string theory times g^2 (review [hep-ph/0204315](https://arxiv.org/abs/hep-ph/0204315), seen in a search extract). V = (g^2/2) (q|phi|^2 + xi)^2.
2. For phi = 0: V = g^2 xi^2/2 = rho_DE. The scalar gets the mass m^2 = g^2 q xi.
3. The pull between two charges is linear: field = g q/(4 pi r^2), acceleration g q x field/m.
4. The row wants the pull at which this saturates. **This is where it breaks.** Maxwell's energy is exactly field^2/2. The law needs W = x^2/2 + x^3/3 + ... with an upper limit D < 1. The induced term is a number and does not bend the force. No a0 appears.

**The row's quickest kill, tested fairly.** Scalars usually shift and cancel xi. That needs a scalar whose charge has the sign opposite to xi. With the cold charge alone (TrQ = q) there is none, so V survives. This kill can be dodged. Another cannot: the mechanism works through a field whose shift repairs the anomaly, and with supersymmetry its partner sets g, so xi ~ g^2 M_P^2 follows that field ("dilaton dependent", hep-ph/9804236, search extract). V then has a slope towards g = 0. "Field-independent" is false there, and whatever holds that field may add its own vacuum energy.

**What does come out.** In m^2 = g^2 q xi the strength g does drop out of ratios, as the row hopes:
- push over gravity between two charges = q/(4 pi G xi) = 384 pi^2 q/TrQ = 3,790 for one charge. The calm-charge form needs exactly 1 at weak pull.
- m = sqrt(1152 pi^2 q/TrQ) H_L = 107 H_L, a wavelength (over 2 pi) of 50 Mpc: such a charge cannot gather in a galaxy.
- g itself must be 2.3e-57 to give the measured rho_DE. With g = 1 the energy is 1.9e113 times too large. So rho_DE is not explained, only traded for g.

**Repair, once.** Let the force saturate where its field equals the induced one, field = g xi (the energies are then equal; it is also where the field could make pairs, m^2/(g q)). This is put in, not derived. Two readings:
1. a0 = the pull there = m c: kappa = sqrt(3072 pi^3 q/TrQ) = **308.6 / 255.1** for one charge.
2. a0^2/(4 pi G) = 2 V, so s = 1/2: kappa = sqrt(8 pi) = **5.01 / 4.14**.

They agree only if TrQ/q = 384 pi^2, which is also what makes push equal gravity at weak pull. Even then kappa = 5.01, ten times too large. For reading 1 to give 1/2, TrQ/q must be 3.8e5: the list of charges would be chosen for it. So the repair fails as well.

**Other tests.** *Does the vacuum push?* The energy V sits in empty space without calm charge; that is allowed, but then it is a separate piece from W. *Expansion:* V lasts only if the partner field is held. *Units:* fine.

**The large number.** 384 pi^2 = 3,790 comes in, a true loop factor. It lands on the strength of the push against gravity, where it does harm, and not on s.

**What carries the row.** The assumption that a linear gauge force has a saturation pull set by the induced term.

Numbers: QGRAV-056.py, QGRAV-056.out.
