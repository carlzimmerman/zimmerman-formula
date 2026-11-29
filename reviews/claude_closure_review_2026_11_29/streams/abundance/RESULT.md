# Can a neutron reaction fix the clock abundance?

Nuclear masses can constrain the energy transferred to the clock per baryon to **0.17%** without using a cold abundance. They do not fix how many baryons transfer. For the single-neutron route tested here, the measured nuclear thresholds, the native clock pressure and an ordinary post-nucleosynthesis helium inventory yield a **conditional upper bound of 3.08** on the late cold-to-visible mass ratio. This even allows conversion of all the hydrogen. A different low-temperature limit can select an absolute density of clock charge. It does not select a universal ratio.

## The extra interaction and its laboratory test

Consider the homogeneous timelike branch of the quadratic clock, with proper bare shift charge d, Q=1+kd and energy density d+kd²/2, k=4πG/μ_K²>0. Use natural units. Postulate that a neutron can transfer one baryon number into the clock while emitting a photon and a light neutrino. A possible low-energy operator is proportional to exp(iEτ) times ν̄ σ^{μν} n F_{μν}, plus its conjugate. The phase raises the clock momentum by E when the neutron is removed. A compensating baryon phase rotation preserves total baryon number, so the clock-carried baryon number density is x=d/E. The corresponding chemical energy per baryon is E Q. The photon and neutrino can share energy while conserving momentum. This is an effective interaction with an undetermined coefficient, with no UV or rate calculation here. PAPER70 itself couples ordinary matter minimally and contains no such neutron operator. Compactifying the clock would quantize multiples of E once its period was fixed; the period is also an extra assumption.

Assume the laboratory clock is at its Q=1 vacuum, free-neutron transfer is allowed, and transfer from stable beryllium-9 to two helium-4 atoms is kinematically blocked. With negligible neutrino mass the measured neutral atomic masses give

    M(⁹Be)−2M(⁴He) ≤ E < m_n,
    937.992725 ≤ E < 939.565422 MeV.

Both sides of the nuclear threshold have four electrons. Using the final two alpha particles accounts for the instability of beryllium-8. The energy difference is fixed independently of any halo or CMB fit. Nuclear longevity could instead result from suppression of the matrix element. Also, at a general laboratory clock value the experiment constrains E Q_lab. The numbers below use Q_lab=1. This adapts a nuclear dark-decay kinematic argument to a field absorbing conserved charge; it assumes no new dark particle. [NIST isotope masses](https://pml.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii) · [CODATA](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf) · [Fornal & Grinstein](https://doi.org/10.1103/PhysRevLett.120.191801)

## A finite-temperature equilibrium test

With photon and neutrino chemical potentials zero, an interior equilibrium requires μ_n=EQ. At x=0, the free-energy derivative for loading a unit of clock baryon number is E−μ_n. Positive loading therefore requires μ_n≥E_min, independently of the matrix element and the initial partition. Finite positive k makes the requirement stronger. For free neutrons and antineutrons the required net number density at the most favorable chemical potential is

    n_req(T) = π⁻² ∫ p² [f((√(p²+m_n²)−E_min)/T)
                        −f((√(p²+m_n²)+E_min)/T)] dp,   f(y)=1/(exp(y)+1).

As a generous bound on the available free neutrons, allow *all* reference baryons to be neutrons, and overestimate the ideal radiation entropy by s=(2π²/45)10.75 T³ over 0.02–2 MeV. The reference Y_B=8.4254×10⁻¹¹ follows from the primordial-deuterium standard-BBN inference 10¹⁰η=5.931±0.051 with the authors' specified nuclear rate and ideal s/n_γ=7.040. This is a conditional radiation-era abundance, independent of a late cold fit. An altered BBN history or large lepton chemical potential needs another calculation. [Cooke, Pettini & Steidel, eq. 11](https://arxiv.org/pdf/1710.11129#page=14)

| Plasma temperature | n_req / maximum available at Y_B | Same, allowing 10 Y_B |
|---:|---:|---:|
| 50 keV | 18.0 | 1.80 |
| 80 keV | 1.18×10⁶ | 1.18×10⁵ |
| 100 keV | 4.31×10⁷ | 4.31×10⁶ |
| 800 keV | 1.72×10¹² | 1.72×10¹¹ |

The first crossing in the exact ideal-gas calculation is 45.61 keV, or 49.04 keV for the tenfold supply. A conservative analytic check uses √(p²+m²)≤m+p²/(2m), f≥exp[−(E_p−μ)/T]/(1+exp[−(m−μ)/T]), and the antiparticle upper bound exp[−(E_p+μ)/T]. Throughout the interval the resulting lower bound is 0.499999×2(m_n T/2π)^{3/2} exp[−(m_n−E_min)/T]. Its ratio to the available density increases to a single maximum and then decreases. It exceeds unity from 46.59 keV (50.18 keV in the tenfold case) through 2 MeV. Falling below a necessary density threshold does not produce a neutron reservoir or establish an actual reaction rate.

## Pressure and the helium budget

A rest neutron depositing its energy in a homogeneous clock requires E Q≤m_n. Even for a freely moving neutron of momentum p, the escaping massless products must carry that momentum, so the energy available to the homogeneous field is at most √(p²+m_n²)−|p|≤m_n. The same inequality holds for dilute thermal chemical equilibrium with μ_n≤m_n and zero lepton chemical potential. It gives an absolute proper number capacity

    x ≤ (m_n/E−1)/(k E).

On an expanding homogeneous background isolated decays from initially empty storage cannot push the density through this bound. Once reactions stop, dilution reduces it. External work, plasma-assisted reactions driven out of equilibrium, a preloaded clock above capacity, spatial clock excitations or a changed clock action can evade this statement.

At 10 keV, using E_min and *only the photon contribution* to entropy to maximize x/(Y_B s), the upper limits are 4.61×10⁻¹³, 7.40×10⁻⁹ and 9.27×10⁻⁴ for the repository reference μ_K of 198.25, 25,120 and 8.89×10⁶ Mpc⁻¹. Hence the tested storage channel can carry very little by the end of ordinary nucleosynthesis, even at the most permissive listed scale.

Let f₄ be the fraction of the then-visible baryon number locked in helium that subsequently survives, and let u=x_pre/b_visible at that epoch. Assume negligible late stiff energy and no external destruction of that protected helium. Give every remaining baryon to the clock, even those in hydrogen. Baryon counting gives the rate-independent bound

    R_late ≤ m_n (1−f₄+u) / [(M(⁴He)/4) f₄].

The denominator uses the actual 932.10033 MeV per baryon of the remaining neutral helium. With u≤0.000928, f₄>0.15721 suffices to exclude 5.41 **for this route**. Applying the standard-BBN helium fit at the deuterium reference η gives f₄≈0.24679 and R≤3.081; even f₄=0.20 gives R≤4.037. This is a conditional number-budget test of a post-BBN conversion. If conversion changes the deuterium-to-hydrogen abundance used for calibration, or materially alters nucleosynthesis or later helium survival, one must recompute the inference; the formula in f₄ and u still applies. A large conversion of hydrogen would itself change the measured light-element ratios. [Cooke et al., standard-BBN relation, eq. 13](https://doi.org/10.1088/0004-637X/781/1/31)

## Can a genuinely equilibrated low-temperature phase select a fraction?

In full dilute zero-temperature equilibrium permitting nuclear assembly, each unit in the clock costs at least E_min. A neutral helium atom costs 5.8924 MeV *less per baryon* than this minimum. If the reactions and lepton reservoirs allow conversion to neutral helium, a mixture containing positive clock storage can lower its energy by that conversion. Full equilibrium thus favors ordinary baryons in this comparison. This compares ground states; it asserts no helium formation rate.

Alternatively freeze nuclear assembly, keep neutral hydrogen and the clock, and allow the effective inverse-beta and neutron transfer channels to equilibrate, with escaping light products carrying negligible chemical potential. For total number density B, minimize the zero-temperature energy

    ℰ(x) = M_H(B−x)+E x+k E²x²/2,          0≤x≤B.

This yields x=min[B,max(0,(M_H−E)/(kE²))]. Below M_H=938.783075 MeV an interior equilibrium pins the absolute density and Q=M_H/E. For a conserved expanding B∝a⁻³ the fraction changes until all available hydrogen has transferred. Above M_H the minimum is x=0. Requiring kinematic stability of hydrogen also selects this latter case. At fixed k and B, two E values at the midpoints of the independently allowed subintervals on either side of M_H predict fractions 1/2 and zero in the supplied counterexample. Both obey the beryllium and neutron requirements. An analytic minimizer and independent numerical minimization agree. At fixed E in the coexistence regime, changing B alone also changes the fraction, and an initial fluctuation in B does not induce a proportional fluctuation in x on a common-state slice. Away from equilibrium, changing the portal rate changes when the partition freezes.

Thus the neutron threshold almost fixes an energy and gives observable composition and temperature tests. Neither quantization of charge, equilibrium nor the measured nuclear thresholds give a deformation-invariant positive ratio near 5.41. The adopted action has no mechanism for this transfer.

**Reproduction.** Run `python3 -B check_neutron.py` in this directory with SciPy. The output records the script hash, versions, numerical thresholds, both equilibrium controls and the source URLs. No cold-density estimate enters the computation of the allowed energy window, free-neutron density, capacity, or helium budget.
