# HCM1: a ceiling on kappa from a crystal sheet at its melting point. Frozen criteria

Written and committed alone, before any script or Lean file of this lane. Third swing after NXI1 and HBI1, on Carl's request (2026-12-21) to let the adopted theory change if that fixes kappa near 1/2.
Information only; adopts nothing; no gate word moves; **kappa = 1/2 stays FITTED whatever comes out**. a0 = kappa c sqrt(G rho). Footings are never pooled.

## 1. Question

Form B carries three fitted numbers: kappa, 5.41 and L*. Can its equations stay as they are while kappa stops being free, through one statement about empty space that does not contain kappa?

**What changes in the theory:** no field equation. a0 is no longer a free constant; the statement below limits it.

## 2. Premises

| | premise | status |
|---|---|---|
| P1 | Empty space has a two-dimensional crystal sheet. A pull g multiplies the sheet's elastic energy by 1 + g/a0. The law's extra energy is the change this makes in the sheet's equilibrium free energy, beyond first order | **postulate** |
| P2 | The sheet belongs to the cosmic horizon, and its free energy counts evenly through the volume inside (the volume rule of Verlinde 2016) | **postulate** |
| P3 | The sheet is as stiff as relativity allows | **postulate**, needed only for "equals", not for "at most" |
| P4 | The sheet is at its melting point | **postulate**, needed only for "equals" |
| K1 | The law has no linear answer at zero pull (form B's own deep limit) | adopted theory |
| K2 | Horizon entropy A/4G, temperature H/2 pi, so T S = rho V for the volume 4 pi R^3/3 | textbook |
| K3 | Sound in the sheet is not faster than light: B + mu <= enthalpy per area = T s (no conserved charge) | textbook |
| K4 | A two-dimensional crystal exists only if Y b^2 >= 16 pi k T (Kosterlitz, Thouless, Halperin, Nelson, Young; measured in colloids, PRL 93, 255703) | textbook |

B, mu, Y: two-dimensional bulk, shear and Young's modulus. b: lattice step. a_c: area per site. s: entropy per area.

## 3. What follows (worked by hand before this file)

1. A classical harmonic sheet of N sites has 2N sideways motions. Stiffening all of them by 1 + x costs N k T ln(1 + x). Taking off the first-order part leaves -N k T [x - ln(1 + x)]. With x = g/a0 this is exactly the extra energy in form B.
2. K1 then gives a0^2 = 4 pi G N k T/V. With K2: kappa^2 = 4 pi N k/S. Temperature and hbar drop out.
3. Y = 4 B mu/(B + mu) <= B + mu <= T s. With K4: s b^2 >= 16 pi k. **A sheet needs at least 16 pi units of entropy per b^2.**
4. kappa^2 = 4 pi k/(s a_c) <= (1/4)(b^2/a_c). The two 4 pi cancel. No plane lattice has a_c below (sqrt 3/2) b^2.

| case | kappa |
|---|---|
| **any plane lattice, any stiffness, any melting: at most** | **(1/2)(4/3)^(1/4) = 0.5373** |
| P3 and P4, triangular lattice | equals 0.5373 |
| P3 and P4, one site per b^2 | equals 1/2 |
| P4, triangular lattice with nearest-neighbour springs (B = 2 mu), sound at c | equals 0.5066 |

## 4. This is not blind

- kappa = 1/2 means rho c^2 = 16 pi x a0^2/(4 pi G). That was known first. The melting number was then recognised by looking for a known constant equal to 16 pi. **So landing on 1/2 is no evidence.**
- Measured values known beforehand: LCK3 five-set mean 0.456 +- 0.053 canonical, 0.377 +- 0.044 alt; SHO15 0.533 +- 0.087 and 0.441 +- 0.072; CFG493 0.417 +- 0.095 and 0.345 +- 0.078.
- Other ideas tried by hand in the same sitting (kappa): one equal share of the vacuum energy per kind of particle 0.485, 0.479, 0.462, 0.456 (0.331 with supersymmetry; 0.34 with the other factor of 2); one equal share per e-fold of size between the Planck length and the horizon 0.423 or 0.299;
  dark energy and the law from the same vacuum modes 1.77 or 2.31; fluctuations of the P field 0.342; defect pairs pulled apart without heat 1.0 or 0.5; the Gross-Witten-Wadia matrix model (its energy function is exactly form B's) 5.01 or 2.89; the cosmic baryon share 0.4515 and 0.430; the vacuum's Jeans length 0.564;
  1/sqrt(2 pi) 0.399; the largest black hole in de Sitter space 0.557 or 1.67. About half land between 0.40 and 0.56. So the class is **MENU**.
- Counting the sites' motion energy as well doubles N: the ceiling becomes 0.760.

## 5. Weaknesses stated in advance

1. Nothing known says that a horizon is a crystal.
2. A pull near a star cannot reach the horizon and return in time, and anything at the de Sitter temperature answers in more than 100 Gyr. So P1 cannot be the working mechanism inside a galaxy. It is a statement about equilibrium that fixes a constant; the law in galaxies stays form B's field.
3. K1 forces the sheet to answer a pull about 5.8 times more strongly than Unruh's temperature formula would.
4. Dark energy itself cannot be this sheet: a solid with pressure -rho has no inertia, so no stiffness is allowed.
5. K4 is a classical result.

## 6. Tests and words

- **C (mathematics).** Every step of section 3 in Lean 4 with the pinned Mathlib, no unproved step, standard axioms only. This includes 16 pi itself from the energy of a defect pair, and the lattice inequality. Wrong twins must fail and must be proved false.
- **D1 (ceiling).** The five data sets of LCK3 and their mean. BROKEN if any canonical value minus two of its errors is above 0.5373; else BELOW THE CEILING. Alt is printed with its own word.
- **D2 (at the ceiling).** Is the canonical mean within two errors of 0.5373, and of 1/2? Yes to both: AT THE CEILING ALLOWED. Alt printed.
- **D3 (16 pi).** Integrate the melting equations for at least five core energies. The stiffness at the transition must be 16 pi within 2 %.
- **D4 (defect energy).** From the stress field of a dislocation: equilibrium holds, the closure gap is b, the energy per e-fold is Y b^2/8 pi. Exact algebra.
- **D5 (law).** A small triangular lattice of springs: the free-energy change from its mode determinant equals form B's function to 1e-10.
- **Gates.** At kappa = 1/2 nothing changes. At 0.5373 a0 lies between the two footings' values, which are both graded; no gate is graded again here.

**Theory word:** CONDITIONAL CEILING if C, D3, D4 and D5 pass and the independent audit finds no broken step; VOID otherwise. "Derived" is not available, because P1 and P2 are postulates.
**Data word:** from D1 and D2. Rule S3: only the two-dimensional sheet is worked, so no claim for general dimension.

## 7. Controls (each must fail)

Sound at 2c (ceiling doubles to 1.075); a sheet held at half the melting stiffness (0.760); 8 pi G in place of 4 pi G; the pair integral at 15 pi must diverge and at 17 pi converge; springs with one sideways motion per site must miss form B's function.

## 8. The other line of the request

Actions with no cold dark energy at all are covered by the NWT lanes of the same date. This lane does not repeat them; RESULT.md quotes their words.
