# LGJ1 amendments (written as they were made; the frozen file is unchanged, see FROZEN_CRITERIA.sha256)

**A1 (KA3, before any data number was seen).** The frozen Prugniel-Simien deprojection failed KA3 (4.3 % against a 3 %
limit at 0.1 / 5 r_eff). Replaced by the exact Abel inversion of the Sersic profile (the integral PS approximates).
KA3 then passes to 3e-5. PS kept in the code for the record.

**A2 (KA4, before any data number was seen).** The frozen softened polar-grid disc sum (0.1 kpc softening) failed KA4
(21 % low at 0.5 R_d: the softening acts as a thick disc). Replaced by the exact razor-thin ring sum (elliptic integrals);
KA4 then passes to 0.3 %. The softened sum is kept as a reported bracket ("thick gas disc"), which moves toward the law.

**A3 (KA5; adopted AFTER seeing the KA5 failure and ONE data line: NGC 147, form B canonical, circularised geometry,
Delta_J -0.150, s 0.094, D+2s +0.039).** KA5 fails under the frozen primary geometry (circularised radii): Newton M/L_V
3.17 / 3.34 against Geha's 4.24 / 4.57 (27 % off). Under the frozen "major-axis radii" bracket it passes (4.25 / 3.80;
17 %): for major-axis kinematics of a flattened rotator, a spherical model at the major-axis radius reproduces the
axisymmetric two-integral answer, the circularised one does not. Both readings are run and reported in full:
- FROZEN reading (circularised): every word is NO VERDICT under the frozen rule (KA5 fails); its numbers are reported.
- A3 reading (major-axis radii, KA5 PASS): the words are read here; the circularised geometry becomes its geometry
  bracket (so it counts for FRAGILE).
A3 is post hoc in the sense above; RESULT.md labels every A3 word as such.

**A4 (input, disclosed).** IC 1613's distance error for the s_J term was not frozen; 14 kpc (half the 731-759 bracket)
is used.
