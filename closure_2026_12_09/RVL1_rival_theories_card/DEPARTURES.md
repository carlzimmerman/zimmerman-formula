# RVL1 departures

D0 (in FROZEN_CRITERIA.md itself): the K1 checks are from memory of the papers, several weak; stated before any number.

**D1 (written after the criteria, before any RVL1 number had been seen).** G3 for MOG: the criteria named "Mars's bound as
the record uses it". That bound was not found in the record files read (V3W W1 gives gamma / beta bands, not a Mars
acceleration bound). MOG's G3 number is therefore graded as its largest fractional anomaly in g at 0.39-9.6 AU against
W1's gamma band width (2.5e-5), the loosest PPN line the record uses. The anomaly is expected to be many orders below
any line, so the word does not hinge on the choice.

**D2 (written after the criteria, before any RVL1 number had been seen: all three run logs were empty at 02:33 UTC).**
The session that started this lane pointed out that the record already holds a superfluid dark matter verdict:
- QX28 (criteria c5852ac12f, result 9d4b9dae31), a two-phase Berezhiani-Khoury-class superfluid as the cold sector under
  form B's law: FAILS (ellipticals, X-COP in the normal phase +0.120 / +0.139, groups, the T1 Jeans-length gate,
  Cassini inherited);
- QXA1 (criteria 47f08823fe, result 0b17a4ddc3), a read-only audit: the numbers match, X-COP and groups STRUCTURAL,
  G6a STRUCTURAL, G8 (Cassini) STRUCTURAL; the growth Delta chi2 falls to 0.006 / 0.004 after the PAPER70 erratum;
- LSF1, a Lifshitz superfluid as the law's microphysics: KILLED AT G0.

So superfluid DM is **not new to the record**. What changes:
- The card carries a second superfluid column, **"SFDM (record: QX28 / QXA1)"**, mapped to the FRZ1 rows:
  - G1 FAILS (QX28's G8, Cassini, inherited AQUAL quadrupole 2.44-4.55 x Hees; QXA1 STRUCTURAL);
  - G10 FAILS (QX28's G3, ellipticals, a G10d-type row; and RVL1's G10c);
  - G13 FAILS (X-COP fails in both phases, QXA1 STRUCTURAL: a cluster sub-row FAILS, and FRZ1's rule is that a parent
    fails if any sub-row fails);
  - G14 FAILS (the T1 Jeans-length gate, QXA1 STRUCTURAL; the growth chi2 itself passes after the erratum, printed beside);
  - G7 FAILS (a particle superfluid);
  - every gate QX28 did not grade is filled exactly as RVL1's own SFDM column.
- RVL1's own SFDM column stays. It grades a different member: BK / BFK's **published** law a = a_N + sqrt(a0 a_N) with
  BFK's benchmark a0, where QX28 used form B's law inside the condensate. Both are reported. Superfluid DM is not
  regraded from scratch beyond the rows section 2 already freezes.
- The result says plainly that superfluid DM was already ruled out (QX28, QXA1, LSF1) and what the 17-gate card adds.
- The effort goes to SIDM, MOG and emergent gravity, which the record has never graded.

**D3 (after the G11a K0 number was seen).** K0's LCDM L0 CENTRAL chi2 through the unreplaced KRR1 harness reads
8954.5416 against LFX1's 8954.1425: relative 4.5e-5, outside the frozen 1e-6, so `rvl1_g11a.json` prints K0 FAIL. Every
group's logA and every corner word match LFX1's to the printed digits (FAILS on both footings). The difference sits in
LFX1's rebuilt LCDM functions (its own lens_fun / nb_M3list / lens_stack for model L), which the rivals do not use. The
rival path is KRR1's harness exactly as form B's is, and form B's chi2 reproduces ISO1's to 0.0 on both footings
(199.1118 / 195.8267). The G11a words for MOG and EG are therefore kept, with this departure attached. The tolerance
is not changed after the fact; K0 stays printed as FAIL beside.

**D4 (after MOG's G11a words and its G13a number at f* 0.034, Z -1.56 / -1.63 PASSING, had been seen).** The session that
started this lane relayed the lesson of MUT2's erratum (`deepseek_push/AGENTS_2026_12_10/MUT2/ERRATUM_2026-12-09.md`):
lensing must come from the theory's own null potential phi + psi, never from the force on matter. Section 1 froze
"lensing uses the same G_eff (Moffat's statement)", and that was wrong for STVG.
- **MOG's metric.** In STVG the metric is GR's form with the scalar G = G_N (1 + alpha). The vector phi_mu carries a
  repulsive Yukawa that couples to mass (charge Q = sqrt(alpha G_N) M) and not to photons. So massive bodies feel
  G_N [1 + alpha - alpha (1 + mu r) e^(-mu r)], while light feels G_N (1 + alpha) at every radius.
- **What RVL1 had projected.** Section 1's M3 / cold-mass functions put the matter force (vector Yukawa included) into
  the shear: `rvl1_g11a.py` M3_mog, `rvl1_g13a.py` mode mog. The vector term matters at r <~ 5 / mu ~ 0.1 Mpc. It is
  e^(-40) at G13a's 1-3 Mpc but not negligible at KiDS's inner radii.
- **Regrade.** Light sees M_lens(r) = (1 + alpha) M_b(<r) with no Yukawa: `rvl1_g11a.py --null` (MOGNULL) and
  `rvl1_g13a.py` job MOGNULL (cold = alpha M_b(r)). **The card's MOG G11 and G13 words are the MOGNULL words.** The
  matter-force readings are printed beside, never counted.
- **MOG G3.** With the published universal alpha (Moffat & Rahvar 2013), the Sun deflects light by (1 + alpha) = 9.89
  times GR, while the planets feel G_N. In PPN terms (1 + gamma) / 2 = 9.89, i.e. gamma ~ 18.8, against W1's band
  [-2.5e-5, 6.7e-5] on gamma - 1. **MOG G3 FAILS** in the frozen published form. The planetary-orbit anomaly (1.8e-15
  at float floor) is printed beside. Moffat & Toth's mass-dependent alpha (alpha -> 0 for small M) is the known escape.
  It is a different member and is not graded here. G1 (a quadrupole in matter orbits) and G5 (the metric's own slip,
  zero in STVG) keep their words.
- **Emergent gravity.** Verlinde 2017 gives no metric. Brouwer et al. 2017 *assume* the apparent dark mass lenses like
  real mass; it does not follow from a metric. The card prints two EG columns: "EG" (Brouwer's assumption, computed
  G11a / G13a words) and "EG (lensing strict: no metric)", where G11 and G13 read NOT PREDICTED. The verdict is stated
  under both.
- **MUT2.** Its erratum withdraws the G13a flip: MUT2's best valid member is 11 / 4 / 2 / 0, the same as MUT1's. The card
  uses the corrected tally.
