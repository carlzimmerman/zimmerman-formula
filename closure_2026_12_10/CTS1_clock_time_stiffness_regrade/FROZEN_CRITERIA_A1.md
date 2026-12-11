# CTS1 addendum A1, frozen criteria: the same grade on the record's corrected lensing kernel, and the same-epoch rows

2026-12-10. Frozen after the lane's first result (as frozen, criteria 23a5fa29b1) and before any A1 script or number.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 0. Why an addendum (a defect in the lead's freeze, disclosed)

The frozen gate G-H5 reused SV5's harness, whose `limber_ratio` (QX3 iter2) omits the lensing potential's k^-4.
The record found that on 2026-11-07 (CK4; GL2 CONFIRMED by an independent rebuild), re-read the affected labels with
the factor restored (GL1 sector side, GL3 web line, GL4), and the corrected labels were accepted as standing
(`closure_2026_11_07/OWNER_DECISION_2026-11-07_ACCEPT_CORRECTED_KERNEL_LABELS.md`). One accepted move is SV5 T0.2
itself: on the corrected kernel a late Jeans length of 30 / 100 / 1000 Mpc is tolerated below z 2.0 / 1.5 / 0.75
(GL3 RESULT.md:45). The lead did not check this before freezing, so the first result's G-H5 numbers are on the
pre-correction kernel. They stay as frozen and are not rewritten. This addendum repeats the grade on the standing
kernel. The requirement sheet's row H5 / census row R11 (2026-11-20) quote the pre-correction T0.2 numbers.

Read by the lead before this freeze (record numbers, none of them an A1 result): GL3's corrected T0.2 table
(`gl3_compare.json`: single-fluid dchi2 at 10 Mpc, z_s 0.5 is 0.0005; at 30 Mpc, z_s 0.5 is 0.012), GL3's reading
that the corrected kernel is nearly blind to suppression at k >~ 0.3 per Mpc at low z, and MK1's table of rows
(`fable52_push/MK1_one_dust_constant/RESULT.md:46-57`). The lead expects G-H5 to pass easily in both arms on the
corrected kernel; that expectation is not a result.

## 1. Kernel and known answers

- Kernel: GL1's `limber_n` (`closure_2026_11_07/GL1_limber_kernel_reread/gl1.py:28-43`), the harness's code with the
  weight times (chi / (L + 1/2))^n. n = 4 is the standing kernel; n = 0 is the pre-correction one.
- KA-A1a: arm J with n = 4 reproduces GL3's corrected T0.2 dchi2 (`gl3_compare.json`, SV5_t0 / T02, column "new",
  48 cells) to 1e-6 absolute. KA-A1b: both arms with n = 0 reproduce this lane's first result exactly.
- Power check: arm J at lambda_s 1000 Mpc, z_s 3 must fail G-H5c (GL3: 41.98). Report the largest arm-S dchi2 on
  the step grid, so the reader sees how much power the gate has on late switches.

## 2. Gates (arm S unless stated; everything else as in the lane's frozen section 3)

- G-H5c: PR4 dchi2 <= `I2.DCHI2_LINE` on the corrected kernel, amplitude refitted as before.
- G-H5a: |refitted amplitude shift| <= 3 sigma_A on the corrected kernel (sheet row H5, first clause; census R09).
- G-H6: T^2(k = 1 h/Mpc, z 0) >= 0.835 (kernel-free; the sigma8 part stays NOT GRADED, as in the first result).
- Histories: the frozen step grid, E-host at every stiffness named below, the power laws and the two forest-floor
  variants of the first result.

## 3. The same-epoch rows (cited, not recomputed)

MK1's table grades one stiffness against every row with one static held-well equation and one cap. For a stiffness
that depends on the clock's time, the rows that share the late epoch are 3 to 7: X-COP (none, 0 of 701), groups
(0.912-1.514 / 0.759-1.380 per Mpc), SPARC (<= 7.08 / 5.62), KiDS host-free capped (<= 1.00 / 0.765), Solar System
(<= 6.22e3). Rows 1 and 2 (z 3400, early clustering) and the BBN and forest bounds belong to earlier epochs.

- Late window, capped host set: W = groups, SPARC, KiDS and Solar System together = [0.912, 1.00] canonical,
  [0.759, 0.765] alt (arithmetic on MK1's printed edges; check it and print it).
- Uncapped host bound: SV5 T0.3, mu <= 0.3149 on both footings (TRACE.md section 1b). Say whether any stiffness meets
  it and the groups row together.
- X-COP is empty at every stiffness in MK1 and is not touched here. G11a stays FAILS on the card.

## 4. Words (frozen; canonical and alt separately)

- SHEET ROW R11: **STALE ON THE STANDING KERNEL** if arm J (the single-fluid term) passes G-H5c at lambda_s 20 Mpc,
  z_s 0.5; otherwise **STANDS**. Beside it, arm J's G-H6 T^2 at that history (pass or fail).
- LATE WINDOW, CAPPED HOST SET: **OPEN (linear response; X-COP unchanged)** if E-host (z_s 0.5) at both ends of W
  passes G-H5c, G-H5a and G-H6 in arm S; otherwise **CLOSED (gate named)**.
- LATE WINDOW, UNCAPPED HOST BOUND: **EMPTY BY ROWS** if the groups row's lower edge exceeds 0.3149 per Mpc;
  otherwise graded as the line above at the stiffness that meets both.
- If KA-A1a or KA-A1b fails: **NOT EVALUABLE**.

## 5. What no word here can mean

As in the lane's frozen section 5. In addition: an OPEN word rests on MK1's capped host model and on rows cited from
MK1 as printed; the degeneracy MK1 itself reports between the share and the stiffness in its KiDS row
(`RESULT.md:72-75`) is inherited. It says nothing about X-COP, about the conversion of a dust halo, or about
where a switch history would come from. Rule 6 stays an input.
