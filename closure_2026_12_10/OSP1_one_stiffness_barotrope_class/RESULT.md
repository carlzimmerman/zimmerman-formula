# OSP1 RESULT: the whole barotropic cold-term class against the forest cap

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings never pooled.
Criteria `FROZEN_CRITERIA.md` (commit 328e8ffd99, committed alone before any script). `out:N` = line N of `osp1.out`.

## The word

**BAROTROPIC CLASS CLOSED (conditional on H and F) + STATIC LOOPHOLE NAMED**, on both footings (out:312).
- Under the record's forest cap extended by H, every cold term that is a function of Q alone puts more than 0.1 of the
  phantom mass inside R3 for v >= 80 km/s when its edge density is the z = 2 mean (T1). Under F the trapped share
  cannot hold itself up at v >= 80 km/s (T4).
- One static door stays open under H alone: a member stiff below n_2 with its edge today below n_2 (T3). L closes
  it; so does F for v >= 80 km/s, since the share trapped at assembly sits at 117-2395 n_2 (T4), inside the capped range.

## Envelope lemma

Set h_c(n) = Int_{n_e}^{n} c^2(m) dm/m (increasing; take c^2 > 0). The held clock fixes h_c(n(r)) = D(r) >= 0.
Suppose c_a^2 >= c_b^2 at every density. Then h_a >= h_b on n >= n_e, so h_a(n_b(r)) >= h_b(n_b(r)) = D(r) = h_a(n_a(r)).
Because h_a is increasing, n_a(r) <= n_b(r). Rigid above some density is the limit c -> infinity, which keeps the
inequality. Hence, over the class with c_s <= c_cap, the cap-saturating member holds the least cold mass at every
radius: if it GATHERS, every member under the cap does. Checked numerically on 400 random pairs x 50 depths, with 0
violations (out:6). Self-gravity is omitted. Adding it only deepens D, which raises n, so the omission favours ABSENT
(argued, not computed).
## Record inputs

- **Forest cap.** c_s <= 13 km/s at the mean cold density at z = 2, with mu_F = sqrt(4 pi G rho_c(z))/c_s (FLH1
  FROZEN_CRITERIA.md:52; flh1_numbers.py:244-247). It comes from census_A R13, which cites
  rebuild_2026_10_22/COLD_SECTOR_SPEC_2026-10-24.md:29.
- **Mean cold density.** KD1's footing omega_d (closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json, as
  flh1_numbers.py:120-128): n_2 = 6.1335e-26 / 6.1329e-26 kg/m^3 (about 906 Msun/kpc^3); FLH1's 17.0 per Mpc comes
  back as 17.024 / 17.023 (out:4-5). Caveat: the record calls the forest not a graded data row for the framework's own
  models (FOREST_KILL_AUDIT.md:19); the cap is used as the record states it.

## T1: the cap-saturating fluid

M_c/M_ph, where M_c is the excess over the edge density inside R3. Primary setting: r_in = 1 kpc, z_max = 1100,
n_e = n_2 (out:11-28, 128-145).

| v (km/s) | 30 | 50 | 80 | 120 | 190 | 300 |
|---|---|---|---|---|---|---|
| canonical | 3.51e-4 | 1.09e-2 | 0.343 | 7.76 | 288 | 1.03e4 |
| alt | 2.14e-4 | 7.34e-3 | 0.234 | 5.31 | 197 | 7.02e3 |

- **Words.** eta = 0.1: ABSENT, ABSENT, then GATHERS from v = 80; eta = 1: GATHERS from v = 120. At v = 80,
  n_e = 10 / 100 n_2 gives 0.446 / 0.737 (canonical), 0.304 / 0.504 (alt). Central density 6.8e4 / 5.7e4 n_2 at
  80 km/s; at 300 km/s n_max = 4.94e7 n_2 out to r_sat = 25.4 / 21.0 kpc.
- **Beside, not graded.** r_in = 0.1 R3 and z_max = 3400 give the same words. z_max = 30 gives the same words at
  eta 0.1 (alt v = 80 reads 0.1048), but v = 120 reads ABSENT at eta = 1.

## T2: critical speed v_crit (km/s), cap-saturating fluid (out:246-257)

| n_e | canonical, eta 0.1 | canonical, eta 1 | alt, eta 0.1 | alt, eta 1 |
|---|---|---|---|---|
| n_2 | 67.9 | 92.1 | 71.5 | 96.7 |
| 10 n_2 | 64.4 | 89.6 | 68.2 | 94.4 |
| 100 n_2 | 57.1 | 83.9 | 61.1 | 89.0 |

The ratio rises monotonically with v on every scan.
## T3: the static loophole

H caps nothing below n_2. The member here is stiff on [n_e, n_2], with its edge today at n_e = n_0 = n_2/27.

- **Requirement.** Least constant c_s keeping n <= n_2 everywhere: 397.9 / 391.3 km/s (v = 300) and 1089.5 km/s
  (cluster depth (1000 km/s)^2 ln 50) (out:260-261, 275-276); edge n_2/8: 500.9 / 492.6 and 1371.6. Exact least
  constant c_s for M_c/M_ph = 0.1 with H above n_2: 323.4 / 317.8 (v = 300), 1143.2 / 1142.0 (cluster) (out:264-265,
  279-280).
- **Jeans length 2 pi/k_J at c_min.** Galaxy: 58.7 / 57.7 Mpc today, 20.8 / 20.4 Mpc physical at z = 1 (41.5 / 40.8
  comoving). Cluster: 160.7 Mpc today, 56.8 Mpc physical at z = 1 (out:266-268, 281-283).
- **Under H alone the member is ABSENT.** With c_s = 1e4 km/s below n_2, M_c/M_ph = 9.5e-8 / 6.5e-8 at v = 300 km/s
  and 1.2e-5 / 8.1e-6 for the cluster (out:273-274, 288-289). The loophole is therefore NAMED.
- **ASSUMPTION L closes it.** The L cap runs from 42.6 km/s at n_0 to 73.8 km/s below n_2 and supplies 1.09e4
  (km/s)^2 against 5.2e5 / 5.0e5 needed; L+H reads 7.1e3 / 4.9e3 (v = 300) and 3.0e6 / 2.1e6 (cluster): GATHERS
  (out:270-272, 285-287).
- **Beside, not graded.** R7: cosmic c_s today <= 270-330 km/s (COLD_SECTOR_SPEC_2026-10-24.md:33); every c_min
  exceeds it, the exact v = 300 value (318-323) sits inside it. The record wants the cold part present in clusters
  (R4, :31), so the cluster column is a depth reference only. The forest's underdense regions are not tested here.
- Nothing more is claimed: the loophole is not called viable or excluded.
## T4: formation under F (out:292-305)

Trapping X M_b inside R3 needs c_s >= v/sqrt 2 at n_trap. The ratio below is c_cap(n_trap)/(v/sqrt 2).

| v (km/s) | 30 | 50 | 80 | 120 | 190 | 300 |
|---|---|---|---|---|---|---|
| n_trap/n_2, canonical | 1.17e4 | 4.20e3 | 1.64e3 | 729 | 291 | 117 |
| ratio, canonical | 2.92 | 1.48 | 0.789 | 0.460 | 0.249 | 0.136 |
| ratio, alt | 3.11 | 1.57 | 0.841 | 0.490 | 0.265 | 0.144 |

On the r^-2 profile the cap reaches v/sqrt 2 at r_* = 4.03 kpc for v = 80 (R3 = 14.2 / 11.8 kpc): the core inside
r_* is supported; the shell outside holds 0.716 / 0.657 of X M_b (0.999 / 0.998 at v = 300) and is not. Beside: at
z_max = 30, n_trap exceeds n_max at v = 80 (out:298, 306), H caps nothing there, and the formation half does not close.
## Controls (all pass)

K0: the general solver on the record's quadratic gives FLH1's density to 7.9e-8 and 6.9315e13 against JSS1's 6.9e13
(out:3). K0b: forest mu_F (out:4-5). K0c: closed form vs solver 1.1e-10 (out:242). K1: rigid 1e4 km/s reads ABSENT
in all 216 T1 cells, max 2.6e-4 (out:243). MUTATE (cap x 100): 144 T1 cells flip, word OPEN, exit 1
(`osp1_MUTATE.out`). SI check: two cells from a separate script, relative 5e-12 and 2e-12 (`osp1_si_check.out`).

## Fixed paragraph

This is a statement about cold terms that are functions of the cold density alone on one held clock. It rests on the
record's forest number, on H (this lane's extension of it to earlier epochs) and, for the formation half, on F. It does
not cover a cold term with a second variable, a phase change, or a clock that is not static. It derives nothing about
rule 6, which stays an input. kappa = 1/2, 5.41 and L* stay FITTED.

## What the record already had, and what is new

Already in the record: the quadratic member's one length (FLH1 RESULT.md:35-38, 94-96; JCL1
JOINT_CLOSURE_STATEMENT.md:75-76; JSS1 MEMBERS.md:29-38); power-law members fail (QX3 iter3 README.md:6-17), with the
density-ordering argument in words (:23-28); DBI fails (KR1 RESULT.md:1; CODEX mixed_clock RESULT.md:46-57); QX12
iter 1 keeps the static barotropic class ALIVE without the forest (README.md:19), which agrees with T3 (statics alone
leave the door open); FPC1 A5: the static law needs the cold term absent, in (A) mu_K = 0 (RESULT_A5.md:61).

New here:
- The envelope lemma, which turns the function class into one extremal member.
- The H-saturating closed form n = n_2[(n_e/n_2)^(1/3) + D/(3 c0^2)]^3 and v_crit = 57-97 km/s.
- The formation bound under F.
- The exact loophole: stiff on [n_0, n_2] at c_s of about 320-400 km/s (galaxies) or about 1100 km/s (clusters).
  L closes it.
