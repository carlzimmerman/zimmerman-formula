# SHK2 RESULT: shock plus cooling, is a cooling channel sufficient? (2026-11-22)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy of SHK1's, in this folder); RAD1's folder not touched. Criteria `FROZEN_CRITERIA.md`, sha256
0a2b3f6f081f9eb7bf318e5e53e16caf4fe7ef87989e90b46dee57be3f0c0a7f, frozen 2026-11-22T20:16:36Z (UTC), after
INVENTORY.md and before any physics script or number. Three amendments, all POST HOC and reported only
(`AMENDMENTS.md`): A1 a core diagnostic, A2 the 11.5 cell re-run, A3 SHK1's pooled payment with cooling. None changes a
frozen word. Cold dark energy is a gravitating field component, never a particle; the "fluid" is the clock's conserved
charge with an internal-energy degree of freedom (SHK1's model). Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. Units: v_f^2 = sqrt(G M_b a0), M_b v_f^2 for energies.

## 1. Words

| reading | canonical | alt |
|---|---|---|
| **Lane, as frozen** | **OVER-CONCENTRATES** (best evaluable point c_psi 10 v_f, n 5) | **OVER-CONCENTRATES** (same point) |
| COOLING SUFFICES at any (c_psi, n)? | **no** (no point ON THE LAW; f_held <= 0.54 in every finished MAIN run, <= 0.77 with pooled payment) | **no** |
| Points where cooling matters (c_psi 0.3, 1, 3), as frozen | NOT EVALUABLE (runs stop before t0) | NOT EVALUABLE |
| Same points, A1 core diagnostic (POST HOC) | c_psi 1-3: OVER-CONCENTRATES (one point DOES NOT SETTLE); c_psi 0.3: NOT EVALUABLE | c_psi 1-3: OVER-CONCENTRATES; c_psi 0.3: NOT EVALUABLE |
| Dwarf end (9.4), as frozen / A1 | OVER-CONCENTRATES / OVER-CONCENTRATES (c_psi 1 n 3: DOES NOT SETTLE) | OVER-CONCENTRATES / OVER-CONCENTRATES |
| C1 (no cooling = SHK1) | SHK1 reproduced exactly (max rel. diff. 0); OVER-CONCENTRATES in this lane's words | same |
| C0 (cooling, no switch) | NOT EVALUABLE at 7 of 8 points (cold central collapse); c_psi 10 n 5 = BASE | same |
| Cluster-like 11.5 | stands on the law at NO point (frozen and A1/A2) | same |
| ALREADY CLOSED? | no (INVENTORY.md) | no |
| MUTATE MZ / MU / MC | BITES / BITES / BITES (only at the reference point; see section 6) | BITES / BITES / BITES (same caveat) |

**Plainly.** A cooling channel does not rescue the heat-paid switch. It fails in two ways, and no grid point
avoids both.
- **Weak cooling changes nothing.** At c_psi = 10 v_f the charge radiates 0.01-1.3 M_b v_f^2 in total. The runs
  are SHK1 again: half the charge held (a checkerboard), the held half hot, pressure carrying about 70 % of its
  weight, and the layout 0.09-0.27 dex off the law. This is the point the frozen rule grades.
- **Cooling strong enough to matter starves the payment.** The switch is paid from the element's own heat. Cooling
  removes that heat before the element can pay. As frozen these runs stop before t0 (section 4); with the centre kept
  warm (A1, POST HOC) they reach t0, and at c_psi = 1 v_f:
  - the elements waiting to switch keep only 0.3-2 % of their switch cost in heat (37-40 % without cooling);
  - so fewer switch (f_held 0.32-0.37), and 61-67 % of the charge inside R_k ends cold and unswitched, with no push
    and no pressure, and falls inward;
  - the held charge does end cold (heat 0.04-0.17 v_f^2, against 0.55-0.83 without cooling);
  - but the halo over-fills R_k (D_k 1.8-3.8), piles into the centre (4.7-11 times the law's charge inside 0.2 R_k),
    and the layout is 0.6-0.7 dex off.
- **In between (c_psi = 3, A1)** less is starved, but the switched fraction stays at about 0.5 and the hot halo still
  carries the held charge (pressure share 0.48-0.75): D_k 0.9-2.2, layout 0.10-0.45 dex.
- **So the cold, held, on-the-law state is not reached** by adding a sink.
  - The limit is not the heat left in the held charge; cooling removes it.
  - It is that payment from the element's own heat never switches more than about half the charge, and cooling only
    lowers that.
  - With SHK1's pooled payment (A3, POST HOC) 0.69-0.77 switches. That is still short of 0.794, and the cold halo then
    over-fills R_k (D_k 1.4-3.8).
  - Whatever stays unswitched and cold has nothing to hold it up.

## 2. The model and what is set by hand

- SHK1's model, unchanged: its supply S1 (STP1's 1D smooth infall, p 1.5, ASSUMED, not calibrated: SHK1's KA-SUP
  limitation stands), equal-mass zones N_z 400, DTFAC 0.25, A2's step rule, entropy key k_th from the no-cooling BASE
  run, switch paid from the element's own heat, every 10 steps.
- Added: after every hydro step, internal energy is removed at rate e / t_cool, with
  t_cool = A T_dyn (c_psi / sigma)^n, sigma^2 = (gamma - 1) e, T_dyn = sqrt(r^3 / (M_b(r) + Q(<r))), A = 1. The update
  is the exact solution at fixed T_dyn over the step. The radiated energy E_rad is booked in the ledger.
- **Set by hand:** the cooling law's form (an ASSUMED form, the brief's), A = 1, the c_psi grid {0.3, 1, 3, 10} v_f,
  n in {3, 5}, cooling of all charge with heat (held or not), the order (hydro, then cooling, then switch check), k_th
  from the no-cooling run. c_psi is in units of each cell's v_f: 75 / 137 / 250 km/s at log M_b 9.4 / 10.45 / 11.5
  (canonical; alt 78 / 143 / 262). So the grid spans 22-1434 km/s at the graded masses.
- A channel built from c alone (c_psi = c) is far slower than any grid point (AKS1 F3); every point here is a
  hypothetical slow channel. Whether a field can supply one is RAD1's question, not this lane's.
- Fitted: kappa = 1/2 (record). Nothing is fitted here. The heat, the switching, E_rad and the layouts are computed.

## 3. Known answers (all PASS)

- KA-N (Noh) PASS; KA-S (held law at rest) PASS, 4.6e-12.
- KA-COOL (a): update against RK4, max 2.4e-14 (line 1e-8); ledger U + E_rad exact (0). (b) c_psi = 1e6 equals no
  cooling to all digits.
- KA-KTH: the BASE re-runs give SHK1's k_th exactly. KA-C1: the no-cooling MAIN runs give SHK1's S1 graded numbers
  exactly (max relative difference 0).
- KA-E over all 188 runs (incl. probes, S2 and the POST HOC arms): ledger drift (kinetic + gravitational + E_W +
  internal + radiated) at most 0.64 % of E_scale (line 2 %); event identity at most 1.6e-16 in every paid run.
- KA-RES at the best point (c_psi 10, n 5): N_z 200 vs 400 PASS on both footings (D_2 within 1.5 %, f_held within
  0.03; same word).

## 4. The frozen grid (MAIN at t0, graded masses 9.4 and 10.45, k = 2 and 3)

| point (c_psi / v_f, n) | word (canonical = alt) | what happens |
|---|---|---|
| none (C1 = SHK1) | OVER-CONCENTRATES | D_k 0.93-1.69, layout 0.08-0.26, f_held 0.49-0.51, pressure share 0.70-0.74, central excess 1.35-2.37 |
| 10, n 5 (best) | OVER-CONCENTRATES | E_rad 0.01-0.02; D_k 0.93-1.67, layout 0.09-0.26, f_held 0.50-0.54, pressure share 0.70-0.76, central excess 1.38-2.36 |
| 10, n 3 | OVER-CONCENTRATES | E_rad 1.1-1.3; the same numbers within 0.03 |
| 3, n 5 | NOT EVALUABLE | 3 of the 4 runs (two per footing) reach the 240 s cap at t/t0 0.57-0.95; the one that finishes (canonical 10.45) reads D_k 1.61-1.73, layout 0.29, f_held 0.52, pressure share 0.72 |
| 3, n 3 | NOT EVALUABLE | cap at t/t0 0.14-0.29 |
| 1, n 3 / n 5 | NOT EVALUABLE | cap at t/t0 0.08-0.22 (cold held core pinned at s -> 1), or dt underflow at 0.013 (canonical 10.45, n 3) |
| 0.3, n 3 / n 5 | NOT EVALUABLE | dt underflow at t/t0 0.009: nothing switches; the cold innermost zone falls to r ~ 1e-7 |

- The best point has 6 of 20 (cell x test) passes on each footing. It is settled. It fails f_held (about 0.5) and T2
  (pressure share about 0.7) in every cell. D_k is in band and the layout misses at 9.4. At 10.45 D_k is over and the
  layout is 0.23-0.26 dex off. The central excess is over 1.26 in every cell, which sets the word.
- "OVER-CONCENTRATES" at the best point is the hot halo of SHK1 piling into the centre (it is there with no cooling
  too). It is not cooled charge: there, cooling has removed 0.01 M_b v_f^2.
- **Why the cooled runs stop.** Two causes, both read in the stopped states (AMENDMENTS A1).
  - Unswitched, the innermost zone (0.19 M_b on the softened central point) loses the Noh-wall heat that holds it up in
    SHK1 and falls to r ~ 1e-7. The E_rad of these runs (1.6e4-1.9e5 M_b v_f^2) is that zone's unsoftened 1/r
    self-energy, a numerical singularity, not a budget.
  - Switched and cooled, that zone sits at s -> 1 (node at sqrt(dM_0/2) = 0.305 r_M). The push stiffness then sets a
    tiny step and the run reaches the cap.
  - The law holds only about 0.07 M_b inside 0.3 r_M, so this is a central resolution limit of the equal-mass grid,
    exposed once heat is removed.
- **The stopped states already show the mechanism.**
  - At c_psi = 1 the elements keyed but not switched hold heat / cost 0.02-0.15 (median), against 0.37-0.40 without
    cooling.
  - 3-29 % of the charge inside R_2 has never keyed by the stop.

## 5. POST HOC diagnostics (reported only; they change no frozen word)

**A1, core (no cooling for zones with centre inside b = 0.3 r_M; graded region [0.1, 1] R_k still cooled):**

| point | canonical | alt | numbers (both footings, 9.4 and 10.45, k 2 and 3) |
|---|---|---|---|
| 1, n 3 | DOES NOT SETTLE | OVER-CONCENTRATES | f_held 0.32-0.34; cold unswitched 0.62-0.67 of the charge inside R_k; D_k 1.8-3.8; central excess 4.8-11.3; layout 0.65-0.69; pressure share 0.49-0.66; E_rad 204-212; held heat 0.04-0.05 v_f^2 |
| 1, n 5 | OVER-CONCENTRATES | OVER-CONCENTRATES | f_held 0.35-0.37; cold unswitched 0.61-0.63; D_k 1.8-3.8; central excess 4.7-10.7; layout 0.61-0.62; pressure share 0.10-0.56 (two cells pass T2); E_rad 169-186 |
| 3, n 3 | OVER-CONCENTRATES | OVER-CONCENTRATES | f_held 0.49-0.52; D_k 1.15-2.24; central excess 3.3-4.6; layout 0.34-0.45; pressure share 0.48-0.70; E_rad 24-27 |
| 3, n 5 | OVER-CONCENTRATES | OVER-CONCENTRATES | f_held 0.50-0.52; D_k 0.94-1.70; layout 0.10-0.29; pressure share 0.70-0.75; E_rad 1.3-2.3 (close to SHK1) |
| 0.3, n 3 / n 5 | NOT EVALUABLE | NOT EVALUABLE | cap at t/t0 0.03-0.06; 53-79 % of the charge inside R_2 never keys; f_held 0.06-0.14 |

- With the core kept warm every c_psi >= 1 run reaches t0.
- **No point is ON THE LAW. No cell reaches f_held 0.794** (largest 0.52).
- The pressure share passes T2 in only two cells (c_psi 1, n 5), and there the layout is 0.6 dex off.

A1's C0 arm and A3 (SHK1's pooled payment with cooling) are in section 7.

## 6. Controls, MUTATE, dwarf end

- **C1 (cooling off):** SHK1's S1 MAIN numbers are reproduced exactly. This is MZ, and it BITES: SHK1's fail comes
  back.
- **C0 (cooling, no switch):** cooled charge with no held phase collapses. As frozen, every C0 run except c_psi 10,
  n 5 stops by the central cold collapse, at t/t0 0.009-0.78. The c_psi 10, n 5 run is SHK1's BASE (D_k 0.79-1.39,
  E_rad 0.03-0.06). The over-fill expected of C0 is seen only in stopped states: at c_psi 3-10 they read D_k 0.46-1.40
  and central excess 0.8-2.6 at the stop (the c_psi 0.3-1 runs stop at t/t0 ~ 0.01, too early to read).
- **MU (switch unpaid + cooling): BITES.** The event identity fails in every MU run (3e-6 to 4.2e-2 of E_scale).
- **MC (cooling only on unswitched charge): BITES, but weakly.** At the reference point (1, 3) MAIN as frozen stops
  early, while MC (held charge never cooled, so no pinned cold core) reaches t0 in 3 of 4 runs. Outcomes differ in 2
  (canonical) and 6 (alt) cells, so part of the bite is evaluability. What MC shows: when the held charge is not cooled
  it stays hot (heat 1.5-1.9 v_f^2 per unit held charge), pressure carries 0.66-0.71 of its weight, D_k is 1.7-2.8 and
  the layout 0.36-0.46 dex off. At the best point (10, 5) cooling is negligible and MC changes nothing.
- **Dwarf end (9.4):** the same as the lane on both footings. As frozen it is OVER-CONCENTRATES at c_psi 10, n 5
  (D_k 0.93-1.12, layout 0.09-0.14, f_held 0.51-0.54, pressure share 0.73-0.76). Under A1 it is OVER-CONCENTRATES
  (canonical c_psi 1, n 3: DOES NOT SETTLE).

## 7. Cluster-like cell (log M_b 11.5) and the remaining POST HOC arms

**The cluster-like cell stands on the law at no point, frozen or POST HOC.** log M_b 11.5 is RRG1's highest row
(v_f 250 / 262 km/s, at rule 5's v_vir threshold). It is not a rich cluster.
- **As frozen,** C1 (no cooling) does not stand on alt: D_k 2.09-2.29, layout 0.35, f_held 0.48-0.50, pressure share
  0.70-0.71. On canonical it reaches the cap at t/t0 0.67. Every cooled point with c_psi <= 3 stops early, and
  c_psi 10 n 3 stops at the cap. c_psi 10 n 5 does not stand on alt (D_k 2.07-2.23) and stops at the cap on canonical.
- **A2 (POST HOC).** C1 canonical at a 900 s cap does not stand (D_k 2.34-2.49, layout 0.38). With A1's core:
  - **c_psi 1 v_f (250-262 km/s):** it radiates 160-190 M_b v_f^2. Its heat content at t0 falls to 17-43 % of the
    no-cooling value (U 6-16 against 37-41). It is colder (pressure share 0.05-0.49) but over-concentrated: D_k 4.1-5.8,
    layout 0.57-0.65, f_held 0.33-0.35. It does not stand.
  - **c_psi 3 v_f (750-790 km/s):** it radiates 3-30, and its heat content at t0 is 96-101 % of the
    no-cooling value. D_k 2.2-3.5, layout 0.37-0.51. It
    does not stand.
  - **c_psi 0.3 v_f:** it stops at t/t0 0.09-0.12 (NOT EVALUABLE).
- **For rule 5's hot branch.** Cooling never puts the hottest charge on the law here. That is not a pass for the hot
  branch: at c_psi <= 1 v_f(11.5) the cluster-like charge loses most of its heat and collapses, so it is not a hot
  halo either.
- **At which c_psi it would not cool.** It keeps its heat content only at c_psi >= 3 v_f(11.5), i.e.
  >= 750-790 km/s (`shk2_scaling.out`). At that physical speed the graded galaxies sit at 5.5-10 v_f, between the
  c_psi 3 and 10 grid points. There cooling removes about 1-2 M_b v_f^2 (n 5) or up to about 25 (n 3, A1), and the
  state stays SHK1's (off the law).
- **By scaling (not run).** If the same 3 v_f carries over, rich clusters (log M_b 13.5-14, v_f 790-1100 km/s) would
  need c_psi of about 2400-3300 km/s to stay hot. Conversely, any c_psi that makes galaxy cooling matter (<= 3 v_f there, <= 410-430 km/s)
  is <= 0.4-0.5 v_f in a rich cluster, so the cluster charge would cool faster still.
- **No window.** With t_cool / T_dyn = (c_psi / sigma)^n at a fixed physical c_psi, there is no window in which galaxy
  charge cools while cluster charge stays hot. The point is moot here, since galaxy cooling does not reach the law
  anyway.

**A1's C0 arm (core, n 3; cooling, no switch):** with the centre kept warm the cooled charge no longer collapses to a
point, but every run is still slow and reaches the 240 s cap, at t/t0 0.10-0.31 (NOT EVALUABLE). By then it is
already over-concentrated: central excess 1.8-8.8 times the law's charge inside 0.2 R_k, layout 0.21-0.62 dex. It
radiates 77-358 M_b v_f^2 while falling onto the warm core. So the expected C0 answer holds where it can be read:
cooled dust with no held phase collapses inward.

**A3 (SHK1's pooled payment pp + cooling + A1's core), at (1, 3), (3, 5), (10, 5):** pooling lets more charge switch,
but it still misses the line, and the colder held charge over-fills more.
- f_held is 0.69-0.77 (line 0.794). At (10, 5) this reproduces SHK1's own pp arm (0.74-0.76).
- The pressure share falls to 0.13-0.35. Only one cell passes T2.
- D_k is 1.39-3.78, the central excess 1.8-4.2, and the layout 0.20-0.51 dex off.
- Every point reads OVER-CONCENTRATES, except alt (1, 3), which reads DOES NOT SETTLE (S_kin 0.103 in one cell).
- With cooling at (1, 3) the held charge is colder (heat 0.10-0.14 v_f^2 against 0.16-0.26) but D_k rises to
  1.8-3.8. Removing the residual heat takes away the support that kept the pooled halo from collapsing further.

**S2 (SHK1's calibrated supply; reported only, its KA-SUP(S2) fails), at the best point (10, 5):** alt
OVER-CONCENTRATES (D_k 1.62-1.93, layout 0.34-0.35, f_held 0.47-0.48, pressure share 0.66-0.68); canonical NOT
EVALUABLE (the two 9.4 runs reach the 180 s cap at t/t0 0.49; 10.45 reads D_k 1.97-2.20, layout 0.37).

**Against the hand estimate (frozen before numbers).**
- Lane OVER-CONCENTRATES (estimated 40 %; COOLING SUFFICES was 5 %).
- f_held never reached 0.794 (estimated 10 % that it would).
- No graded cell passed T2 at a cooled point as frozen (estimated 50 % that one would). Under A1 / A3 it passes in
  three cells.
- C0 collapses where it can be read (estimated 80 %).
- The cluster-like cell never stands on the law (estimated 90 %).
- MZ and MU bite (estimated 95 %), and MC bites only weakly (estimated 60 %).
- The NOT EVALUABLE share was larger than estimated (15 %): every point where cooling matters stops as frozen. That is
  the central-zone limit of this 1D grid (A1).

## 8. Limits and caveats

- Spherical 1D Lagrangian model, Newtonian order, Plummer baryons (b = 0.3 r_M), SHK1's 1D supply S1. The supply
  is not calibrated to CLA2's 3D assembly (SHK1's KA-SUP failure carries over). S2 is reported only (section 7).
- In 1D, cold unswitched zones cannot pass through held zones, and the per-element switch makes a grid-scale
  checkerboard (SHK1 A5). A 3D two-phase flow could differ.
- The central zone limits every cooled run; A1's core rule is an inner boundary set by hand.
- The cooling law is an assumed form, not derived from any field. Rich clusters (log M_b 13.5-14) were not run; they
  are reached only by scaling.
- Compute: CPU only, nice 19, at most 6 processes at once, about 50 MB per process. The lane took about 55 min of
  wall for the runs (stage walls in run_commands.txt). Stopped runs leave their state in `runs/*_ckpt.npz`.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, shk2_fluid.py (SHK1's shk1_fluid.py plus
cooling), shk2_kacool.py, shk2_kth.py, shk2_runall.py, shk2_grade.py, shk2_diag.py, shk2_grade_a1.py, shk2_grade_a2.py,
shk2_grade_a3.py, their .out/.json, run_*.txt, runs/, runs_S2/, runs_cap900/, runs_probe/, shk2_scaling.out,
shk1_kth_S1_copy.json, shk1_kth_S2_copy.json, run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field
component, never a particle. This lane says nothing about whether the data favour the framework over LCDM.
