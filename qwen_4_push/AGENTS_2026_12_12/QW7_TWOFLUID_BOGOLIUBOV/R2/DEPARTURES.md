# QW7_TWOFLUID_BOGOLIUBOV / R2 (G11a, KiDS groups) — readings and departures

Written BEFORE any R2 number was computed (criteria commit e8df6a37ae; nothing here changes a
line or a word of FROZEN_CRITERIA.md). Each reading is kept whatever the result; none is tuned.
Footings canonical / alt computed separately, never pooled.

**RD1 · Clause (a) is the BASE harness with M3_formB replaced; the compensated table is not added.**
The frozen line names the G11R1 harness (GLX1 prefix of ISO1's build, C0 = rule 6, CENTRAL, a1,
c_F 0.013), whose unpatched value is the base chi2 199.11 / 195.83. The mass model (S) replaces
`NS["M3_formB"]` and nothing else. The record's in-sample compensated table (ONE_SHOT, the m = 1.0
rows) is a control (C3) only. As INFORMATION, not graded, the script also prints (S) with the
compensated table and its donor debit added on top.
Variants c / m / p enter as `replay.transfer(variants=True)` does: the R3 variant selects the node
(`node(f, v, lg)`) and the counted-once support `R6vX`.

**RD2 · (S) is applied to every body the harness builds through M3_formB** (each central mass
point, each neighbour mass point outside r_ta, the c_F host term at 3 M_b), each with its own
v_vir and f. Per body: `p = node(f, v, log10 M_b)`, `r_M = rM_Mpc(M_b, a0)`, `R_out = 3.5 x_ta r_M`,
`M_d,tot = M_b * E.M3(p, 3.5 x_ta)` (the layout's own charge; M3 is constant beyond x_ta),
`M_tot(<R_out) = M_b + M_d,tot`, `v_vir = sqrt(G M_tot / R_out)` with the harness's own G, M_sun,
Mpc; `f = min(1, (v_vir/v_c)^3)`;
`M(<r) = M_b [1 + (1-f) M3(r/r_M) + f (M_d,tot/M_b) min(r/R_out, 1)]`.

**RD3 · Clause (b), "the quasiparticle mass supplied in situ" (primary reading, graded).** The
demand being debited is the compensated table's delivery of `w_k X M_b` into the inner shells
k = [0.12, 0.20, 0.30, 0.42, 0.60, 0.80] x_ta (row sums 1, 1, 1, 0.8 = W_ROW). In situ means in
those shells. The model (S) changes the dark mass there by
`s_k = f [M_qp(shell k) - M_sf(shell k)]` (M_qp = M_d,tot r/R_out, M_sf = M3); this signed net
change is the in-situ supply. Per shell, the remaining demand is `max(0, w_k X M_b - s_k)`; the
host's debit (volume units) is scaled by `sum_k max(0, w_k X M_b - s_k) / sum_k w_k X M_b`.
A negative s_k (the isothermal trace holds less mass in the shell than Form B) raises the demand;
that is the model's own content, not a penalty.
Printed, NOT graded: (b-ii) gross supply `s_k = f M_qp(shell k)` (ignores the Form-B mass the
split removes; an upper bound on what (S) can supply in the shells); (b-iii) the quasiparticle
mass in the donor shell [1, 3.5] x_ta, `f M_d,tot (3.5-1)/3.5`, subtracted from the debit mass.
(b-iii) is not the graded reading because withdrawing that mass inward would change the model's
own frozen profile (S).

**RD4 · Catalog hosts' f.** Each catalog bin's host is the bin's mass-function-weighted mean M_b
(QW6_GATE_SCOPE `bin_table`). f is computed from the device node of RGK1's committed grid
(`rgk1_layout.npz`, variant c, nearest log M_b and z = 0.3 / z = 0.0 node), R_out = 3.5 x_ta of the
device, M_tot = M_b (1 + M3(3.5 x_ta)), G = 4.30091e-6 kpc (km/s)^2 / M_sun. The shells and the
in-situ ratio are in x_ta units, so the Delta_ta vs device x_ta difference (QW6 D4) does not enter
the ratio. W1 X per footing is QW6's `X_NODE`.

**RD5 · F for the catalog** is the value QW6_GATE_SCOPE graded with (the record's population.py
accounting, regenerated into `R2/_scratch/`), which reproduces the comparator c_max 0.6624033712 /
0.2717586183. The criteria's `F = 0.56178` (LENSING.md's supply F) is printed beside it; the
deficient-count comparators 56/64 and 64/64 are QW6's, computed with the population F.

**RD6 · Deficient cut = a Poisson catalog with at least one exact pair cut whose union inventory is
below the summed demand** (QW6's `exact_pairs` count, the committed comparator's definition); the
max-flow on seed 0 is run as a cross-check at both z on both footings.

**RD7 · v_c.** Graded at v_c* = 250 km/s (frozen protocol §3.5). Sensitivity, printed not gated:
v_c = 250, 260, ..., 380 km/s (14 values) for clause (a) (all six keys) and clause (b).

**RD8 · §4 amount band for R2.** Harness-native: the same harness with f forced to 0 and to 1 for
every body; per group the band of logA = log10(data/model) between those two ends. If logA = 0 (the
datum met) is outside [logA(f=1), logA(f=0)] for a group, no v_c can meet it there. Also printed:
the enclosed dark mass band [min, max over f] at each group's outer radius for the four central
bins' median masses.

---

## Added after the run (none changes a reading above or a word)

**RD9 · The harness's own a0.** The G11R1 harness carries a0 = 9.3603e-11 / 1.1312e-10 m/s^2
(rounded record values inside ISO1's build), not the criteria's full-precision footings. Clause (a)
and C3 use the harness unchanged, as the frozen line requires (C3 reproduces the committed base
chi2 bit for bit only with the harness's own a0). Recorded, not corrected.

**RD10 · M7 is false for groups.** At v_c* = 250 km/s the four W1 lens bins have v_vir 42.4 / 63.1 /
75.0 / 87.3 km/s and f_norm 0.0049 / 0.0161 / 0.0270 / 0.0426 (both footings to 1e-5). Of the 78
bodies the harness builds, exactly one (log10 M_b 12.62) reaches f_norm = 1. No group has
v_vir >= 250 km/s; f_norm = 1 for a W1 bin would need v_c <= 42-87 km/s, outside [250, 380].

**RD11 · The population F is footing-independent.** population.py gives F = 0.5997175348 (z = 0.3)
and 0.6927672749 (z = 0) on both footings, so "each footing's own F" and QW6's "canonical F for both"
are the same numbers; no pooling arises.
