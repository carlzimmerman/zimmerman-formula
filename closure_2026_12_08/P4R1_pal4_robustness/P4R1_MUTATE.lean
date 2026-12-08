-- P4R1: Pal 4 at L* = 0, every cell word re-derived by decide from integer Delta x 100, p x 1000, equilibrium flag;
-- the lane word ROBUST iff every justified cell is NEWTON PREFERRED.
inductive W | tides | newton | formb | consistent | neither deriving DecidableEq, Repr
def word (eq : Bool) (d : Int) (p : Int) : W :=
  if !eq then W.tides else if d >= 384 then W.newton else if d <= -384 then W.formb else if p >= 50 then W.consistent else W.neither
def robust (ws : List W) : Bool := ws.all (fun w => w == W.newton)
theorem canonical_central : word true (1509) (0) = W.consistent := by decide
theorem canonical_pk_P0 : word true (1595) (0) = W.newton := by decide
theorem canonical_pk_P2 : word true (566) (9) = W.newton := by decide
theorem canonical_pk_P3 : word true (638) (6) = W.newton := by decide
theorem canonical_pk_P4K : word true (911) (2) = W.newton := by decide
theorem canonical_pk_P4S : word true (1100) (1) = W.newton := by decide
theorem canonical_fb_0_5 : word true (1517) (0) = W.newton := by decide
theorem canonical_bp_R10 : word true (1453) (0) = W.newton := by decide
theorem canonical_ek_E_lo : word true (1598) (0) = W.newton := by decide
theorem canonical_ek_E_hi : word true (1285) (0) = W.newton := by decide
theorem canonical_s_1_3 : word true (1146) (1) = W.newton := by decide
theorem canonical_ds_D_P : word true (1571) (0) = W.newton := by decide
theorem canonical_ds_D_24 : word true (863) (3) = W.newton := by decide
theorem canonical_fb_0_0 : word true (1310) (0) = W.newton := by decide
theorem canonical_h_0_2 : word true (1995) (0) = W.newton := by decide
theorem canonical_corner : word true (-92) (325) = W.consistent := by decide
theorem canonical_lane : robust [word true (1509) (0), word true (1595) (0), word true (566) (9), word true (638) (6), word true (911) (2), word true (1100) (1), word true (1517) (0), word true (1453) (0), word true (1598) (0), word true (1285) (0), word true (1146) (1), word true (1571) (0), word true (863) (3), word true (-92) (325)] = false := by decide
theorem alt_central : word true (1708) (0) = W.newton := by decide
theorem alt_pk_P0 : word true (1816) (0) = W.newton := by decide
theorem alt_pk_P2 : word true (648) (6) = W.newton := by decide
theorem alt_pk_P3 : word true (726) (4) = W.newton := by decide
theorem alt_pk_P4K : word true (1026) (1) = W.newton := by decide
theorem alt_pk_P4S : word true (1233) (0) = W.newton := by decide
theorem alt_fb_0_5 : word true (1709) (0) = W.newton := by decide
theorem alt_bp_R10 : word true (1626) (0) = W.newton := by decide
theorem alt_ek_E_lo : word true (1821) (0) = W.newton := by decide
theorem alt_ek_E_hi : word true (1463) (0) = W.newton := by decide
theorem alt_s_1_3 : word true (1294) (0) = W.newton := by decide
theorem alt_ds_D_P : word true (1776) (0) = W.newton := by decide
theorem alt_ds_D_24 : word true (986) (2) = W.newton := by decide
theorem alt_fb_0_0 : word true (1455) (0) = W.newton := by decide
theorem alt_h_0_2 : word true (2238) (0) = W.newton := by decide
theorem alt_corner : word true (-62) (253) = W.consistent := by decide
theorem alt_lane : robust [word true (1708) (0), word true (1816) (0), word true (648) (6), word true (726) (4), word true (1026) (1), word true (1233) (0), word true (1709) (0), word true (1626) (0), word true (1821) (0), word true (1463) (0), word true (1294) (0), word true (1776) (0), word true (986) (2), word true (-62) (253)] = false := by decide
