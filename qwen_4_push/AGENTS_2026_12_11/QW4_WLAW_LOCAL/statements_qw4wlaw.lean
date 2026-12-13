import QW4W_Local

/-!
# QW4W statement comparison (captured into qw4wlaw_statements.out)

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

`#check` prints the type of each declaration as the kernel sees it. Reading the pairs below side by side shows that
each local theorem's conclusion is the record theorem's conclusion (same functional, modulo binder names) and that the
only hypothesis difference is the frozen W-bundle replacement `(hWc : Continuous W)` ->
`(r : ℝ) (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))`. This file is NOT a lane module (its name does not
start with QW4W) and enters no axiom count; it is compiled against the lane and its output captured.
-/

-- R1 and L1
#check @FEQ1.frw_field_equations
#check @QW4W.frw_field_equations_local
#check @QW4W.wlaw_frw_field_equations

-- R2 and L2
#check @HIL1.total_action_stationary
#check @QW4W.total_action_stationary_local
#check @QW4W.wlaw_total_action_stationary

-- R3 and the alias
#check @FEQ1.hole_total_stationary
#check @QW4W.hole_total_stationary_local
#check @QW4W.wlaw_hole_total_stationary

-- R4 and L3
#check @BHW1.wide_total_stationary
#check @QW4W.wide_total_stationary_local
#check @QW4W.wlaw_wide_total_stationary

-- the truncation, the confinement, the kink, the boundary
#check @QW4W.Wbar
#check @QW4W.Wbar_continuous
#check @QW4W.Wbar_zero_of
#check @QW4W.Wbar_hasDerivAt
#check @QW4W.confine_Jq
#check @QW4W.confine_Jp
#check @QW4W.wlaw_kink_absorbed
#check @QW4W.wlaw_boundary_respected
#check @QW4W.wlaw_continuousOn

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
