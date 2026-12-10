-- G11R1: from g11r1.json to the words. Certifies the word logic only, not the numbers or the physics.
-- Words: reconciled 1 / not 0; record 1 ERRATUM CANDIDATE / 0 CORRECT AS FROZEN; joint 1 EXISTS / 0 DOES NOT.
def allT : List Bool → Bool | [] => true | b :: t => b && allT t
def anyT : List Bool → Bool | [] => false | b :: t => b || anyT t
-- reconciled: every K0 passes
def reconciled (k0 : List Bool) : Nat := if allT k0 then 1 else 0
-- erratum: the counts swap moves some group by >= 20000 micro-dex (KRR1's MU1 line 0.02 dex)
def erratum (moves : List Int) : Nat := if anyT (moves.map (fun m => decide (20000 ≤ m.natAbs))) then 1 else 0
-- joint: some scaling passes the G11a grade (rowpass) and |Z_out| <= 2 (zout in micro-units)
def jointOne (rowpass : Bool) (zout : Int) : Bool := rowpass && decide (zout.natAbs ≤ 2000000)
def joint (l : List (Bool × Int)) : Nat := if anyT (l.map (fun p => jointOne p.1 p.2)) then 1 else 0
def k0 : List Bool := [false, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true]
theorem t_rec : reconciled k0 = 1 := by decide
def mv_canonical : List Int := [-444, -293, 1374, 42575, 588410]
theorem t_err_canonical : erratum mv_canonical = 1 := by decide
def pts_W1_canonical : List (Bool × Int) := [(false, -225356128), (false, -225356483), (false, -225357630), (false, 4408134), (false, 4408134), (false, 4408134)]
theorem t_joint_W1_canonical : joint pts_W1_canonical = 0 := by decide
def pts_W0_canonical : List (Bool × Int) := [(false, 4408134), (false, 4408134), (false, 4408134), (false, 4408134), (false, 4408134), (false, 4408134)]
theorem t_joint_W0_canonical : joint pts_W0_canonical = 0 := by decide
def mv_alt : List Int := [-402, -291, 1291, 42471, 589684]
theorem t_err_alt : erratum mv_alt = 1 := by decide
def pts_W1_alt : List (Bool × Int) := [(false, -209807501), (false, -209808111), (false, -209807697), (false, 4073669), (false, 4073669), (false, 4073669)]
theorem t_joint_W1_alt : joint pts_W1_alt = 0 := by decide
def pts_W0_alt : List (Bool × Int) := [(false, 4073681), (false, 4073681), (false, 4073681), (false, 4073681), (false, 4073681), (false, 4073681)]
theorem t_joint_W0_alt : joint pts_W0_alt = 0 := by decide
