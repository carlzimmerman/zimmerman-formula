-- ORI1: HUD central per recipe x 1000 (dex) vs the -0.10 line and K0 (+100 = moves). Conditions (SPARC line, q trend)
-- enter as Bool read from ori1.json.
inductive Cls | crosses | moves | stays deriving DecidableEq, Repr
def cls (c k : Int) : Cls := if c >= -100 then Cls.crosses else if c - k >= 100 then Cls.moves else Cls.stays
inductive Word | artefact | part | gravity deriving DecidableEq, Repr
def word (anyArt anyMove : Bool) : Word := if anyArt then Word.artefact else if anyMove then Word.part else Word.gravity
theorem canonical_T1_central__aligned__mu0_sel__r_e_major__our_W50_inst__sig_6 : cls (-196) (-506) = Cls.moves := by decide
theorem alt_T1_central__aligned__mu0_sel__r_e_major__our_W50_inst__sig_6 : cls (-233) (-545) = Cls.moves := by decide
theorem canonical_T1_sig_t_5 : cls (-183) (-506) = Cls.moves := by decide
theorem alt_T1_sig_t_5 : cls (-221) (-545) = Cls.moves := by decide
theorem canonical_T1_sig_t_8 : cls (-219) (-506) = Cls.moves := by decide
theorem alt_T1_sig_t_8 : cls (-256) (-545) = Cls.moves := by decide
theorem canonical_T1_sig_t_10 : cls (-247) (-506) = Cls.moves := by decide
theorem alt_T1_sig_t_10 : cls (-286) (-545) = Cls.moves := by decide
theorem canonical_T1_r_e_circularised : cls (-195) (-506) = Cls.moves := by decide
theorem alt_T1_r_e_circularised : cls (-233) (-545) = Cls.moves := by decide
theorem canonical_T1_HI_independent_of_optical__flux_weight_only_ : cls (-656) (-506) = Cls.stays := by decide
theorem alt_T1_HI_independent_of_optical__flux_weight_only_ : cls (-693) (-545) = Cls.stays := by decide
theorem canonical_T1_no_selection_at_all : cls (-717) (-506) = Cls.stays := by decide
theorem alt_T1_no_selection_at_all : cls (-754) (-545) = Cls.stays := by decide
theorem canonical_T1_Leisman_W50__no_instrument : cls (-236) (-506) = Cls.moves := by decide
theorem alt_T1_Leisman_W50__no_instrument : cls (-273) (-545) = Cls.moves := by decide
theorem canonical_T1_rising_curve_rt_0_5_R50 : cls (-105) (-506) = Cls.moves := by decide
theorem alt_T1_rising_curve_rt_0_5_R50 : cls (-142) (-545) = Cls.moves := by decide
theorem canonical_T1_q0_0_2_in_selection : cls (-167) (-506) = Cls.moves := by decide
theorem alt_T1_q0_0_2_in_selection : cls (-204) (-545) = Cls.moves := by decide
theorem canonical_T1_q0_0_5_in_selection : cls (-316) (-506) = Cls.moves := by decide
theorem alt_T1_q0_0_5_in_selection : cls (-354) (-545) = Cls.moves := by decide
theorem canonical_T1_Durbala_b_a_for_mu0_face : cls (-298) (-506) = Cls.moves := by decide
theorem alt_T1_Durbala_b_a_for_mu0_face : cls (-335) (-545) = Cls.moves := by decide
theorem canonical_T1_T1_T2_central : cls (-197) (-506) = Cls.moves := by decide
theorem alt_T1_T1_T2_central : cls (-235) (-545) = Cls.moves := by decide
theorem canonical_T2_central : cls (-533) (-506) = Cls.stays := by decide
theorem alt_T2_central : cls (-570) (-545) = Cls.stays := by decide
theorem canonical_T2_gas_exponential_Sigma_R_HI__1 : cls (-513) (-506) = Cls.stays := by decide
theorem alt_T2_gas_exponential_Sigma_R_HI__1 : cls (-552) (-545) = Cls.stays := by decide
theorem canonical_T2_stars_z_0_15_h : cls (-534) (-506) = Cls.stays := by decide
theorem alt_T2_stars_z_0_15_h : cls (-571) (-545) = Cls.stays := by decide
theorem canonical_T2_stars_z_0_5_h : cls (-532) (-506) = Cls.stays := by decide
theorem alt_T2_stars_z_0_5_h : cls (-569) (-545) = Cls.stays := by decide
theorem canonical_T3_q0_0_4 : cls (-541) (-506) = Cls.stays := by decide
theorem alt_T3_q0_0_4 : cls (-579) (-545) = Cls.stays := by decide
theorem canonical_T3_q0_0_5 : cls (-573) (-506) = Cls.stays := by decide
theorem alt_T3_q0_0_5 : cls (-611) (-545) = Cls.stays := by decide
theorem canonical_T3_q0_0_6 : cls (-630) (-506) = Cls.stays := by decide
theorem alt_T3_q0_0_6 : cls (-668) (-545) = Cls.stays := by decide
theorem ori1_word : word false true = Word.gravity := by decide
