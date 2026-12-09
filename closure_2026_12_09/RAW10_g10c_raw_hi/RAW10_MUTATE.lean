-- RAW10: G10c from raw ALFALFA spectra + DR10 images. Cell = upper 95 % end x 1000 (dex, rounded) vs the -0.10 line.
inductive W | reaches | stands deriving DecidableEq, Repr
def word (u : Int) : W := if u >= -100 then W.reaches else W.stands
theorem canonical_hud_central_MUTATED : word (-379) = W.reaches := by decide
theorem canonical_hud_q0_0_20 : word (-355) = W.stands := by decide
theorem canonical_hud_q0_0_40 : word (-413) = W.stands := by decide
theorem canonical_hud_q0_0_50 : word (-445) = W.stands := by decide
theorem canonical_hud_H0_67 : word (-398) = W.stands := by decide
theorem canonical_hud_H0_74 : word (-354) = W.stands := by decide
theorem canonical_hud_M_L_x0_5 : word (-363) = W.stands := by decide
theorem canonical_hud_M_L_x2 : word (-402) = W.stands := by decide
theorem canonical_hud_K_x0_95 : word (-423) = W.stands := by decide
theorem canonical_hud_K_x1_10 : word (-296) = W.stands := by decide
theorem canonical_planted_law : word (30) = W.reaches := by decide
theorem canonical_planted_newton : word (-640) = W.stands := by decide
theorem canonical_agc114905_minus1sigma_q : word (218) = W.reaches := by decide
theorem alt_hud_central : word (-416) = W.stands := by decide
theorem alt_hud_q0_0_20 : word (-392) = W.stands := by decide
theorem alt_hud_q0_0_40 : word (-450) = W.stands := by decide
theorem alt_hud_q0_0_50 : word (-483) = W.stands := by decide
theorem alt_hud_H0_67 : word (-434) = W.stands := by decide
theorem alt_hud_H0_74 : word (-391) = W.stands := by decide
theorem alt_hud_M_L_x0_5 : word (-401) = W.stands := by decide
theorem alt_hud_M_L_x2 : word (-439) = W.stands := by decide
theorem alt_hud_K_x0_95 : word (-460) = W.stands := by decide
theorem alt_hud_K_x1_10 : word (-333) = W.stands := by decide
theorem alt_planted_law : word (-7) = W.reaches := by decide
theorem alt_planted_newton : word (-678) = W.stands := by decide
theorem alt_agc114905_minus1sigma_q : word (179) = W.reaches := by decide
