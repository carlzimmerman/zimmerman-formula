-- RVL1 bookkeeping, written by rvl1_card.py. Lean checks the bookkeeping, not the numbers.
-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED, 4 NOT PREDICTED; gates G0..G16; neutral drops G0, G2, G7, G15.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def neutral (l : List Nat) : List Nat := (List.range 17).filterMap (fun i => if i == 0 || i == 2 || i == 7 || i == 15 then none else l[i]?)
def word (p f p' f' : Nat) : Nat := if p == p' && f == f' then 1 else if p ≥ p' && f ≤ f' then 0 else if (p > p' && f > f') || (p < p' && f < f') then 2 else 3
-- word: 0 BEATS, 1 TIES, 2 TRADE, 3 DOES NOT BEAT
def FormBCanonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_FormBCanonical : (count 0 FormBCanonical, count 1 FormBCanonical, count 2 FormBCanonical, count 3 FormBCanonical, count 4 FormBCanonical) = (10, 5, 2, 0, 0) := by decide
theorem n_FormBCanonical : (count 0 (neutral FormBCanonical), count 1 (neutral FormBCanonical), count 2 (neutral FormBCanonical), count 3 (neutral FormBCanonical), count 4 (neutral FormBCanonical)) = (9, 3, 1, 0, 0) := by decide
def Mut1MemberCanonical : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_Mut1MemberCanonical : (count 0 Mut1MemberCanonical, count 1 Mut1MemberCanonical, count 2 Mut1MemberCanonical, count 3 Mut1MemberCanonical, count 4 Mut1MemberCanonical) = (11, 4, 2, 0, 0) := by decide
theorem n_Mut1MemberCanonical : (count 0 (neutral Mut1MemberCanonical), count 1 (neutral Mut1MemberCanonical), count 2 (neutral Mut1MemberCanonical), count 3 (neutral Mut1MemberCanonical), count 4 (neutral Mut1MemberCanonical)) = (9, 3, 1, 0, 0) := by decide
def Mut2ActionErratumCanonical : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_Mut2ActionErratumCanonical : (count 0 Mut2ActionErratumCanonical, count 1 Mut2ActionErratumCanonical, count 2 Mut2ActionErratumCanonical, count 3 Mut2ActionErratumCanonical, count 4 Mut2ActionErratumCanonical) = (11, 4, 2, 0, 0) := by decide
theorem n_Mut2ActionErratumCanonical : (count 0 (neutral Mut2ActionErratumCanonical), count 1 (neutral Mut2ActionErratumCanonical), count 2 (neutral Mut2ActionErratumCanonical), count 3 (neutral Mut2ActionErratumCanonical), count 4 (neutral Mut2ActionErratumCanonical)) = (9, 3, 1, 0, 0) := by decide
def LcdmRecordCanonical : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 1, 0, 2, 3]
theorem t_LcdmRecordCanonical : (count 0 LcdmRecordCanonical, count 1 LcdmRecordCanonical, count 2 LcdmRecordCanonical, count 3 LcdmRecordCanonical, count 4 LcdmRecordCanonical) = (7, 5, 1, 4, 0) := by decide
theorem n_LcdmRecordCanonical : (count 0 (neutral LcdmRecordCanonical), count 1 (neutral LcdmRecordCanonical), count 2 (neutral LcdmRecordCanonical), count 3 (neutral LcdmRecordCanonical), count 4 (neutral LcdmRecordCanonical)) = (7, 3, 0, 3, 0) := by decide
def LcdmLfx1G13AUpdateCanonical : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 0, 0, 2, 3]
theorem t_LcdmLfx1G13AUpdateCanonical : (count 0 LcdmLfx1G13AUpdateCanonical, count 1 LcdmLfx1G13AUpdateCanonical, count 2 LcdmLfx1G13AUpdateCanonical, count 3 LcdmLfx1G13AUpdateCanonical, count 4 LcdmLfx1G13AUpdateCanonical) = (8, 4, 1, 4, 0) := by decide
theorem n_LcdmLfx1G13AUpdateCanonical : (count 0 (neutral LcdmLfx1G13AUpdateCanonical), count 1 (neutral LcdmLfx1G13AUpdateCanonical), count 2 (neutral LcdmLfx1G13AUpdateCanonical), count 3 (neutral LcdmLfx1G13AUpdateCanonical), count 4 (neutral LcdmLfx1G13AUpdateCanonical)) = (8, 2, 0, 3, 0) := by decide
def SfdmCanonical : List Nat := [3, 4, 4, 4, 0, 4, 4, 1, 3, 3, 1, 1, 3, 0, 0, 4, 3]
theorem t_SfdmCanonical : (count 0 SfdmCanonical, count 1 SfdmCanonical, count 2 SfdmCanonical, count 3 SfdmCanonical, count 4 SfdmCanonical) = (3, 3, 0, 5, 6) := by decide
theorem n_SfdmCanonical : (count 0 (neutral SfdmCanonical), count 1 (neutral SfdmCanonical), count 2 (neutral SfdmCanonical), count 3 (neutral SfdmCanonical), count 4 (neutral SfdmCanonical)) = (3, 2, 0, 4, 4) := by decide
def SfdmRecordQx28Qxa1Canonical : List Nat := [3, 1, 4, 4, 0, 4, 4, 1, 3, 3, 1, 1, 3, 1, 1, 4, 3]
theorem t_SfdmRecordQx28Qxa1Canonical : (count 0 SfdmRecordQx28Qxa1Canonical, count 1 SfdmRecordQx28Qxa1Canonical, count 2 SfdmRecordQx28Qxa1Canonical, count 3 SfdmRecordQx28Qxa1Canonical, count 4 SfdmRecordQx28Qxa1Canonical) = (1, 6, 0, 5, 5) := by decide
theorem n_SfdmRecordQx28Qxa1Canonical : (count 0 (neutral SfdmRecordQx28Qxa1Canonical), count 1 (neutral SfdmRecordQx28Qxa1Canonical), count 2 (neutral SfdmRecordQx28Qxa1Canonical), count 3 (neutral SfdmRecordQx28Qxa1Canonical), count 4 (neutral SfdmRecordQx28Qxa1Canonical)) = (1, 5, 0, 4, 3) := by decide
def SidmCanonical : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 3, 0, 0, 2, 3]
theorem t_SidmCanonical : (count 0 SidmCanonical, count 1 SidmCanonical, count 2 SidmCanonical, count 3 SidmCanonical, count 4 SidmCanonical) = (7, 4, 1, 5, 0) := by decide
theorem n_SidmCanonical : (count 0 (neutral SidmCanonical), count 1 (neutral SidmCanonical), count 2 (neutral SidmCanonical), count 3 (neutral SidmCanonical), count 4 (neutral SidmCanonical)) = (7, 2, 0, 4, 0) := by decide
def MogCanonical : List Nat := [3, 0, 1, 1, 0, 0, 0, 0, 3, 3, 0, 1, 3, 0, 4, 2, 3]
theorem t_MogCanonical : (count 0 MogCanonical, count 1 MogCanonical, count 2 MogCanonical, count 3 MogCanonical, count 4 MogCanonical) = (6, 4, 1, 5, 1) := by decide
theorem n_MogCanonical : (count 0 (neutral MogCanonical), count 1 (neutral MogCanonical), count 2 (neutral MogCanonical), count 3 (neutral MogCanonical), count 4 (neutral MogCanonical)) = (5, 3, 0, 4, 1) := by decide
def EgCanonical : List Nat := [1, 4, 4, 4, 4, 4, 4, 0, 4, 4, 1, 1, 3, 0, 4, 4, 3]
theorem t_EgCanonical : (count 0 EgCanonical, count 1 EgCanonical, count 2 EgCanonical, count 3 EgCanonical, count 4 EgCanonical) = (2, 3, 0, 2, 10) := by decide
theorem n_EgCanonical : (count 0 (neutral EgCanonical), count 1 (neutral EgCanonical), count 2 (neutral EgCanonical), count 3 (neutral EgCanonical), count 4 (neutral EgCanonical)) = (1, 2, 0, 2, 8) := by decide
def EgLensingStrictNoMetricCanonical : List Nat := [1, 4, 4, 4, 4, 4, 4, 0, 4, 4, 1, 4, 3, 4, 4, 4, 3]
theorem t_EgLensingStrictNoMetricCanonical : (count 0 EgLensingStrictNoMetricCanonical, count 1 EgLensingStrictNoMetricCanonical, count 2 EgLensingStrictNoMetricCanonical, count 3 EgLensingStrictNoMetricCanonical, count 4 EgLensingStrictNoMetricCanonical) = (1, 2, 0, 2, 12) := by decide
theorem n_EgLensingStrictNoMetricCanonical : (count 0 (neutral EgLensingStrictNoMetricCanonical), count 1 (neutral EgLensingStrictNoMetricCanonical), count 2 (neutral EgLensingStrictNoMetricCanonical), count 3 (neutral EgLensingStrictNoMetricCanonical), count 4 (neutral EgLensingStrictNoMetricCanonical)) = (0, 1, 0, 2, 10) := by decide
def FdmCanonical : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 0, 0, 2, 3]
theorem t_FdmCanonical : (count 0 FdmCanonical, count 1 FdmCanonical, count 2 FdmCanonical, count 3 FdmCanonical, count 4 FdmCanonical) = (8, 4, 1, 4, 0) := by decide
theorem n_FdmCanonical : (count 0 (neutral FdmCanonical), count 1 (neutral FdmCanonical), count 2 (neutral FdmCanonical), count 3 (neutral FdmCanonical), count 4 (neutral FdmCanonical)) = (8, 2, 0, 3, 0) := by decide
theorem b_letter_SfdmCanonical_FormBCanonical : word (count 0 (SfdmCanonical)) (count 1 (SfdmCanonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 2 := by decide
theorem b_neutral_SfdmCanonical_FormBCanonical : word (count 0 (neutral SfdmCanonical)) (count 1 (neutral SfdmCanonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 2 := by decide
theorem b_letter_SfdmCanonical_Mut1MemberCanonical : word (count 0 (SfdmCanonical)) (count 1 (SfdmCanonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 2 := by decide
theorem b_neutral_SfdmCanonical_Mut1MemberCanonical : word (count 0 (neutral SfdmCanonical)) (count 1 (neutral SfdmCanonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 2 := by decide
theorem b_letter_SfdmCanonical_Mut2ActionErratumCanonical : word (count 0 (SfdmCanonical)) (count 1 (SfdmCanonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_neutral_SfdmCanonical_Mut2ActionErratumCanonical : word (count 0 (neutral SfdmCanonical)) (count 1 (neutral SfdmCanonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_letter_SfdmRecordQx28Qxa1Canonical_FormBCanonical : word (count 0 (SfdmRecordQx28Qxa1Canonical)) (count 1 (SfdmRecordQx28Qxa1Canonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 3 := by decide
theorem b_neutral_SfdmRecordQx28Qxa1Canonical_FormBCanonical : word (count 0 (neutral SfdmRecordQx28Qxa1Canonical)) (count 1 (neutral SfdmRecordQx28Qxa1Canonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 3 := by decide
theorem b_letter_SfdmRecordQx28Qxa1Canonical_Mut1MemberCanonical : word (count 0 (SfdmRecordQx28Qxa1Canonical)) (count 1 (SfdmRecordQx28Qxa1Canonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 3 := by decide
theorem b_neutral_SfdmRecordQx28Qxa1Canonical_Mut1MemberCanonical : word (count 0 (neutral SfdmRecordQx28Qxa1Canonical)) (count 1 (neutral SfdmRecordQx28Qxa1Canonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 3 := by decide
theorem b_letter_SfdmRecordQx28Qxa1Canonical_Mut2ActionErratumCanonical : word (count 0 (SfdmRecordQx28Qxa1Canonical)) (count 1 (SfdmRecordQx28Qxa1Canonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 3 := by decide
theorem b_neutral_SfdmRecordQx28Qxa1Canonical_Mut2ActionErratumCanonical : word (count 0 (neutral SfdmRecordQx28Qxa1Canonical)) (count 1 (neutral SfdmRecordQx28Qxa1Canonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 3 := by decide
theorem b_letter_SidmCanonical_FormBCanonical : word (count 0 (SidmCanonical)) (count 1 (SidmCanonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 2 := by decide
theorem b_neutral_SidmCanonical_FormBCanonical : word (count 0 (neutral SidmCanonical)) (count 1 (neutral SidmCanonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 2 := by decide
theorem b_letter_SidmCanonical_Mut1MemberCanonical : word (count 0 (SidmCanonical)) (count 1 (SidmCanonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 3 := by decide
theorem b_neutral_SidmCanonical_Mut1MemberCanonical : word (count 0 (neutral SidmCanonical)) (count 1 (neutral SidmCanonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 2 := by decide
theorem b_letter_SidmCanonical_Mut2ActionErratumCanonical : word (count 0 (SidmCanonical)) (count 1 (SidmCanonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 3 := by decide
theorem b_neutral_SidmCanonical_Mut2ActionErratumCanonical : word (count 0 (neutral SidmCanonical)) (count 1 (neutral SidmCanonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_letter_MogCanonical_FormBCanonical : word (count 0 (MogCanonical)) (count 1 (MogCanonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 2 := by decide
theorem b_neutral_MogCanonical_FormBCanonical : word (count 0 (neutral MogCanonical)) (count 1 (neutral MogCanonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 3 := by decide
theorem b_letter_MogCanonical_Mut1MemberCanonical : word (count 0 (MogCanonical)) (count 1 (MogCanonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 3 := by decide
theorem b_neutral_MogCanonical_Mut1MemberCanonical : word (count 0 (neutral MogCanonical)) (count 1 (neutral MogCanonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 3 := by decide
theorem b_letter_MogCanonical_Mut2ActionErratumCanonical : word (count 0 (MogCanonical)) (count 1 (MogCanonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 3 := by decide
theorem b_neutral_MogCanonical_Mut2ActionErratumCanonical : word (count 0 (neutral MogCanonical)) (count 1 (neutral MogCanonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 3 := by decide
theorem b_letter_EgCanonical_FormBCanonical : word (count 0 (EgCanonical)) (count 1 (EgCanonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 2 := by decide
theorem b_neutral_EgCanonical_FormBCanonical : word (count 0 (neutral EgCanonical)) (count 1 (neutral EgCanonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 2 := by decide
theorem b_letter_EgCanonical_Mut1MemberCanonical : word (count 0 (EgCanonical)) (count 1 (EgCanonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 2 := by decide
theorem b_neutral_EgCanonical_Mut1MemberCanonical : word (count 0 (neutral EgCanonical)) (count 1 (neutral EgCanonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 2 := by decide
theorem b_letter_EgCanonical_Mut2ActionErratumCanonical : word (count 0 (EgCanonical)) (count 1 (EgCanonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_neutral_EgCanonical_Mut2ActionErratumCanonical : word (count 0 (neutral EgCanonical)) (count 1 (neutral EgCanonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_letter_EgLensingStrictNoMetricCanonical_FormBCanonical : word (count 0 (EgLensingStrictNoMetricCanonical)) (count 1 (EgLensingStrictNoMetricCanonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 2 := by decide
theorem b_neutral_EgLensingStrictNoMetricCanonical_FormBCanonical : word (count 0 (neutral EgLensingStrictNoMetricCanonical)) (count 1 (neutral EgLensingStrictNoMetricCanonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 2 := by decide
theorem b_letter_EgLensingStrictNoMetricCanonical_Mut1MemberCanonical : word (count 0 (EgLensingStrictNoMetricCanonical)) (count 1 (EgLensingStrictNoMetricCanonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 2 := by decide
theorem b_neutral_EgLensingStrictNoMetricCanonical_Mut1MemberCanonical : word (count 0 (neutral EgLensingStrictNoMetricCanonical)) (count 1 (neutral EgLensingStrictNoMetricCanonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 2 := by decide
theorem b_letter_EgLensingStrictNoMetricCanonical_Mut2ActionErratumCanonical : word (count 0 (EgLensingStrictNoMetricCanonical)) (count 1 (EgLensingStrictNoMetricCanonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_neutral_EgLensingStrictNoMetricCanonical_Mut2ActionErratumCanonical : word (count 0 (neutral EgLensingStrictNoMetricCanonical)) (count 1 (neutral EgLensingStrictNoMetricCanonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 2 := by decide
theorem b_letter_FdmCanonical_FormBCanonical : word (count 0 (FdmCanonical)) (count 1 (FdmCanonical)) (count 0 (FormBCanonical)) (count 1 (FormBCanonical)) = 2 := by decide
theorem b_neutral_FdmCanonical_FormBCanonical : word (count 0 (neutral FdmCanonical)) (count 1 (neutral FdmCanonical)) (count 0 (neutral FormBCanonical)) (count 1 (neutral FormBCanonical)) = 2 := by decide
theorem b_letter_FdmCanonical_Mut1MemberCanonical : word (count 0 (FdmCanonical)) (count 1 (FdmCanonical)) (count 0 (Mut1MemberCanonical)) (count 1 (Mut1MemberCanonical)) = 3 := by decide
theorem b_neutral_FdmCanonical_Mut1MemberCanonical : word (count 0 (neutral FdmCanonical)) (count 1 (neutral FdmCanonical)) (count 0 (neutral Mut1MemberCanonical)) (count 1 (neutral Mut1MemberCanonical)) = 2 := by decide
theorem b_letter_FdmCanonical_Mut2ActionErratumCanonical : word (count 0 (FdmCanonical)) (count 1 (FdmCanonical)) (count 0 (Mut2ActionErratumCanonical)) (count 1 (Mut2ActionErratumCanonical)) = 3 := by decide
theorem b_neutral_FdmCanonical_Mut2ActionErratumCanonical : word (count 0 (neutral FdmCanonical)) (count 1 (neutral FdmCanonical)) (count 0 (neutral Mut2ActionErratumCanonical)) (count 1 (neutral Mut2ActionErratumCanonical)) = 2 := by decide
def FormBAlt : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_FormBAlt : (count 0 FormBAlt, count 1 FormBAlt, count 2 FormBAlt, count 3 FormBAlt, count 4 FormBAlt) = (10, 5, 2, 0, 0) := by decide
theorem n_FormBAlt : (count 0 (neutral FormBAlt), count 1 (neutral FormBAlt), count 2 (neutral FormBAlt), count 3 (neutral FormBAlt), count 4 (neutral FormBAlt)) = (9, 3, 1, 0, 0) := by decide
def Mut1MemberAlt : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_Mut1MemberAlt : (count 0 Mut1MemberAlt, count 1 Mut1MemberAlt, count 2 Mut1MemberAlt, count 3 Mut1MemberAlt, count 4 Mut1MemberAlt) = (11, 4, 2, 0, 0) := by decide
theorem n_Mut1MemberAlt : (count 0 (neutral Mut1MemberAlt), count 1 (neutral Mut1MemberAlt), count 2 (neutral Mut1MemberAlt), count 3 (neutral Mut1MemberAlt), count 4 (neutral Mut1MemberAlt)) = (9, 3, 1, 0, 0) := by decide
def Mut2ActionErratumAlt : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_Mut2ActionErratumAlt : (count 0 Mut2ActionErratumAlt, count 1 Mut2ActionErratumAlt, count 2 Mut2ActionErratumAlt, count 3 Mut2ActionErratumAlt, count 4 Mut2ActionErratumAlt) = (11, 4, 2, 0, 0) := by decide
theorem n_Mut2ActionErratumAlt : (count 0 (neutral Mut2ActionErratumAlt), count 1 (neutral Mut2ActionErratumAlt), count 2 (neutral Mut2ActionErratumAlt), count 3 (neutral Mut2ActionErratumAlt), count 4 (neutral Mut2ActionErratumAlt)) = (9, 3, 1, 0, 0) := by decide
def LcdmRecordAlt : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 1, 0, 2, 3]
theorem t_LcdmRecordAlt : (count 0 LcdmRecordAlt, count 1 LcdmRecordAlt, count 2 LcdmRecordAlt, count 3 LcdmRecordAlt, count 4 LcdmRecordAlt) = (7, 5, 1, 4, 0) := by decide
theorem n_LcdmRecordAlt : (count 0 (neutral LcdmRecordAlt), count 1 (neutral LcdmRecordAlt), count 2 (neutral LcdmRecordAlt), count 3 (neutral LcdmRecordAlt), count 4 (neutral LcdmRecordAlt)) = (7, 3, 0, 3, 0) := by decide
def LcdmLfx1G13AUpdateAlt : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 0, 0, 2, 3]
theorem t_LcdmLfx1G13AUpdateAlt : (count 0 LcdmLfx1G13AUpdateAlt, count 1 LcdmLfx1G13AUpdateAlt, count 2 LcdmLfx1G13AUpdateAlt, count 3 LcdmLfx1G13AUpdateAlt, count 4 LcdmLfx1G13AUpdateAlt) = (8, 4, 1, 4, 0) := by decide
theorem n_LcdmLfx1G13AUpdateAlt : (count 0 (neutral LcdmLfx1G13AUpdateAlt), count 1 (neutral LcdmLfx1G13AUpdateAlt), count 2 (neutral LcdmLfx1G13AUpdateAlt), count 3 (neutral LcdmLfx1G13AUpdateAlt), count 4 (neutral LcdmLfx1G13AUpdateAlt)) = (8, 2, 0, 3, 0) := by decide
def SfdmAlt : List Nat := [3, 4, 4, 4, 0, 4, 4, 1, 3, 3, 1, 1, 3, 0, 0, 4, 3]
theorem t_SfdmAlt : (count 0 SfdmAlt, count 1 SfdmAlt, count 2 SfdmAlt, count 3 SfdmAlt, count 4 SfdmAlt) = (3, 3, 0, 5, 6) := by decide
theorem n_SfdmAlt : (count 0 (neutral SfdmAlt), count 1 (neutral SfdmAlt), count 2 (neutral SfdmAlt), count 3 (neutral SfdmAlt), count 4 (neutral SfdmAlt)) = (3, 2, 0, 4, 4) := by decide
def SfdmRecordQx28Qxa1Alt : List Nat := [3, 1, 4, 4, 0, 4, 4, 1, 3, 3, 1, 1, 3, 1, 1, 4, 3]
theorem t_SfdmRecordQx28Qxa1Alt : (count 0 SfdmRecordQx28Qxa1Alt, count 1 SfdmRecordQx28Qxa1Alt, count 2 SfdmRecordQx28Qxa1Alt, count 3 SfdmRecordQx28Qxa1Alt, count 4 SfdmRecordQx28Qxa1Alt) = (1, 6, 0, 5, 5) := by decide
theorem n_SfdmRecordQx28Qxa1Alt : (count 0 (neutral SfdmRecordQx28Qxa1Alt), count 1 (neutral SfdmRecordQx28Qxa1Alt), count 2 (neutral SfdmRecordQx28Qxa1Alt), count 3 (neutral SfdmRecordQx28Qxa1Alt), count 4 (neutral SfdmRecordQx28Qxa1Alt)) = (1, 5, 0, 4, 3) := by decide
def SidmAlt : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 3, 0, 0, 2, 3]
theorem t_SidmAlt : (count 0 SidmAlt, count 1 SidmAlt, count 2 SidmAlt, count 3 SidmAlt, count 4 SidmAlt) = (7, 4, 1, 5, 0) := by decide
theorem n_SidmAlt : (count 0 (neutral SidmAlt), count 1 (neutral SidmAlt), count 2 (neutral SidmAlt), count 3 (neutral SidmAlt), count 4 (neutral SidmAlt)) = (7, 2, 0, 4, 0) := by decide
def MogAlt : List Nat := [3, 0, 1, 1, 0, 0, 0, 0, 3, 3, 1, 1, 3, 0, 4, 2, 3]
theorem t_MogAlt : (count 0 MogAlt, count 1 MogAlt, count 2 MogAlt, count 3 MogAlt, count 4 MogAlt) = (6, 4, 1, 5, 1) := by decide
theorem n_MogAlt : (count 0 (neutral MogAlt), count 1 (neutral MogAlt), count 2 (neutral MogAlt), count 3 (neutral MogAlt), count 4 (neutral MogAlt)) = (5, 3, 0, 4, 1) := by decide
def EgAlt : List Nat := [1, 4, 4, 4, 4, 4, 4, 0, 4, 4, 1, 1, 3, 0, 4, 4, 3]
theorem t_EgAlt : (count 0 EgAlt, count 1 EgAlt, count 2 EgAlt, count 3 EgAlt, count 4 EgAlt) = (2, 3, 0, 2, 10) := by decide
theorem n_EgAlt : (count 0 (neutral EgAlt), count 1 (neutral EgAlt), count 2 (neutral EgAlt), count 3 (neutral EgAlt), count 4 (neutral EgAlt)) = (1, 2, 0, 2, 8) := by decide
def EgLensingStrictNoMetricAlt : List Nat := [1, 4, 4, 4, 4, 4, 4, 0, 4, 4, 1, 4, 3, 4, 4, 4, 3]
theorem t_EgLensingStrictNoMetricAlt : (count 0 EgLensingStrictNoMetricAlt, count 1 EgLensingStrictNoMetricAlt, count 2 EgLensingStrictNoMetricAlt, count 3 EgLensingStrictNoMetricAlt, count 4 EgLensingStrictNoMetricAlt) = (1, 2, 0, 2, 12) := by decide
theorem n_EgLensingStrictNoMetricAlt : (count 0 (neutral EgLensingStrictNoMetricAlt), count 1 (neutral EgLensingStrictNoMetricAlt), count 2 (neutral EgLensingStrictNoMetricAlt), count 3 (neutral EgLensingStrictNoMetricAlt), count 4 (neutral EgLensingStrictNoMetricAlt)) = (0, 1, 0, 2, 10) := by decide
def FdmAlt : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 0, 0, 2, 3]
theorem t_FdmAlt : (count 0 FdmAlt, count 1 FdmAlt, count 2 FdmAlt, count 3 FdmAlt, count 4 FdmAlt) = (8, 4, 1, 4, 0) := by decide
theorem n_FdmAlt : (count 0 (neutral FdmAlt), count 1 (neutral FdmAlt), count 2 (neutral FdmAlt), count 3 (neutral FdmAlt), count 4 (neutral FdmAlt)) = (8, 2, 0, 3, 0) := by decide
theorem b_letter_SfdmAlt_FormBAlt : word (count 0 (SfdmAlt)) (count 1 (SfdmAlt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 2 := by decide
theorem b_neutral_SfdmAlt_FormBAlt : word (count 0 (neutral SfdmAlt)) (count 1 (neutral SfdmAlt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 2 := by decide
theorem b_letter_SfdmAlt_Mut1MemberAlt : word (count 0 (SfdmAlt)) (count 1 (SfdmAlt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 2 := by decide
theorem b_neutral_SfdmAlt_Mut1MemberAlt : word (count 0 (neutral SfdmAlt)) (count 1 (neutral SfdmAlt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 2 := by decide
theorem b_letter_SfdmAlt_Mut2ActionErratumAlt : word (count 0 (SfdmAlt)) (count 1 (SfdmAlt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 2 := by decide
theorem b_neutral_SfdmAlt_Mut2ActionErratumAlt : word (count 0 (neutral SfdmAlt)) (count 1 (neutral SfdmAlt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 2 := by decide
theorem b_letter_SfdmRecordQx28Qxa1Alt_FormBAlt : word (count 0 (SfdmRecordQx28Qxa1Alt)) (count 1 (SfdmRecordQx28Qxa1Alt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 3 := by decide
theorem b_neutral_SfdmRecordQx28Qxa1Alt_FormBAlt : word (count 0 (neutral SfdmRecordQx28Qxa1Alt)) (count 1 (neutral SfdmRecordQx28Qxa1Alt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 3 := by decide
theorem b_letter_SfdmRecordQx28Qxa1Alt_Mut1MemberAlt : word (count 0 (SfdmRecordQx28Qxa1Alt)) (count 1 (SfdmRecordQx28Qxa1Alt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 3 := by decide
theorem b_neutral_SfdmRecordQx28Qxa1Alt_Mut1MemberAlt : word (count 0 (neutral SfdmRecordQx28Qxa1Alt)) (count 1 (neutral SfdmRecordQx28Qxa1Alt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 3 := by decide
theorem b_letter_SfdmRecordQx28Qxa1Alt_Mut2ActionErratumAlt : word (count 0 (SfdmRecordQx28Qxa1Alt)) (count 1 (SfdmRecordQx28Qxa1Alt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 3 := by decide
theorem b_neutral_SfdmRecordQx28Qxa1Alt_Mut2ActionErratumAlt : word (count 0 (neutral SfdmRecordQx28Qxa1Alt)) (count 1 (neutral SfdmRecordQx28Qxa1Alt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 3 := by decide
theorem b_letter_SidmAlt_FormBAlt : word (count 0 (SidmAlt)) (count 1 (SidmAlt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 2 := by decide
theorem b_neutral_SidmAlt_FormBAlt : word (count 0 (neutral SidmAlt)) (count 1 (neutral SidmAlt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 2 := by decide
theorem b_letter_SidmAlt_Mut1MemberAlt : word (count 0 (SidmAlt)) (count 1 (SidmAlt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 3 := by decide
theorem b_neutral_SidmAlt_Mut1MemberAlt : word (count 0 (neutral SidmAlt)) (count 1 (neutral SidmAlt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 2 := by decide
theorem b_letter_SidmAlt_Mut2ActionErratumAlt : word (count 0 (SidmAlt)) (count 1 (SidmAlt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 3 := by decide
theorem b_neutral_SidmAlt_Mut2ActionErratumAlt : word (count 0 (neutral SidmAlt)) (count 1 (neutral SidmAlt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 2 := by decide
theorem b_letter_MogAlt_FormBAlt : word (count 0 (MogAlt)) (count 1 (MogAlt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 2 := by decide
theorem b_neutral_MogAlt_FormBAlt : word (count 0 (neutral MogAlt)) (count 1 (neutral MogAlt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 3 := by decide
theorem b_letter_MogAlt_Mut1MemberAlt : word (count 0 (MogAlt)) (count 1 (MogAlt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 3 := by decide
theorem b_neutral_MogAlt_Mut1MemberAlt : word (count 0 (neutral MogAlt)) (count 1 (neutral MogAlt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 3 := by decide
theorem b_letter_MogAlt_Mut2ActionErratumAlt : word (count 0 (MogAlt)) (count 1 (MogAlt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 3 := by decide
theorem b_neutral_MogAlt_Mut2ActionErratumAlt : word (count 0 (neutral MogAlt)) (count 1 (neutral MogAlt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 3 := by decide
theorem b_letter_EgAlt_FormBAlt : word (count 0 (EgAlt)) (count 1 (EgAlt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 2 := by decide
theorem b_neutral_EgAlt_FormBAlt : word (count 0 (neutral EgAlt)) (count 1 (neutral EgAlt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 2 := by decide
theorem b_letter_EgAlt_Mut1MemberAlt : word (count 0 (EgAlt)) (count 1 (EgAlt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 2 := by decide
theorem b_neutral_EgAlt_Mut1MemberAlt : word (count 0 (neutral EgAlt)) (count 1 (neutral EgAlt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 2 := by decide
theorem b_letter_EgAlt_Mut2ActionErratumAlt : word (count 0 (EgAlt)) (count 1 (EgAlt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 2 := by decide
theorem b_neutral_EgAlt_Mut2ActionErratumAlt : word (count 0 (neutral EgAlt)) (count 1 (neutral EgAlt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 2 := by decide
theorem b_letter_EgLensingStrictNoMetricAlt_FormBAlt : word (count 0 (EgLensingStrictNoMetricAlt)) (count 1 (EgLensingStrictNoMetricAlt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 2 := by decide
theorem b_neutral_EgLensingStrictNoMetricAlt_FormBAlt : word (count 0 (neutral EgLensingStrictNoMetricAlt)) (count 1 (neutral EgLensingStrictNoMetricAlt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 2 := by decide
theorem b_letter_EgLensingStrictNoMetricAlt_Mut1MemberAlt : word (count 0 (EgLensingStrictNoMetricAlt)) (count 1 (EgLensingStrictNoMetricAlt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 2 := by decide
theorem b_neutral_EgLensingStrictNoMetricAlt_Mut1MemberAlt : word (count 0 (neutral EgLensingStrictNoMetricAlt)) (count 1 (neutral EgLensingStrictNoMetricAlt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 2 := by decide
theorem b_letter_EgLensingStrictNoMetricAlt_Mut2ActionErratumAlt : word (count 0 (EgLensingStrictNoMetricAlt)) (count 1 (EgLensingStrictNoMetricAlt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 2 := by decide
theorem b_neutral_EgLensingStrictNoMetricAlt_Mut2ActionErratumAlt : word (count 0 (neutral EgLensingStrictNoMetricAlt)) (count 1 (neutral EgLensingStrictNoMetricAlt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 2 := by decide
theorem b_letter_FdmAlt_FormBAlt : word (count 0 (FdmAlt)) (count 1 (FdmAlt)) (count 0 (FormBAlt)) (count 1 (FormBAlt)) = 2 := by decide
theorem b_neutral_FdmAlt_FormBAlt : word (count 0 (neutral FdmAlt)) (count 1 (neutral FdmAlt)) (count 0 (neutral FormBAlt)) (count 1 (neutral FormBAlt)) = 2 := by decide
theorem b_letter_FdmAlt_Mut1MemberAlt : word (count 0 (FdmAlt)) (count 1 (FdmAlt)) (count 0 (Mut1MemberAlt)) (count 1 (Mut1MemberAlt)) = 3 := by decide
theorem b_neutral_FdmAlt_Mut1MemberAlt : word (count 0 (neutral FdmAlt)) (count 1 (neutral FdmAlt)) (count 0 (neutral Mut1MemberAlt)) (count 1 (neutral Mut1MemberAlt)) = 2 := by decide
theorem b_letter_FdmAlt_Mut2ActionErratumAlt : word (count 0 (FdmAlt)) (count 1 (FdmAlt)) (count 0 (Mut2ActionErratumAlt)) (count 1 (Mut2ActionErratumAlt)) = 3 := by decide
theorem b_neutral_FdmAlt_Mut2ActionErratumAlt : word (count 0 (neutral FdmAlt)) (count 1 (neutral FdmAlt)) (count 0 (neutral Mut2ActionErratumAlt)) (count 1 (neutral Mut2ActionErratumAlt)) = 2 := by decide
