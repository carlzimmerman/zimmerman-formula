/- DR4RVV2 mutation twin: C3 read as PASSING (z > 2). It must fail to compile. Adopts nothing. -/
import Mathlib

theorem c3_passes_MUTATED :
    4 * (((17 : ℚ) / 104) * (1 - 17 / 104) / 104 + (898 / 7788) * (1 - 898 / 7788) / 7788)
      < ((17 : ℚ) / 104 - 898 / 7788) ^ 2 := by norm_num
