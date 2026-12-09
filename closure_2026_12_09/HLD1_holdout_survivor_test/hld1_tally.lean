-- HLD1 tally arithmetic (main search, footings separate). The false twin below must fail to check.
def canonicalRun : Nat := 212
def canonicalSurv : Nat := 34
def canonicalFail : Nat := 178
def altRun : Nat := 290
def altSurv : Nat := 81
def altFail : Nat := 209
theorem canonical_tally : canonicalSurv + canonicalFail = canonicalRun := by decide
theorem alt_tally : altSurv + altFail = altRun := by decide
theorem total_run : canonicalRun + altRun = 502 := by decide
