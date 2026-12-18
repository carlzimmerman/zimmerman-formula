# TTH1 correction, version 1.1 (2026-12-18)

Version 1.0 (DOI 10.5281/zenodo.25399051) was titled "Thermal Time Fixes the One-Half" and said the
thermal-time identification gives kappa = 1/2 "with no tuned number". A re-check after publication found:

1. Under the thermal time hypothesis ds/dtau = k_B T/hbar for any thermal state, so the identification
   a_T = c ds/dtau equals TVP-T's a_T = c k_B T/hbar identically (sympy difference zero). It is TVP-T restated.
2. The Unruh, Gibbons-Hawking and Deser-Levin checks confirm the Bisognano-Wichmann normalisation only. They do
   not involve a_T; the alternative identification a_T = c d(eta)/dtau passes them equally and gives alpha = 2 pi.
3. The modular clock does not evade HOL1's irrationality obstruction: modular time is rapidity / (2 pi) by
   definition, so the factor is moved into the clock's definition, not explained.

What stands: the algebra and its certificates (script 7/7, Lean 6 theorems with failing twin); the equivalence
"TVP-T <=> the a0 scale reads the thermal-time clock, not the rapidity clock"; kappa = 1/2 derived given TVP-1,
TVP-T (either form) and TVP-3; frozen v3s kappa = 1/2 FITTED. The lane verdict word THERMAL-TIME-GIVES-ALPHA-ONE
is correct as computed (alpha = 1 under the identification) but must be read as conditional on an identification
equivalent to TVP-T. No gate word moves. Version 1.1 retitles the paper ("TVP-T as the de Sitter Thermal-Time
Clock: an equivalent reading, not a derivation"), adds a correction section and softens three sentences.
