# CKC1 amendments

## A1 (POST HOC, reported only; written after ckc1.out was read)

The frozen G-micro row used BBKS with shape Gamma = Omega_m h and printed sigma8 = 1.166, a sanity miss (no baryon
suppression). `ckc1_posthoc_A1.py` re-runs only that reported row with the baryon-corrected shape (Sugiyama 1995,
Gamma = 0.1692): sigma8 = 0.869. The frozen numbers stay in ckc1.out; both are quoted in RESULT.md. No graded word
depends on G-micro, so no word changes.

## A2 (POST HOC, reported only; written after ckc1.out was read)

The brief asks for the heat's pressure against SLR1 H8 (extra mass <= 0.33 / 0.19 M_b on the exact field); the frozen
A3 line is SHK1's T2 (pressure share <= 0.132). `ckc1_posthoc_A2.py` reads A3 the H8 way: hot-supported charge inside
R_k counted as extra mass (FORMAL_MECHANISM Prop. 2's reading), phi <= f_H8 / C_law(R_k). This line is stricter than
T2 (phi_max 0.015-0.036 canonical, 0.008-0.019 alt), so it cannot change the frozen word (which already fails on T2).
