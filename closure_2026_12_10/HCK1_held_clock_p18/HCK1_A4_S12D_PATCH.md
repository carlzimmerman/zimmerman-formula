# HCK1 A4 patch for DRV1, candidate P18M (NOT APPLIED)

Carl's decision (2026-12-11): data decide; Lean certifies. Changes no count and no word unless a DRV1 addendum with
its own frozen criteria applies it.

Proposed replacement for the H3 line under "S12d: candidate P18M", health list:

> - **H3: ILL-POSED (HCK1 A4): the clock gradient mode on exterior states with Q < 1.**
>   - The record's stationary relation b Pi = -mu Q (Q - 1) puts Pi > 0 wherever Q < 1
>     (`HCK1A4.N1_Qlt1_Pi_pos`). There the gamma_L F term caps the J regularisation at 1/gamma_L (`N2_cap`), so the
>     growth rate rises in proportion to k: s^2/k^2 -> 2 Q a gamma (1 - Q)/(1 + 2 Q^2 a gamma) (sympy; `N3_unbounded`).
>   - Q >= 1 is not shown outside FRW (`N5_frw` covers FRW only). The conserved charge is D + Pi, and no record bound
>     excludes Q < 1.
>   - Beside: well-posed (linear, frozen coefficients, background switch) on the sector Q >= 1. Bulk growth there is
>     bounded (`N4_bounded`), the junction Kreiss-Lopatinskii condition holds with a bounded shift (192 frozen
>     states; glancing as for the GR transparent interface, `N6_value`).
>   - The W_g reader uses f''' (`N7_reader_third`), so the switch is second order only as a background switch. That
>     needs Q = 1 on Sigma for the Bianchi identity (p_K = L_K, `N8_pressure_zero_iff`), which the isolated profile
>     does not give.

Status: P18M stays a candidate, not adopted. The postulate count stays 2. S12d stays OPEN. P14 stays a POSTULATE.
What would change the H3 word: a bound giving Q >= 1 wherever K(Q) is active outside the screen, or a change to (A)
that keeps J uncapped where Pi > 0 (for example a Pi-independent short-distance term in the P-sector). Either would
need its own frozen lane.
