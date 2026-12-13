# QW4_G0B_FLUX — departures (D1..D9)

Every departure is disclosed here; none changes a frozen check's threshold or a verdict word.

**D1 — G0B_DERIVE is empty on this snapshot.** The task names `deepseek_push/AGENTS_2026_12_10/
G0B_DERIVE` first. The folder exists but contains no files (`find` returns nothing). Its content is
carried by its successors G0B_DERIVE2 (the no-go by exhaustion), G0B_FIXED (the CMB fixed point
selects nothing) and G0B_HORIZON (both horizon routes NO), which were read and pinned in
`SOURCES.md`. Nothing was invented for G0B_DERIVE and nothing was written there.

**D2 — the cosmological integration is the record's S-cos integration, not a new 2400-shell run.**
The task says "integrate from cosmological initial conditions"; this lane integrates the
moving-boundary identity along CSD1's committed S-cos histories (cosmic share in the patch,
`z_i = 10`, law on, 2400 shells, both footings) rather than re-running the device. Rationale: the
brief forbids redoing closed work and CSD1/FLD1/COL1 are the record's own integrated histories; the
lane's new computation is the identity integral, the target comparison and the donor/energy ledger.
Scope of the word: the identity is verified on the stored histories and on smooth exact witnesses,
not on a newly produced simulation. A new 2400-shell S-cos run at the benchmark is an open step
(REPORT section 9, item 2).

**D3 — the benchmark `log10 M_b = 10.75`, `z = 0.3` is interpolated.** CSD1's S-cos grid has
`log M_b` 9, 10.45, 11.5 and `z` 0, 2.2 only (for these masses). The benchmark is bilinear in
`log M_b` and `z`; the bracketing values are printed in `g0bf_cosmo.out` and in the results JSON
(`K5_bench`: D3 at z=0 and z=2.2 for each footing). The verdict does not depend on the interpolation:
the best un-interpolated grid cell alone fails by 8.281x (canonical) / 9.149x (alt) on the frozen
target and by 2.111x / 2.980x on the charitable reading.

**D4 — boundary band width.** The frozen test uses the narrowest stored band, `w = 0.05`. The
criterion also requires the `w = 0.10/0.20` bands printed as sensitivity; they are printed in
`g0bf_cosmo.out` and stored as `K4_band_sensitivity`: corrected ratio median `0.9106` (range
`0.897-0.960`) at `w=0.10` and `0.8270` (`0.805-0.836`) at `w=0.20`; the slipped sign stays
`0.3852` / `0.4508`. The `w=0.05` band is the closest to the caustic and the least diluted by the
band averaging; wider bands bias the net flux low. The identity's corrected-sign match is robust to
the band choice (all corrected bands > 0.80); the slipped sign is rejected in every band.

**D5 — `Phi_3/c^2` at the benchmark is log-M interpolated.** R6CONV's committed cells are at
`z = 0, 2.2, 3, 4.4`; the benchmark `z = 0.3` potential is taken from the `z = 0` cells, interpolated
in `log M_b` between 10.7 and 10.9. The K8 pass/fail is the rest-mass debit residual and
`Q_req <= M_pass`, neither of which uses `Phi_3`; the potential is reported as the released-energy
fraction.

**D6 — K1 is a witness-family proof, not a general symbolic proof.** The general identity is the
divergence theorem (derived in REPORT section 2); the sympy check evaluates two nontrivial exact
witnesses (a polynomial `N, v` with a non-zero source, and the exact Gaussian zero-source solution
in V1). The general statement is not formalised in Lean here; FPC1 A6's `xi_conservation_covariant`
is the cited Lean charge-conservation identity, used as the on-shell `s = 0` input, not re-proved.

**D7 — the CMB-token scan is literal.** K9/V3 scan the lane's `.py` files for the literal tokens
`planck`, `chi2`, `chi_sq`, `theta_star`, `likelihood(` (assembled in the script so the scanner does
not match itself). A CMB input under an unrelated name would evade the scan. The substantive
statement is the one printed: the transport chain never reads a likelihood, and the verdict is
unchanged over `X in {5.2137, 5.4096, 5.4112, 5.41}` (shortfall `4.628x-6.092x`).

**D8 — the K6 "charitable" reading is not the frozen target.** K6 subtracts the halo's own cosmic
share `X M_b` from the demand, treating it as pre-supplied charge. The frozen target does not do
this: the charge is a separate conserved field (ZBS2 Q1: the same `N` is the flux density, the
enclosed charge and the Poisson source), and the initial charge inside the comoving volume of
`R_3` is negligible — the halo's baryons do not put `X M_b` of charge inside `R_3`. K6 is reported
because it is the most generous accounting available; even it fails by 2.111x / 2.980x at the best
cell and 4.630x / 5.837x at the benchmark, so the no-go does not rest on the stricter reading.

**D9 — the record's charge normalization is used as committed.** `D_3 = Q/C_law` is read from CSD1's
stored series in the record's normalization (the reduced FLD1/COL1 shell charge). This lane does not
re-derive that normalization; the identity check is normalization-independent (both sides use the
same `N`). If a future completion rescales the charge quantum, `D_3` rescales and the target
comparison must be redone. The `5.41` share enters only as the charitable subtraction (K6), the
donor budget (`P_patch = 59.5 M_b`) and the K9 sensitivity; the frozen target `D_3 = 1` does not use
it.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
