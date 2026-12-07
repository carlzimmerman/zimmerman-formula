PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA14 departure D1 (POST-RESULT, 2026-12-07): one interpolation for M at the first caustic

Written after the frozen run (`pa14.out`, `pa14.json`) was read, and committed alone before it is used. The frozen words
stand as they fell; D1's words are printed beside them, labelled POST-RESULT. Adopts nothing.

## What missed

The frozen run's K3 (compiler identities, tolerance 1e-9) read 1.50e-4, so every frozen word is NOT EVALUABLE.
The miss is in one identity only, the C1 one: the solver stored M(lambda_1) at the first caustic by linear
interpolation of its table (0.6753837), while the compiler evaluates M by log-log interpolation of the same table
(0.6752820). Relative difference -1.505e-4. The C1 halo's medium mass inside its first caustic is therefore
X M_b x (1 - 1.5e-4), not X M_b. The TA identities (M_med(< r_ta) = X M_b; r_ta from the closed form) pass to rounding,
and no TA number uses lambda_1's mass.

## The change

`pa14.py D1`: M(lambda_1) is taken from the compiler's own interpolator (log-log), K3 is recomputed, and the C1 row is
recomputed. Every other number (K0, K1, K2, K4, the twins, the TA row, the information rows) is read from the frozen run's
cache unchanged, since none of them uses M(lambda_1). Outputs `pa14_D1.out` / `pa14_D1.json`; the frozen outputs are not
touched. Expected size of the C1 change: about 6e-5 dex in the medium's mass, far below every printed digit of the rms.

## Words

Under D1 the frozen words apply (section 7 of the criteria) if K3 passes and every other control stays as it read.
They are labelled "via D1 (POST-RESULT)". The frozen word stays NOT EVALUABLE.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
