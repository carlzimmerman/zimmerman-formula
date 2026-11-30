# NEON05 amendments

## A1 (implementation of KA2 and KA3; written after the symbolic printout, before any cell number)

What happened. The first complete symbolic run printed the general dispersion with an exact factor
k^2 / (k^2 - 3 K C), which comes from GR's -3 Psidot^2 term. My code checked KA2 by a Taylor series of the exact
formula at k -> 0, and KA3's Jeans factor by setting k = 0. Both evaluations cross k^2 = 3 K C, that is, they leave
the sub-horizon regime in which the Jeans-swindle Lagrangian of criteria section 3 is built ("weak field, Minkowski
background with the Jeans swindle", truncation "sub-horizon order K c rho0 / k^2 << 1"). There the code printed
KA2 False (series k^2/3) and KA3 Jeans factor 0.

Change. The two checks are now taken at leading order in K C / k^2 (the declared regime), then to first order in
k^2 / mu^2 (KA2) and at mu -> oo (KA3). The KA lines in CRITERIA.md are not changed. No other line, gate, grid or
word is changed. At the time of this amendment the script had printed no cell, escape, size or row number (the run
stopped at the static-limit printout, before Part B).

Reading. If one insists on the code's first implementation, KA2 and KA3 fail and the lane word would be NO VERDICT by
criteria section 8. I read that as a bug in the check, not in the physics: the k^2 / (k^2 - 3 K C) factor is an
O(K C / k^2) correction that the frozen truncation rule already discards elsewhere.

## A2 (POST HOC; KA3's Jeans clause; written after the B0 cell table and the B1 sample dispersion values were printed, before any escape, size, row or verdict number)

What happened. With A1 in place, KA3's sound-speed clause matches (c_s^2 = -lambda / (2 + 3 lambda), the mimetic
gamma / (2 - 3 gamma) with gamma = -lambda) and the khronometric clause matches. The Jeans-factor clause does not: at
leading sub-horizon order the derived Jeans term is -K C with factor 1, not 1 / (1 + 3 lambda/2). The factor 1 comes
from the cross term of lambda k^2 with the exact k^2 / (k^2 - 3 K C) factor, which is O(lambda K C).

Reading. An O(lambda K C) term is of the order of the terms the frozen Jeans-swindle truncation discards (O(K C)
corrections without two spatial derivatives, and every Hubble term). The Minkowski derivation therefore cannot fix
it, and KA3's Jeans clause is untestable at this order rather than failed. The proper value needs FRW perturbation
theory (not in scope). No graded line uses it: escape and the energy sign are evaluated where |lambda| k^2 / 2 is at
least about 100 K C (the WKB line), H12's ghost line sits at |lambda| ~ 1e-21, and the row lines H5-H7 use
delta omega^2 at k where K C / k^2 <= 1e-5. The FRW G_cosmo / G = 1 / (1 + 3 lambda/2) of check 4(a) comes from the
minisuperspace equations directly and is not affected.

Effect on the word. Read literally, KA3 fails and criteria section 8 gives NO VERDICT. Under A2 the lane word is
graded with KA3's Jeans clause set aside. Both readings are printed by the script and reported in RESULT.md.

## A3 (POST HOC readings beside the word)

Any reading added after the escape, size, row or verdict numbers were seen is listed in RESULT.md section 5 under
POST HOC and changes no word.
