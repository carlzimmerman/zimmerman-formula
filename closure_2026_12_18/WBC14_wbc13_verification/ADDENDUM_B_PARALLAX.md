# WBC14 addendum B: parallax re-check (2026-12-18)

Written AFTER the v1.0 list of 304 was published (10.5281/zenodo.25392991) and after a look at the
parallaxes showed background stars in it. The rule was NOT fixed blind: an exploratory scratch run had
already tried two rules on all 304 (this one: 262 pass; a looser one, |difference| < 10 % with the same
precision cuts: 279 pass). Carl chose this, the stricter one. It can only remove stars.

## Why

The screen asked for parallaxes that agree within 3 sigma. Where a host pair's parallax is poor
(sigma 0.1-0.6 mas), stars at 0.01-0.2 mas pass. Some host pairs are also outside the 5-10 mas window
in their components' own parallaxes (the window was applied to the pair table's value). The own-field
decoy test shifts proper motions only, so it cannot catch this.

## Rule (all four must hold)

Values from Gaia DR4 `gaia_source` for the companion C and both host components A, B.
Host parallax = inverse-variance mean of the components with a finite parallax.

1. host parallax / its error >= 10;
2. host parallax >= 4.5 mas;
3. companion parallax / its error >= 5;
4. |plx_C - plx_host| / sqrt(err_C^2 + err_host^2 + 0.05^2) < 3   (0.05 mas: allowance for DR4 systematics).

A star that fails is WITHDRAWN. Its v1.0 name is retired, not reused.

## Names

Survivors keep their v1.0 names. If a named star (Bandit, Smokey, Crispy Chicken, Fried Okra) is withdrawn,
its nickname moves to the star that the v1.0 rule for that nickname picks among the survivors; that star's
v1.0 "Zimmerman N" name is then retired.

Outputs: `WBC14_parallax.csv` (all 304, with the four quantities and pass/fail), `WBC14_new_v1_1.csv` (survivors).
