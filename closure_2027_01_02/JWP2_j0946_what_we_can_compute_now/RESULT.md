# JWP2 RESULT: the J0946+1006 perturber, what can be computed before JWST GO 12088

Criteria 4709f741b0 (committed alone first). `jwp2.py` -> `jwp2.out`, `jwp2.json`; K1 (distances match He et al. to 0.1 %), K2 (no host field gives the sealed
Q_max to 1e-3), K3 (a0 -> 0 gives Q_max = 1) pass; MUTATE (host field x 100) bites. The sealed CFG667 rules and grid are untouched and stay the scoring lines.
Information only; adopts nothing; moves no gate word. kappa = 1/2 FITTED; footings never pooled. Pairs are canonical / alt.

## A. The host's pull: the cap TIGHTENS (word as frozen)
The ring (1.43") as an isothermal lens gives sigma = 289 km/s. At the perturber (projected 4.53 kpc) the host's actual pull is 12.7 / 10.5 a0 if it sits at that
distance, 6.4 / 5.3 a0 at twice it. That is stronger than the perturber's own pull, so the law's boost nearly vanishes:
- inside 0.3 kpc: Q_max 1.002 to 1.056 (sealed, no host: 1.076 / 1.092), normal matter >= 95 %;
- inside 1 kpc: Q_max 1.002 to 1.121 (sealed: 1.80 / 1.98), normal matter >= 89 %.
The low end is the ALIGNED reading, the high end the TOTAL reading at twice the distance. In short: for this object the law is close to plain Newton, and the
lensing mass must be nearly all normal matter at every radius. The sealed rules, which used the isolated cap, are therefore LENIENT: a SURVIVES under them at
1 kpc could still sit above the law with the host counted.

## B. He et al. 2025's light against the law
Light inside 1 kpc: 60 to 69 % of 2.5e8 L_sun (Sersic n 2 to 0.5, R_e 0.77 kpc). Stellar M/L (F814W, rest ~0.66 um) the law needs at their median
M(<1 kpc) = 10^8.9:
- isolated law: 1.9 to 2.3 (gas 20 %) up to 4.6 to 5.3 (no gas): FITS the old-population band 1.5 to 3.5, on both footings and all n;
- with the host's pull: at least 3.5 to 4.2: NEEDS HEAVY STARS in 17 of 18 rows (the one FITS is alt, TOTAL, n = 0.5, at 3.47).
Forward: with the host and M/L 2.5 the law predicts M(<1 kpc) = 10^8.60, with M/L 3.5 10^8.75, against the measured 10^8.9 (10^8.1 to 10^10.0 at 95 %): inside
their 95 % range, below their median by 0.15 to 0.3 dex. So He et al.'s numbers do not yet decide; at their median the law wants a heavy (Salpeter-like) stellar
population. Dark-matter cosmology also fits this light (He et al.); nothing here is evidence for the law over it.

## C. What GO 12088 has to show, in numbers
- With the host counted, the stars plus gas inside any radius must carry 89 to 100 % of the lensing mass there; at He et al.'s median that is 6.3e8 to 7.9e8
  M_sun inside 1 kpc (stars alone at least about 5.0e8 if gas is 20 %).
- He et al.'s light is about F814W = 23.8 AB (rough, no k-correction). No NIRCam magnitude is claimed: that needs a stellar-population model not installed here.

## Limits
Isothermal host with the ring as Einstein radius; the perturber's distance along the line of sight unknown (R to 2R shown); two readings of the law in an outside
field, neither chosen; spherical masses from projected numbers, as in CFG667; He et al.'s light band and the M/L band are stated, not fitted; their 95 % mass
range spans two dex, so B is a lean, not a verdict.
