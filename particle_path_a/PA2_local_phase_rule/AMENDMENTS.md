PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA2 amendments and POST HOC notes

None of these changes a part word in RESULT.md.

## A0: disclosure of code fixes (not POST HOC on any graded number)

The first two starts of `pa2.py` exited 1 before printing any number of the dark medium:

- **Start 1** stopped on a Python syntax error (`dict(lambda=...)`: `lambda` is a reserved word). The key was renamed
  to `lambda_J`.
- **Start 2** printed the helium and G6a known answers (KA4, KA6: both were the same in the kept run) and stopped
  with a KeyError in `gates()`: the conditional expression read `d_c` from the C1 records, which carry no `d_c`. The
  parentheses were fixed so C1 records give NaN, as intended.

No critical mass, phase layout or gate value had been printed when either fix was made. The kept run is the third
start (`run_time.txt`, exit 0).

## A1: POST HOC readings (reported, not graded; `pa2_posthoc.py`)

Decided after seeing `pa2.out`.

- **The galaxy side inside G3's own window.** G3 passes alone for m in [5.252, 5.556) canonical and [5.356, 5.762)
  alt. Inside that window:
  - SPARC is no longer fully condensed: 15-41 points in 3-5 galaxies canonical, 16-51 points in 3-9 galaxies alt,
    go normal. The exact-field grade still passes (rms 0.0575-0.0631 @ 0.57-0.58 canonical; 0.0588-0.0662 @ 0.51
    alt).
  - Every X-COP and group point is normal there (X-COP +0.120 / 0.139, groups [+0.129, +0.430]: QX28's frozen
    numbers), and KiDS C2 is +0.711 / +0.740.
  - So the G3 window is the region where the hot side is all normal and only the heaviest ellipticals' outer points
    have flipped. It does not carry the groups.
- **How cold the early medium must be for its thermal part to be dust-like.** The isothermal Jeans length meets
  0.42/h Mpc at sigma_cosmic <= 14.5 / 43.8 / 144 km/s at z = 10 / 100 / 1089 (the same on both footings: one
  cosmological corner). If sigma ~ a^-1, that is <= 1.3 / 0.43 / 0.13 km/s today. The Liouville bound from the
  condensed cores in the diagnostic layout (sigma_cosmic <= 788 / 760 km/s at z = 1089) is weaker than that. So the
  thermal part sets the stronger requirement on the primordial entropy, and it can be met by choice. P3b's FAIL is
  the interaction EOS, not the thermal part.
- **Readings B and V** (graded reading A only) give no window either; both are in `pa2.out`. No word changes.
- **X-COP never passes at any m in any reading.** The best X-COP is +0.012 / 0.151 (canonical, m about 2 eV) and
  +0.072 / 0.126 (alt, m about 2.7 eV). That is a core-condensed, envelope-normal layout, and it misses the rms line.
  This was read off the exact scan, not frozen as a line.
- **The groups' radii in P4.** The radii of the condensed and normal group points at the diagnostic m (condensed
  155-309 kpc; normal 357-797 kpc canonical, 253-797 kpc alt) were read after the main run, in a one-line call of
  pa2.py's build(). They are quoted in RESULT.md section 5 as reported, not graded.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
