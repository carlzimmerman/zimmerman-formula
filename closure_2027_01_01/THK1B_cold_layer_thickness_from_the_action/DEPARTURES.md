# THK1B departures from the frozen page (136b1836be)

**D1 (before any scan number; after known answer K5 was seen to fail).** The spherical SPARC smoother first built each
galaxy's cold mass profile by linear interpolation of M_c in ln r with a constant density inside the first point. That
profile has jumps of density at the data radii, and a Yukawa smoothing of a jump moves mass of order l times the jump,
so K5 (l = 1e-3 kpc must give the law to 1e-3 dex) failed (0.036 dex, at innermost points; a first try with PCHIP in
linear M still left a jump at the first point). The profile is now PCHIP in log M against log r (continuous density
between points) with an inner power law of the same log slope; K5 then passes (9e-5 dex canonical, 1e-4 alt). Two coding
errors were also fixed before any scan number: a0 was divided by the unit factor twice in the spherical parts (ODF1's
A0 is already in (km/s)^2/kpc), and the thin-shell formula overflowed in the branch not taken (now evaluated by mask).
Shells are placed at the middle of each radial step, with steps of l/10 within 10 l of every data radius. No line, word
or known answer of the page was changed.

**D2 (POST_HOC, after the scan's numbers were seen; cannot turn a word).** `thk1b_posthoc.py` adds two readings that the
page did not name: (1) per count, the range of l that meets each line, interpolated in the frozen scan (no new solve),
the most counts on both lines at one l, and a bound for any cold part that adds the same Phi400 on every count;
(2) a stiffness length tied to each body's size, l = l_MW sqrt(M_b / M_MW) (radii where the pull is a0 scale as
sqrt(M_b)), costed on SPARC and the isolated small galaxies with the frozen cost lines. Both are information only.
