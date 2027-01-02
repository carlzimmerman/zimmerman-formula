# PSP1 departures

Frozen page: 9ca443fbc3.

- **D1 (PRE-GATE, code fix found by the known answer K2, before any gate mock ran).** The first run of K2 failed
  (harmonic Omega off by 0.6 %): z_max was read off a tabulated potential by linear interpolation. Three Newton steps
  on Phi(z_max) = E were added; K2 then passes (1e-13). The model is unchanged.
- **D2 (PRE-GATE, numerical, on development mock seed 101).** The mock generator drew 1.6 N stars before the window and
  was taken to fall short of N (192,785 of 200,000); it now draws 2.5 N. Read after the gate: the printed N is the count
  inside the velocity window |w| <= 45 km/s; N = 200,000 is reached in the cylinder (no shortfall warning in any gate
  mock), as the page says. The change was harmless; nothing else in the mock changed.
- **D3 (information, development mock, before the gate).** On development mocks the fitted spiral time comes out
  near 0.25 Gyr where the truth is 0.5 (W) and 0.4 (O), even in a scan with the true potential fixed; star by star
  the true phase is coherent at the true time (checked with the truth angles). The binned fit's time is only loosely
  held (the bulk's w-odd terms and the unmixed part of the kick share its signal). The potential is the scored
  quantity; the fitted time is not read as the spiral's age anywhere in this lane. No setting was changed for this.
- Count-only step: 208,839 rows in the base cylinder (approximate frame), 202,444 with a single-star RV; the mock size
  is N = 200,000 (page section 5).
- **D4 (POST_HOC, information only, written after the data run; it cannot turn a word).** The total error hangs on
  one term: (i), MPD6's giants alone (51,002 stars in the window, a quarter of the base), gives 351.3 against the
  base 307.9, a shift of 43.4 that also holds that subsample's own statistical noise (not separated by the page).
  Without (i) sigma_tot would be 22.8 and n would be +2.99 (canonical) and +3.94 (alt). The page's rule keeps (i), so
  the words stay ALLOWS. Also stated, not scored: variants c (|w| <= 35 and <= 55 km/s) and f (even degree 4) ended on
  a bound of t or of the centre offsets and were left out as the page says; the inner and outer halves of the cylinder
  (433.3 and 295.4) both end on the bound t = 0.1 Gyr; the base fit puts the spiral's centre 40 pc above the frame's
  midplane (dz0 = -40.3 pc), larger than the mocks' 10 pc.
