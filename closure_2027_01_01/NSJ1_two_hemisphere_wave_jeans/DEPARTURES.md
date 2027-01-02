# NSJ1 departures

Frozen page: 0b41dfe894. No line of the page was changed after any number of this lane was seen. The mocks, the
coverage line and the four required sabotages passed or bit as frozen, with no change to any estimator.

- **D1 (information; the rule was followed).** The wave-size rule took the first pair reaching a north/south ratio
  of 0.25: t_w = 0.3 Gyr, V0 = 4 km/s, ratio 0.373 (V0 = 2 gave 0.240, just under). So the bending mocks carry a
  wave about 1.4 times the data's gap (0.27) on potential A; on B it is about 0.19, on C about 0.05 (the same kick
  in a different potential). The families still pass; this is stated so that nobody reads family Cw as a strong wave.
- **D2 (POST_HOC, information only, cannot turn a word).** After the data run the calibrated bending mock was set
  beside the data (`nsj1_posthoc_pattern.py`, `.out`). In 0.1 to 0.4 kpc the data's north/south count ratio rises to
  about 1.15 and falls below 1 past 0.35 kpc; the mock with V0 = 4 km/s does the same (peak 1.17, then 0.82 to 0.86),
  and the bending velocity is as small in both (rms 0.39 km/s in the data, 0.35 in the mock). So the data's north/south
  gap looks like a phase-mixed bending wave that no longer shows much mean motion, which is the case the hemisphere
  average removes. This is a reading of one mock, not a fit.
- **D3 (POST_HOC, information only, cannot turn a word).** The breathing scale W_b does not, on its own, cover the
  breathing mock: on family Ab the mean W_b is 2.8 while the J1-Seg error is 9.3 (J2: 17.6). The frozen coverage line
  passed through its 10 % arm, and Ab's bias enters the floor (J1-Seg floor 3.49 % is Cw's, Ab's is 3.40 %; J2-Seg
  floor 6.44 % is Ab's). On the data W_b = 12.8 (J1-Seg) is larger than in any mock. The data's m1_br is small (rms
  about 0.4 km/s in 0.1 to 0.4 kpc) and mostly negative (both halves drifting toward the plane), at 1 to 2 sigma per
  slice; since W_b integrates |m1_br|, part of it is noise that cannot average away. Read W_b as part signal, part
  noise. A stronger, real
  breathing wave than Ab's (vz x 1.10, 0.3 Gyr) would not be covered by W_b; the floor then carries it only up to the
  mock's size.
- **D4 (information).** The data run ran the mock families again from the same seeds (the calibration read from
  `nsj1_calibration.json`) and reproduced every mock number of `nsj1_mocks_SABOTAGE_none.out`.
