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
