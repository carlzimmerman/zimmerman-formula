# QW21_FINDER_CONFOUNDER — DEPARTURES

- **D1 inputs.** QW19's `qw19.py` (daae532928) is executed read-only up to `results = {}`. That brings in
  QW18's definitions, sample, catalogue hash check and QW19's mock bias for Part B.
- **D2 rms centre.** Part A's projected rms radius is measured about QW18's sky centre. The 500 kpc
  aperture is also centred there. The aperture is not re-centred on the window members.
- **D3 truncated mocks.** The truncated Gaussian is drawn by rejection: normal draws with |v| >= 1000 km/s
  are discarded and refilled until N0 are in hand.
- **D4 M_HALO.** M_HALO is read from the catalogue only for Part B. It is the maximum over the group's rows,
  used only as a control covariate and never as a feature. It is loaded separately and never enters QW18's
  feature matrix. All 13,226 groups have M_HALO > 0.
- **D5 footings.** All Part A groups but one pass the regime cut on both footings. The words are identical
  by construction; both are computed and printed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
