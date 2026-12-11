"""DBI1 SI check, no shared code with dbi1.py: B(27) and mu(n_F) per footing recomputed in SI from KD1 omega_d.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED."""
import json
from math import pi, sqrt
from pathlib import Path
root = Path(__file__).resolve().parents[2]
kd = json.loads((root / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json').read_text())['footings']
lane = json.loads((Path(__file__).resolve().parent / 'dbi1.json').read_text())
Gn = 6.67430e-11; Mpc = 3.0856775814913673e22; cF = 1.3e4
B = cF ** 2 * (27 ** 2 - 1) / 2 / 1e6                 # (km/s)^2
worst = abs(B / lane['footings']['canonical']['B27'] - 1)
print(f'B(27) = {B:.6f} (km/s)^2; lane {lane["footings"]["canonical"]["B27"]:.6f}')
for f in ('canonical', 'alt'):
    H0 = 1e5 / Mpc
    nF = 27 * kd[f]['setting']['omega_d'] * 3 * H0 ** 2 / (8 * pi * Gn)
    mu = sqrt(4 * pi * Gn * nF) / cF * Mpc
    r = abs(mu / lane['footings'][f]['mu_F'] - 1); worst = max(worst, r)
    print(f'[{f}] n_F {nF:.6e} kg/m^3, mu(n_F) {mu:.6f} per Mpc; lane {lane["footings"][f]["mu_F"]:.6f}; rel {r:.1e}')
print(f'max relative difference {worst:.1e} ->', 'OK' if worst < 1e-9 else 'MISMATCH')
