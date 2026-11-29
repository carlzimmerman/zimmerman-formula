"""Verify the inverse current against an analytic beam and resolution changes."""
import json
import sys
from pathlib import Path
import numpy as np

coarse, fine = (json.loads(Path(p).read_bytes()) for p in sys.argv[1:3])
assert len(coarse['cells'])==len(fine['cells'])==28
changes = []
mass_changes = []
sign_flips = []
for a,b in zip(coarse['cells'],fine['cells']):
    assert (a['group'],a['seed'],a['z'],a['footing'])==(b['group'],b['seed'],b['z'],b['footing'])
    for x,y in zip(a['results'],b['results']):
        assert x['energy_choice']==y['energy_choice']
        changes.append(abs(x['inward_Msun_per_year']/y['inward_Msun_per_year']-1))
        mass_changes.append(abs(x['minimum_regularized_weight_over_central']-y['minimum_regularized_weight_over_central']))
        sign_flips.append(np.sign(x['minimum_regularized_weight_over_central'])!=np.sign(y['minimum_regularized_weight_over_central']))
assert not any(sign_flips) and max(changes)<2e-7 and max(mass_changes)<3e-6
# Constant-speed limit gives analytic H(q)=F0/(1+q/u0), in units F0=u0=1.
nodes, weights=np.polynomial.legendre.leggauss(160)
theta=(nodes+1)*np.pi/4
dw=weights*np.pi/4
q=np.geomspace(.0001,1e4,240)[:,None]
z=q*np.sin(theta)**2
inverted=(1+z)**(-1.5) @ (np.sin(theta)*dw)
expected=1/(1+q[:,0])
err=float(np.max(abs(inverted/expected-1)))
assert err<2e-9
print(json.dumps(dict(cells=len(coarse['cells']),trial_spectra=len(changes),
        sign_changes=int(sum(sign_flips)),maximum_relative_incident_current_change=max(changes),
        maximum_absolute_change_of_minimum_regularized_weight=max(mass_changes),
        analytic_constant_speed_inverse_max_relative_error=err),indent=2))
