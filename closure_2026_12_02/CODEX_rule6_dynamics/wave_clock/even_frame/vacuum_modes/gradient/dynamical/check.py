"""Independent longitudinal test of the action with an added convective polarization kinetic term."""
import json
from pathlib import Path
import sys
import importlib.util
import mpmath as mp

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('frozen_inputs',HERE.parent/'check.py')
base=importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
mp.mp.dps=65


def check():
    groups=json.loads(base.CELLS.read_text())['static']; out={}; err=mp.mpf(0)
    for key,data in groups.items():
        foot=key.split('_')[0]; e_values=[]; speed_excess={s:[] for s in ('.5','1')}
        for row in data['uncapped_cells']:
            c=base.cell(row,foot); x=c['x_p']; y=x/(1+x)
            a=row['a0_km2_s2_kpc']; e=mp.mpf(4*base.BGR*(a*base.LENGTH[foot]/base.LIGHT**2)**2*y*y/base.A)
            e_values.append(e)
            for setting,measure in speed_excess.items():
                s=mp.mpf(setting); trace=1+s+e
                # delta=z_plus-1 solves delta^2+(1-s-e)delta-e=0.
                delta=2*e/(1-s-e+mp.sqrt((1-s-e)**2+4*e))
                eigen=mp.eigsy(mp.matrix([[1+e,mp.sqrt(e*s)],[mp.sqrt(e*s),s]]),eigvals_only=True)
                assert eigen[0]>0 and eigen[0]<1<eigen[1]
                err=max(err,abs((eigen[1]-1)/delta-1))
                measure.append(delta/(1+mp.sqrt(1+delta)))
        bounds=lambda arr:[float(min(arr)),float(max(arr))]
        out[key]=dict(count=len(e_values),e=bounds(e_values),speed_excess_c={s:bounds(v) for s,v in speed_excess.items()})
    assert err<mp.mpf('1e-32')
    return dict(dps=mp.mp.dps,relative_excess_error=float(err),cells=out)

if __name__=='__main__':
    print(json.dumps(check(),indent=2))
