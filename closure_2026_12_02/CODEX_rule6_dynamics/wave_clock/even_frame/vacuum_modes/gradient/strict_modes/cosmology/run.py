"""Run the reduced strict cosmology and compare to the frozen lensed baseline."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.util
import json
import sys
import tempfile
from pathlib import Path
import numpy as np
from strict_class import HERE, PREVIOUS, old


def likelihood_module():
    # The archived score script imports its sibling run.py under the short name.
    sys.modules['run'] = old
    spec = importlib.util.spec_from_file_location('prior_likelihood',PREVIOUS/'likelihood/score.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run(work):
    mod=likelihood_module()
    like=mod.Likelihood()
    controls=np.load(PREVIOUS/'likelihood/lensed.npz')
    grows=json.loads(old.GROW.read_text())['footings']
    nuclei=json.loads(old.BBN.read_text())['footings']
    def one(case):
        foot,lmax=case
        with tempfile.TemporaryDirectory(prefix='strict-lensed-') as scratch:
            arr,yhe=mod.lensed(work,Path(scratch),foot,'strict',grows[foot]['inputs'],nuclei[foot],
                               '3e-19',False,lmax)
        score,band=like.score(arr)
        orig=controls[foot+'_own19']
        dust=controls[foot+'_dust']
        reference,_=like.score(orig)
        noise,_=like.score(dust)
        qr=arr[:,1:]-orig[:,1:]
        norm=np.column_stack([orig[:,1],np.sqrt(orig[:,1]*orig[:,3]),orig[:,3]])
        return f'{foot}_{lmax}',dict(fixed_helium=yhe,max_spectrum_shift_TT_TE_EE=np.max(abs(qr/norm),axis=0).tolist(),
                new_score=score,old_score=reference,dust_score=noise,
                delta_versus_old=score['profile_chi2']-reference['profile_chi2'],
                delta_versus_dust=score['profile_chi2']-noise['profile_chi2']), arr
    plan=[('canonical',3000),('alt',3000)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(one,plan))
    np.savez_compressed(HERE/'spectra.npz',**{tag:arr for tag,_,arr in results})
    out={tag:score for tag,score,_ in results}
    (HERE/'scores.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('work',type=Path)
    run(ap.parse_args().work.resolve())
