"""Reproduce radial runs. Optional single case and scratch directory for wave diagnostics."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from sphere import HERE, run

CASES = {
    # grid, time steps, eps, final time, orbital support, radius, gravity, rays, baryons
    "base": (1023,2520,.05,3.5,1,10,1,3200,2000),
    "high": (2047,5040,.05,3.5,1,10,1,6400,4000),
    "higher": (4095,10080,.05,3.5,1,10,1,12800,8000),
    "largebox": (3071,5040,.05,3.5,1,15,1,9600,6000),
    "no_g": (511,280,.05,3.5,1,10,0,3200,2000),
    "support": (2047,5040,.05,3.5,.5,10,1,6400,4000),
    "radial_baryons": (2047,5040,.05,3.5,0,10,1,6400,4000),
    "dispersion": (2047,5040,.1,3.5,1,10,1,6400,4000),
    "eps025": (4095,10080,.025,3.5,1,10,1,12800,8000),
    "eps025_refined": (8191,20160,.025,3.5,1,10,1,12800,8000),
    "eps0125": (8191,15120,.0125,3.5,1,10,1,12800,8000),
    "eps0125_refined": (16383,60480,.0125,3.5,1,10,1,25600,16000),
    "cmb_coarse": (8191,9000,.00075,2.15,1,10,1,16000,8000),
    "cmb_fine": (16383,18000,.00075,2.15,1,10,1,16000,8000),
    "cmb_extended": (16383,24360,.00075,2.4,1,10,1,20000,10000),
    "cmb_double": (32767,48720,.00075,2.4,1,10,1,20000,10000),
    "cmb_focus": (65535,32000,.00075,2.15,1,10,1,20000,10000),
}


def execute(job):
    name,root,scratch=job
    folder=scratch/name if scratch and name in ('higher','eps025') else None
    result=run(*CASES[name],snapshots=folder)
    (root/f'{name}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    return name,result['max_fractional_energy_drift']


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cases',nargs='*')
    p.add_argument('--output',type=Path,default=HERE/'run')
    p.add_argument('--scratch',type=Path)
    p.add_argument('--jobs',type=int,default=3)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    selected=args.cases or list(CASES)
    if any(k not in CASES for k in selected):
        p.error('unknown run')
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for label,error in pool.map(execute,[(k,args.output,args.scratch) for k in selected]):
            print(label,error,flush=True)
