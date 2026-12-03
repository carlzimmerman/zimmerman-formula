"""Wave-only local momentum diagnostics, with an independent ray comparison."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import next_fast_len,fft
from scipy.signal import find_peaks

from sphere import folds


def examine(path):
    data=np.load(path)
    r,u,eps=data["r"],data["u"],float(data["eps"])
    dx=r[0]
    signed=np.r_[-u[::-1],0j,u]
    x=dx*(np.arange(len(signed))-len(u))
    scan=np.arange(601)*.005
    rows=[]
    mass=dx*np.cumsum(abs(u)**2)
    for factor in [.5,1.,2.]:
        width=np.sqrt(eps)*factor
        radius=int(np.ceil(8*width/dx))
        offsets=np.arange(-radius,radius+1)
        fftlen=next_fast_len(max(2048,(2*radius+1)*4))
        count=[]
        for loc in scan:
            idx=np.searchsorted(x,loc)+offsets
            frame=signed[idx]*np.exp(-(x[idx]-loc)**2/(4*width**2))
            power=np.abs(np.fft.fftshift(fft(frame,n=fftlen)))**2
            count.append([len(find_peaks(power,prominence=p*max(power))[0]) for p in [.01,.05,.10]])
        for j,p in enumerate([.01,.05,.10]):
            npeak=np.array(count)[:,j]
            sharp=np.where((npeak[:-1]==7)&(npeak[1:]==5))[0]
            entries=np.where((npeak[:-1]>=7)&(npeak[1:]<7))[0]
            def points(which):
                return [float((scan[i]+scan[i+1])/2) for i in which]
            candidates=points(entries)
            edge=candidates[-1] if candidates else None
            rows.append(dict(window=factor,prominence=p,strict=points(sharp),outermost_seven=edge,
                         charge_fraction_at_outermost=float(np.interp(edge,r,mass)) if edge else None,
                         max_n=int(npeak.max()),n_at_outer_endpoint=int(npeak[-1])))
    # The field analysis above has no access to ray positions or velocities.
    ray_reference=folds(data['ray'])
    return dict(eps=eps,ray_R3=ray_reference[0] if ray_reference else None,criteria=rows)


if __name__=="__main__":
    arg=argparse.ArgumentParser()
    arg.add_argument('folders',nargs='+',type=Path);arg.add_argument('--out',required=True,type=Path)
    args=arg.parse_args();out={}
    for folder in args.folders:
        for t in ("2.550","2.750"):
            row=examine(folder/f't{t}.npz')
            out[f"{row['eps']}_{t}"]=row
    args.out.write_text(json.dumps(out,indent=2)+"\n")
