"""Score every saved lensed spectrum independently of the forward run."""
from pathlib import Path
import io
import json
import zipfile
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from score import ZIP,HERE,SIGMA


def main():
    result=json.loads((HERE/'results.json').read_text())
    archive=np.load(HERE/'lensed.npz')
    with zipfile.ZipFile(ZIP) as f:
        load=lambda n: np.loadtxt(io.BytesIO(f.read(n)))
        low=load('blmin.dat').astype(int)[:215]+30
        high=load('blmax.dat').astype(int)[:215]+30
        weight=load('bweight.dat')[:2479]
        raw=f.read('c_matrix_plik_v22.dat')[4:-4]
        upper=np.frombuffer(raw,dtype='<f8').reshape((613,613),order='F')
        cov=np.triu(upper)+np.triu(upper,1).T
        data=load('cl_cmb_plik_v22.dat')[:,1]
    # Write the band window as a matrix acting on C_l at ell=30..2508.
    W=np.zeros((215,len(weight)))
    for i,(l,h) in enumerate(zip(low,high)):
        W[i,l-30:h-29]=weight[l-30:h-29]
    factor=cho_factor(cov)
    assert np.max(abs(W.sum(axis=1)-1))<1.e-10
    discrepancy=[]
    for foot,items in result['footings'].items():
        for name,item in items.items():
            label=foot+'_'+name
            a=archive[label]
            ell=a[28:,0]
            C=a[28:,1:]*((2*np.pi/ell/(ell+1))[:,None])
            b=np.r_[W@C[:,0],(W@C[:,1])[:199],(W@C[:,2])[:199]]
            assert np.allclose(b,archive[label+'_bands'],rtol=1e-12,atol=1e-17)
            scale=SIGMA**2
            p=data@cho_solve(factor,b);q=b@cho_solve(factor,b)
            roots=np.roots([1,-1,0,0,2*scale*p,0,-2*scale*q])
            positive=[z.real for z in roots if abs(z.imag)<1e-8 and z.real>0]
            def chi(A):
                r=data-b/A**2
                return r@cho_solve(factor,r)+((A-1)/SIGMA)**2
            A=min(positive,key=chi)
            assert abs(A-item['A_planck'])<1e-9
            discrepancy.append(max(abs(chi(A)-item['profile_chi2']),abs(chi(1.)-item['chi2_calibration_one'])))
    assert max(discrepancy)<1.e-7
    print(json.dumps(dict(cases=len(discrepancy),max_abs_chi2_discrepancy=max(discrepancy),
                          max_band_window_normalization_error=max(abs(W.sum(axis=1)-1))),indent=2))


if __name__=='__main__':
    main()
