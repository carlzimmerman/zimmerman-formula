"""Fixed-footing lensed CLASS spectra against all 613 Plik-lite v22 bands."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import zipfile

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import brentq, minimize_scalar

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import run as primary

ZIP=HERE/'plik_lite_2018_AL.zip'
REFERENCE=HERE/'Dl_planck2015fit.dat'
SIGMA=.0025
# C2b's recorded digests from its independent local installation in October.
HASHES=dict(zip(['cl_cmb_plik_v22.dat','c_matrix_plik_v22.dat','bweight.dat','blmin.dat',
                 'blmax.dat','plik_lite_v22.dataset'],[
    'dac0d9d493213e77c940a10a968cf0da3c5730bae60e1356c4cd8bcff96377ff',
    'ad90378c50bd67841764179c90ae6711fa4317c649966ab2b0712143b31e0a32',
    '8afcbd8bad769e2de96bacd80177e6543f96b2b406e6c2da1fd0d26718c9e415',
    '325b351cbf8f694556bb13e98f285344e8d66811bb8eef18bcdcf1626518719d',
    'c28ade0fa5270c7e87ba07bdcb68aef8783b132b352bfaa36c04d17694ab4014',
    '0dc7318de1b1b8fe0ad79e6bdb13135eae0190c9678e52a0a4f5120ceafa64ca']))


class Likelihood:
    def __init__(self):
        with zipfile.ZipFile(ZIP) as f:
            src={n:f.read(n) for n in HASHES}
        assert {n:hashlib.sha256(v).hexdigest() for n,v in src.items()}==HASHES
        def read(k):
            return np.loadtxt(io.BytesIO(src[k]))
        self.data=read('cl_cmb_plik_v22.dat')[:,1]
        self.low=30+read('blmin.dat').astype(int)[:215]
        self.high=30+read('blmax.dat').astype(int)[:215]
        self.ells=np.arange(30,2509)
        self.weight=read('bweight.dat')[:len(self.ells)]
        raw=src['c_matrix_plik_v22.dat']
        assert len(raw)==613**2*8+8 and struct.unpack('<I',raw[:4])[0]==613**2*8
        assert raw[:4]==raw[-4:]
        c=np.frombuffer(raw,dtype='<f8',offset=4,count=613**2).reshape(613,613)
        self.cov=np.tril(c)+np.tril(c,-1).T
        self.L=cholesky(self.cov,lower=True)
        self.data_white=solve_triangular(self.L,self.data,lower=True)
        assert len(self.data)==613 and self.high[-1]==2508 and self.high[198]==1996

    def bins(self,arr):
        # Input ell, D_TT, D_TE, D_EE in uK^2; native weights act on C_ell.
        start=int(arr[0,0])
        assert start<=30 and int(arr[-1,0])>=2508
        assert np.array_equal(arr[:,0],np.arange(start,start+len(arr)))
        c=arr[self.ells-start,1:]*((2*np.pi/self.ells/(self.ells+1))*self.weight)[:,None]
        return np.concatenate([np.array([np.sum(c[l-30:h-29,j]) for l,h in
                                        zip(self.low[:n],self.high[:n])])
                               for j,n in enumerate([215,199,199])])

    def score(self,arr):
        band=self.bins(arr)
        white=solve_triangular(self.L,band,lower=True)
        def data_chi(A):
            delta=self.data_white-white/A**2
            return float(delta@delta)
        def deriv(A):
            return 4*(white@(self.data_white-white/A**2))/A**3+2*(A-1)/SIGMA**2
        best=brentq(deriv,.8,1.2)
        def objective(A):
            return data_chi(A)+((A-1)/SIGMA)**2
        opt=minimize_scalar(objective,bounds=(.8,1.2),method='bounded',options={'xatol':1e-12})
        assert abs(best-opt.x)<1.e-7 and abs(objective(opt.x)-objective(best))<1e-7
        return dict(chi2_calibration_one=data_chi(1.),A_planck=best,data_at_profile=data_chi(best),
                    gaussian_calibration_penalty=((best-1)/SIGMA)**2,profile_chi2=objective(best)),band


def lensed(work,scratch,foot,label,inp,nuc,mass,nonlinear,lmax):
    fit=inp['fit']
    folder=scratch/(foot+'_'+label)
    folder.mkdir()
    env={key:value for key,value in os.environ.items() if not key.startswith('EVEN_')}
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    oc=fit['oc']
    he=nuc['zero']['Y4']
    binary=work/'class_native'
    if mass:
        he=nuc['masses'][mass]['network']['Y4']
        x=inp['I0']/(2*inp['mu']**2)
        oc*=1+x/(1+math.hypot(1,math.sqrt(inp['lambda_D'])*x))
        binary=work/'class'
        env.update(EVEN_I0=str(inp['I0']),EVEN_MU=str(inp['mu']),EVEN_LAMBDA=str(inp['lambda_D']),
                   EVEN_M=str(float(mass)/primary.EV),EVEN_ZHI='3400')
    pars=dict(output='tCl,pCl,lCl',gauge='newtonian',lensing='yes',l_max_scalars=lmax,
              h=fit['h'],omega_b=fit['ob'],omega_cdm=oc,A_s=math.exp(fit['lnA'])*1e-10,n_s=fit['ns'],
              tau_reio=fit['tau'],N_ur=3.046,T_cmb=2.7255,YHe=he,root=str(folder/'p_'),
              headers='yes',tol_perturbations_integration=2e-7,k_step_sub=.025,l_linstep=20)
    if nonlinear:
        pars['non_linear']='halofit'
    (folder/'input.ini').write_text(''.join(f'{k} = {v}\n' for k,v in pars.items()))
    completed=subprocess.run([str(binary),str(folder/'input.ini')],cwd=work,env=env,capture_output=True,text=True)
    if completed.returncode:
        raise RuntimeError(f'{label} {completed.returncode} {completed.stdout} {completed.stderr}')
    lens,raw=next(folder.glob('*cl_lensed.dat')),next(folder.glob('*_cl.dat'))
    assert '2:TT' in lens.read_text()[:1000] and '3:EE' in lens.read_text()[:1000] and '4:TE' in lens.read_text()[:1000]
    l=np.loadtxt(lens)[:2507,[0,1,3,2]]
    u=np.loadtxt(raw)[:2507,[0,1,3,2]]
    assert l[-1,0]==2508 and max(abs(l[:,1]/u[:,1]-1))>0.02
    l[:,1:]*=(2.7255e6)**2
    return l,he


def main():
    like=Likelihood()
    stated=-291.33481235418026
    control,_=like.score(np.loadtxt(REFERENCE))
    loglike=-control['chi2_calibration_one']/2
    assert abs(loglike-stated)<1e-9
    inputs=json.loads(primary.GROW.read_text())['footings'];bbn=json.loads(primary.BBN.read_text())['footings']
    out={};arrays={}
    with tempfile.TemporaryDirectory(prefix='even_plik_') as temp:
        scratch=Path(temp);build=primary.make(scratch/'build')
        for foot,rows in inputs.items():
            plan={tag:(m,False,3000) for tag,m in [('dust',None),('own20','1e-20'),
                                                    ('own19','3e-19'),('own18','1e-18')]}
            if foot=='canonical':
                for tag,m in [('dust',None),('own20','1e-20'),('own18','1e-18')]:
                    plan[tag+'_lmax3500']=(m,False,3500)
                    plan[tag+'_halofit']=(m,True,3000)
            def go(item):
                tag,(m,nl,ll)=item
                arr,he=lensed(build,scratch,foot,tag,rows['inputs'],bbn[foot],m,nl,ll)
                likelihood,band=like.score(arr)
                return tag,arr,band,dict(**likelihood,YHe=he,mass_eV=float(m) if m else None,
                                         halofit=nl,lmax_scalars=ll)
            with ThreadPoolExecutor(max_workers=2) as pool:
                result=list(pool.map(go,plan.items()))
            out[foot]={}
            for tag,arr,band,obj in result:
                out[foot][tag]=obj
                arrays[foot+'_'+tag]=arr
                arrays[foot+'_'+tag+'_bands']=band
            for tag,obj in out[foot].items():
                ref=out[foot]['dust'+('_halofit' if tag.endswith('halofit') else '_lmax3500' if tag.endswith('3500') else '')]
                obj['delta_chi2_calibration_one']=obj['chi2_calibration_one']-ref['chi2_calibration_one']
                obj['delta_profile_chi2']=obj['profile_chi2']-ref['profile_chi2']
    arrays['measured_bands']=like.data
    np.savez_compressed(HERE/'lensed.npz',**arrays)
    sources=[ZIP,REFERENCE,Path(__file__),HERE.parent/'class.patch',HERE.parent/'run.py',primary.GROW,primary.BBN]
    report=dict(footings=out,known_answer_loglike=loglike,forward_archive_sha=primary.digest(HERE/'lensed.npz'),
                source_sha256={str(p.relative_to(primary.ROOT)):primary.digest(p) for p in sources})
    (HERE/'results.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
