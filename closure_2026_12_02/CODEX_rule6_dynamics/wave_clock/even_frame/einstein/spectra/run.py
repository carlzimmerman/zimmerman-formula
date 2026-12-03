"""Build in a temporary copy, evolve each common radiation seed, save spectra."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

HERE=Path(__file__).resolve().parent
WAVE=HERE.parents[2]
ROOT=HERE.parents[5]
SRC=ROOT/'real_research/handoff_resolution_2026_09_27/turnaround/mirror/real_research/cross_thread_review_2026_09_26/classy'
GROW=WAVE/'growth/results.json'
BBN=WAVE/'cosmology/nuclei/results.json'
EV=1.973269804e-7/3.085677581491367e22
FILES=['include/background.h','include/perturbations.h','source/background.c','source/perturbations.c']


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def make(build):
    build.mkdir(parents=True,exist_ok=False)
    for name in ['native','even']:
        work=build/('class_native_tree' if name=='native' else 'class')
        shutil.copytree(SRC,work)
        if name=='even':
            subprocess.run(['patch','-p1','-i',str(HERE/'class.patch')],cwd=work,check=True,
                           stdout=subprocess.DEVNULL)
        with (build/('build_'+name+'.log')).open('w') as stream:
            subprocess.run(['make','-j6','class'],cwd=work,stdout=stream,stderr=stream,check=True)
    shutil.copy2(build/'class_native_tree/class',work/'class_native')
    return work


def analyze(ref,wave):
    # Arrays ordered multipole, TT, EE, TE. TE normalized without a singularity at its zeroes.
    ell=ref[:,0].astype(int)
    delta=wave[:,1:]-ref[:,1:]
    norm=np.array([ref[:,1],ref[:,2],np.sqrt(ref[:,1]*ref[:,2])]).T
    frac=delta/norm
    C=np.zeros((len(ell),2,2));dC=C.copy()
    C[:,0,0],C[:,1,1],C[:,0,1],C[:,1,0]=ref[:,1],ref[:,2],ref[:,3],ref[:,3]
    dC[:,0,0],dC[:,1,1],dC[:,0,1],dC[:,1,0]=delta[:,0],delta[:,1],delta[:,2],delta[:,2]
    assert np.linalg.eigvalsh(C).min()>0
    dice=np.linalg.solve(C,dC)
    sn2=.5*np.sum((2*ell+1)*np.einsum('lij,lji->l',dice,dice))
    return dict(max_norm_diff=np.max(abs(frac),axis=0).tolist(),rms_norm_diff=np.sqrt(np.mean(frac**2,axis=0)).tolist(),
                ell_max=ell[np.argmax(abs(frac),axis=0)].tolist(),signed_at_ell2000=frac[ell==2000].ravel().tolist(),
                gaussian_full_sky_distance=math.sqrt(max(sn2,0.)))


def run_case(work,scratch,name,inp,nuc,config):
    mode,m,he,zhi,tight=config
    case=scratch/name
    case.mkdir()
    fit=inp['fit']
    env={k:v for k,v in os.environ.items() if not k.startswith('EVEN_')}
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    oc=fit['oc']
    if mode in ['wave','passive']:
        x=inp['I0']/(2*inp['mu']**2)
        if mode=='wave':
            oc*=1+x/(1+math.hypot(1,math.sqrt(inp['lambda_D'])*x))
        else:
            env['EVEN_PASSIVE']='1'
        env.update(EVEN_I0=str(inp['I0']),EVEN_MU=str(inp['mu']),EVEN_LAMBDA=str(inp['lambda_D']),
                   EVEN_M=str(m/EV),EVEN_ZHI=str(zhi))
    inpfile=dict(output='tCl,pCl',gauge='newtonian',lensing='no',l_max_scalars=2500,h=fit['h'],
                 omega_b=fit['ob'],omega_cdm=oc,A_s=math.exp(fit['lnA'])*1e-10,n_s=fit['ns'],
                 tau_reio=fit['tau'],N_ur=3.046,T_cmb=2.7255,YHe=he,
                 root=str(case/'c_'),headers='yes',perturbations_verbose=0)
    if tight:
        inpfile.update(tol_perturbations_integration=2.e-7,k_step_sub=.025,l_linstep=20)
    (case/'input.ini').write_text(''.join(f'{k} = {v}\n' for k,v in inpfile.items()))
    binary=work/('class_native' if mode=='native' else 'class')
    log=subprocess.run([str(binary),str(case/'input.ini')],env=env,cwd=work,capture_output=True,text=True)
    if log.returncode: raise RuntimeError(f'{name}: return {log.returncode}\n{log.stdout}\n{log.stderr}')
    out=next(case.glob('*cl.dat'))
    assert '2:TT' in out.read_text()[:800] and '3:EE' in out.read_text()[:800] and '4:TE' in out.read_text()[:800]
    array=np.loadtxt(out)[:,:4]
    assert np.array_equal(array[:,0],np.arange(2,2501)) and np.isfinite(array).all()
    return array


def run(work,where):
    grows=json.loads(GROW.read_text())['footings'];nuclei=json.loads(BBN.read_text())['footings']
    arrays={};results={}
    for label in ['canonical','alt']:
        inp=grows[label]['inputs'];nuc=nuclei[label];std=nuc['zero']['Y4']
        config={'dust':('native',0,std,0,False),'off':('off',0,std,0,False),
                'barotropic':('wave',0,std,3400,False),'held20':('wave',1e-20,std,3400,False)}
        for tag,key in [('own20','1e-20'),('own19','3e-19'),('own18','1e-18')]:
            he=nuc['masses'][key]['network']['Y4']
            config[tag]=('wave',float(key),he,3400,False)
        config['passive']=('passive',0,std,3400,False)
        for s in ['dust','passive','own20','own18','own19','barotropic','held20']:
            config[s+'_tight']=(*config[s][:-1],True)
        if label=='canonical':
            config.update({'held18':('wave',1e-18,std,3400,False),
                           'earlier20':('wave',1e-20,std,30000,False),
                           'resolved_light':('wave',1e-26,std,3400,False),
                           'native_own20':('native',0,nuc['masses']['1e-20']['network']['Y4'],0,False)})
            config['native_own18']=('native',0,nuc['masses']['1e-18']['network']['Y4'],0,False)
        def go(item):
            key,cfg=item
            return key,run_case(work,where,label+'_'+key,inp,nuc,cfg)
        with ThreadPoolExecutor(max_workers=2) as pool:
            val=dict(pool.map(go,config.items()))
        for k,v in val.items(): arrays[label+'_'+k]=v[:,1:]
        if not np.array_equal(val['dust'],val['off']):
            raise AssertionError('Disabled extension did not reproduce native primary spectra')
        comparisons={name+'_vs_dust':analyze(val['dust'],val[name]) for name in ['off','barotropic','held20','own20','own19','own18']}
        comparisons['held20_vs_barotropic']=analyze(val['barotropic'],val['held20'])
        if label=='canonical':
            for n,r in [('earlier20','held20'),('resolved_light','barotropic'),('own20','native_own20'),
                        ('held18','barotropic'),('own18','native_own18')]:
                comparisons[n+'_vs_'+r]=analyze(val[r],val[n])
        for n,r in [('held20','barotropic'),('own20','dust'),('own19','dust'),('own18','dust'),('barotropic','dust'),
                    ('passive','dust'),('barotropic','passive')]:
            comparisons[n+'_tight_vs_'+r+'_tight']=analyze(val[r+'_tight'],val[n+'_tight'])
        for n,r in [('own20','dust'),('own19','dust'),('own18','dust'),('held20','barotropic'),('barotropic','dust')]:
            # Numerical convergence of the *model difference*, with a common reference on each grid.
            raw=val[r].copy()
            raw[:,1:]+=(val[n+'_tight'][:,1:]-val[r+'_tight'][:,1:])-(val[n][:,1:]-val[r][:,1:])
            comparisons[n+'_paired_refinement_vs_'+r]=analyze(val[r],raw)
        results[label]=dict(configs=config,comparisons=comparisons)
    checks=results['canonical']['comparisons']
    assert checks['resolved_light_vs_barotropic']['max_norm_diff'][0]>1.e-5
    assert checks['own20_vs_dust']['max_norm_diff'][0]>.01
    arrays['ell']=np.arange(2,2501)
    np.savez_compressed(HERE/'spectra.npz',**arrays)
    result=dict(footings=results,ell=[2,2500],npz_columns=['TT','EE','TE'],
                input_sha256={str(p.relative_to(ROOT)):digest(p) for p in [GROW,BBN,HERE/'class.patch',Path(__file__),
                                                                           *[SRC/f for f in FILES]]},
                compiler=subprocess.check_output(['cc','--version'],text=True).splitlines()[0],
                archive_sha256=digest(HERE/'spectra.npz'))
    (HERE/'results.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--built',type=Path,help='previously prepared private CLASS tree (otherwise build fresh)')
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='even_frame_spectra_') as temp:
        root=Path(temp)
        work=args.built.resolve() if args.built else make(root/'build')
        run(work,root)
