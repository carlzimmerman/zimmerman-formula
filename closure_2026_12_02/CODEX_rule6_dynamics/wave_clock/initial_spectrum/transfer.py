"""Evaluate the baryon and U(1) transfer functions on the two fixed F1A calibrations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'even_frame/einstein/spectra'))
import run as spectra

REDSHIFTS = [10,1,0]
C = 299792.458
MASS = 3e-19


def prepare(path):
    work = spectra.make(path)
    source = work/'source/perturbations.c'
    s = source.read_text()
    for field, expression in [('delta_cdm','y[ppw->pv->index_pt_delta_cdm]/(1.+f.w)-y[ppw->pv->index_pt_even_x]'),
                              ('theta_cdm','y[ppw->pv->index_pt_theta_cdm]-f.d*y[ppw->pv->index_pt_even_relative_theta]')]:
        # Replace only the stored output. The integrator and all Einstein sources are unchanged.
        marker = '    /* '+('delta_idm' if field=='delta_cdm' else 'theta_idm')+' */'
        assert s.count(marker) == 1
        addition = f'''    if (pba->even_on && ppt->has_source_{field} && getenv("EVEN_CHARGE_DIAGNOSTIC")) {{
      struct even_material f=even_at(pba,a,k);
      _set_source_(ppt->index_tp_{field}) = {expression};
    }}

'''
        s = s.replace(marker,addition+marker)
    source.write_text(s)
    # On request, evaluate both Fourier outputs at the identical stored source node.
    # Move the nearest interior timestamp; retain the number of nodes, endpoints and order.
    marker = "  ppt->tau_sampling[counter] = pba->conformal_age;"
    exact_sample = r"""
  if (getenv("EVEN_SEED_EXACT_TIMES")) {
    double zs[] = {10., 1.};
    for (int j=0; j<2; ++j) {
      double sample_tau;
      class_call(background_tau_of_z(pba,zs[j],&sample_tau),pba->error_message,ppt->error_message);
      int nearest=1;
      for (int i=2; i<counter; ++i)
        if (fabs(ppt->tau_sampling[i]-sample_tau)<fabs(ppt->tau_sampling[nearest]-sample_tau)) nearest=i;
      class_test(sample_tau<=ppt->tau_sampling[nearest-1] || sample_tau>=ppt->tau_sampling[nearest+1],
                 ppt->error_message,"Requested seed diagnostic time outside an interior source bracket.");
      ppt->tau_sampling[nearest]=sample_tau;
    }
  }
"""
    for folder in (work, path/'class_native_tree'):
        src = folder/'source/perturbations.c'
        text = src.read_text()
        assert text.count(marker)==1
        src.write_text(text.replace(marker,marker+exact_sample))
        with (path/('diagnostic-'+folder.name+'.log')).open('w') as log:
            subprocess.run(['make','-j6','class'],cwd=folder,check=True,stdout=log,stderr=subprocess.STDOUT)
    shutil.copy2(path/'class_native_tree/class',work/'class_native')
    return work


def transfer(work, scratch, foot, cfg, kmax, sampling, exact_times=False):
    inp = json.loads(spectra.GROW.read_text())['footings'][foot]['inputs']
    nuc = json.loads(spectra.BBN.read_text())['footings'][foot]
    fit = inp['fit']; oc = fit['oc']; env={k:v for k,v in os.environ.items() if not k.startswith('EVEN_')}
    case = scratch/(foot+'_'+cfg+'_'+str(kmax)+'_'+str(sampling))
    case.mkdir(parents=True,exist_ok=False)
    env.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    yhe=nuc['zero']['Y4']; binary='class_native'
    if cfg != 'dust':
        binary='class'; x=inp['I0']/(2*inp['mu']**2)
        oc *= 1 + x/(1+math.hypot(1,math.sqrt(inp['lambda_D'])*x))
        m = 0 if cfg=='circular' else MASS
        yhe=nuc['masses'][str(MASS)]['network']['Y4']
        switch_z=3400.
        if cfg=='early':
            hr=100/C*math.sqrt(2.47e-5*(1+.2271*3.046))
            qsat=1+1/math.sqrt(inp['lambda_D'])
            astar=math.sqrt(hr/(m/spectra.EV*qsat))
            switch_z=1/(10*astar)-1
        env.update(EVEN_I0=str(inp['I0']),EVEN_MU=str(inp['mu']),EVEN_LAMBDA=str(inp['lambda_D']),
                   EVEN_M=str(m/spectra.EV),EVEN_ZHI=str(switch_z))
        if cfg != 'energy': env['EVEN_CHARGE_DIAGNOSTIC']='1'
    if exact_times: env['EVEN_SEED_EXACT_TIMES']='1'
    ini=dict(output='dTk,vTk,mPk',gauge='newtonian',h=fit['h'],omega_b=fit['ob'],omega_cdm=oc,
             N_ur=3.046,T_cmb=2.7255,YHe=yhe,A_s=math.exp(fit['lnA'])*1e-10,n_s=fit['ns'],tau_reio=fit['tau'],
             z_pk=','.join(map(str,REDSHIFTS)),k_per_decade_for_pk=sampling,headers='yes',
             nbody_gauge_transfer_functions='no',matter_source_in_current_gauge='no',root=str(case/'p_'),
             tol_perturbations_integration=2e-6)
    ini['P_k_max_1/Mpc']=kmax
    config=case/'input.ini'; config.write_text(''.join(f'{k} = {v}\n' for k,v in ini.items()))
    log=subprocess.run([str(work/binary),str(config)],cwd=work,env=env,capture_output=True,text=True)
    if log.returncode: raise RuntimeError(log.stdout+log.stderr)
    out={}
    power={}
    for idx,z in enumerate(REDSHIFTS,1):
        p=next(case.glob(f'*z{idx}_tk.dat')); header=[r for r in p.read_text().splitlines() if r.startswith('#')]
        assert any(re.search(r'redshift z\s*=\s*'+str(z)+r'(?:\.|\s|$)',r) for r in header),header[:3]
        cols={name:int(i)-1 for i,name in re.findall(r'(\d+):([^ ]+)',header[-1])}
        a=np.loadtxt(p); k=a[:,0]*fit['h']; assert np.all(np.diff(k)>0)
        out[f'z{z}']=np.column_stack([k]+[a[:,cols[name]] for name in ('d_b','d_cdm','t_b','t_cdm','d_m')])
        ptotal=np.loadtxt(next(case.glob(f'*z{idx}_pk.dat')))
        primordial=ini['A_s']*(k/.05)**(ini['n_s']-1)
        reconstructed=2*np.pi**2/k**3*primordial*a[:,cols['d_m']]**2
        assert np.allclose(ptotal[:,0],a[:,0],rtol=3e-11,atol=0)
        independent=ptotal[:,1]/fit['h']**3
        rel=np.abs(reconstructed/independent-1)
        assert np.all(np.isfinite(rel)) and np.all(independent>0)
        if exact_times or z==0:
            assert np.max(rel)<1e-8, (foot,cfg,z,k[np.argmax(rel)],np.max(rel))
        power[str(z)]=dict(max_power_relative_error=float(np.max(rel)),k_at_max_Mpc_inv=float(k[np.argmax(rel)]),
                           max_error_below_3=float(np.max(rel[k<3.])),max_error_below_40=float(np.max(rel[k<40.])),
                           median_error=float(np.median(rel)),points=len(k))
    return out,power


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scratch',type=Path);parser.add_argument('--built',type=Path)
    parser.add_argument('--configs',default='wave,dust');parser.add_argument('--feet',default='canonical,alt')
    parser.add_argument('--kmax',type=float,default=85.);parser.add_argument('--sampling',type=int,default=36)
    parser.add_argument('--exact-times',action='store_true')
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();scratch=args.scratch.resolve();scratch.mkdir(parents=True,exist_ok=True)
    work=args.built.resolve() if args.built else prepare(scratch/'build')
    jobs=[(foot,cfg) for foot in args.feet.split(',') for cfg in args.configs.split(',')]
    def go(job):
        foot,cfg=job; vals,power=transfer(work,scratch,foot,cfg,args.kmax,args.sampling,args.exact_times)
        return {foot+'_'+cfg+'_'+k:v for k,v in vals.items()},foot+'_'+cfg,power
    rows={};checks={}
    with ThreadPoolExecutor(max_workers=2) as pool:
        for result,label,power in pool.map(go,jobs):
            rows.update(result);checks[label]=power
    np.savez_compressed(args.out,**rows)
    args.out.with_suffix('.power.json').write_text(json.dumps(dict(exact_times=args.exact_times,cases=checks),indent=2)+'\n')
    print('Saved', len(rows),'transfer tables')


if __name__=='__main__':
    main()
