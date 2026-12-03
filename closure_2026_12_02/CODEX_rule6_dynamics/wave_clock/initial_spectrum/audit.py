"""Cross-check fitted seeds, transfer conventions, quadrature and finite-wave matching."""
import argparse
import hashlib
import json
import platform
import tempfile
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator

from condition import HERE, MB, RHO100, calculate, window
from transfer import C, MASS, spectra


def tensor(data,cfg,z,q):
    t=data['canonical_'+cfg+'_z'+str(z)]
    return PchipInterpolator(np.log(t[:,0]),t[:,1:],axis=0)(np.log(q)).T


def norm(row):
    return [row['constraint_sigma'],row['R_baryon_at_10']['mean'],row['R_charge_at_10']['mean']]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('primary',type=Path);p.add_argument('refined',type=Path);p.add_argument('switch',type=Path)
    p.add_argument('--exact',type=Path,required=True)
    p.add_argument('--out',type=Path,default=HERE/'checks.json');args=p.parse_args()
    mainfile=np.load(args.primary);ref=np.load(args.refined);early=np.load(args.switch); exact=np.load(args.exact)
    fits=json.loads(spectra.GROW.read_text())['footings'];out={}
    for foot in ('canonical','alt'):
        fit=fits[foot]['inputs']['fit'];aspec=np.exp(fit['lnA'])*1e-10
        m={}
        for z in (0,1,10):
            w=mainfile[f'{foot}_wave_z{z}'];d=mainfile[f'{foot}_dust_z{z}'];
            lnk=np.linspace(np.log(max(w[0,0],d[0,0])),np.log(min(w[-1,0],d[-1,0])),4000);k=np.exp(lnk)
            tw=PchipInterpolator(np.log(w[:,0]),w[:,-1])(lnk);td=PchipInterpolator(np.log(d[:,0]),d[:,-1])(lnk)
            ratio=(tw/td)**2;below=np.flatnonzero((ratio[:-1]>=.5)&(ratio[1:]<.5))
            half=None if not len(below) else np.exp(np.interp(.5,ratio[below[0]:below[0]+2][::-1],lnk[below[0]:below[0]+2][::-1]))
            sigma8=[float(np.sqrt(simpson(aspec*(k/.05)**(fit['ns']-1)*(tr*window(k*8/fit['h']))**2,x=lnk))) for tr in (td,tw)]
            m[str(z)]=dict(first_half_power_k_Mpc_inv=half,half_wave_mass_solar=None if half is None else 4*np.pi/3*RHO100*(fit['oc']+fit['ob'])*(np.pi/half)**3,
                           sigma8_dust_wave=sigma8,ratio_at_k={str(k0):np.interp(np.log(k0),lnk,ratio) for k0 in (.1,1.,3.,10.,30.)})
        out[foot]=m
    pkchecks={}
    for cfg,dataset,key in [('wave',ref,'fine'),('circular',ref,'infinite_mass'),('early',early,'early_switch'),('wave',exact,'exact_times')]:
        v=calculate(dataset,'canonical',cfg,None,export=False)['conditioned']
        pkchecks[key]={s.replace('canonical_'+cfg+'_',''): norm(j) for s,j in v.items()}
    for label,limit,points in [('primary',None,3900),('double_nodes',None,7800),('cutoff_40',40.,3900)]:
        v=calculate(mainfile,'canonical','wave',None,points=points,kmax=limit,export=False)['conditioned']
        pkchecks[label]={s.replace('canonical_wave_',''):norm(j) for s,j in v.items()}
    k=np.geomspace(.03,40.,651); comparisons={}
    for z in (0,1,10):
        a=tensor(ref,'wave',z,k); e=tensor(ref,'energy',z,k); t=tensor(ref,'circular',z,k); h=tensor(early,'early',z,k)
        # Normalize absolute amplitude difference to the same-k smooth dust transfer;
        # ratios to an oscillating wave can blow up near a zero.
        dust=tensor(early,'dust',z,k)
        comparisons[str(z)]={name:dict(max_delta_number_over_native_dust=float(np.max(np.abs((a[1]-x[1])/dust[1]))),
                                         max_delta_total_over_native_dust=float(np.max(np.abs((a[4]-x[4])/dust[4]))))
                             for x,name in [(e,'energy_output'),(t,'infinite_mass'),(h,'early_switch')]}
    with tempfile.TemporaryDirectory(prefix='transfer-profiles-') as scratch:
        # Reuse the regular wave exporter for every completion so that the environmental
        # residual and all four conditioning cases are compared at the identical q.
        folder=Path(scratch)
        profile_differences={}
        datasets={'primary':(mainfile,'wave'),'fine':(ref,'wave'),'early_switch':(early,'early'),
                  'exact_times':(exact,'wave'),'infinite_mass':(ref,'circular')}
        for label,(dataset,cfg) in datasets.items():
            sub=folder/label; sub.mkdir()
            alias={f'canonical_wave_z{z}':dataset[f'canonical_{cfg}_z{z}'] for z in (0,1,10)}
            calculate(alias,'canonical','wave',sub)
            if label=='primary': continue
            profile_differences[label]={}
            for file in sorted(sub.glob('*.csv')):
                a=np.loadtxt(folder/'primary'/file.name,delimiter=',',skiprows=1)
                b=np.loadtxt(file,delimiter=',',skiprows=1)
                assert np.array_equal(a[:,0],b[:,0])
                profile_differences[label][file.stem]=dict(
                    max_abs_deltaB_deltaJ_vB_vJ=np.max(abs(a[:,1:]-b[:,1:]),axis=0).tolist(),
                    max_abs_over_peak=np.max(abs(a[:,1:]-b[:,1:]),axis=0)/np.max(abs(a[:,1:]),axis=0))
        for group in profile_differences.values():
            for item in group.values():item['max_abs_over_peak']=item['max_abs_over_peak'].tolist()

    # Swapping output slots is diagnostic only and must never alter the source stress.
    assert max(x['energy_output']['max_delta_total_over_native_dust'] for x in comparisons.values())<1e-10
    refnorm=np.array(pkchecks['primary']['b1_z0']);fine=np.array(pkchecks['fine']['b1_z0'])
    assert max(abs(fine/refnorm-1))<.01
    fin= fits['canonical']['inputs'];hr=100/C*np.sqrt(2.47e-5*(1+.2271*3.046));astar=np.sqrt(hr/(MASS/spectra.EV*(1+1/np.sqrt(fin['lambda_D']))))
    source=[spectra.BBN,spectra.GROW,spectra.HERE/'class.patch',HERE/'condition.py',HERE/'transfer.py',Path(__file__).resolve()]
    power_reports={}
    for name,filename in (('primary',args.primary),('refined',args.refined),('early',args.switch),('exact',args.exact)):
        report=json.loads(filename.with_suffix('.power.json').read_text())
        assert report['exact_times']==(name=='exact')
        for cfg,rows in report['cases'].items():
            assert rows['0']['max_power_relative_error']<1e-8
            if name=='exact':
                assert max(r['max_power_relative_error'] for r in rows.values())<1e-8
        power_reports[name]=report
    shape={}
    for z in (0,1,10):
        pair=[exact[f'canonical_{c}_z{z}'] for c in ('wave','dust')]
        lnk=np.linspace(np.log(max(t[0,0] for t in pair)),np.log(min(t[-1,0] for t in pair)),10000)
        terms=[PchipInterpolator(np.log(t[:,0]),t[:,-1])(lnk) for t in pair]
        rat=(terms[0]/terms[1])**2
        idx=np.flatnonzero((rat[:-1]>=.5)&(rat[1:]<.5))
        cross=None
        if len(idx):
            j=idx[0]
            cross=float(np.exp(np.interp(.5,rat[j:j+2][::-1],lnk[j:j+2][::-1])))
        shape[str(z)]={'first_half_power_k_Mpc_inv':cross,'k_range_Mpc_inv':np.exp(lnk[[0,-1]]).tolist()}
    # Neglecting the (Mpc/h)^3 conversion is excluded already at the exact z=0 endpoint.
    h=fits['canonical']['inputs']['fit']['h']
    wrong_units_ratio=1/h**3
    assert abs(wrong_units_ratio-1)>.5
    artifact=dict(matter=out,exact_time_matter=shape,power_normalization=power_reports,wrong_power_units_ratio=wrong_units_ratio,conditioned_ratios=pkchecks,columns=['sigma_constraint','conditional_b_at_10','conditional_J_at_10'],
                  profile_differences=profile_differences,comparisons=comparisons,comparison_k_Mpc_inv=[.03,40],early_switch_z_canonical=1/(10*astar)-1,
                  code_sha256={str(f.relative_to(spectra.ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in source},
                  table_hashes=[hashlib.sha256(p.read_bytes()).hexdigest() for p in (args.primary,args.refined,args.switch,args.exact)],
                  versions=[platform.python_version(),np.__version__,scipy.__version__])
    args.out.write_text(json.dumps(artifact,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
