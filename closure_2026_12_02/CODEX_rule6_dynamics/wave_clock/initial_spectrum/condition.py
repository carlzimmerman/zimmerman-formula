"""Condition adiabatic curvature modes on an enclosed baryon contrast, keeping the charge response free."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator
from scipy.special import spherical_jn

from transfer import C, HERE, MASS, spectra

MB = 10**10.45
BARRIER = 3/20*(12*np.pi)**(2/3)
# Mass inside a comoving Mpc sphere. This unit conversion does not use a halo fit.
RHO100 = 3*(100.)**2/(8*np.pi*4.30091727003628e-9)


def window(x):
    out=np.ones_like(x)
    mask=np.abs(x)>1e-4
    out[mask]=3*spherical_jn(1,x[mask])/x[mask]
    out[~mask]=1-x[~mask]**2/10
    return out


def background(inp,z,wave):
    a=1/(1+z);fit=inp['fit'];h=fit['h'];oc=fit['oc']
    rad=2.47298e-5*(1+.22710731766*3.046)
    def cold(scale):
        if not wave: return oc/scale**3
        x=inp['I0']/(2*inp['mu']**2*scale**3)
        return oc/scale**3*(1+x/(1+np.hypot(1,np.sqrt(inp['lambda_D'])*x)))
    lam=h*h-rad-fit['ob']-cold(1)
    return 100/C*a*np.sqrt(rad/a**4+fit['ob']/a**3+cold(a)+lam)


def calculate(data,foot,cfg,folder,points=3900,kmax=None,export=True):
    inp=json.loads(spectra.GROW.read_text())['footings'][foot]['inputs']; fit=inp['fit']
    tables={z:data[f'{foot}_{cfg}_z{z}'] for z in (0,1,10)}
    wave=cfg!='dust'
    # Same comoving-baryon slicing for all density contrasts. In Newtonian gauge
    # delta_n on this slice is delta_n(Newt) + 3*aH*theta_b/k^2 for conserved number.
    lo=max(t[0,0] for t in tables.values()); hi=min(t[-1,0] for t in tables.values())
    if kmax is not None:hi=min(hi,kmax)
    lnk=np.linspace(np.log(lo),np.log(hi),points);k=np.exp(lnk)
    arr={}
    for z,t in tables.items():
        slopes=PchipInterpolator(np.log(t[:,0]),t[:,1:],axis=0)(lnk).T
        db,dj,tb,tj,dm=slopes;g=3*background(inp,z,wave)*tb/k**2
        arr[z]=(db+g,dj+g,tb,tj,dm,db,dj)
    prim=np.exp(fit['lnA'])*1e-10*(k/.05)**(fit['ns']-1)
    q=np.geomspace(.05,20000,321);wq=window(q[:,None]*.001*k)
    rho_b=RHO100*fit['ob']; rows={}
    for factor in (1,3):
        R=(3*MB*factor/(4*np.pi*rho_b))**(1/3)
        wb=window(R*k)
        for zc in (0,1):
            cond=arr[zc][0]*wb
            var=simpson(prim*cond**2,x=lnk)
            def regress(tr):
                return BARRIER*simpson(wq*(prim*tr*cond)[None,:],x=lnk,axis=1)/var
            db,dj,tb,tj=[regress(tr) for tr in arr[10][:4]]
            vb=C*q*.001*tb/3; vj=C*q*.001*tj/3
            tab=np.column_stack((q,db,dj,vb,vj))
            name=f'{foot}_{cfg}_b{factor}_z{zc}'
            if export and folder is not None:
                np.savetxt(folder/(name+'.csv'),tab,delimiter=',',header='q_kpc,delta_b,delta_J,vb_kms,vJ_kms',comments='',fmt='%.12g')
            def moment(tr,smooth):
                s=tr*smooth
                v=simpson(prim*s*s,x=lnk);cross=simpson(prim*s*cond,x=lnk)
                return dict(mean=BARRIER*cross/var,conditional_rms=np.sqrt(max(0.,v-cross**2/var)),
                            unconditional_rms=np.sqrt(v),correlation=cross/np.sqrt(v*var))
            rows[name]={'R_Mpc':R,'constraint_sigma':np.sqrt(var),'constraint_nu':BARRIER/np.sqrt(var),
                        'R_baryon_at_10':moment(arr[10][0],wb),'R_charge_at_10':moment(arr[10][1],wb),
                        'R_charge_at_collapse_redshift':moment(arr[zc][1],wb),
                        'initial_ranges':[list(map(float,[v.min(),v.max()])) for v in (db,dj,vb,vj)],
                        'initial_central_values':[db[0],dj[0],vb[0],vj[0]],
                        'max_abs_gauge_correction_in_seed':max(abs(db-regress(arr[10][5]))),
                        'q20Mpc_charge':float(dj[-1]),
                        'same_field_conditional':moment(arr[zc][0],wb)}
            if factor==1 and zc==0 and cfg=='wave':
                outer=arr[zc][0]*window(2*R*k)
                coeff=simpson(prim*outer*cond,x=lnk)/var
                independent=outer-coeff*cond
                std=np.sqrt(simpson(prim*independent**2,x=lnk))
                assert abs(simpson(prim*independent*cond,x=lnk))<1e-10*var
                response=[simpson(wq*(prim*tr*independent)[None,:],x=lnk,axis=1)/std for tr in arr[10][:4]]
                responses=np.column_stack((response[0],response[1],C*q*.001*response[2]/3,C*q*.001*response[3]/3))
                rows[name]['environment']={'R_Mpc':2*R,'conditional_mean':coeff*BARRIER,'conditional_rms':std}
                for sign,tag in ((-1,'minus'),(1,'plus')):
                    shifted=tab.copy()
                    shifted[:,1:]+=sign*responses
                    if export and folder is not None:
                        np.savetxt(folder/(name+'_env_'+tag+'.csv'),shifted,delimiter=',',
                                   header='q_kpc,delta_b,delta_J,vb_kms,vJ_kms',comments='',fmt='%.12g')
                    rows[name]['environment'][tag]=dict(delta_b0=shifted[0,1],delta_J0=shifted[0,2],
                                                        delta_b_constraint=coeff*BARRIER+sign*std)
            assert abs(rows[name]['same_field_conditional']['mean']-BARRIER)<1e-12
            assert all(np.isfinite(tab.ravel())) and var>0
    powers={}
    for z in (0,1,10):
        powers[str(z)]={}
        for kval in (.015,.1,.3,1.,3.,10.,30.):
            if kval>hi:continue
            a=[float(np.interp(np.log(kval),lnk,v)) for v in arr[z]]
            powers[str(z)][str(kval)]=dict(baryon=a[0],charge=a[1],total_matter=a[4])
    return dict(conditioned=rows,transfer_samples=powers,range_Mpc_inv=[lo,hi])


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('tables',type=Path)
    p.add_argument('out',type=Path);p.add_argument('--profiles',type=Path);p.add_argument('--kmax',type=float)
    args=p.parse_args()
    if args.profiles:args.profiles.mkdir(parents=True,exist_ok=True)
    data=np.load(args.tables);groups=sorted({tuple(key.split('_')[:2]) for key in data.files})
    rows={f+'_'+c:calculate(data,f,c,args.profiles,kmax=args.kmax) for f,c in groups}
    out=dict(branch='adc8920d79',wave_mass_eV=MASS,barrier=BARRIER,compact_mass_Msun=MB,
             tables_sha256=hashlib.sha256(args.tables.read_bytes()).hexdigest(),models=rows)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
