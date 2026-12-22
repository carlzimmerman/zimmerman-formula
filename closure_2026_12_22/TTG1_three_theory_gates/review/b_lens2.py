#!/usr/bin/env python3
"""b_lens2.py -- reviewer B, PART 1 (blind).  Two rougher variants on top of b_lens1's smooth run:
 (a) 'halo pull': the slope at wavenumber k is taken at sqrt(rms web pull^2 + pull of the clumps that carry the power at k^2),
     clump overdensity ~ 5 x Delta^2_halofit(k) (skewness ~ 5), pull = 4piG rho_b a delta/(3k): fewer extra pull at small scales.
 (b) the same with halofit matter power in both law and standard.
Ratios fed to b_prim's rough cost.  Also: ratio kept only below L=600 (flat above), to see where the cost comes from."""
import numpy as np, json, camb
import b_lens1 as B
from camb import model
k,lk,Prim=B.k,B.lk,B.Prim
zg=np.array([0,0.1,0.2,0.35,0.5,0.75,1,1.5,2,3,4,6]); 
cp=camb.set_params(ombh2=B.pars['ombh2'],omch2=B.pars['omch2'],H0=B.pars['H0'],As=B.pars['As'],ns=B.pars['ns'],tau=B.pars['tau'],nnu=3.046,mnu=0.0,num_massive_neutrinos=0)
cp.set_matter_power(redshifts=zg[::-1],kmax=60.); cp.NonLinear=model.NonLinear_both
r=camb.get_results(cp); PKn=r.get_matter_power_interpolator(nonlinear=True,hubble_units=False,k_hunit=False,extrap_kmax=80); PKl=r.get_matter_power_interpolator(nonlinear=False,hubble_units=False,k_hunit=False,extrap_kmax=80)
Ls=np.array([8,20,40,60,100,150,200,300,400,600,800,1000,1500,2000,3000,4000])
out={}
std=B.run(None,nst=400)
for foot in B.FOOT:
    hh=B.run(foot,nst=400); fo=B.FOOT[foot]
    for tag in ('halo pull, linear matter','halo pull, halofit matter'):
        nl='halofit' in tag; num=[];den=[]
        aa=np.array([q[0] for q in hh]); z=1/aa-1; sel=np.where((z<12))[0][::-1]
        chi=B.res.comoving_radial_distance(z[sel])
        N=np.zeros((len(sel),len(Ls)));D=np.zeros_like(N);D0=np.zeros_like(N)
        for i,j in enumerate(sel):
            if chi[i]<20: continue
            a,W,g,mm,S,Leff,db=hh[j]; zz=min(z[j],6)
            pn=PKn.P(zz,k); pl=PKl.P(zz,k); D2=k**3*pn/(2*np.pi**2)
            gc=B.gfac(a)*5*D2/3/k/fo['a0']; Wk=B.Weff(np.sqrt((g)**2+gc**2)) ; Wk=np.minimum(Wk,W)
            S1=1+(B.ob/B.om)*(db/S)*Wk/(1+mm*Wk/k**2)
            kq=(Ls+0.5)/chi[i]; ok=(kq<k[-1])&(kq>k[0]); 
            st=np.interp(np.log(kq),lk,std[j][4]); ss=np.interp(np.log(kq),lk,S*S1); boost=np.interp(np.log(kq),lk,pn/pl) if nl else 1.0
            pr=np.exp(np.interp(np.log(kq),lk,np.log(Prim))); geo=4*((B.chis-chi[i])/(B.chis*chi[i]))**2/chi[i]**2*(1.5*B.om*(B.H0/B.c*B.Mpc)**2*(1+z[j])/kq**2)**2*pr
            N[i]=geo*ss**2*boost*ok; D[i]=geo*st**2*boost*ok; D0[i]=geo*st**2*ok
        n=np.trapz(N,chi,axis=0); d=np.trapz(D,chi,axis=0); d0=np.trapz(D0,chi,axis=0)
        full=(n-d)/d0+1    # change measured in units of the linear standard, as a likelihood with linear lensing would see it
        out[f'{foot} {tag}']=dict(L=Ls.tolist(),ratio=full.tolist())
        lo=np.where(Ls<=600,full,np.interp(600,Ls,full)); out[f'{foot} {tag}, flat above 600']=dict(L=Ls.tolist(),ratio=lo.tolist())
        print(f'{foot} {tag}: '+' '.join(f'{L}:{x:.4f}' for L,x in zip(Ls,full)),flush=True)
json.dump(out,open('b_lens2.json','w'),indent=1)
