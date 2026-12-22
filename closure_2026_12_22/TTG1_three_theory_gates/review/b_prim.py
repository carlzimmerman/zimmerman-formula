#!/usr/bin/env python3
"""b_prim.py -- reviewer B, PART 1 (blind). What a changed lensing power does to the primary CMB fit: Gaussian (Fisher) estimate with rough
Planck + ACT noise (not the record's likelihood). chi2 at fixed six numbers, and after the six are moved (linear projection)."""
import numpy as np, json, sys, camb, os
P0=dict(ombh2=0.022357,omch2=0.120942,H0=67.408,lnA=3.0752,ns=0.96707,tau=0.0697)
ST=dict(ombh2=1.5e-4,omch2=1.3e-3,H0=0.6,lnA=0.015,ns=0.005,tau=0.008)
lmax=4200
def results(p):
    cp=camb.set_params(ombh2=p['ombh2'],omch2=p['omch2'],H0=p['H0'],As=np.exp(p['lnA'])*1e-10,ns=p['ns'],tau=p['tau'],nnu=3.046,mnu=0.0,num_massive_neutrinos=0,lmax=lmax,lens_potential_accuracy=1)
    cp.NonLinear=camb.model.NonLinear_none
    return camb.get_results(cp)
fn='/private/tmp/claude-501/s/962609819237/scratchpad/revB/prim_cls.npz'
if os.path.exists(fn): D=np.load(fn); base=D['base']; un=D['clpp']; der=D['der']; lensed_A=None
else:
    r=results(P0); un=r.get_lens_potential_cls()[:,0]; base=r.get_lensed_cls_with_spectrum(un,lmax=lmax,CMB_unit='muK')
    der=[]
    for q in ST:
        a=dict(P0);a[q]+=ST[q]; b=dict(P0); b[q]-=ST[q]
        der.append((results(a).get_lensed_scalar_cls(lmax=lmax,CMB_unit='muK')-results(b).get_lensed_scalar_cls(lmax=lmax,CMB_unit='muK'))/(2*ST[q]))
    der=np.array(der); 
r=results(P0)
def lens(ratioL,ratio):
    L=np.arange(len(un)); f=np.ones(len(un)); f[2:]=np.interp(np.log(L[2:]),np.log(ratioL),ratio); return r.get_lensed_cls_with_spectrum(un*f,lmax=lmax,CMB_unit='muK')
if not os.path.exists(fn): np.savez(fn,base=base,clpp=un,der=der)
l=np.arange(lmax+1); l2=l*(l+1)/(2*np.pi); l2[0]=1
am=np.pi/180/60
def noise(kind):
    ll=np.maximum(l,2)
    if kind=='planck': b=np.exp(-ll*(ll+1)*(7.2*am)**2/(8*np.log(2))); return (33*am)**2/b,(70*am)**2/b
    b=np.exp(-ll*(ll+1)*(1.4*am)**2/(8*np.log(2))); NT=(10*am)**2*(1+(ll/3000.)**-3.2)/b+ (6*(ll/3000.)**2+3*(ll/3000.)**0.6)/l2 ; NP=(14*am)**2*(1+(ll/700.)**-1.4)/b
    return NT,NP
def fish(dA,dB):
    tot=0
    for kind,fs,rT,rP in (('planck',0.6,(30,1000),(30,600)),('act',0.25,(600,lmax),(600,lmax))):
        NT,NP=noise(kind)
        T=base[:,0]/l2+NT; E=base[:,1]/l2+NP; X=base[:,3]/l2
        for lo,hi,useT in ((max(rT[0],rP[0]),min(rT[1],rP[1]),True),(min(rP[1],rT[1]),max(rP[1],rT[1]),'T')):
            if hi<=lo: continue
            s=slice(lo,hi)
            if useT is True:
                C=np.array([[T[s],X[s]],[X[s],E[s]]]).transpose(2,0,1); Ci=np.linalg.inv(C)
                mk=lambda d:np.array([[d[s,0]/l2[s],d[s,3]/l2[s]],[d[s,3]/l2[s],d[s,1]/l2[s]]]).transpose(2,0,1)
                A=Ci@mk(dA);B=Ci@mk(dB); tot+=np.sum((2*l[s]+1)*fs/2*np.einsum('lij,lji->l',A,B))
            else: tot+=np.sum((2*l[s]+1)*fs/2*dA[s,0]*dB[s,0]/l2[s]**2/T[s]**2)
    return tot
F=np.array([[fish(a,b) for b in der] for a in der]); 
Fp=F.copy()   # no tau prior from low-l; lnA, tau nearly degenerate
def score(d):
    v=np.array([fish(d,a) for a in der]); x=np.linalg.solve(Fp,v); return fish(d,d), fish(d,d)-v@x, -x
if __name__=='__main__':
    sig=np.sqrt(np.diag(np.linalg.inv(F))); print('errors of the six (rough noise):',dict(zip(ST,np.round(sig,5))))
    d1=lens([2,4000],[1.05,1.05])-base; a,b,x=score(d1); print(f'A_L +5%: chi2 fixed {a:.2f}, after moving six {b:.2f} -> sigma(A_L) fixed {0.05/np.sqrt(a):.4f}, free {0.05/np.sqrt(b):.4f}')
    if len(sys.argv)>1:
        J=json.load(open(sys.argv[1]))
        for nm,q in J.items():
            d=lens(q['L'],q['ratio'])-base; a,b,x=score(d); print(f'{nm:28s} L100 {np.interp(100,q["L"],q["ratio"]):.4f} L200 {np.interp(200,q["L"],q["ratio"]):.4f} L400 {np.interp(400,q["L"],q["ratio"]):.4f}: chi2 at fixed numbers {a:7.2f}, after moving six {b:6.2f}  shifts/sigma '+' '.join(f'{n}:{y/s:+.2f}' for n,y,s in zip(ST,x,sig)))
