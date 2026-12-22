import numpy as np
from lib import D
G=6.67430e-11; Ms=1.98841e30; kpc=3.0856775814913673e19
A0={'9.3603e-11':9.3603e-11,'1.1312e-10':1.1312e-10}
def ds_profile(R,lm,a0,rcut=1000.):
    """Delta Sigma [Msun/pc2] at R [kpc] of point mass M plus halo X(r) M cut at rcut"""
    M=10**lm; rM=np.sqrt(G*M*Ms/a0)/kpc           # kpc
    X=lambda r:(np.sqrt(1+4*(r/rM)**2)-1)/2
    dX=lambda r: 2*r/rM**2/np.sqrt(1+4*(r/rM)**2)   # per kpc
    x,w=np.polynomial.legendre.leggauss(400); out=np.empty(len(R))
    for i,r0 in enumerate(R):
        # r=R0 cosh t ; dr = R0 sinh t dt ; sqrt(r^2-R^2)=R0 sinh t
        if r0<rcut:
            tm=np.arccosh(rcut/r0); t=(x+1)/2*tm; wt=w/2*tm; r=r0*np.cosh(t)
            S=2*np.sum(wt*M*dX(r)/(4*np.pi*r**2)*r)                         # Msun/kpc2
            rem=np.sum(wt*r0*np.sinh(t)*M*dX(r)*(1-np.tanh(t)))              # sqrt(1-R2/r2)=tanh t
            M2=M*X(r0)+rem
        else: S=0; M2=M*X(rcut)
        out[i]=((M2+M)/(np.pi*r0**2)-S)/1e6
    return out
LM=np.arange(7.5,14.51,.02); LR=np.linspace(np.log10(5.),np.log10(2000.),160)
ED=[60.,100.,160.,250.]
def build(rcut=1000.):
    o={}
    for k,a in A0.items():
        T=np.array([ds_profile(10**LR,m,a,rcut) for m in LM]); 
        ring=np.empty((len(LM),3))
        for j in range(3):
            r=np.linspace(ED[j],ED[j+1],41); s=(r[1:]+r[:-1])/2; v=np.array([np.interp(np.log10(s),LR,np.log(t)) for t in T]); ring[:,j]=(np.exp(v)*s).sum(1)/s.sum()
        o[k]=(T,ring)
    return o
if __name__=='__main__':
    o=build(); np.savez(D+'model.npz',**{f'T{i}':v[0] for i,v in enumerate(o.values())},**{f'r{i}':v[1] for i,v in enumerate(o.values())})
    # checks: brute force projection at one point; deep-regime isothermal value
    a=9.3603e-11; M=1e11; rM=np.sqrt(G*M*Ms/a)/kpc; print('rM %.2f kpc'%rM)
    r=np.geomspace(1e-3,1000,400001); X=(np.sqrt(1+4*(r/rM)**2)-1)/2; dm=np.diff(M*X); rm=np.sqrt(r[1:]*r[:-1]); R0=120.
    # shells: mass of shell projected inside R0; Sigma by derivative
    f=lambda R: np.sum(dm*np.where(rm<R,1,1-np.sqrt(np.clip(1-(R/rm)**2,0,1)))); h=.5; S=(f(R0+h)-f(R0-h))/(np.pi*((R0+h)**2-(R0-h)**2))
    print('brute %.4f  table fn %.4f'%(((f(R0)+M)/(np.pi*R0**2)-S)/1e6, ds_profile([R0],11.,a)[0]),' isothermal limit M/(4 rM R)+M/piR2 %.4f'%((M/(4*rM*R0)+M/np.pi/R0**2)/1e6))
    print('ring model at logM 11.09:',[np.array([np.interp(11.09,LM,v[1][:,j]) for j in range(3)]).round(3) for v in o.values()])
