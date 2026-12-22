"""I1: eight variants. python3 -I i1_var.py dir"""
import sys; sys.path.insert(0,sys.argv[1]); import types
from multiprocessing import Pool
from i1_fit import *
h0=np.log([.015,.062,.067,.617,1.16])
def matern(s,h):
    fl,ac,as_,le,fe=np.exp(h); l=s.u; d=np.sqrt(3)*np.abs(l[:,:,None]-l[:,None,:])/le; k=(1+d)*np.exp(-d); same=(s.sd[:,:,None]==s.sd[:,None,:]); mm=s.m[:,:,None]&s.m[:,None,:]
    C=(ac**2*k+as_**2*k*same)*mm; i=np.arange(C.shape[1]); C[:,i,i]+=np.where(s.m,((fe*s.e)**2+(fl*s.vtop[:,None])**2)/s.vr**2,1.); return C
spL=SP.copy(); spL[6]=.1*L10
spG=SP.copy(); spG[5]=.10
V=dict(main={},canonical=dict(fixed={0:np.log(.93603)},sp=spL),alt=dict(fixed={0:np.log(1.1312)},sp=spL),
 smooth_kernel=dict(mat=1),noise_refit_locked=dict(hfree=True),one_side_radii=dict(k=dict(oneside=True)),inside_to_60deg=dict(k=dict(incin=60.)),beyond_1_length=dict(k=dict(rmin=1.)),gradient_error_0p10=dict(sp=spG))
def one(a):
    n,law=a; v=V[n]; s=Sam('locked',law,**v.get('k',{})); h=h0
    if v.get('mat'): s.cov_noise=types.MethodType(matern,s); h=np.log([.0292,.066,.0545,.6285,1.134])
    r=[]
    for z in (None,0.,1.):
        f=dict(v.get('fixed',{})); 
        if z is not None: f[7]=z
        p,l,e,hh=s.fit(h,sp=v.get('sp',SP),fixed=f,hfree=v.get('hfree',False)); r.append((p,l,e,hh))
    p,l,e,hh=r[0]; m=(' noise '+str(np.exp(hh).round(3))) if v.get('hfree') else ''
    print(f"{n:22s} {law} n {s.ng} {s.n.sum()/2:.0f} size {p[7]:+.3f} +- {e[7]:.3f}  held 0: +{r[1][1]-l:.1f}  held 1: +{r[2][1]-l:.1f}  p {p.round(3)}{m}",flush=True)
if __name__=='__main__':
    with Pool(6) as po: po.map(one,[(n,l) for n in V for l in 'AB'],chunksize=1)
