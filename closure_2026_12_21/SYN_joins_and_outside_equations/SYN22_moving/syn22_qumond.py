"""SYN22 D, after the frozen rows, decides nothing: the same Milky Way and Clouds forecast under QUMOND (Milgrom 2010), the standard law of this kind that also has ordinary matter only and also comes from an action.
python3 -B syn22_qumond.py <footing> -> $SYN22_SCRATCH/lmc_<footing>_qumond.npz, then syn22_lmc.py run <footing> qumond main. Pull = law read on Newton's pull, then its curl-free part (Fourier, 144^3). Pair force: the standard two-body formula plus Newton's.
Information only; kappa = 1/2 FITTED."""
import sys,os; ft=sys.argv[1]; sys.argv=["x","none"]
import numpy as np, torch, syn22_lmc as L, syn22_few as F
from scipy.interpolate import RegularGridInterpolator
from scipy.special import erf
B=L.pair(ft,"main"); z=dict(np.load(f"{L.SC}/lmc_{ft}_main.npz")); a0=B.a0; M=B.M; dev="mps" if torch.backends.mps.is_available() else "cpu"; N=144
def ball(b,j):
    """Newton's pull of body j at offsets b"""
    d=np.sqrt((b*b).sum(-1))+1e-9; o=np.zeros_like(b)
    for m,v in zip(B.m[B.own==j],B.V[B.own==j]): t=d/np.sqrt(2*v); o-=(B.G*m*(erf(t)-2*t/np.sqrt(np.pi)*np.exp(-t*t))/d**3)[...,None]*b
    return o
def boost(g): y=np.sqrt((g*g).sum(-1))/a0; return (F.law(np.maximum(y,1e-14))/np.maximum(y,1e-14)-1)[...,None]*g          # the extra pull read on Newton's
def field(d,Y):
    """extra pull beyond the two lone ones, at places Y (Milky Way at 0, Clouds at d along x)"""
    out=[]
    for box in (60.*d,14.*d,5.*d):
        h=box/N; u=(np.arange(N)-N/2+.5)*h; X=(np.stack(np.meshgrid(u,u,u,indexing="ij"),-1)+[d*.5,0,0]).astype(np.float32); g0,g1=ball(X,0),ball(X-[d,0,0],1); w=boost(g0+g1)-boost(g0)-boost(g1); k=np.sqrt(F.GN*a0)*(np.sqrt(M.sum())-np.sqrt(M[0])-np.sqrt(M[1])); c=X-np.array([d*M[1]/M.sum(),0,0]); r2=(c*c).sum(-1); far=-k*c/(r2+(2*d)**2)[...,None]; w=torch.tensor((w-far).astype(np.float32),device=dev); q=torch.tensor(2*np.pi*np.fft.fftfreq(N,h).astype(np.float32),device=dev); K=torch.stack(torch.meshgrid(q,q,q,indexing="ij"),-1); W=torch.fft.fftn(w,dim=(0,1,2)); k2=(K*K).sum(-1); k2[0,0,0]=1; W=K*((K*W).sum(-1)/k2)[...,None]; e=torch.fft.ifftn(W,dim=(0,1,2)).real.cpu().numpy(); out.append((box,u,e))
    res=np.zeros_like(Y)
    for box,u,e in out: s=np.abs(Y-[d*.5,0,0]).max(1)<.42*box; res[s]=np.stack([RegularGridInterpolator((u+d*.5,u,u),e[...,i],bounds_error=False,fill_value=0.)(Y[s]) for i in range(3)],1)          # the finer box last
    c=Y-np.array([d*M[1]/M.sum(),0,0]); return res-k*c/((c*c).sum(1)+(2*d)**2)[:,None]
P,Q=np.meshgrid(L.PG,L.QG,indexing="ij"); C=np.zeros_like(z["C"]); f=np.zeros(len(L.DG))
PICK=list(range(0,len(L.DG),2))+[len(L.DG)-1]
for i in PICK:
    d=L.DG[i]
    Y=np.stack([P.ravel()*d+1e-6,Q.ravel()*d,0*P.ravel()],1); C[i]=field(d,Y)[:,:2].reshape(P.shape+(2,))*d; f[i]=B.G*M[0]*M[1]/d**2+2/3*np.sqrt(B.G*a0)*(M.sum()**1.5-M[0]**1.5-M[1]**1.5)/d
    if i==8: print("distance",round(d,1),"pull on a speck at the Milky Way over the pair force per mass:",round((C[i][np.argmin(abs(L.PG)),0,0]/d+0*d+(np.exp(np.interp(np.log(d),np.log(z["r"]),np.log(z["g1"])))))/(f[i]/M[0]),2),"force over this law's",round(f[i]/np.interp(d,L.DG,z["f"]),3))
from scipy.interpolate import interp1d
f=2/3*np.sqrt(B.G*a0)*(M.sum()**1.5-M[0]**1.5-M[1]**1.5)/L.DG+B.G*M[0]*M[1]/L.DG**2; C=interp1d(np.log(L.DG[PICK]),C[PICK],axis=0)(np.log(L.DG)); z.update(C=C,f=f); np.savez(f"{L.SC}/lmc_{ft}_qumond.npz",**z); print(ft,"done",flush=True)
