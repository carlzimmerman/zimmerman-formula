"""BRC1 rows R2a, R2b, R2c and what the moving peak carries. python3 -B brc1_balance.py [MUTATE2] -> brc1_balance[_MUTATE2].out"""
import sys
from brc1_fast import *
MUT="MUTATE2" in sys.argv; o=Out("brc1_balance","_MUTATE2" if MUT else ""); P=o.P; MEAN=(RB,RA-RB)
def cloud(seed,nb=8,nc=8,Rb=30,Rc=60):
    g=np.random.default_rng(seed); return (np.concatenate([10**g.uniform(9.3,10.7,nb),10**g.uniform(10.3,11.5,nc)]),np.concatenate([g.normal(size=(nb,3))*Rb,g.normal(size=(nc,3))*Rc]),np.concatenate([g.uniform(1.5,6,nb),g.uniform(10,40,nc)])**2,np.repeat([0,1],[nb,nc]))
P("== R2a, R2b. Lumpy, lopsided matter: 8 ordinary and 8 cold lumps, rho_mean on, both terms, cut L = 30 pc")
w1=w2=w3=0.
for f in FOOT:
    a0=AK[f]
    for seed in ((12,13,14) if not MUT else (12,)):
        m,x,v,k=cloud(seed); g=np.random.default_rng(seed+100)
        for w,rm in ((1,800.),(2,3000.)):
            T=Fast(w,Gk,a0,mean=MEAN,rmax=rm,noshift=MUT,step=.08); a,F3,info=T.value(m,x,v,k,parts=True); F=F3.sum(0); rms=np.sqrt((F**2).sum(1).mean()); e=0.
            for i in g.choice(16,6,replace=False):
                for j in range(3):
                    q=[]
                    for h in (.02,.01): xp=x.copy(); xp[i,j]+=h; xm=x.copy(); xm[i,j]-=h; q.append((T.value(m,xp,v,k,False)[0]-T.value(m,xm,v,k,False)[0])/2/h)
                    e=max(e,abs((4*q[1]-q[0])/3-F[i,j])/rms)
            t=np.cross(x,F); s1=np.abs(F.sum(0)).max()/np.sqrt((F**2).sum(1)).sum(); s2=np.abs(t.sum(0)).max()/np.sqrt((t**2).sum(1)).sum(); N=F3[0]+F3[1]; s0=np.abs(N.sum(0)).max()/np.sqrt((N**2).sum(1)).sum(); w1=max(w1,e); w2=max(w2,s1); w3=max(w3,s2); r=[np.sqrt((z**2).sum(1).mean())/rms for z in F3]
            P(f"   {f}, cloud {seed}, T{w}: {len(info)} stretches of peaks, {int((info[:,3]==1).sum())} merge; slope by differences off by {e:.1e}; sum of forces {s1:.0e}, of torques {s2:.0e}; size of the parts ball / centre factor / moving peak {r[0]:.2f} / {r[1]:.2f} / {r[2]:.2f}; forces left over without the moving peak {100*s0:.0f} per cent")
o.ck("R2a",w1<1e-4,f"the variation is the slope of the energy, within {w1:.1e} of the rms force"); o.ck("R2b",max(w2,w3)<1e-6,f"forces cancel to {w2:.0e}, torques to {w3:.0e}")
if MUT: o.end()
m,x,v,k=cloud(12,3,3); a0=AK["canonical"]; bad=0
for w,rm in ((1,800.),(2,3000.)):
    A=Term(w,Gk,a0,mean=MEAN,rmax=rm); B=Fast(w,Gk,a0,mean=MEAN,rmax=rm); a=A.value(m,x,v,k); b=B.value(m,x,v,k); bad=max(bad,abs(a[0]/b[0]-1),np.abs(a[1]-b[1]).max()/np.abs(b[1]).max())
o.ck("two_programs",bad<1e-3,f"the numpy form and the compiled form agree on energy and forces to {bad:.0e}")
P("\n== R2c. In motion through mergers of peaks: 3 ordinary lumps let go from rest close together inside 3 cold lumps, so that they pass through each other; Newton + T1 + T2, leapfrog, 0.8 Gyr")
for f in FOOT:
    a0=AK[f]; m,x0,v,k=cloud(21,3,3,12,40); S=System(m,v,k,Gk,(Fast(1,Gk,a0,mean=MEAN,rmax=800.,step=.1),Fast(2,Gk,a0,mean=MEAN,rmax=3000.,step=.1))); dr=[]
    for n in (300,600,1200):
        h=.8/n; x=x0.copy(); u=np.zeros_like(x); U,F=S.UF(x); E0=U; Km=0; D=0; nm=0; last=None; dm=9e9; mx=0
        for i in range(n):
            u+=h/2*F/m[:,None]; x=x+h*u; U,F=S.UF(x); u+=h/2*F/m[:,None]; K=.5*(m[:,None]*u*u).sum(); Km=max(Km,K); D=max(D,abs(K+U-E0)); c=len(S.t[0].value(m,x,v,k,False)[2]); nm+=last is not None and c!=last; last=c; z=x[:3,None]-x[None,:3]; dm=min(dm,np.sqrt((z*z).sum(-1))[np.triu_indices(3,1)].min())
        p=np.abs((m[:,None]*u).sum(0)).max()/np.sqrt(((m[:,None]*u)**2).sum(1)).sum(); L=np.cross(x,m[:,None]*u); l=np.abs(L.sum(0)).max()/np.sqrt((L**2).sum(1)).sum(); dr.append(D/Km); P(f"   {f}, {n} steps: energy drift {D/Km:.1e} of the largest kinetic energy; momentum {p:.0e}, angular momentum {l:.0e}; closest pass {dm:.1f} kpc; the number of stretches of ordinary peaks changed {nm} times")
    o.ck("R2c_"+f,dr[-1]<1e-3 and dr[-1]<dr[0]/2 and nm>=3,f"energy holds: drift {dr[0]:.1e}, {dr[1]:.1e}, {dr[2]:.1e} with the step halved twice")
o.end()
