import numpy as np, sys
from scipy.spatial import cKDTree
from sim import load,wrap,L,PH,H
from fit import *
G=4.30091e-9 # Mpc km2/s2/Msun
GYR=1/977.792 # Mpc/(km/s) per Gyr
KP2=3.0856776e22
A0={'can':9.3603e-11,'alt':1.1312e-10}
def a0u(f): return A0[f]*KP2/1e6  # km2/s2/Mpc
def true_pairs(third=.4,lone=True):
    s,lm,pos,vel=load(); p=np.where((lm>=10.6)&(lm<=11.4))[0]
    t=cKDTree(pos[p],boxsize=L); near=np.full(len(s),-1); K=60
    dd,ii=t.query(pos[p],k=K,distance_upper_bound=4/PH)
    for q in range(len(p)):
        for d,i in zip(dd[q],ii[q]):
            if not np.isfinite(d): break
            g=p[i]
            if g!=p[q] and abs(lm[g]-lm[p[q]])<=.5: near[p[q]]=g;break
    i=p[near[p]>=0]; j=near[i]; k=(near[j]==i)&(i<j); i,j=i[k],j[k]; n0=len(i)
    if lone:
        ta=cKDTree(pos,boxsize=L); ok=np.ones(n0,bool); lo=np.minimum(lm[i],lm[j])-third
        for g in (i,j):
            nb=ta.query_ball_point(pos[g],1/PH)
            for q in range(n0):
                n=np.array(nb[q]); n=n[(n!=i[q])&(n!=j[q])]
                if np.any(lm[n]>lo[q]): ok[q]=False
        i,j=i[ok],j[ok]
    x=wrap(pos[i]-pos[j])*PH; v=vel[i]-vel[j]+H*x
    return dict(x=x,v=v,l1=lm[i],l2=lm[j],M1=s['m'][i]/.678,M2=s['m'][j]/.678,r1=s['r'][i]*PH/1e3,r2=s['r'][j]*PH/1e3,up=(s['upid'][i]>=0)|(s['upid'][j]>=0),i=i,j=j,n0=n0)
def Menc(d,M,rv,c=9.,trunc=True):
    y=c*d/rv
    if trunc: y=np.minimum(y,c)
    return M*(np.log1p(y)-y/(1+y))/(np.log1p(c)-c/(1+c))
def mheld(b,a0):
    R=.0527*(b/1e10)**(1/3);gn=G*b/R**2;g=gn/2+np.sqrt(gn**2/4+gn*a0);return g*R*R/G/b-1
def acc(x,P,S,mu,foot,mfix,sign=1.,trunc=True,cap=True,late=False,Mfac=1.):
    d=np.sqrt((x**2).sum(1)+1e-6)   # 1 kpc softening
    b1,b2=P['b1'],P['b2'];M1=Mfac*Menc(d,P['M1'],P['r1'],trunc=trunc);M2=Mfac*Menc(d,P['M2'],P['r2'],trunc=trunc)
    F=M1+M2
    if S:
        Q1=np.maximum(M1-b1,0);Q2=np.maximum(M2-b2,0);h=(1+mu*d)*np.exp(-mu*d)
        if mfix is None:
            a0=a0u(foot)
            m1=mheld(b1,a0);m2=mheld(b2,a0)
            if cap:
                m1=np.minimum(m1,d*np.sqrt(a0/(G*np.maximum(Q2,1e5))));m2=np.minimum(m2,d*np.sqrt(a0/(G*np.maximum(Q1,1e5))))
        else: m1=m2=mfix
        F=F-sign*h*(Q1*m2/(1+m2)+Q2*m1/(1+m1))
    return x*(-G*F/d**3+67.8**2*.693)[:,None]
def run(P,T=4.2,dt=.002,S=1,mu=0.,foot='can',mfix=None,back=False,**k):
    x,v=P['x'].copy(),P['v'].copy(); n=int(round(T/dt));h=dt*GYR*(-1 if back else 1)
    # kick-drift-kick; velocities km/s
    g=acc(x,P,S,mu,foot,mfix,**k); dmin=np.full(len(x),9e9)
    for _ in range(n):
        v+=.5*h*g;x+=h*v;g=acc(x,P,S,mu,foot,mfix,**k);v+=.5*h*g
        dmin=np.minimum(dmin,(x**2).sum(1))
    return x,v,np.sqrt(dmin)
def dirs(n,nd,seed=5):
    r=np.random.default_rng(seed).normal(size=(nd,n,3));return r/np.linalg.norm(r,axis=2)[...,None]
def widths(x,v,mt,w,D,vc=1000.):
    los=(D*v).sum(2);R=np.sqrt(np.maximum((x**2).sum(1)-(D*x).sum(2)**2,0))*1e3
    R,dv=R.ravel(),los.ravel();MT=np.tile(mt,len(D));W=np.tile(w,len(D));k=(R>=50)&(R<500)&(abs(dv)<vc)
    return rings(R[k],dv[k],MT[k],W[k],vc),np.histogram(R[k],ED,weights=W[k]/len(D))[0]
def setup(lone=True,smhalf=False,third=.4):
    P=true_pairs(lone=lone,third=third);P['b1']=1.3*10**P['l1'];P['b2']=1.3*10**P['l2'];P['mt']=np.log10(10**P['l1']+10**P['l2'])
    if smhalf: P['b1']/=2;P['b2']/=2
    P['w']=weights(P['mt'],np.load('dp_main.npz')['mt']);return P
