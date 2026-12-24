import numpy as np
from lib import *
def thirds(p,I,T1,T2,s0,p0,bk,j,rng,f):
    N=len(I); has=rng.random(N)<f; M1=T1.copy(); M2=T2.copy(); M3=np.zeros(N); ex=np.zeros((N,2)); er=np.zeros(N)
    todo=np.where(has)[0]
    for it in range(40):
        if len(todo)==0: break
        q=todo; n=len(q); one=rng.random(n)<.5
        MGo=np.where(one,p['MG1'][I[q]],p['MG2'][I[q]]); Go=np.where(one,p['G1'][I[q]],p['G2'][I[q]]); pe=np.where(one,p['pe1'][I[q]],p['pe2'][I[q]])
        qq=.1+.9*rng.random(n)
        # host magnitude such that host + third = listed magnitude
        mh=MGo.copy()
        for _ in range(12):
            m=mass_a(mh); l=10**(-.4*(mag_of(np.maximum(qq*m,.08))-mh)); mh=.5*mh+.5*(MGo+2.5*np.log10(1+l))
        m=mass_a(mh); host=np.where(one,T1[q],T2[q])*m/mass_a(MGo); l=10**(-.4*(mag_of(np.maximum(qq*m,.08))-mh)); third=np.maximum(qq*host,.08); Q=third/host
        P=10**(5.+2.3*rng.normal(size=n)); ok=P>1
        ain=((host+third)*(P/365.25)**2)**(1/3)
        e=np.where(P<12,0,.9*rng.random(n))
        other=np.where(one,T2[q],T1[q])
        ao=s0[q]/bk['rho'][j[q]]; eo=bk['e'][j[q]]
        lim=ao*(1-eo)/2.8*((1+other/(host+third))*(1+eo)/np.sqrt(np.maximum(1-eo,1e-6)))**-.4
        ok&=ain<lim
        # photocentre track over 66 months
        T=5.5; tt=np.linspace(-T/2,T/2,48)+(rng.random(48)-.5)*T/48; ph=rng.random(n)*2*np.pi
        mm=np.mod(ph[:,None]+2*np.pi*tt[None]/(P/365.25)[:,None],2*np.pi); E=np.where(e[:,None]>.6,np.pi,mm+e[:,None]*np.sin(mm)); e_=e[:,None]
        for _ in range(12): E=E-np.clip((E-e_*np.sin(E)-mm)/(1-e_*np.cos(E)),-1,1)
        X,Y=np.cos(E)-e_,np.sqrt(1-e_**2)*np.sin(E)
        a,b=axes(n,rng)
        tc=tt-tt.mean(); sl=lambda Z:(Z*tc).sum(1)/(tc**2).sum()
        sx,sy=sl(X),sl(Y); RX=X-X.mean(1)[:,None]-sx[:,None]*tc; RY=Y-Y.mean(1)[:,None]-sy[:,None]*tc
        fac=ain*(Q/(1+Q)-l/(1+l)) # AU
        v=(sx[:,None]*a+sy[:,None]*b)*K # km/s per AU
        rms=0
        for c in (0,1): rms=rms+((RX*a[:,c:c+1]+RY*b[:,c:c+1])**2).mean(1)
        rms=np.sqrt(rms/2)*np.abs(fac)*p0[q]  # mas, one axis
        sig1=pe*T*np.sqrt(600/12.) # per-CCD noise implied by the listed error
        ok&=np.sqrt(1+(rms/sig1)**2)<1.4
        x,yy=X[:,24],Y[:,24]; sep=np.hypot(x*a[:,0]+yy*b[:,0],x*a[:,1]+yy*b[:,1])*ain*p0[q]*1e-3; dG=-2.5*np.log10(l)
        ok&=~((sep>1.)&(Go+dG<20.5))&~((sep>.2)&(sep<=1.)&(dG<2.5))
        w=q[ok]; sg=np.where(one,1.,-1.)[ok]
        ex[w]=v[ok][:,:2]*(fac[ok]*sg)[:,None]; er[w]=(v[:,2]*ain*Q/(1+Q))[ok]*sg
        o=one[ok]; M1[w[o]]=host[ok][o]; M2[w[~o]]=host[ok][~o]; M3[w]=third[ok]
        todo=q[~ok]
    return M1+M2+M3,ex,er
