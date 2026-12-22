from m2 import *
from r0 import tq
from sens import lam
print('A. radial speed today with v_t=0 (quadrature), and with v_t=57')
for s in 'AB':
    M,K=pair(s)
    for nm,mu,z in CASES:
        lb=lb_on(z); out=[]
        for vt in (0.,57.):
            g=np.concatenate([-np.geomspace(400,.05,150),np.geomspace(.05,400,150)])
            f=lambda x:min(tper(770.,x,G*M,K,mu/1e3,770*vt,lb),1e4)-T0
            T=[f(x) for x in g]; r=[]
            for i in range(299):
                if T[i]*T[i+1]<0:
                    x=brentq(f,g[i],g[i+1],xtol=1e-9)
                    if abs(f(x))<1e-3: r.append(round(x,1))
            out.append(r)
        print(s,nm,out)
print('B. R0 with other m')
for s in 'AB':
    for nm,mu,z in [CASES[1],CASES[2],CASES[4],CASES[5]]:
        o=[]
        for m in (0.,12.,24.,40.,1e9):
            M,Kq=light(s,m); f=lambda R:tq(R,G*M,Kq,mu/1e3,lb_on(z))-T0
            g=np.linspace(200,1600,141); T=[]
            for R in g:
                try:T.append(f(R))
                except Exception:T.append(np.nan)
            r=[round(brentq(f,g[i],g[i+1]),0) for i in range(140) if T[i]*T[i+1]<0]
            o.append((m,r))
        print(s,nm,o)
print('C. softened (extended) bodies, ODE, lambda; eps = 0,100,200 kpc')
def lamsoft(M,K,mu,lb,eps,L):
    def ac(d,GM,on):
        k=(1-(K if on else 0)); return -GM*k*d/(d*d+eps*eps)**1.5+LAM*d+L*L/d**3
    def T(x):
        y=[770.,-109.3]; 
        for a,b,on in ((0,min(lb,1.3*T0),True),(min(lb,1.3*T0),1.3*T0,False)):
            if b<=a: continue
            f=lambda t,y:[-y[1],-ac(y[0],G*M*x,on)]
            ev=lambda t,y:y[1]
            ev.direction=-1; ev.terminal=True
            s=solve_ivp(f,(a,b),y,method='LSODA',rtol=1e-9,atol=1e-8,events=ev)
            if s.t_events[0].size: return s.t_events[0][0]
            y=list(s.y[:,-1])
        return 1.4*T0
    g=np.geomspace(.5,30,50); a=T(g[0])-T0
    for i in range(1,50):
        b=T(g[i])-T0
        if a>0>=b: return brentq(lambda x:T(x)-T0,g[i-1],g[i],xtol=1e-5)
        a=b
for s in 'AB':
    M,K=pair(s)
    for nm,mu,z in CASES[:3]:
        print(s,nm,[round(lamsoft(M,K,0,lb_on(z),e,770*82.4),3) for e in (0.,100.,200.)])
print('D. free common charge: fraction f of all clock charge outside the galaxies, smooth ball of radius d about the pair; relative pull / locked pull, mu=0')
for s in 'AB':
    Q=sum(SETS[s]); b=b1+b2; m=Q/b
    for f in (0,.1,.3,.5,.9,1.):
        mp=(1-f)*m; print(s,f,round(((1+2*mp)/(1+mp)+f*m/(1+mp))/((1+2*m)/(1+m)),2),end='; ')
    print()
print('E. held charge per star mass = R/sqrt(G Q/a0), a0=1.2e-10 assumed')
A0=1.2e-10*1e-3*KPC
for s in 'AB':
    Q1,Q2=SETS[s]; Q=Q1+Q2
    print(s,'g1 holds m<=%.1f (needs %.1f), g2 m<=%.1f (needs %.1f) at 770'%(770/np.sqrt(G*Q2/A0),Q1/b1,770/np.sqrt(G*Q1/A0),Q2/b2),'light galaxy at 1000 kpc m<=%.1f; m=40 needs R>=%.0f kpc'%(1000/np.sqrt(G*Q/A0),40*np.sqrt(G*Q/A0)))
# self-consistent held charge for B
Q1,Q2=SETS['B']
for d in (770.,900.):
    q1,q2=Q1,Q2
    for _ in range(500):
        n1=min(Q1,b1*d/np.sqrt(G*q2/A0)); n2=min(Q2,b2*d/np.sqrt(G*q1/A0)); q1=.5*(q1+n1); q2=.5*(q2+n2)
    k=q1*q2/((b1+q1)*(b2+q2)); print('B self-consistent held at',d,'%.3g %.3g'%(q1,q2),'K',round(k,4),'locked pull 1-K times M: %.4g vs %.4g'%((1-k)*(b1+b2+q1+q2),(1-pair('B')[1])*pair('B')[0]))
