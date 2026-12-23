"""Attacks on CEP, on top of second.py (own code throughout)."""
import numpy as np, second as s
from scipy.integrate import quad, cumulative_trapezoid as ct
from scipy.optimize import brentq
co=s.Cos(); T=s.T; dl=np.log(T[1]/T[0]); sm=lambda t:s.MD(np.maximum(co.zt(t),-.9999)); R=s.convolve(sm,T); tL0=co.tL
def Vc(t,tL): l=s.tau(t,tL); return 4*np.pi/3*np.maximum(np.minimum(l,s.TAU0*tL**(1/3)-l),0)**3
print('1. DIAMOND'); 
f=lambda tL:quad(lambda u:Vc(np.array(np.exp(u)),tL)*np.exp(u),-12,4,limit=300)[0]
print(' largest volume %.2f tL; four-volume/tL^2 at tL=1,10: %.3f %.3f'%(Vc(np.linspace(.2,.26,601),1.).max(),f(1.),quad(lambda u:Vc(np.array(np.exp(u)),10.)*np.exp(u),-12,6,limit=300)[0]/100))
# with radiation: conformal time from the bang loses about 2 sqrt(a_eq)-like offset; do it exactly
Om=1-co.OL; Or=Om/3400
lr=np.linspace(-6,5,221); rho=10**lr
def radrun():
    W=[]
    a=np.logspace(-9,14,6000)
    for r in rho:
        H=co.H*np.sqrt(Or*a**-4+Om*a**-3+co.OL*r); t=ct(1/H,np.log(a),initial=0)+.5/H[0]; e=ct(1/(a*H),np.log(a),initial=0)+1/(a[0]*H[0]); tot=e[-1]
        rr=np.interp(np.log(T),np.log(t),np.minimum(e,tot-e)); W.append(np.sum(rr**3*R*T*dl))
    return np.array(W)
def med(W,pr=1.):
    P=W*rho**pr; k=s.A0/(co.unit*rho**.5); return s.wq(k,P,s.Q),P[k>=.456].sum()/P.sum()
W0=np.array([np.sum(Vc(T,tL0*r**-.5)*R*T*dl) for r in rho])
for n,W in (('no radiation',W0),('radiation in',radrun())): q,p=med(W); print(' %-14s'%n,np.round(q,3),'ours or more %.3f'%p)
up=np.array([np.sum(4*np.pi/3*s.tau(T,tL0*r**-.5)**3*R*T*dl) for r in rho]); q,p=med(up); print(' upper cone only (causal patch)',np.round(q,3),'ours or more %.3f'%p)
i0=np.argmin(abs(lr)); print('   dS at 1e-4,.01,1,100 of ours',[round(float(W0[np.argmin(abs(lr-x))]/W0[i0]),4) for x in(-4,-2,0,2)])
print('2. PRIOR: per ln kappa and per unit kappa peaks'); P=W0*rho; k=s.A0/(co.unit*rho**.5); print('  %.3f  %.3f'%(k[np.argmax(P)],k[np.argmax(P/k)]))
for n,cut in (('star formation stops today',13.8),('stops at 30 Gyr',30.)):
    R2=s.convolve(lambda t:sm(t)*(t<cut),T); q,p=med(np.array([np.sum(Vc(T,tL0*r**-.5)*R2*T*dl) for r in rho])); print('  ',n,np.round(q,3),'%.3f'%p)
print('3. ALT')
W=np.array([rho[i]*Vc(T,tL0*rho[i]**-.5)*R*T*dl for i in range(len(rho))])
own=W[i0]/W[i0].sum(); print('  our own region: share of entropy made after 13.8 Gyr %.3f; median time %.2f Gyr; kappa_alt at that time %.3f'%(own[T>13.8].sum(),s.wq(T,own,[.5])[0],.456*np.tanh(1.5*s.wq(T,own,[.5])[0]/tL0)))
for d in (0,3,5,8):
    ka=k[:,None]*np.tanh(np.minimum(1.5*(T[None,:]+d)/(tL0*rho[:,None]**-.5),50)); q=s.wq(ka.ravel(),W.ravel(),s.Q); print('  read %d Gyr after the entropy is made: '%d,np.round(q,3),'ours or more %.3f'%(W[ka>=.377].sum()/W.sum()))
print('4. CLOSED FORM'); x=np.linspace(.05,1,20001); v=x*Vc(x,1.); xs=x[np.argmax(v)]
print('  sharp star time: best x=%.4f (edge .2310), kappa coefficient %.2f; x range where weight > 0.9 of top: %.3f-%.3f'%(xs,np.sqrt(8*np.pi/3)/xs,x[v>.9*v.max()].min(),x[v>.9*v.max()].max()))
print('  at t_p 4.07, c/a0 111.3: %.3f ; c/a0 over t_p = %.1f ; stars-time median needed for full peak %.2f Gyr'%(np.sqrt(8*np.pi/3)/xs*4.07/111.3,111.3/4.07,k[np.argmax(P)]*111.3/12.53))
u=np.logspace(-3,2.5,900); wt=u*Vc(u,1.)  # P per ln x for a sharp time
q=s.wq(np.sqrt(8*np.pi/3)/u*4.07/111.3,wt,s.Q); print('  sharp time 4.07 Gyr, full spread of kappa',np.round(q,3))
print('5/7. a0 FREE')
acc=lambda r:-(.5/r**2+np.sqrt(.25/r**4+1/r**2))
from scipy.integrate import solve_ivp
ev=lambda t,y:y[0]-9e-4; ev.terminal=True; ev.direction=-1
so=solve_ivp(lambda t,y:[y[1],acc(y[0])],[0,10],[1e-3,np.sqrt(2/1e-3)],events=ev,rtol=1e-9,atol=1e-12); C=so.t[-1]; print('  collapse constant C %.3f'%C)
def burst(tc): a=np.logspace(-6,4,3000); return np.sum(a*s.kernel(a)*Vc(tc+a,tL0))*np.log(a[1]/a[0])
def expo(tc): R3=s.convolve(lambda t:np.exp(-t/tc)/tc,T); return np.sum(Vc(T,tL0)*R3*T*dl)
def delayed(tc): R3=s.convolve(lambda t:t*np.exp(-t/tc)/tc**2,T); return np.sum(Vc(T,tL0)*R3*T*dl)
fr=np.logspace(-4,.7,48)
G,c=s.G,s.c; Ms=1.989e30
for n,fn in (('one burst at t_c',burst),('exponential, scale t_c',expo),('t exp(-t/t_c)',delayed)):
    w=np.array([fn(z*tL0) for z in fr]); j=np.argmax(w); tc=fr[j]*tL0*s.GYR
    M=1e11*Ms; a0=(C*(G*M)**.25/tc)**(4/3)
    print('  %-24s best t_c %.3f tL (%.2f Gyr); left as t_c->0: %.2f of the top; collapse clock 1e11: a0 %.2e kappa %.4f'%(n,fr[j],fr[j]*tL0,w[0]/w[j],a0,a0/co.unit))
    # gas-use clock: t_c = N (V/a0), V^4 = G M a0
    need=tc*s.A0/((G*M*s.A0)**.25); print('     disc clock t_c = N V/a0, V of 1e11: N needed for a0 as measured %.0f; N=1 gives kappa %.4f, N=2pi %.4f, N=2pi*50 (2%% per turn) %.3f'%(need,*[((n_*(G*M)**.25/tc)**(4/3))/co.unit for n_ in (1,2*np.pi,100*np.pi)]))
