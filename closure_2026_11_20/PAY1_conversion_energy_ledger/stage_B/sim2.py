import numpy as np, time, mpmath as mp
from scipy.integrate import solve_ivp
Xs=5.0; N=100; dm=Xs/N
lab=(np.arange(N)+0.5)*dm; req=np.sqrt(lab**2+lab); sM=np.sqrt(lab)
def U(r,M,q): return -(1+M)/r + np.sqrt(M)*0.5*(np.log(r+np.sqrt(M))-q)
# turning point (inner) via mpmath
mp.mp.dps=50
def Ump(r,M): return -(1+M)/r+mp.sqrt(M)*mp.atanh(mp.sqrt(M)/r)
tp=[]
for M,r0 in zip(lab,req):
    M=mp.mpf(M); E0=Ump(1.2*mp.mpf(r0),M); s=mp.sqrt(M)
    f=lambda lq: Ump(s+mp.e**lq,M)-E0
    tp.append(float(mp.findroot(f,(mp.log(1e-40),mp.log(0.2*r0)),solver='anderson')))
tp=np.array(tp); print('ln(r_min - sqrtM) for shells 1,2,5,10,50,100:',tp[[0,1,4,9,49,99]])
print('(r_min-sqrtM)/sqrtM shell1:',np.exp(tp[0])/sM[0])
def rhs(t,y,M,s):
    q,v=y; e=np.exp(q); r=s+e
    return [v/e, -(1+M)/r**2 + M/(e*(r+s))]
def periods():
    pass
h=1e-6
def acc(r,M): g=M/r**2; return -1/r**2-g+g/(1-g)
k=-(acc(req+h,lab)-acc(req-h,lab))/(2*h); P=2*np.pi/np.sqrt(k)
T=5*P.max(); print('T',T,'Pmax',P.max(),'Pmin(lin)',P.min())
ts=np.linspace(0,T,2001)
R=np.empty((N,len(ts)));V=np.empty_like(R);Q=np.empty_like(R)
t0=time.time()
for i in range(N):
    M=lab[i]; s=sM[i]
    y0=[np.log(1.2*req[i]-s),0.0]
    sol=solve_ivp(rhs,(0,T),y0,args=(M,s),method='DOP853',rtol=1e-12,atol=1e-12,t_eval=ts)
    assert sol.status==0,(i,sol.message)
    Q[i]=sol.y[0]; R[i]=s+np.exp(sol.y[0]); V[i]=sol.y[1]
print('integration s',time.time()-t0)
E=np.sum(dm*(0.5*V**2+U(R,lab[:,None],Q)),axis=0)
En=np.sum(dm*(0.5*V**2-(1+lab[:,None])/R),axis=0)
print('E0',E[0],'max rel drift',np.max(np.abs(E-E[0]))/abs(E[0]))
print('Newtonian-self-energy E0',En[0],'max rel drift',np.max(np.abs(En-En[0]))/abs(En[0]))
per=np.abs(np.sum(dm*(0.5*V**2+U(R,lab[:,None],Q))*0,axis=0))
# crossings
cross=np.where(np.any(np.diff(R,axis=0)<0,axis=0))[0]
print('first sample with order violation t=',ts[cross[0]] if len(cross) else None,'fraction',len(cross)/len(ts))
print('min Q reached vs tp (shell1)',Q[0].min(),tp[0])
