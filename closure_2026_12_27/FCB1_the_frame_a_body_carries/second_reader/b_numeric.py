import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import CubicSpline
# Units R=1,v=1. sigma(r)=rho/rhobar ; k^2 = 6 q sigma. psi=f(r)cos(theta)
# route A: linear shooting on (f,f',g,P) with P = g' + k^2(1-f') (total radial flux, continuous)
def shoot(q,sig,r0=1e-4,rtol=1e-10):
    k2=lambda r: 6*q*sig(r)
    def rhs(r,Y,inh):
        f,fp,g,P=Y; k=k2(r)
        gp=P-k*(inh-fp)
        # lap g = -div[k^2 grad(h cos)] , h=inh*r-f  ->  P'+2P/r = 2g/r^2 + 2 k^2 h/r^2
        return [fp,g-2*fp/r+2*f/r**2,gp,-2*P/r+2*g/r**2+2*k*(inh*r-f)/r**2]
    k0=k2(r0)
    # regular: f=a r + b r^3/10, g=b r ; P=g'+k^2(inh-f')
    ini=[([r0,1,0,-k0],0.),([r0**3/10,3*r0**2/10,r0,1-k0*3*r0**2/10],0.),([0,0,0,k0],1.)]
    S=[solve_ivp(rhs,(r0,1),y,args=(i,),method='DOP853',rtol=rtol,atol=1e-14).y[:,-1] for y,i in ini]
    # exterior f=C+B/r^2, f'=-2B, g=-2C, P=4C at r=1
    M=np.array([[S[0][j],S[1][j],-e1,-e2] for j,(e1,e2) in enumerate([(1,1),(0,-2),(-2,0),(4,0)])],float)
    a,b,C,B=np.linalg.solve(M,-S[2])
    return C/q       # F = C/q from the far field
# route B: finite elements (cubic Hermite, C1) minimising the energy -> upper bound on F
def fem(q,sig,n=400):
    # nodes on [0,1]; exterior energy for (C,B) matched to f(1),f'(1): f=C+B,f'=-2B -> C=f+f'/2 ; ext int = 4C^2 *int_1^inf r^2/r^4 = 4 C^2
    x=np.linspace(0,1,n+1)**1.0; N=2*(n+1); A=np.zeros((N,N)); rhs=np.zeros(N); c0=0
    gx,gw=np.polynomial.legendre.leggauss(6)
    for e in range(n):
        h=x[e+1]-x[e]; u=(gx+1)/2; r=x[e]+h*u; w=gw*h/2
        ph=np.array([1-3*u**2+2*u**3,h*(u-2*u**2+u**3),3*u**2-2*u**3,h*(u**3-u**2)])
        dp=np.array([(-6*u+6*u**2)/h,1-4*u+3*u**2,(6*u-6*u**2)/h,3*u**2-2*u])
        d2=np.array([(-6+12*u)/h**2,(-4+6*u)/h,(6-12*u)/h**2,(6*u-2)/h])
        L=d2+2*dp/r-2*ph/r**2; k=6*q*sig(r); ix=np.arange(2*e,2*e+4)
        # energy density/(cos^2 avg=1/3): g^2 ; matter: k^2[(1-f')^2 + 2(1-f/r)^2]
        A[np.ix_(ix,ix)]+= (L*w*r**2)@L.T + (dp*w*r**2*k)@dp.T + 2*(ph*w*k)@ph.T
        rhs[ix]+= (dp*w*r**2*k).sum(1)+2*(ph*w*k*r).sum(1); c0+= (3*w*r**2*k).sum()
    v=np.zeros(N); v[2*n]=1; v[2*n+1]=.5; A+=4*np.outer(v,v)
    keep=np.arange(1,N)                    # f(0)=0
    sol=np.linalg.solve(A[np.ix_(keep,keep)],rhs[keep])
    return (c0-rhs[keep]@sol)/c0
closed=lambda q:(lambda s:9/(6+s*s+s*s/(s/np.tanh(s)-1)))(np.sqrt(6*q))
one=lambda r: np.ones_like(np.asarray(r,float))
print('uniform ball:   q    closed      shooting     FEM')
for q in (.01,.1,1,10,21.2,100): print('%8.3g %.8f %.8f %.8f'%(q,closed(q),shoot(q,one),fem(q,one)))
# polytrope n=3
le=solve_ivp(lambda x,y:[y[1],-max(y[0],0)**3-2*y[1]/x],(1e-6,8),[1,0],events=lambda x,y:y[0],rtol=1e-12,atol=1e-14,dense_output=True)
x1=le.t_events[0][0]; dth=le.y_events[0][0][1]; cr=x1/(-3*dth)
print('LE n=3: xi1=%.6f rho_c/rhobar=%.4f'%(x1,cr))
g=np.linspace(1e-6/x1,1,20001); tab=CubicSpline(g,np.maximum(le.sol(g*x1)[0],0)**3*cr)
sig=lambda r: np.maximum(tab(np.clip(r,g[0],1)),0)
print('mass norm',quad(lambda r:3*r*r*sig(r),0,1,limit=200)[0])
m=lambda r: 3*np.array([quad(lambda s:s*s*sig(s),0,rr,limit=200)[0] for rr in np.atleast_1d(r)])
xg,wg=np.polynomial.legendre.leggauss(80); rr=(xg+1)/2; W=(wg/2*m(rr)*3*rr*sig(rr)).sum()
print('binding energy /(GM^2/R) =',W)
print('polytrope n=3:  q    shooting     FEM      1-2q     q*F   (1-F)/q')
for q in (1e-3,.01,.03,.1,.3,1,3,10,21.2,30,100,300,1000):
    F1=shoot(q,sig); F2=fem(q,sig,500); print('%8.3g %.6f %.6f %8.3f %.4f %.4f'%(q,F1,F2,1-2*q,q*F1,(1-F1)/q))
# weak limit, third route: Monte Carlo of the double integral with the tensor kernel (uniform ball)
rng=np.random.default_rng(1); N=4_000_000
def pts(N): 
    p=rng.normal(size=(N,3)); return p/np.linalg.norm(p,axis=1)[:,None]*rng.random(N)[:,None]**(1/3)
d=pts(N)-pts(N); R=np.linalg.norm(d,axis=1); kz=(1-(d[:,2]/R)**2)/R
print('MC uniform (1-F)/q = %.5f +- %.5f  (4/5)'%(kz.mean(),kz.std()/N**.5))
# check at q=1 of direct FD residual of the 4th order eq is implicit in both routes
