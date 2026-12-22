# same star-frame equations, propagated panel by panel in ln r with Chebyshev collocation (spectral accuracy, vectorised)
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
from numpy.polynomial import chebyshev as Ch
import shoot
from shoot import G,Ms,kpc,Gyr,SETS,RR,xofh
def cheb(N):
  x=-np.cos(np.pi*np.arange(N)/(N-1)); V=Ch.chebvander(x,N-1)
  dV=np.stack([Ch.chebval(x,Ch.chebder(np.eye(N)[k])) for k in range(N)],1); return x,dV@np.linalg.inv(V)
def prop(edges,N,Afun,Y0):
  """integrate y'=A(t)y (t=ln r) through given panel edges; returns y at edges [E,n,cols]"""
  x,D=cheb(N); e=np.log(edges);h=np.diff(e)/2;mid=(e[1:]+e[:-1])/2
  t=mid[:,None]+h[:,None]*x; A=Afun(np.exp(t))*h[:,None,None,None]   # [P,N,n,n]
  P,_,n,_=A.shape
  M=np.zeros((P,N*n,N*n),dtype=A.dtype)
  M+=np.kron(D,np.eye(n))
  for i in range(N): M[:,i*n:(i+1)*n,i*n:(i+1)*n]-=A[:,i]
  M[:,:n]=0; M[:,:n,:n]=np.eye(n)
  rhs=np.zeros((P,N*n,n),dtype=A.dtype); rhs[:,:n]=np.eye(n)
  T=np.linalg.solve(M,rhs)[:,-n:]
  Y=[np.asarray(Y0,dtype=A.dtype)]
  for k in range(P): Y.append(T[k]@Y[-1])
  return np.array(Y)
class Gal(shoot.Gal):
  def __init__(s,M,K,a0,mu,Rd=None,edge=1.,N=14,ppe=3,r0=1e-6):
    s.N=N;s.ppe=ppe
    if mu:
      s._mu(M,K,a0,mu,Rd,edge,r0)
    else: super().__init__(M,K,a0,mu,Rd,edge,r0=r0)
  def _mu(s,M,K,a0,mu,Rd,edge,r0):
    s.a0=a0;s.r0=r0;s.Rdk=Rd if Rd else np.sqrt(G*M*Ms/(a0*K))/kpc
    s.K=K=G*M*Ms/(a0*(s.Rdk*kpc)**2);s.Re=Re=edge*52.7*(M/1e10)**(1/3)/s.Rdk;s.mu=m=mu*s.Rdk/1000;m2=m*m
    s.m=lambda r:-np.expm1(-r)-r*np.exp(-r);s.zf=25.;s.rf=25/m
    mm=s.m
    def inn(t,y):
      r=np.exp(t);return [xofh((K*mm(r)-m2*y[1])/r**2)*r,y[0]*r**3]
    def out(t,y):
      r=np.exp(t);j=y[1]/r**2;return [j/(1-j)*r,m2*y[0]*r**3]
    def ends(v,tol,d=False):
      a=solve_ivp(inn,np.log([r0,Re]),[v[0],v[0]*r0**3/3],method='DOP853',rtol=tol,atol=1e-14,dense_output=d)
      X=-v[1]*np.exp(-25)/s.rf
      b=solve_ivp(out,np.log([s.rf,Re]),[X,-X*s.rf*26],method='DOP853',rtol=tol,atol=1e-30,dense_output=d);return a,b
    def res(v,tol=1e-12):
      a,b=ends(v,tol);Xi,S=a.y[:,-1];j=b.y[1,-1]/Re**2
      return [Xi-b.y[0,-1],xofh((K*mm(Re)-m2*S)/Re**2)-j/(1-j)]
    v=fsolve(res,[-2*np.sqrt(K),3*K],xtol=1e-12);s.res=res(v);s.Q=v[1];s.Xc=v[0]
    a,b=ends(v,1e-13,True)
    s.insol=lambda r:a.sol(np.log(np.ravel(r))).reshape((2,)+np.shape(r));s.osol=lambda r:b.sol(np.log(np.ravel(r))).reshape((2,)+np.shape(r))
    S=a.y[1,-1];s.Mt=Re**2*xofh((K*mm(Re)-m2*S)/Re**2)-K*mm(Re)
  def edges(s,a,b,extra=()):
    e=np.geomspace(a,b,int(np.ceil(s.ppe*np.log(b/a)))+1); return np.unique(np.concatenate([e,[x for x in extra if a<x<b]]))
  def outer(s):
    m2=s.mu**2
    def A(r):
      x=s.xout(r);cr=(1+x)**-2;ct=1/(1+x);M=np.zeros(r.shape+(2,2));M[...,0,1]=1/(r*cr);M[...,1,0]=r*(2*ct+m2*r*r);return M
    if m2:
      e=np.unique(np.concatenate([s.edges(s.Re,s.rf),np.arange(1,25)/s.mu])); e=e[(e>=s.Re)]
    else: e=s.edges(s.Re,s.rf)
    y=prop(e,s.N,A,np.diag([1.,s.Re**2]))[-1,0]
    if m2: z=25.; i=3*(z*np.cosh(z)-np.sinh(z))/z**2/s.mu
    else: i=s.rf+s.Mt/s.rf
    return y/i
  def solve(s,s2=None,mode='grow',Rs=RR,full=False,p=1.,g=1.):
    m2=s.mu**2;r0=s.r0;Re=s.Re;AX,AF=s.outer();I0=(1+Re)*np.exp(-Re);x0=s.bg(np.array(r0))[0]
    n=(-1+np.sqrt(1+8*(1+x0)/(2+x0)))/2
    ed=s.edges(r0,Re,Rs)
    st=lambda r:r*np.exp(-r)/3
    tot=s.K+s.Mt; rhsm=tot*g-s.Q*p
    if mode=='grow':
      def A(r):
        x,q=s.bg(r);cr=(1+x)**-2;ct=1/(1+x);w=q/s2;ocr=x*(2+x)*cr;D=cr+w*ocr
        M=np.zeros(r.shape+(6,6),dtype=np.result_type(w));r2=r*r
        # scaled state U, psi, r^2F, r^2H, I, J ; d/dlnr
        a=cr/D/r;b=w/D/r;c=ocr/D/r;d=-1/D/r
        M[...,0,2]=a;M[...,0,3]=b;M[...,1,2]=c;M[...,1,3]=d
        M[...,2,0]=2*r;M[...,2,1]=2*w*r;M[...,3,0]=(2*x*ct-m2*r2)*r;M[...,3,1]=-(2*ct+m2*r2)*r
        M[...,4,2]=st(r)*a;M[...,4,3]=st(r)*b;M[...,4,0]=2*st(r)
        M[...,5,2]=q*c*r2/3;M[...,5,3]=q*d*r2/3;M[...,5,1]=q*2*r2/3
        return M
      x,q=s.bg(np.array(r0));cr=(1+x)**-2;ocr=1-cr;w=q/s2
      Y0=[[U,ps,r0**2*(Up+w*pp),r0**2*(ocr*Up-cr*pp),0,0] for (U,Up,ps,pp) in ((r0,n,0,0),(0,0,r0,2**.5))]
      Y=prop(ed,s.N,A,np.array(Y0).T);U,ps,F,H,I,J=Y[-1];F=F/Re**2;H=H/Re**2;al=(F+2*U/Re)/3
      M=np.zeros((3,3),dtype=Y.dtype);M[0,:2]=AX*(U+ps)+AF*(F-H);M[1,:2]=al;M[1,2]=-1;M[2,:2]=I+al*I0
      c=np.linalg.solve(M,np.array([-p,-g,0]));a=c[2];y=Y@c[:2];s.det=np.linalg.det(M);s.fields=(ed,y)
      mom=tot*a+y[-1,5]-rhsm;Fe=y[-1,2]/Re**2;Ue=y[-1,0];Ui=y[:,0]
    else:
      def A(r):
        x,q=s.bg(r);ct=1/(1+x);ocr=x*(2+x)*ct**2;M=np.zeros(r.shape+(3,3));M[...,0,1]=1/(r*ocr);M[...,1,0]=(2*x*ct-m2*r*r)*r
        M[...,2,0]=2*st(r);M[...,2,1]=st(r)/ocr/r;return M
      Y=prop(ed,s.N,A,np.array([[r0],[r0**2*n*(1-(1+x0)**-2)],[0]]));U,V,I=Y[-1,:,0]
      xe=s.bg(np.array(Re))[0];cr=(1+xe)**-2;Up=V/Re**2/(1-cr);al=(Up+2*U/Re)/3
      M=np.array([[AX*U+AF*cr*Up,AF,0],[al,1/3,-1.],[I+al*I0,I0/3,0]])
      if mode=='static':M[2]=[0,0,1.]
      c=np.linalg.solve(M,np.array([-p,-g,0]));a=c[2];Ui=Y[:,0,0]*c[0];Ue=Ui[-1];Fe=c[0]*Up+c[1]
      if mode=='static':a=-(c[0]*I+(Fe+2*Ue/Re)/3*I0);mom=s.K*a-rhsm
      else:mom=tot*a+0-rhsm
      s.fields=(ed,Ui);s.sig=c[1]
    al=(Fe+2*Ue/Re)/3;C=(Ue-al*Re)*Re**2
    P=[(-(Ui[np.argmin(abs(ed-R))] if R<Re else al*R+C/R**2)/R-(a if mode=='static' else 0)) for R in Rs]
    return np.array(P),a,mom
def table(**kw):
  for n,S in SETS.items():
    g=Gal(**S,**kw)
    print(n,'Rd %.4f K %.6f Re/Rd %.4f  Mt/Mb %.6f Q/Mt %.6f xe %.4f'%(g.Rdk,g.K,g.Re,g.Mt/g.K,g.Q/g.Mt,g.bg(np.array(g.Re))[0]),flush=True)
    for T in (.05,.25,.5,1,2,5,20):
      P,a,m=g.solve(g.s2(T));print(' T%6.2f'%T,' '.join('%8.4f'%v for v in P),' a/g %.5f  mom %.1e'%(a,m),flush=True)
    for md in ('inf','static'):
      P,a,m=g.solve(mode=md);print(' %-7s'%md,' '.join('%8.4f'%v for v in P),' a/g %.5f  mom %.1e'%(a,m),flush=True)
if __name__=='__main__':
  table(); print('--- coarser: N=9, 2 panels/e-fold, r0=1e-4'); table(N=9,ppe=2,r0=1e-4)
