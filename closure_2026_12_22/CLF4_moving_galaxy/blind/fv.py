# independent check: INERTIAL frame, unknowns u, X; finite volumes on a log grid, sparse LU; surface layer enters through fluxes.
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from cheb import *
def fvsolve(g,T,n,Rs=RR,rin=1e-6,zout=14.):
  Re=g.Re;m2=g.mu**2;Rm=zout/g.mu if m2 else 1e4;s2=g.s2(T)
  L=np.log
  ni=int(round(n*L(Re/rin)/L(Rm/rin)));no=n-ni
  f=np.concatenate([np.geomspace(rin,Re,ni+1),np.geomspace(Re,Rm,no+1)[1:]]);c=np.sqrt(f[1:]*f[:-1]);dr=np.diff(f)
  def prof(r):
    i=r<Re;x=np.empty_like(r);q=np.zeros_like(r);x[i],q[i]=g.bg(r[i]);x[~i]=g.xout(r[~i]);return x,q
  xc,qc=prof(c);F=f[1:-1];xf,qf=prof(F)
  dl=L(c[1:]/c[:-1])
  Kf=np.zeros((n-1,2,2));W=qf/s2;cr=(1+xf)**-2
  Kf[:,0,0]=1-W;Kf[:,0,1]=W;Kf[:,1,0]=-W;Kf[:,1,1]=cr+W
  Tm=Kf*(F/dl)[:,None,None]
  k=ni-1;xe,qe=g.bg(np.array(Re));We=qe/s2;ce=(1+xe)**-2
  Ki=np.array([[1-We,We],[-We,ce+We]]);Ko=np.diag([1,ce])
  Tm[k]=np.linalg.inv(np.linalg.inv(Ki)*L(Re/c[k])+np.linalg.inv(Ko)*L(c[k+1]/Re))*Re
  k=np.arange(n-1);I=[];J=[];V=[]
  for a in (0,1):
    for d in (0,1):
      t=Tm[:,a,d]
      I+= [2*k+a,2*k+a,2*k+2+a,2*k+2+a];J+=[2*k+2+d,2*k+d,2*k+2+d,2*k+d];V+=[t,-t,-t,t]
  # cell terms: -(2 u +2 w psi) dr ; -(2ct X + m2 r^2 X + 2 w psi) dr
  k=np.arange(n);wc=qc/s2;ct=1/(1+xc)
  vr2=np.diff(f**3)/3
  I+=[2*k,2*k,2*k+1,2*k+1];J+=[2*k,2*k+1,2*k+1,2*k];V+=[-(2-2*wc)*dr,-2*wc*dr,-(2*ct+2*wc)*dr-m2*vr2,2*wc*dr]
  # stars: 4piG drho_b r^2 = -xi_s rho_b' r^2 , 4piG rho_b=K e^-r/r ; as = s2 xi ; column 2n
  rb=lambda r:g.K*np.exp(-r)/r
  src=-(np.diff(f**2*rb(f))-np.diff(-g.K*2*np.exp(-f)))/s2  # -int r^2 rho' dr = -[r^2rho]+int 2r rho
  I+=[2*k];J+=[0*k+2*n];V+=[-src]
  # background force on the displaced stars: -xi_s (1/3) < lap phi0 >
  from scipy.integrate import quad
  e=np.exp
  tid=(quad(lambda t:e(2*t-e(t))*(rb(e(t))+float(g.bg(np.array(e(t)))[1])),L(1e-6),L(Re),epsabs=1e-12,epsrel=1e-11,limit=400)[0]+quad(lambda r:r*e(-r)*rb(r),Re,60)[0])/3/s2
  # as = -(1/3) int r e^-r (u'+2u/r) = -(1/3)int e^-r (2u) dr - (1/3)[r e^-r u] + (1/3) int (1-r)e^-r u dr
  wt=np.diff(-np.exp(-f))*2/3-np.diff(f*np.exp(-f))/3
  I+=[0*k+2*n,np.array([2*n])];J+=[2*k,np.array([2*n])];V+=[wt,np.array([1.+tid])]
  b=np.zeros(2*n+1)
  # inner boundary zero flux. outer: u'+2u/r=-3 ; X: X=-i+Bk
  def outer(row,col,D,cf,al,val): # flux r^2 cf X' at Rm, with X' = al X + val; X(Rm)=Xc+ X' h
    h=Rm*L(Rm/c[-1]);den=1-al*h
    I.append(np.array([row]));J.append(np.array([col]));V.append(np.array([Rm**2*cf*al/den])); b[row]-=Rm**2*cf*val/den
  outer(2*n-2,2*n-2,0,1.,-2/Rm,-3.)
  xm=g.xout(np.array([Rm]))[0]
  if m2:
    m=g.mu;z=m*Rm;i=3*(z*np.cosh(z)-np.sinh(z))/z**2/m;ip=3*((z*z+2)*np.sinh(z)-2*z*np.cosh(z))/z**3
    kl=-m*(z*z+2*z+2)/(z*(z+1))
    outer(2*n-1,2*n-1,0,(1+xm)**-2,kl,-ip+kl*i)
  else:
    k0=g.Mt;i=Rm+k0/Rm;ip=1-k0/Rm**2;outer(2*n-1,2*n-1,0,(1+xm)**-2,-2/Rm,-ip-2*i/Rm)
  A=sp.csc_matrix((np.concatenate([np.ravel(v) for v in V]),(np.concatenate(I),np.concatenate(J))),shape=(2*n+1,2*n+1))
  # row scaling
  d=1/np.abs(A).max(1).toarray().ravel();y=sl.splu(sp.csc_matrix(sp.diags(d)@A)).solve(b*d)
  u=y[0:-1:2];a=y[-1]
  from scipy.interpolate import CubicSpline
  U=np.array([CubicSpline(L(c),u)(L(R)) for R in Rs]) if True else 0
  phi0p=np.array([g.bg(np.array(R))[0] if R<Re else (g.K*g.m(R)+g.Mt)/R**2 for R in Rs])
  return -(U+a/s2*phi0p+a*Rs)/Rs,a,-U/Rs-a   # comoving, a, literal inertial point
if __name__=='__main__':
  for nme,S in SETS.items():
    g=Gal(**S)
    for T in (.25,1.,2.):
      P,a,l=fvsolve(g,T,4000);P2,a2,l2=fvsolve(g,T,8000)
      R=(4*P2-P)/3
      print(nme,T,'FV8000 ',' '.join('%8.4f'%v for v in P2),' a %.5f'%a2)
      print('     Richardson',' '.join('%8.4f'%v for v in R),' a %.5f'%((4*a2-a)/3))
      print('     cheb      ',' '.join('%8.4f'%v for v in g.solve(g.s2(T))[0]),' a %.5f'%g.solve(g.s2(T))[1])
      print('     fixed-point literal',' '.join('%8.3f'%v for v in l2),flush=True)
