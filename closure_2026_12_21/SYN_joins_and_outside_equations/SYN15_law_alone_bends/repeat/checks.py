from fem import *; import time
from scipy.integrate import solve_bvp
from scipy.special import j0
from scipy.integrate import trapezoid
# (3) sphere
Rs=np.array([.25,.5,1,2,3,5,8,15])
for q in [.3,3,30]:
    m=Mesh(edges_sinh(.5,1000.,90),edges_sinh(.5,1000.,90)); r=np.hypot(m.R,m.z); rho=np.exp(-r)/(4*PI*r)
    u,it=solve_bg(m,q,rho,phi_sph(q,np.hypot(m.RR,m.ZZ),Mdisc)); l=Lin(m,q,rho,u)
    # 1-D: t=ln r, y=(F, W=r^2 mu(1+L)F'),  F=r at outer
    def bg(x): N=q*Mdisc(x)/x**2; g=(N+np.sqrt(N*N+4*N))/2; return g/(1+g),1/(1+g)
    def f(t,y): x=np.exp(t); mu,L=bg(x); return np.array([y[1]/(x*mu*(1+L)),2*mu*y[0]*x])
    ta,tb=np.log(1e-4),np.log(1000.); t=np.linspace(ta,tb,2000)
    s=solve_bvp(f,lambda a,b:np.array([a[1]-1e-4*np.prod([bg(1e-4)[0],1+bg(1e-4)[1]])*a[0],b[0]-1000.]),t,np.array([np.exp(t),np.exp(t)**2]),tol=1e-9,max_nodes=200000)
    def P(x): mu,L=bg(x); y=s.sol(np.log(x)); return y[1]/(x*x*mu*(1+L))/3+2*y[0]/x/3
    x=np.exp(np.linspace(ta,np.log(60),40001)); w=x*np.exp(-x); mean=trapezoid(w*P(x),x)/trapezoid(w,x)
    # shell average from the 2-D solution: finite-element gradient sampled on a shell
    def shell(R0):
        xg,wg=np.polynomial.legendre.leggauss(60); c=(xg+1)/2; tot=0
        for ci,wi in zip(c,wg/2):
            RR,zz=R0*np.sqrt(1-ci*ci),R0*ci; k=min(np.searchsorted(m.ze,zz)-1,m.nz-1); i=np.searchsorted(m.Re,RR)-1
            Sa=shp(2*(RR-m.Re[i])/(m.Re[i+1]-m.Re[i])-1)[0]; dS=shp(2*(zz-m.ze[k])/m.hz[k]-1)[1]*2/m.hz[k]
            tot-=wi*Sa@l.push.reshape(m.NR,m.NZ)[2*i:2*i+3,2*k:2*k+3]@dS
        return tot
    a=np.array([shell(R) for R in Rs]); b=P(Rs)/mean
    print('sphere q',q,'bvp ok',s.success,'ampl FEM %.5f ODE %.5f'%(1/l.raw,1/mean),'\n  r   ',Rs,'\n  FEM ',np.round(a,5),'\n  ODE ',np.round(b,5),'max rel %.1e'%np.abs(a/b-1).max(),flush=True)
# extra: Newtonian response against Hankel transform, Z=R^2
for h in [.1,.3]:
    l=disc_case(1,h,newton=True); l.bend(14.,24)
    k=3; t=np.r_[[0]*k,np.linspace(0,14,25),[14]*k]; g=np.linspace(0,14-1e-9,2000)
    c=np.linalg.lstsq(BSpline.design_matrix(g,t,k).toarray(),g**2,rcond=None)[0]; fem=2*c@l.S@c
    R=(np.arange(20000)+.5)*50/20000; dR=R[1]-R[0]; Zf=np.minimum(R,14)**2
    kk=np.linspace(1e-4,40,4000); Hk=lambda F:np.array([(R*F*np.exp(-R)*j0(x*R)).sum()*dR for x in kk])/(2*PI)
    A,B,C=Hk(1+0*R),Hk(Zf),Hk(Zf**2)
    zz=np.linspace(-12*h,12*h,1201); dz=zz[1]-zz[0]; ff=sech2(zz/h)/(2*h); D=np.abs(zz[:,None]-zz)
    I=np.array([ff@np.exp(-x*D)@ff*dz*dz for x in kk[::20]]); I=np.interp(kk,kk[::20],I)
    an=2*PI*2*PI*trapezoid(kk*kk*I*(B*B-A*C)*1.,kk)*(2*PI)**0
    # sigma-hat with 2 pi convention: energy = (1/2pi) int k dk (2pi s1)(2pi s2)kernel = 2pi int k dk s1 s2 kernel
    print('Newton response h',h,'Z^T S Z  FEM %.6f  Hankel %.6f'%(fem,an),flush=True)
