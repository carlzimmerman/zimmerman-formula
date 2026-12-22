"""Blind repeat, part A: known answers and attempts to break 'nothing escapes the bend'. Units a0=R_d=1, G M=q."""
from blind_partA import *
import scipy.sparse.linalg as sla
from scipy.special import j0
h=.1; PI=np.pi
def newton_form(c,Rb,nk,q):
    """quadratic form c.S.c / c.M.c in Newtonian gravity, straight from Bessel integrals (no mesh field)"""
    k=np.concatenate([np.linspace(0,60,6001),np.geomspace(60,4000,3001)[1:]]); wk=np.gradient(k); wk[0]/=2; wk[-1]/=2
    # H(k) = int dp/2pi |zeta(p)|^2 2 k p^2/(k^2+p^2), zeta the Fourier transform of sech^2(z/h)/(2h)
    p=(np.arange(4000)+.5)*(30/h)/4000; dp=p[1]-p[0]; zt=(PI*p*h/2)/np.sinh(PI*p*h/2); H=np.array([(zt**2*2*kk*p*p/(kk*kk+p*p)).sum()*dp/PI for kk in k])
    R,wR=np.polynomial.legendre.leggauss(400); R=(R+1)*12.5; wR=wR*12.5; dm=wR*R*np.exp(-R); Z=c@basis(R,Rb,nk)
    J=j0(np.outer(k,R)); Zh=J@(dm*Z); Sg=J@dm; Z2h=J@(dm*Z*Z)
    return q*((Z2h*Sg-Zh**2)*H*wk).sum()/(dm*Z*Z).sum()
print("== N1: Newtonian stiffness against Bessel integrals (q=1)")
l=fem.disc_case(1.,h,90,80,newton=True); Rb,nk=8,16; S,M,P,one=system(l,Rb,nk); g=np.linspace(0,Rb,400)
for name,fn in (("R",lambda r:r),("R^2",lambda r:r*r),("exp(-R)",lambda r:np.exp(-r)),("cos 2R",lambda r:np.cos(2*r)*np.exp(-r/3))):
    c=np.linalg.lstsq(basis(g,Rb,nk).T,fn(g),rcond=None)[0]; print("   Z=%-8s fem %.5f  integrals %.5f"%(name,c@S@c/(c@M@c),newton_form(c,Rb,nk,1.)),flush=True)
print("   Newtonian push must be flat (1):",np.array(fem.pushprof(l,[.01,1,3,8])))
class Full:
    """nonlinear solve on the full z range; disc may be bent by Zfun(R); outside pull ge at the edge"""
    def __init__(s,q,nR=64,nz=52,L=1000.):
        zp=fem.edges_sinh(1.2*h,L,nz); s.m=fem.Mesh(fem.edges_sinh(3.,L,nR),np.r_[-zp[:0:-1],zp]); s.q=q
        s.own=fem.phi_sph(q,np.hypot(s.m.RR,s.m.ZZ),fem.Mdisc)
    def run(s,Zfun=None,ge=0.,far=False,u0=None):
        m=s.m; m.outer=(m.RR==m.Rn[-1])|(np.abs(m.ZZ)==np.abs(m.zn).max())
        dz=0 if Zfun is None else Zfun(m.R); rho=fem.disc_rho(h)(m.R,m.z-dz)
        b=(0 if far else s.own)-ge*m.ZZ; u=(s.own-ge*m.ZZ) if u0 is None else u0.copy(); u[m.outer]=(b*np.ones(m.N))[m.outer]
        u,it=fem.solve_bg(m,s.q,rho,u); s.u=u; s.rho=rho; s.dz=dz; return u
    def loads(s,Rb,nk):
        """upward force on each spline ring, and its mass, half-mass normalisation as in fem"""
        m=s.m; F=basis(m.R,Rb,nk).reshape(-1,m.R.size); W=(m.w*s.rho).ravel()
        return F@(W*(-m.grad(s.u)[1]).ravel())/2, F@W/2
    def acc(s,Rs,Zfun=None):
        return np.array([-s.m.colz(s.u,R,lambda z:fem.sech2((z-(0 if Zfun is None else Zfun(np.array([R]))[0]))/h)) for R in Rs])
for q in (0.3,7.5):
    l=fem.disc_case(q,h,90,80); Rb,nk=8,16; S,M,P,one=system(l,Rb,nk); a=analyse(S,M,P,one,Rb,nk); F=Full(q)
    print("== N2: finite bends, nonlinear field, q",q)
    for name,cc in (("settled shape",a['V']@(a['c']/a['w'])),("mode 3",a['V'][:,2]),("mode 8",a['V'][:,7])):
        zz=lambda R:np.tensordot(cc,basis(R,Rb,nk),(0,0)); amp=.01/np.abs(zz(np.linspace(0,5,99))).max()
        up=F.run(lambda R:amp*zz(R)) is None or F.loads(Rb,nk)[0]; dn=F.run(lambda R:-amp*zz(R)) is None or F.loads(Rb,nk)[0]
        fnl=(up-dn)/2/amp; flin=-S@cc; print("   %-14s cos(angle) %.6f  size nonlinear/linear %.5f"%(name,fnl@flin/np.linalg.norm(fnl)/np.linalg.norm(flin),np.linalg.norm(fnl)/np.linalg.norm(flin)),flush=True)
    print("== N3: flat disc in a uniform outside pull of any size: (A(R)-A(0))/mean A at R=1,2,3,5; linear theory",np.array(fem.pushprof(l,[1,2,3,5]))-fem.pushprof(l,[.01])[0])
    for ge in (1e-3,.01,.03,.1,.3,1.,3.,10.):
        F.run(None,ge,far=True); A=F.acc([.01,1,2,3,5]); ff,mm=F.loads(Rb,nk); mean=(F.m.w*F.rho*(-F.m.grad(F.u)[1])).sum()
        print("   ge %-6g mean A/ge %.4f  "%(ge,mean/ge),(A[1:]-A[0])/mean,flush=True)
print("== N4: sign of Z(R)-Z(0) over its settled value, exp(t/T), all R in 0.25..8, T 1 Myr to 10 Gyr")
for q in (0.3,1.4,7.5):
    l=fem.disc_case(q,h,90,80); Rb,nk=10,30; S,M,P,one=system(l,Rb,nk); a=analyse(S,M,P,one,Rb,nk)
    R=np.arange(.25,8.01,.25); d=(basis(R,Rb,nk)-basis(np.zeros(1),Rb,nk)).T@a['V']; lo=[]
    for T in np.geomspace(1e-3,10,40): lo.append(((d*a['c']/(a['w']+1/((T*GYR)**2*a['s0']))).sum(1)/(d*a['c']/a['w']).sum(1)).min())
    print("   q",q,"smallest ratio over R, first and last T:",lo[0],lo[-1],"min",min(lo),"| T->0 limit needs p(R)<p(0):",np.diff(fem.pushprof(l,[.01,1,2,3,5,8])))
    # oscillating pull cos(Om t), light damping (Q about 10) to smooth the edge-dependent poles
    per=np.array([5.,3,2,1.5,1.2,1,.8,.6,.5,.4,.3,.2,.1]); out=[]
    for p in per:
        O=2*PI/(p*GYR)/np.sqrt(a['s0']); out.append(((a['d3']*a['c']/(a['w']-O*O+.1j*O*O)).sum()/a['Z3']).real)
    print("   oscillating pull, period Gyr",per,"\n      in-phase Z(3)-Z(0) over settled",np.array(out))
    # step on at t=0 from rest, and a flyby pulse
    t=np.linspace(0,3,1201)*GYR*np.sqrt(a['s0']); st=((a['d3']*a['c']/a['w'])*(1-np.cos(np.outer(t,np.sqrt(np.abs(a['w'])))))).sum(1)/a['Z3']
    print("   pull switched on at once: height over settled, min %.2f max %.2f, mean over 1-3 Gyr %.2f"%(st.min(),st.max(),st[400:].mean()))
    for sig in (.05,.1,.2,.5):
        s=sig*GYR*np.sqrt(a['s0']); ws=np.sqrt(np.abs(a['w'])); tt=np.linspace(-5*s,60*max(1,s/3),4000); dt=tt[1]-tt[0]; pulse=np.exp(-tt**2/2/s**2)
        y=np.zeros(len(tt)); C=np.cumsum(np.cos(np.outer(tt,ws))*pulse[:,None],0)*dt; Sn=np.cumsum(np.sin(np.outer(tt,ws))*pulse[:,None],0)*dt
        y=((np.sin(np.outer(tt,ws))*C-np.cos(np.outer(tt,ws))*Sn)*a['d3']*a['c']/ws).sum(1)/a['Z3']
        print("   one passage, Gaussian sigma %.2f Gyr: peak %.2f, most negative %.2f, pull-weighted mean %.2f"%(sig,y.max(),y.min(),(y*pulse).sum()/(pulse**2).sum()),flush=True)
