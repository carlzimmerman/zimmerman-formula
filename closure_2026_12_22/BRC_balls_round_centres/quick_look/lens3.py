"""Coordinator's own check of the lens rows with what the quick look left out: H2 solved for a lone body, the centre factor D of the extended halo, the push that comes from D, and T2 in the halo's answer. Round bodies. No code of BRC4 used."""
import os,sys; Q=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(Q,"lens2.py")).read(); __file__=os.path.join(Q,"lens2.py"); exec(compile(src[:src.index("def tab(foot")],"head","exec"),globals())
SW=dict(push=True,D=True,ans=True); RB=6.7*6.41; EXC=False   # EXC, for reach2.py's edge only: M and rho_s less the mean, because there M is all the matter in the ball. A lens's counted halo is an excess already
# --- lone body: units a0 = G = m = 1, n = 1/r^2 ; target t(n) = [law(sig n) - n]_+ ; H(n) + q d/dx Int dr W (x^2/s) e^{-x^2/2s} = t, W = r^2 Int_0^n H ; only H >= 0 is used in V
ly=np.arange(math.log(1e-10),math.log(1e4),.04); nn=np.exp(ly); rr=nn**-.5
def solveH(sig):
    t=np.maximum(law_(sig*nn,1.)-nn,0); H=t.copy(); s=rr*rr/3; dr=rr*.02; x=rr[:,None]; u=x*x/s[None,:]; K=.5*dr*np.exp(-u/2)*(2*x/s[None,:])*(1-u/2)
    for k in range(300):
        P_=np.maximum(H,0); I=np.concatenate([[0],np.cumsum((P_[1:]*nn[1:]+P_[:-1]*nn[:-1])/2*.04)])+2/3*P_[0]*nn[0]; new=t-(K*(I/nn)).sum(1); d=np.abs(new-H).max(); H=.6*H+.4*new
        if d<1e-9: break
    P_=np.maximum(H,0); I=np.concatenate([[0],np.cumsum((P_[1:]*nn[1:]+P_[:-1]*nn[:-1])/2*.04)])+2/3*P_[0]*nn[0]; return P_,I
MEM={}
R=np.exp(np.arange(math.log(.3),math.log(6e4),.03))
def T2(Mb,sh,foot,sig,x,z=.3):
    """extra pull of T2 at radii x: point Mb plus halo shells sh"""
    if sig not in MEM: MEM[sig]=solveH(sig)
    H,I=MEM[sig]; a0=A0[foot]; a,m=sh; M=np.maximum(Mb+np.interp(np.log(R),np.log(a),np.cumsum(m)-m/2,left=0)-(4/3*math.pi*R**3*RB*(1+z)**3 if EXC else 0),1e-9*Mb); n=GK*M/R**2/a0; h=np.interp(np.log(n),ly,H)*a0; V=np.interp(np.log(n),ly,I)*a0*a0*R**2/GK
    s=R*R/3; e=np.exp(-a[None,:]**2/(2*s[:,None])); S0=Mb+(m*e).sum(1); A2=(m*e*a*a).sum(1)/S0; X=np.maximum(1-A2/(3*s),1e-6); b=(M if EXC else S0)*(2*math.pi*s)**-1.5; mean=RB*(1+z)**3*FOG; f=b/(b+mean); D=X**1.5*f**1.5 if SW["D"] else f**1.5
    out=np.interp(np.log(x),np.log(R),D*h)
    if SW["push"]:
        g=np.array(x)[:,None]; ee=np.exp(-g*g/(2*s)); w=V*D/S0*R*.03; c0=1.5*((A2/(3*s))/X+(1-f)); c1=1.5/(3*s*X)      # psi = -Int V dD/dm, dlnD/dm = ee/S0 [c0 - c1 x^2]
        out=out+(w*ee*(c0*g/s+c1*(2*g-g**3/s))).sum(1)
    return out
def tab3(foot,sig):
    o=[]
    for lg in LGG:
        Mb=10**lg; sh=shells(m200(Mb),.3); ci=lambda s_,x: np.interp(np.log(x),np.log(s_[0]),np.cumsum(s_[1])-s_[1]/2,left=0); rg=np.geomspace(.01,1,14)*sh[0][-1]; c=GK*ci(sh,rg)/rg**2; y=GK*Mb/rg**2+c+(T2(Mb,sh,foot,sig,rg) if SW["ans"] else 0); s2=answered(sh,rg,answer(y,c)); o.append((GK*(Mb+ci(s2,RL))/RL**2+T2(Mb,s2,foot,sig,RL))*RL**2/GK/Mb)
    return np.array(o)
FOG=1.
if __name__=="__main__":
    x=np.array([30.,100,300,1000.]); FOG=0.; one=(np.array([1e-3,2e-3]),np.array([1.,1.]))
    for foot in FEET: n=GK*1e12/x**2; t=np.maximum(law_(.05*n,A0[foot])-n,0); print("control %s, lone 1e12, no fog: T2 pull over the wanted"%foot,(T2(1e12,one,foot,.05,x)/np.where(t>0,t,np.nan)).round(4))
    FOG=1.
    for lab,k in (("all in: D of the halo, push, answer",{}),("no push",dict(push=False)),("no halo in D",dict(D=False)),("T2 not in the answer",dict(ans=False)),("none of the three",dict(push=False,D=False,ans=False))):
        SW.update(push=True,D=True,ans=True); SW.update(k)
        for foot in FEET: t=tab3(foot,.05); v=li(t); print("[%-9s] T2 alone, sigma 0.05, %-36s KRR %6.1f | Li %5.1f (level %.2f)"%(foot,lab,krr(t,foot),*v),flush=True)
