"""ball law at the Sun and in star clusters: q, f as in var.py"""
from ball import *
a0s=list(AK.values()); Rd=2.6; M=44.3e6*2*math.pi*Rd**2*math.exp(8.2/Rd); e=np.exp(np.linspace(math.log(.01*Rd),math.log(12*Rd),400)); a=np.sqrt(e[1:]*e[:-1]); m=np.diff(M*(1-(1+e/Rd)*np.exp(-e/Rd))); b=np.exp(np.linspace(math.log(.05),math.log(6),200)); rb=np.sqrt(b[1:]*b[:-1]); mb=1e10*np.diff((b/(b+.6))**2*(6.6/6)**2)
def W(a0,q,f,test=None,cold=0.):
    """total extra energy with a speck of mass 1 at (R,z) added to first order: returns psi(R,z)"""
    r=np.exp(np.arange(math.log(.3),math.log(300),.004)); dr=r*.004; s=r*r/f; Mc=np.interp(r,a,np.cumsum(m)-m/2,left=0,right=m.sum())+np.interp(r,rb,np.cumsum(mb)-mb/2,left=0,right=mb.sum()); c=G*L6.coldin(cold,r,0.)/r**2 if cold else 0*r; E,p=V(G*Mc/r**2,c,r,a0)
    v=s+.3**2; ed=np.exp(-a[None,:]**2/(2*s[:,None]))*np.sqrt(s/v)[:,None]; eb=np.exp(-rb[None,:]**2/(2*s[:,None])); S0=(m*ed).sum(1)+(mb*eb).sum(1); H=((m*ed*a**2).sum(1)/2+(mb*eb*rb**2).sum(1)/3)/S0; K=((m*ed).sum(1)*(s*s/v**2*0+s*(1-s/v))+(mb*eb*rb**2).sum(1)/3)/S0; X=1-H/s; Z=1-K/s; D=np.maximum(X*X*Z,1e-12)**q
    def psi(R,z): x=math.hypot(R,z); ee=np.exp(-x*x/(2*s))/S0; dl=q*(2/np.maximum(X,1e-4)*(-(R*R/2-H)/s)+1/np.maximum(Z,1e-4)*(-(z*z-K)/s))*ee; w=np.clip((np.log(r)-math.log(x))/.004+.5,0,1); return -((D*p*w+E*D*dl)*dr).sum()
    return psi
for q,f in ((0,5),(1,5),(.5,5),(.5,3),(.25,5)):
    o=[]
    for a0 in a0s:
        for cold in (0.,L6.m200(M+1e10)): P=W(a0,q,f,cold=cold); o.append((P(8.2,1.12)-P(8.2,1.08))/.04/(2*math.pi*G)/1e6)
    print("det^%.2f s=r^2/%g: extra K_z/2piG at 1.1 kpc (about 14 wanted): canonical %.1f (beside a halo %.1f), alt %.1f (%.1f)"%(q,f,*o),flush=True)
