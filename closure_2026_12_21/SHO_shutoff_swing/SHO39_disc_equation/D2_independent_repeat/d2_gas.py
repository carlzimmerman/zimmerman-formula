"""Thick gas layer by Hankel transforms: V^2(R)=2 pi G R int k J1(kR) dk int R' S(R') F(k h(R')) J0(kR') dR'.
F=1 thin; F=erfcx(k h/sqrt2) for a Gaussian layer of rms height h(R')."""
from d2_core import *
from scipy.special import j0,j1,erfcx,erf,i0e,i1e
from scipy.optimize import nnls
G4=4.30091e-6
gaussF=lambda x: erfcx(x/np.sqrt(2)); sheetF=lambda x: np.exp(-x)
class Grid:
    def __init__(s,Rmax,dmin,Ro,ext=1.6):
        Rt=ext*Rmax; dr=max(min(dmin/5,Rt/300),Rt/1500); s.r=np.arange(.5*dr,Rt,dr); s.dr=dr
        km=1.2/dr; dk=np.pi/(8*Rt); s.k=np.arange(.5*dk,km,dk); s.dk=dk; s.Ro=np.asarray(Ro)
        s.J0=j0(np.outer(s.k,s.r))*s.r*dr
        s.J1=2*np.pi*G4*s.Ro[:,None]*j1(np.outer(s.Ro,s.k))*s.k*dk
        # damp the cut in k smoothly (thin discs converge slowly)
        s.w=np.exp(-(s.k/km*1.6)**8)
    def v2(s,S,F=None,h=None):
        K=s.J0 if F is None else s.J0*F(s.k[:,None]*h[None,:])
        return s.J1@(s.w*(K@S)) if S.ndim==1 else s.J1@(s.w[:,None]*(K@S))
def invert(g,smooth=.03):
    R=g["R"]; n=len(R); m=min(n,22); nd=np.interp(np.linspace(0,n-1,m),np.arange(n),R)
    keep=[nd[0]]
    for x in nd[1:]:
        if x-keep[-1]>R[-1]/60: keep.append(x)
    nd=np.array([0]+keep+[R[-1]*1.12,R[-1]*1.27,R[-1]*1.45])
    gr=Grid(R[-1],np.diff(nd).min(),R)
    B=np.array([np.interp(gr.r,np.append(nd,R[-1]*1.6),np.append(np.eye(len(nd))[j],0)) for j in range(len(nd))]).T
    M=gr.v2(B); y=g["vg"]; sc=np.abs(y).max()*.02+.05*abs(y)
    # smoothness of the second difference, weight set by the mean surface density
    S0=abs(y).max()/R[-1]/(2*np.pi*G4); D=np.zeros((len(nd)-2,len(nd)))
    for j in range(len(nd)-2):
        a,b=nd[j+1]-nd[j],nd[j+2]-nd[j+1]; D[j,j:j+3]=[2*b/(a+b),-2,2*a/(a+b)]
    c,_=nnls(np.vstack([M/sc[:,None]*S0,D*smooth*30]),np.append(y/sc,np.zeros(len(D))),maxiter=5000)
    S=B@c*S0; return gr,S,M@c*S0
def layer(g,gr,S,sig=10.,a0=1.,ml=.5,mode="nu"):
    """rms height h(R) of a Gaussian isothermal layer in stars + gas + extra field"""
    R=g["R"]; r=gr.r
    ps=np.maximum(np.interp(r,R,g["sb"]),1e-4)*ml*1e6; out=r>R[-1]; ps[out]=ps[out]*np.exp(-(r[out]-R[-1])/g["Rd"])
    zd=.196*g["Rd"]**.633                        # exponential scale height of the stars
    v2=ml*g["vd"]+.7*g["vb"]+g["vg"]; ex=lambda q: np.interp(r,R,q)*np.where(out,R[-1]/r,1)
    v2=ex(np.maximum(v2,1e-2)); gn=np.maximum(v2/r,1e-3*U*.1); n=nu(gn/(a0*U))
    Kin=v2/r**2                                  # rounder part of the pull per unit height
    if mode=="nu": fs,fg,K=n,n,n*Kin             # the extra field follows the Newtonian vector
    elif mode=="round": fs,fg,K=1.,1.,n*Kin      # Newton for the discs + round extra field
    else: fs,fg,K=1.,1.,Kin                      # no extra field
    x,w=np.polynomial.hermite_e.hermegauss(24); w=w/w.sum(); x,w=x[12:],2*w[12:]
    lo=np.full(len(r),1e-4); hi=np.full(len(r),3*gr.r[-1])
    for _ in range(50):
        h=np.sqrt(lo*hi); z=h[:,None]*x
        P=2*np.pi*G4*(fg*S*h/np.sqrt(np.pi)+fs*ps*((z*(1-np.exp(-z/zd)))@w))+K*h*h
        up=P>sig**2; hi=np.where(up,h,hi); lo=np.where(up,lo,h)
    return np.minimum(h,.5*r+.5)                 # the layer cannot be thicker than the thin-layer picture allows
def gas_terms(g,sig=10.,a0=1.,mode="nu",smooth=.03):
    gr,S,back=invert(g,smooth); h=layer(g,gr,S,sig,a0,mode=mode)
    d=gr.v2(S,gaussF,h)-gr.v2(S)
    # slope of ln S on the grid, smoothed over 0.15 in ln R
    R=g["R"]; Sf=np.maximum(S,S.max()*3e-3); lr=np.log(gr.r); ls=np.log(Sf); sl=[]
    for x in R:
        w=np.exp(-.5*((lr-np.log(x))/.15)**2)*np.gradient(lr); w/=w.sum(); m=(w*lr).sum(); sl.append((w*(lr-m)*ls).sum()/(w*(lr-m)**2).sum())
    sl=np.clip(sl,-8,3)
    return dict(d=d,s2=sig**2*np.array(sl),back=back,h=np.interp(R,gr.r,h),S=np.interp(R,gr.r,S)/1e6)
def test():
    R=np.linspace(.2,12,60); gr=Grid(12,.2,R); a=3.; M=1e9; C=1/(2*np.pi)
    # exponential disc on a long grid, thin: Freeman
    from scipy.special import iv,kv
    gr=Grid(24,.2,R); S=M*C/a**2*np.exp(-gr.r/a); y=R/2/a
    ex=2*G4*M/a*y*y*(iv(0,y)*kv(0,y)-iv(1,y)*kv(1,y)); v=gr.v2(S)
    print("thin exponential: max error %.4f of peak"%(abs(v-ex).max()/ex.max()))
    # Gaussian disc split into two sheets at +-b: field from direct ring sums; Kuzmin cut at large radius has closed form a->a+b
    gr=Grid(200,1.5,R); b=.4; S=M*C*a/(gr.r**2+a*a)**1.5
    f=lambda q: G4*M*R**2/(R**2+q*q)**1.5
    d=gr.v2(S,sheetF,np.full(len(gr.r),b))-gr.v2(S); e=f(a+b)-f(a)
    print("thickened Kuzmin disc, change: max error %.4f of the largest change; change/thin %.3f"%(abs(d-e).max()/abs(e).max(),abs(e/f(a)).max()))
    # flaring Gaussian layer against direct ring sums (elliptic integrals)
    from scipy.special import ellipk,ellipe
    gr=Grid(24,.2,R); S=M*C/a**2*np.exp(-gr.r/a); h=.1+.05*gr.r
    x,w=np.polynomial.hermite_e.hermegauss(60); w/=w.sum()
    rr=np.arange(.005,48*.8,.01); Sr=M*C/a**2*np.exp(-rr/a); hr=.1+.05*rr; tot=np.zeros(len(R))
    for xi,wi in zip(x[30:],2*w[30:]):
        z=hr*xi
        for i,Ri in enumerate(R):
            p=(Ri+rr)**2+z*z; q=(Ri-rr)**2+z*z; m=4*Ri*rr/p
            gR=G4*Sr*2*np.pi*rr*.01/(np.pi*Ri*np.sqrt(p))*(ellipk(m)+(Ri*Ri-rr*rr-z*z)/q*ellipe(m)); tot[i]+=wi*gR.sum()*Ri
    d=gr.v2(S,gaussF,h)
    print("flaring exponential layer against ring sums: max diff %.4f of peak; change itself %.4f"%(abs(d-tot)[5:].max()/ex.max(),abs(d-ex).max()/ex.max()))
    # recover a known surface density from its own pull
    g=dict(R=R[::3],vg=np.interp(R[::3],R,ex)); gr2,S2,bk=invert(g); t=M*C/a**2*np.exp(-gr2.r/a); m=(gr2.r<10)&(gr2.r>.8)
    print("inversion of the exponential disc, 0.8-10 kpc: rms error %.3f"%np.std(S2[m]/t[m]-1))
if __name__=="__main__": test()
