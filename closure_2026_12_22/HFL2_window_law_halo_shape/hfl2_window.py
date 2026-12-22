"""HFL2: halo of a flattened galaxy under the window law (closure_2026_12_22/BLW_window_law): the galaxy law acts on the mass inside balls of every size.
Units G M = 1, a0 = 1 (lengths in r_M = sqrt(G M/a0), surface densities in a0/G). Phi(x) = -Int dR Int_{|z-x|<R} d3z w(z,R), w = mu H(mu/R^2)/(pi R^5), mu = share of the mass in the ball (centre z, radius R).
Because Phi is a sum over balls of any smooth w, its Laplacian is the same sum with w replaced by its Laplacian; everything is done in Legendre parts: shell masses -> ball masses (l to 8) -> w at 16 angles -> l = 0, 2, 4 of the extra density."""
import os,sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np; np.seterr(all="ignore"); HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"../HFL1_halo_flattening"))
_m=os.environ.pop("HFL1_MUTATE",None)
import hfl1_law as H1
MUT=os.environ.get("HFL2_MUTATE","")
def Hm1(u):
    """H - 1 of the window law: 0 for a strong pull, (3/4)/sqrt(u) for a weak one"""
    u=np.maximum(u,1e-300); r=np.sqrt(u); s=np.sqrt(u+16); o=-.5+s/(2*r)-4/(r*s)-16/(r*s**3); big=u>1e4; v=16/u; return np.where(big,(.5*(v/2-v**2/8+v**3/16)-(v/4)*(1-v/2+3*v**2/8)-v**2/16*(1-1.5*v)),o)*((2/3) if MUT=="weak" else 1.)
def leg(c,n):
    P=[np.ones_like(c),c]
    for l in range(1,n): P.append(((2*l+1)*c*P[l]-l*P[l-1])/(l+1))
    return P
def Bt(c,Ls):
    """Int_c^1 P_l, for c clipped to [-1, 1]"""
    c=np.clip(c,-1,1); P=leg(c,max(Ls)+1); return [1-c if l==0 else (P[l-1]-P[l+1])/(2*l+1) for l in Ls]
LM_,LH=(0,2,4,6,8),(0,2,4); CT,WT=np.polynomial.legendre.leggauss(16); CT=.5*(CT+1); WT=.5*WT; PT=np.array(leg(CT,8))[list(LM_)]
def shells(body,nr=240,nt=64):
    """mass of each shell in Legendre parts: a_l = (2 l + 1) * sum over the upper half of the shell of m P_l; total mass 1"""
    g=H1.S23.Grid(1e-3*body.re,300*max(p[1] for p in body.parts),nr,nt); m=g.mass(body.rho); m=m/(2*m.sum()); c=np.cos(g.tf); a,b=c[1:],c[:-1]
    if body.outer: m0=m.sum(1,keepdims=True)*g.dc/g.dc.sum(); w=np.clip(np.log(g.rc/(.5*body.outer[0]*body.re))/np.log(4),0,1)[:,None]; m=m0+(m-m0)*(1+(body.outer[1]-1)*w)
    I=lambda x,l: x if l==0 else (leg(x,l+1)[l+1]-leg(x,l+1)[l-1])/(2*l+1); return g.rc,np.array([(2*l+1)*(m*((I(b,l)-I(a,l))/(b-a))).sum(1) for l in LM_]),g,m
GY,GWY=np.polynomial.legendre.leggauss(64); GE,GWE=np.polynomial.legendre.leggauss(10)
class Balls:
    """share of the mass (Legendre parts in the direction of the centre) inside a ball with centre at distance z = R + s and radius R; s is passed separately to keep accuracy"""
    def __init__(s,y,a): s.t=np.log(y); h=s.t[1]-s.t[0]; r=a/h; s.l0=np.log(np.maximum(r[0],1e-300)); s.q=r/np.maximum(r[0],1e-300); s.sl=(s.l0[-1]-s.l0[-6])/(5*h); s.c=np.concatenate([[0],np.cumsum((r[0][1:]+r[0][:-1])*h)])+2*r[0][0]/3; s.end=np.exp(s.t[min(int(np.searchsorted(s.c,s.c[-1]*(1-1e-8))),len(s.t)-1)])          # beyond this radius there is no mass left to speak of
    def dens(s,t): o=np.interp(t,s.t,s.l0); o=np.where(t>s.t[-1],s.l0[-1]+s.sl*(t-s.t[-1]),np.where(t<s.t[0],s.l0[0]+3*(t-s.t[0]),o)); return np.exp(o)
    def mu(s,sg,R):
        z=R+sg; lo=np.maximum(abs(sg),1e-7*z); hi=np.minimum(z+R,s.end); hi=np.maximum(hi,lo*(1+1e-9)); a,b=np.log(lo),np.log(hi); t=.5*(b+a)[...,None]+.5*(b-a)[...,None]*GY; y=np.exp(t); d=s.dens(t)*GWY*.5*(b-a)[...,None]; B=Bt((y*y+(sg*(2*R+sg))[...,None])/(2*y*z[...,None]),LM_); o=np.array([(d*(np.interp(t,s.t,s.q[i]) if i else 1.)*B[i]).sum(-1) for i in range(5)]); o[0]+=np.where(sg<0,np.interp(np.log(np.maximum(-sg,1e-300)),s.t,s.c)*np.where(-sg<np.exp(s.t[0]),(np.maximum(-sg,1e-300)/np.exp(s.t[0]))**3,1),0); return o
def solve(body,members=(None,),newton=False,f=1,x=None):
    """extra density (l = 0, 2, 4) at radii x for each member (None: no switch; a number Rc: the extra part is on only in balls denser than the whole mass spread over a ball of radius Rc). newton=True: H = 1, returns the galaxy itself.
    Balls larger than x/4: with s = z - R (height of the ball's near edge above the galaxy's centre), after two integrations by parts in z (no large terms cancel),
    rho_l(x) = 1/2 Int ds { Int dR w_l K_l - (R/2x)(x-R) w_l at R = (x-s)/2 } + 1/2 { Int_x^inf dR (R/x)(R-x) w_l(z=R-x) - Int dR (R/x)(R+x) w_l(z=R+x) },  R > max(x/4, (x-s)/2), -x < s < x,
    K_l = (z/x) P_l(c) + (z c')^2 P_l'(c) + l(l+1) Int_c^1 P_l,  c = (x^2 + z^2 - R^2)/(2 x z),  z^2 c' = (z^2 - x^2 + R^2)/(2x).
    Balls smaller than x/4 (they see only smooth outskirts): rho_l(x) = -1/2 Int dR Int dz (z^2 lap w)_l Int_c^1 P_l."""
    y,a,g,m=shells(body,int(300*f)); re=body.re; MB=Balls(y,a); h=.05/f; lR=np.arange(np.log(.004*re),np.log(400*(2500. if x is None else max(x))),h); Rg=np.exp(lR); x=np.geomspace(.1*re,2500.,110) if x is None else x; jx=np.unique(np.round((np.log(x/4)-lR[0])/h).astype(int)); jx=jx[jx>2]; x=4*Rg[jx]
    s0=.01*re; T=np.arcsinh(1.02*x[-1]/s0); sp=s0*np.sinh(np.linspace(0,T,int(130*f)+1)); sg=np.concatenate([-sp[:0:-1],sp]); nm=len(members); W=np.zeros((nm,3,len(Rg),len(sg))); tz=np.arange(np.log(.05*re),np.log(1.4*x[-1]),h); zg=np.exp(tz); V=np.zeros((nm,3,len(Rg),len(zg)))
    def wl(mu,R):
        mu=np.clip(np.einsum("lz,lt->zt",mu,PT),0,1); r=[]
        for Rc in members:
            e=mu/np.pi if newton else mu*Hm1(mu/R**2)/np.pi
            if Rc is not None: e=e*np.clip(.5+np.log(np.maximum(mu,1e-300)*(Rc/R)**3)/.2,0,1)                       # the switch, spread over 10 per cent either side in mass
            r.append([(2*l+1)*(e*(WT*PT[i])[None]).sum(1) for i,l in enumerate(LH)])
        return np.array(r)                                                                                             # R^5 w
    for j,R in enumerate(Rg):
        k=sg>-R*(1-1e-9); W[:,:,j,k]=wl(MB.mu(sg[k],R),R); k=zg>2.6*R
        if k.any(): V[:,:,j,k]=wl(MB.mu(zg[k]-R,R),R)
    D=np.zeros_like(V); 
    for i,l in enumerate(LH): D[:,i,:,1:-1]=(V[:,i,:,2:]-2*V[:,i,:,1:-1]+V[:,i,:,:-2])/h**2+(V[:,i,:,2:]-V[:,i,:,:-2])/(2*h)-l*(l+1)*V[:,i,:,1:-1]
    o=np.zeros((nm,3,len(x)))
    def at(n,i,lr,ks): u=np.clip((lr-lR[0])/h,0,len(lR)-1.001); q=u.astype(int); u=u-q; return (1-u)*W[n,i,q,ks]+u*W[n,i,q+1,ks]       # R^5 w at height index ks and ln R = lr
    def ath(n,i,v): u=np.clip(np.interp(v,sg,np.arange(len(sg))),0,len(sg)-1.001); q=int(u); u=u-q; return (1-u)*W[n,i][:,q]+u*W[n,i][:,q+1]
    def wts(v): d=np.zeros(len(v)); e=np.diff(v); d[:-1]+=.5*e; d[1:]+=.5*e; return d
    for ix,X in enumerate(x):
        Rm=X/4; sm=np.unique(np.concatenate([[-X,X/2],sg[(sg>-X)&(sg<X)],[X]])); ki=np.searchsorted(sg,sm).clip(1,len(sg)-1); us=(sm-sg[ki-1])/(sg[ki]-sg[ki-1]); R0=np.maximum((X-sm)/2,Rm); l0=np.log(R0); ds=wts(sm); low=sm<=X/2*(1+1e-12); db=np.zeros(len(sm)); db[low]=wts(sm[low])
        LR=np.maximum(np.concatenate([l0[:,None],np.broadcast_to(lR,(len(sm),len(lR)))],1),l0[:,None]); RR=np.exp(LR); z=np.maximum(RR+sm[:,None],1e-9*RR); e=sm[:,None]*(2*RR+sm[:,None]); c=np.clip((X*X+e)/(2*X*z),-1,1); zc=(e+2*RR**2-X*X)/(2*X*z); P=leg(c,5); dP=[0*c,3*c,(35*c**3-15*c)/2]; Bk=Bt(c,LH); d=np.diff(LR,axis=1); dl=np.zeros_like(LR); dl[:,:-1]+=.5*d; dl[:,1:]+=.5*d; far=wts(lR)*(Rg>=Rm*(1-1e-9)); far[jx[ix]]=.5*h
        J=np.arange(jx[ix]+1); zq=X+Rg[J][:,None]*GE; uq=(np.log(zq)-tz[0])/h; qq=np.clip(uq.astype(int),1,len(tz)-3); uq=uq-qq; Bq=Bt((X*X+(zq-Rg[J][:,None])*(zq+Rg[J][:,None]))/(2*X*zq),LH); wj=np.full(len(J),h); wj[-1]=wj[0]=.5*h
        for i,l in enumerate(LH):
            K=(z/X)*P[l]+zc**2*dP[i]+l*(l+1)*Bk[i]
            for n in range(nm):
                w0=(1-us)*at(n,i,l0,ki-1)+us*at(n,i,l0,ki); w=np.concatenate([w0[:,None],((1-us)[None]*W[n,i][:,ki-1]+us[None]*W[n,i][:,ki]).T],1); b=(w*K*RR**-4*dl).sum(1); t=(b*ds).sum()-(.5*(R0/X)*(X-R0)*w0*R0**-5*db).sum(); wd,wu=ath(n,i,-X),ath(n,i,X); hd=wts(lR)*(Rg>X); q=np.argmax(Rg>X); hd[q]=.5*h
                t+=((Rg/X)*(Rg-X)*wd*Rg**-4*hd).sum()-((Rg/X)*(Rg+X)*wu*Rg**-4*far).sum(); Dq=(1-uq)*D[n,i][J[:,None],qq]+uq*D[n,i][J[:,None],qq+1]; o[n,i,ix]=.5*t-.5*((Dq*Bq[i]*GWE).sum(1)*Rg[J]**-3*wj).sum()
    return x,o,(y,a,g,m)
RG=np.geomspace(1e-3,1e3,601)
def project(x,rho,R):
    """surface densities S0, S2 (cos 2 phi, along the long side) of a density given in Legendre parts, seen with the short axis in the plane of the sky"""
    lx=np.log(x); xf=np.exp(np.linspace(lx[0]-3,lx[-1],1500)); xc=np.sqrt(xf[1:]*xf[:-1]); r=[]
    for i in range(3): v=rho[i]*x**3; p=np.interp(np.log(xc),lx,v); p=np.where(xc<x[0],v[0]*(xc/x[0])**(2 if i==0 else 3),p); r.append(p/xc**3)
    a,b=xf[:-1],xf[1:]; o0=np.empty(len(R)); o2=np.empty(len(R)); sg=-1. if MUT=="sign" else 1.
    for i,q in enumerate(R): w=2*(np.sqrt(np.maximum(b**2-q**2,0))-np.sqrt(np.maximum(a**2-q**2,0))); t=np.minimum(q**2/np.maximum(xc,q)**2,1); o0[i]=(w*(r[0]+r[1]*(.75*t-.5)+r[2]*(35*.375*t**2-15*t+3)/8)).sum(); o2[i]=sg*(w*(-.75*t*r[1]+(-17.5*t**2+15*t)/8*r[2])).sum()
    return o0,o2
def signals(R,s0,s2):
    L=np.log(R); m=np.concatenate([[0],np.cumsum(.5*((s0*R**2)[1:]+(s0*R**2)[:-1])*np.diff(L))])+s0[0]*R[0]**2/2; w=s2*R**4; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))]); return -s2+6*I/R**4,2*m/R**2-s0
def own(y,a,R):
    """the visible matter itself, through the same projection"""
    MB=Balls(y,a); xx=np.geomspace(y[0],min(y[-1],2500.),900); r0=MB.dens(np.log(xx))/(2*np.pi*xx**3); return project(xx,np.array([r0,r0*np.interp(np.log(xx),MB.t,MB.q[1]),r0*np.interp(np.log(xx),MB.t,MB.q[2])]),R)
def table(body,members=(None,),f=1.6):
    """A and DeltaSigma of galaxy plus extra, for each member, at radii RG"""
    x,o,(y,a,g,m)=solve(body,members,f=f); A0,D0=signals(RG,*own(y,a,RG)); r=[]
    for k in range(len(members)): A,D=signals(RG,*project(x,o[k],RG)); r.append((A0+A,D0+D))
    return RG,np.array(r),(x,o,y,a,g,m)
def marginal_J(g,m,ct):
    """J(direction) = Int ds [sqrt F(s) + sqrt F(-s) - 1], F(s) = share of the mass beyond the plane at height s, for a view at cos(angle to the short axis) = ct; direct sum over cells and azimuth"""
    th=.5*(g.tf[1:]+g.tf[:-1]); ph=(np.arange(48)+.5)/48*np.pi; st=np.sqrt(1-ct**2); h=(g.rc[:,None,None]*(np.sin(th)[None,:,None]*st*np.cos(ph)[None,None]+np.cos(th)[None,:,None]*ct)).ravel(); w=np.repeat(m.ravel(),48)/48; h=np.concatenate([h,-h]); w=np.concatenate([w,w]); i=np.argsort(-h); h,w=h[i],w[i]; c=np.cumsum(w)/w.sum(); sg=np.concatenate([[0],np.geomspace(1e-4*g.rc[len(g.rc)//2],h[0],1500)]); F=lambda s: np.interp(-s,-h,c); q=np.sqrt(F(sg))+np.sqrt(np.clip(1-F(sg),0,1))-1; return np.trapz(q,sg)
if __name__=="__main__":
    import time; bad=[]; say=lambda n,ok,t:(bad.append(n) if not ok else None,print(("PASS " if ok else "FAIL ")+n+" "+t,flush=True))
    t0=time.time(); b=H1.Body([(1,.4,.6,H1.sersic(4))]); xs=np.geomspace(.02,200,110); x,o,(y,a,g,m)=solve(b,newton=True,x=xs,f=1.6); R=np.geomspace(.4*5,.4*100,12); s0,s2=project(x,o[0],RG); A,D=signals(RG,s0,s2); A1,D1=signals(RG,*own(y,a,RG)); i=np.array([np.argmin(abs(RG-r)) for r in R]); print("one solve %.1f s"%(time.time()-t0)); say("K1 H = 1 returns the galaxy",abs(A[i]/A1[i]-1).max()<.01 and abs(D[i]/D1[i]-1).max()<.01 and (A1[i]>0).all(),f"shape signal off by {abs(A[i]/A1[i]-1).max():.4f}, round signal by {abs(D[i]/D1[i]-1).max():.4f}; own quadrupole positive {bool((A1[i]>0).all())}")
    from hfl2_soft import point_law; q=np.array([4.,10.,25.]); law=point_law(q); b=H1.Body([(1,.1,1.,H1.sersic(4))]); r,T,(_,_,_,_,g,m)=table(b); J=marginal_J(g,m,.5); ex=np.interp(np.log(q),np.log(r),T[0,1])-law; ft=1.5*J/(np.pi*q*q); print("K2 as first frozen (half-light radius 0.1, r = 40 to 250 of them), round signal against the point-mass law:",np.array2string(ex/law,precision=4),"FAIL as worded" if abs(ex/law).max()>=.01 else "PASS")
    say("K2b that excess is the law's own first-order term",abs(ex[2]/ft[2]-1)<.1,"excess over 3 J0/(2 pi r^2) at 4, 10, 25 r_M: "+np.array2string(ex/ft,precision=3)); r,T,_=table(H1.Body([(1,.01,1.,H1.sersic(1))])); w=(r>3)&(r<60); e=np.interp(np.log(q),np.log(r),T[0,1])/law-1; say("K2a round compact galaxy",abs(e).max()<.01 and (abs(T[0,0])/T[0,1])[w].max()<1e-4,"round signal against the law's "+np.array2string(e,precision=4)+f", largest shape signal {(abs(T[0,0])/T[0,1])[w].max():.1e}")
    b=H1.Body([(1,1.,.6,H1.sersic(1))]); xs=np.geomspace(20,20000,60); x,o,(y,a,g,m)=solve(b,x=xs,f=1.6); cc,ww=np.polynomial.legendre.leggauss(12); cc=.5*(cc+1); ww=.5*ww; J=np.array([marginal_J(g,m,c) for c in cc]); J2=5*(ww*J*(1.5*cc**2-.5)).sum(); J0=(ww*J).sum(); k=(x>300)&(x<3000); rat=(o[0,1]/o[0,0]*x)[k]; say("K3 first-order formula",abs(rat[-1]/(2.25*J2)-1)<.03,f"J0 {J0:.4f}, J2 {J2:.4f}, 9/4 J2 = {2.25*J2:.4f}; r rho2/rho0 at r = 300 to 3000: "+np.array2string(rat[::6],precision=4))
    b=H1.Body([(1,.4,.6,H1.sersic(4))]); r,T1,_=table(b); _,T3,_=table(b,f=3.2); w=(r>1)&(r<30); say("K4 grid halved",abs(T1[0,0]/T3[0,0]-1)[w].max()<.01,f"largest change {abs(T1[0,0]/T3[0,0]-1)[w].max():.4f}")
    F=H1.table(H1.Shape(b)); q=np.array([3.,6.,12.,25.]); print("example, half-light radius 0.4 r_M, axis ratio 0.6: shape signal / round signal at 3, 6, 12, 25 r_M: window law",np.array2string(np.interp(q,r,T1[0,0])/np.interp(q,r,T1[0,1]),precision=4),"field equation",np.array2string(np.interp(q,F["A"][0],F["A"][1])/np.interp(q,F["A"][0],F["A"][2]),precision=4))
    print("all checks","PASS" if not bad else "FAIL: "+", ".join(bad),"%.0f s"%(time.time()-t0)); sys.exit(1 if bad else 0)
