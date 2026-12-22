"""E5 task 2: what changed-inertia laws predict beyond the round relation in a real gas disc. Set A only; no observed speed is used in a prediction.
Orbit in units of a0: x = V^2/(R a0). Law: x M = y + (thickness) + I s^2 (dln Sigma/dln R)/(R a0). M = mu(x) for a single circle; I = share of the ordinary random-motion pressure that acts.
 parcel    gas parcels are pushed by pressure like any force (I = 1) and rest vertically, so Newton's vertical pull alone holds the layer
 clouds    clouds move freely with random speed s in three directions. Milgrom 2022 (arXiv:2208.07073) eq. 28: A(w_n) = w_n^2 r_n + sum_k w_k^2 r_k theta(w_k/w_n); I = M
 action94  the explicit action, eq. 7 of arXiv:1111.1611 = eq. 40 of astro-ph/9303012: S = (1/2) sum_k <v_k^2> F(S w_k^2/a0^2), M_k = F_k/(1-Q), Q = sum <v_k^2> F_k' z_k/(2 S); F chosen so that circles give x/(1+x)
e5_mi.py test | ideal | score NAME..."""
import os,sys,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H)); os.chdir(os.path.dirname(H))
import s39_try as Y, s39_ord as O, s39_gas as GA
F=Y.F; W=Y.W; C=F.C; G=W.G; nu=W.nu; mu=lambda x:x/(1+x)
# F of the 1994 action, tabulated from the circular law: x^2 lam = x^2 - 2x + 2 ln(1+x), z = x^2 lam/2, F(z) = lam
_x=np.logspace(-4,8,60001); _q=np.where(_x<.02,2*(_x**3/3-_x**4/4+_x**5/5),_x**2-2*_x+2*np.log1p(_x)); _lz=np.log(_q/2); _lF=np.log(_q/_x**2); _dF=np.gradient(_lF,_lz)
def F94(z): l=np.log(z); return np.exp(np.interp(l,_lz,_lF)),np.interp(l,_lz,_dF)
def act94(W2,w2):
    """W2: mean v^2 per frequency, w2: frequency^2, in units with a0 = 1. Returns M_k"""
    S=.5*sum(W2)
    for _ in range(200):
        f=[F94(S*w) for w in w2]; S1=.5*sum(a*b[0] for a,b in zip(W2,f))
        if np.max(np.abs(S1/S-1))<1e-12: break
        S=S1
    f=[F94(S*w) for w in w2]; Q=.5*sum(a*b[0]*b[1] for a,b in zip(W2,f))/S; return [b[0]/(1-Q) for b in f]
TH={"lor":lambda y:2/(1+y*y),"exp":lambda y:np.exp(1-y),"sharp":lambda y:1.*(y<=1)}
def orbit(kind,y,R,s,K,k1,drift):
    """units (km/s)^2/kpc with a0 passed inside y = pull/a0; returns function of a0"""
    def go(a0):
        x=np.maximum(y*nu(y),1e-6); h=np.full(len(R),.3)
        for _ in range(300):
            Om=np.sqrt(x*a0/R); V2=x*a0*R; nz2=K+k1/h; wz=np.sqrt(nz2)
            if kind=="parcel": M=mu(x); Mz=1.; I=1.
            elif kind=="act":
                for _ in range(3): M,Mz=act94([V2/a0,s*s/a0],[Om**2/a0,wz**2/a0]); wz=np.sqrt(nz2/Mz)
                I=M
            else:
                t=TH[kind]; Mz=mu(x)
                for _ in range(30): wz=np.sqrt(nz2/Mz); Mz=.5*Mz+.5*mu((s*wz+x*a0*t(Om/wz))/a0)
                sv=s/np.sqrt(V2); q=np.sqrt(2.)
                a=lambda n,am:n*n*am*t(abs(n)); X=sv                                             # radial amplitude sqrt(2)s/kappa over R with kappa = sqrt(2) Omega (flat curve)
                ep=x*X*(a(1+q,abs(1-q)/2)+a(1-q,(1+q)/2)); M=mu(x+s*wz*t(wz/Om)/a0+ep); I=M
            rhs=np.clip(y+I*drift/a0,.25*y,1.5*y); f=x*M; xn=x*(rhs/f)**.6; h=.5*h+.5*s*np.sqrt(np.maximum(Mz,1e-3)/nz2) if kind!="parcel" else .5*h+.5*s/np.sqrt(nz2)
            if np.max(np.abs(xn/x-1))<1e-9: x=xn; break
            x=xn
        return x,h,(y+I*drift/a0<.25*y)
    return go
def height_pull(x,h):
    f=os.path.join(F.HERE,"cache","gas2_"+x["n"]+".npz"); sg=np.load(f)["sig"]; t=GA.thinof(x["R"]); return GA.matrix(x["R"],h,np.sqrt(2),t)@sg-GA.matrix(x["R"],None,1.,t)@sg
CLIP={}
def table(kind,s=10.,thick="own",cdrift=1.):
    """ln(g_kind / g_round) minus the shared ordinary table (10 km/s), so that score() adds up to the candidate's own total"""
    def f(x):
        R=x["R"]; dr=cdrift*s*s*O.gradln(x,x["gas"])/R; zd=.196*x["Rd"]**.633; k1=4*np.pi*G*np.maximum(x["gas"],0)*1e6/np.sqrt(2*np.pi)
        def K(i,g): return 4*np.pi*G*np.exp(C.UN[i])*x["star"]*1e6/(2*zd)+g/R
        y,g,a=W.yb(x,2,2); h=orbit(kind,y,R,s,K(2,g),k1,dr)(a)[1]; d=height_pull(x,h) if thick=="own" else np.load(os.path.join(F.HERE,"cache","gas2_"+x["n"]+".npz"))["d10"]
        def one(x_,i,j):
            y,g,a=W.yb(x_,i,j); yt=y*(1+np.clip(d/g,-.5,.5)); X,_,cl=orbit(kind,yt,R,s,K(i,g),k1,dr)(a)
            if i==j==2: CLIP[x["n"]]=int((cl&C.used(x)).sum())
            return np.log(X/(y*nu(y)))
        return W.tabf(one)(x)-O.ord_("10")(x)
    return f
NAMES={"parcel":("parcel",{}),"parcel, layer as in gravity-type":("parcel",dict(thick="mg")),"parcel s=8":("parcel",dict(s=8.)),"parcel s=12":("parcel",dict(s=12.)),"parcel, no drift":("parcel",dict(cdrift=0.)),
       "clouds lorentz":("lor",{}),"clouds exponential":("exp",{}),"clouds sharp":("sharp",{}),"action94":("act",{})}
if __name__=="__main__":
    c=sys.argv[1]
    if c=="test":
        for X in (.01,.3,1.,3.,30.): M=act94([np.array([X])],[np.array([X])])[0]; print(f"1994 action on a circle, x={X}: M {M[0]:.6f}, wanted {mu(X):.6f}")   # V^2 = x R a0, w^2 = x a0/R, R = 1
        # brute check of the equation of motion: S must be stationary against (1/2)<v^2>-type variation: dS/dR at fixed frequency = M w^2 R
        def S(R,w,z,wz):
            S=.5*(R*R*w*w+z*z*wz*wz)
            for _ in range(500): S=.5*(R*R*w*w*F94(S*w*w)[0]+z*z*wz*wz*F94(S*wz*wz)[0])
            return S
        R,w,z,wz=1.,.8,.2,1.7; e=1e-4; M=act94([R*R*w*w,z*z*wz*wz],[w*w,wz*wz]); print("two frequencies: dS/dR / (w^2 R) =",round((S(R+e,w,z,wz)-S(R-e,w,z,wz))/2/e/(w*w*R),5),"M",round(float(M[0]),5),"; dS/dz / (wz^2 z) =",round((S(R,w,z+e,wz)-S(R,w,z-e,wz))/2/e/(wz**2*z),5),"M",round(float(M[1]),5))
    elif c=="ideal":
        a0=F.C.L0; a0=np.exp(a0)*C.KPC; r=np.array([.5,1,1.5,2,3,4,5]); from scipy.special import i0e,i1e,k0e,k1e
        for lab,V,Rd in (("dwarf, 60 km/s",60.,1.5),("spiral, 120 km/s",120.,3.),("large, 220 km/s",220.,5.)):
            Mb=V**4/G/a0; R=r*Rd; yy=r/2; gd=lambda M,L:G*M/L**2*(R/L/2)*(i0e(R/2/L)*k0e(R/2/L)-i1e(R/2/L)*k1e(R/2/L)); fg=.7 if V<100 else .3 if V<200 else .15; Lg=2*Rd; g=gd((1-fg)*Mb,Rd)+gd(fg*Mb,Lg); y=g/a0; s=10.
            Sg=fg*Mb/(2*np.pi*Lg**2)*np.exp(-R/Lg); St=(1-fg)*Mb/(2*np.pi*Rd**2)*np.exp(-r); dr=-s*s*(R/Lg)/R; K=4*np.pi*G*St/(2*.196*Rd**.633)+g/R; k1=4*np.pi*G*Sg/np.sqrt(2*np.pi)
            print(f"{lab}: gas share {fg}, gas length 2 Rd; R/Rd"," ".join(f"{q:6.1f}" for q in r)); v2=y*nu(y)*a0*R; print("   usual asymmetric drift alone, per cent in V        "," ".join(f"{100*.5*q:+6.2f}" for q in np.log(1+dr*R/v2)))
            for n,(k,kw) in NAMES.items():
                if kw: continue
                X,h,_=orbit(k,y,R,s,K,k1,dr)(a0); print(f"   {n:20s} per cent in V against round "," ".join(f"{100*.5*q:+6.2f}" for q in np.log(X/(y*nu(y)))),"  layer (kpc)"," ".join(f"{q:.2f}" for q in h))
    else:
        for n in sys.argv[2:]:
            k,kw=NAMES[n]; t=table(k,**kw); cc={}; tt=lambda x:cc.setdefault(x["n"],t(x)) if x["n"] not in cc else cc[x["n"]]
            for lab,q in (("",{}),(" [gam 0]",dict(gam=0.))):
                CLIP.clear(); r=Y.score("E5 "+n+lab,tt,"E5 inertia","none; s of the gas "+str(kw.get("s",10.))+" km/s, as for the rest"+(", theta chosen" if k in TH else ""),log="E5",samples=("clean","clean inside","beyond"),nb=300,**q)
                if not lab: e=r["beyond"]["each"]; top=sorted(e,key=lambda m:-e[m])[:3]; print("   beyond, sum without its three best galaxies",round(r["beyond"]["gain"]-sum(e[m] for m in top),1),top,"| points where the drift was clipped",sum(CLIP.values()),{m:v for m,v in CLIP.items() if v},flush=True)
