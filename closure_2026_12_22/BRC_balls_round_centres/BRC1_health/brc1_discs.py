"""BRC1 rows R6a, R6b, R6c: discs, and matter spread evenly. python3 -B brc1_discs.py -> brc1_discs.out
Ripples of height e in both directions on a disc whose column falls as exp(-x/Rd): blurred column = exp(-x/Rd) (1 + e_s (cos kx + cos ky)), e_s = e exp(-k^2 s/2); place, curvatures and ball mass of a crest are closed forms."""
import sys
from brc1_fast import *
from scipy.special import j1
sys.path.insert(0,os.path.join(HERE,"..","..","BLW_window_law","BLW6_with_cold")); import blw6_lib as L6
o=Out("brc1_discs"); P=o.P; T1=tab1(); T2=tab2(); nu=lambda y:.5+np.sqrt(.25+1/y); tz,wz=np.polynomial.legendre.leggauss(16)
def Tk(k,h): s=np.exp(np.linspace(np.log(1e-6/k**2),np.log(40/k**2),600)); d=np.log(s[1]/s[0]); f=s*np.exp(-k*k*s)/np.sqrt(4*np.pi*(s+h*h)); return 2*k*d*(f.sum()-(f[0]+f[-1])/2)
def thick(r,h): z=r[:,None]*(tz+1)/2; return (r[:,None]*wz*np.exp(-z*z/2/h/h)/np.sqrt(2*np.pi)/h*(1-z*z/r[:,None]**2)).sum(1)          # both halves of the layer
def crestDM(r,e,k,gr,h,Sg,q=Q):
    s=r*r/3; es=e*np.exp(-k*k*s/2); A,B,C=es*k,gr*es,gr*(1+es); Rr=np.hypot(A,B); ok=C<Rr; th=np.where(ok,np.arctan2(B,A)+np.arcsin(np.clip(C/Rr,-1,1)),0); N=1+es*(1+np.cos(th)); ax=s*(es*k*k*np.cos(th)/N+gr*gr); ay=s*es*k*k/N
    return np.where(ok&(ax>0),(np.maximum(ax,0)*ay*s/(s+h*h))**q,0),Sg*(np.pi*r*r+e*(1+np.cos(th))*2*np.pi*r*j1(k*r)/k)*thick(r,h)
def crest(e,k,gr,h,Sg,rc,a0,L=L0,q=Q):
    """T1 per unit area of the crests, one per cell (2 pi/k)^2"""
    r=np.exp(np.arange(np.log(L),np.log(60/k),.02)); D,M=crestDM(r,e,k,gr,h,Sg,q); u=a0*r*r/Gk; v=a0*u*T1.open_(np.maximum(M,0)/u,4*np.pi/3*rc*r**3/u)[0]; return (k/2/np.pi)**2*(D*v*r).sum()*.02
def Sx(e,k,gr,h,Sg,rc,a0,q=Q): d=.02*e; return (crest(e+d,k,gr,h,Sg,rc,a0,q=q)-crest(e-d,k,gr,h,Sg,rc,a0,q=q))/2/d*k/(2*np.pi*Gk*Sg**2*Tk(k,h)*e)
# closed forms against a brute grid
k,e,gr,h=2*np.pi/1.5,.5,1/2.6,.3; bad=0
for r in (.2,.4,.6):
    s=r*r/3; f=lambda x,y:np.exp(-gr*x)*(1+e*np.exp(-k*k*s/2)*(np.cos(k*x)+np.cos(k*y))); x=np.linspace(-.5,.1,600001); v=f(x,0*x); i=np.where((v[1:-1]>v[:-2])&(v[1:-1]>=v[2:]))[0]+1; i=i[-1]; H=1e-3; F=f(x[i],0.); ax=-s*(f(x[i]+H,0.)+f(x[i]-H,0.)-2*F)/H/H/F; ay=-s*(f(x[i],H)+f(x[i],-H)-2*F)/H/H/F
    es=e*np.exp(-k*k*s/2); th=np.arctan2(gr*es,es*k)+np.arcsin(gr*(1+es)/np.hypot(es*k,gr*es)); N=1+es*(1+np.cos(th)); bad=max(bad,abs(th/k+x[i]),abs(s*(es*k*k*np.cos(th)/N+gr*gr)-ax),abs(s*es*k*k/N-ay))
o.ck("crest_forms",bad<1e-4,f"place and curvatures of a crest on a sloping disc, closed form against a grid: {bad:.0e}")
k,e,h=2*np.pi/2.,.2,.3; g_=(np.arange(41)-20)*.3; X=np.array([[a,b,0.] for a in g_ for b in g_]); m=.09*(1+e*np.exp(k*k*h*h/2)*(np.cos(k*X[:,0])+np.cos(k*X[:,1]))); r=np.array([.3,.6,1.,1.4,1.9]); d,_,H=jets(np.zeros((5,3)),r*r/3,m,X,np.full(len(X),h*h),2); Dl=np.sqrt(np.linalg.det(-(r*r/3)[:,None,None]*H.sum(1)/d.sum(1)[:,None,None])); Ml=(ballf(r[:,None],np.sqrt((X*X).sum(1))[None],h*h)[0]*m).sum(1); Df,Mf=crestDM(r,e,k,0.,h,1.)
o.ck("crest_lumps",max(np.abs(Df/Dl-1).max(),np.abs(Mf/Ml-1).max())<.03,f"centre factor and ball mass of a crest against a layer built of 1681 lumps, balls 0.3 to 1.9 kpc: {np.abs(Df/Dl-1).max():.1e}, {np.abs(Mf/Ml-1).max():.1e}")
halo=lambda M,R:float((L6.coldin(L6.m200(M),R*1.01,0.)-L6.coldin(L6.m200(M),R*.99,0.))/(.02*R)/(4*np.pi*R*R))
CASES=(("faint disc",5.,.3,21.,.05,4.,2.,1e9,((5.,8.),)),("the Sun's place",44.3,.3,37.,170.**2/8.2,8.2,2.6,6e10,((33.,35.),(11.3,8.))),("bright inner disc",500.,.3,118.,200.**2/3,3.,2.6,6e10,((450.,60.),(50.,10.)))); ks=np.geomspace(.2,40,26)
P("\n== R6a. Small ripples: no crest beats the disc's own slope, so T1 answers only through the mass inside the ball round the galaxy's centre: S = H'(y)/(k R T), y = g_N/a0")
wa=0
for f in FOOT:
    a0=AK[f]
    for nm,Sg,h,kap,y,R,Rd,M,comp in CASES:
        y=y*AK["canonical"]/a0 if y<1 else y/a0; th=np.array([Tk(k,h) for k in ks]); base=2*np.pi*Gk*Sg*1e6*ks*th; alg=nu(y)-1/(2*y*np.sqrt(.25+1/y))-1; dH=max((T1.k(np.array([y*1.01]))[0]-T1.k(np.array([y*.99]))[0])/(.02*y),0); S=dH/(ks*R*th); sp=lambda E:float(np.sqrt(max(((base*(1+E)-kap**2)/ks**2).max(),0))); a,b,c=sp(0*ks),sp(alg+0*ks),sp(S); wa=max(wa,c/b); P(f"   {f}, {nm}: speed needed Newton {a:.1f}, algebraic law {b:.1f}, this law {c:.1f} km/s; over the algebraic law's {c/b:.2f} (S at 1/k = 1.5, 0.5 kpc {np.interp(np.log(1/1.5),np.log(ks),S):.3f}, {np.interp(np.log(2),np.log(ks),S):.3f})")
o.row("R6a",wa<=1.25,f"largest ratio {wa:.2f} (line 1.25)")
P("\n== R6b. Ripples with crests, both directions; the disc's own slope and real random speeds. Crest height c = 2 e above the mean, 1 to 30 per cent; wavelength 0.3 to 10 kpc")
P("   load = 2 pi G k T (1 + S) Sum Sigma/(kappa^2 + k^2 c^2); above 1 the ripple grows"); wb=0; WB={}
cs=np.array([.01,.02,.03,.05,.07,.1,.14,.2,.25,.3]); lam=np.geomspace(.3,10,24)
for f in FOOT:
    a0=AK[f]
    for nm,Sg,h,kap,y,R,Rd,M,comp in CASES:
        rc=halo(M,R); th=np.array([Tk(2*np.pi/l,h) for l in lam]); kk=2*np.pi/lam; q0=2*np.pi*Gk*1e6*kk*th*sum(a/(kap**2+kk**2*b*b) for a,b in comp); S=np.array([[Sx(c/2,k,1/Rd,h,Sg*1e6,rc,a0) for k in kk] for c in cs]); q=q0*(1+S); i,j=np.unravel_index(q.argmax(),q.shape); WB[f,nm]=q.max(); g=(q>1)&(S>0); on=[lam[S[n]>1e-3].min() if (S[n]>1e-3).any() else np.nan for n in range(len(cs))]
        P(f"   {f}, {nm}: Newton alone at most {q0.max():.2f}; with T1 at most {q.max():.2f}, at {lam[j]:.1f} kpc, crests {100*cs[i]:.0f} per cent, extra pull {S[i,j]:.1f} times Newton's; grows for crests of "+(", ".join(f"{100*cs[n]:.0f}% ({lam[g[n]].min():.1f}-{lam[g[n]].max():.1f} kpc)" for n in range(len(cs)) if g[n].any()) or "no height tried")); P("      shortest wave with a crest, by height: "+", ".join(f"{100*c:.0f}%: {z:.2f}" for c,z in zip(cs,on)))
        P("      load at crests 10, 20, 30 per cent, wave 1, 2, 3, 5, 8 kpc: "+" | ".join(", ".join(f"{np.interp(np.log(l),np.log(lam),q[n]):.2f}" for l in (1,2,3,5,8)) for n in (5,7,9)))
for f in FOOT: o.row("R6b_"+f,max(WB[f,c[0]] for c in CASES)<=1,f"largest load "+", ".join(f"{c[0]} {WB[f,c[0]]:.2f}" for c in CASES))
P("\n   information only, added after the numbers: the slope is what hides the crests. Largest load for crests up to 30 per cent (up to 100 per cent) where the slope along the crest line is only a part of the disc's own, as on a spiral arm, a ring or a flat core")
for f in FOOT:
    a0=AK[f]
    for nm,Sg,h,kap,y,R,Rd,M,comp in CASES:
        rc=halo(M,R); L_=np.geomspace(.3,10,14); kk=2*np.pi/L_; th=np.array([Tk(k,h) for k in kk]); q0=2*np.pi*Gk*1e6*kk*th*sum(a/(kap**2+kk**2*b*b) for a,b in comp); row=[]
        for part in (1.,.7,.5,.35,.2,.1):
            q=[(q0*(1+np.array([Sx(c/2,k,part/Rd,h,Sg*1e6,rc,a0) for k in kk]))).max() for c in (.03,.1,.2,.3,.5,1.)]; row.append(f"{part:g}: {max(q[:4]):.2f} ({max(q):.2f})")
        P(f"      {f}, {nm}: part of the slope -> load "+", ".join(row))
P("\n== R6c. Even states: how the extra energy starts with the height e of ripples in every even direction")
a0=AK["canonical"]; es=np.array([1e-6,1e-5,1e-4,1e-3]); sl=lambda t:np.polyfit(np.log(es),np.log(t),1)[0]
ps=sl([crest(e,2*np.pi,0.,.3,44.3e6,0.,a0) for e in es]); P(f"   sheet (two even directions): T1 goes as e^{ps:.3f}; Sun's column, 1 kpc, no slope: extra force over Newton's at e = 0.05: {Sx(.05,2*np.pi,0.,.3,44.3e6,0.,a0):.1f}, times e: {Sx(.001,2*np.pi,0.,.3,44.3e6,0.,a0)*.001:.2f}")
def thread(e,k=1.,b=1.,lamb=1e8,q=Q): r=np.exp(np.arange(np.log(.03),np.log(60),.02)); s=r*r/3; x=e*np.exp(-k*k*s/2); D=(s*x*k*k/(1+x)*(s/(s+b*b))**2)**q; M=2*lamb*(r+e*np.sin(k*r)/k)*(1-np.exp(-r*r/2/b/b)); u=a0*r*r/Gk; return (D*a0*u*T1.open_(M/u,0*r)[0]*r).sum()*.02
pt=sl([thread(e) for e in es]); P(f"   thread or ring of equal maxima (one even direction): e^{pt:.3f}: the force on a bead is infinite at e = 0")
def medium(e,k,z,w=1,full=True,x=None,q=Q):
    """per unit volume; k comoving 1/kpc; even matter at redshift z, all kinds rippled alike"""
    a=(1+z)**3; K=k*(1+z); r=np.exp(np.arange(np.log(.01/K),np.log(40/K),.02)); s=r*r/3; es_=e*np.exp(-K*K*s/2); N=1+3*es_; X_=(XB if w==1 else XA) if x is None else x; D=(s*es_*K*K/N)**(3*q)*(N/(N+X_))**(3*q); W=12*np.pi*e*(np.sin(K*r)-K*r*np.cos(K*r))/K**3; u=a0*r*r/Gk; vol=4*np.pi/3*r**3
    v=a0*u*T1.open_(np.maximum(RB*a*(vol*full+W),0)/u,(RA-RB)*a*W/u)[0] if w==1 else a0*u*T2.i(np.maximum(RA*a*W,0)/u); return (K/2/np.pi)**3*(D*v*r).sum()*.02
kc=2*np.pi/1e4
pm=[sl([medium(e,kc,0.,w,fu) for e in es]) for w,fu in ((1,True),(1,False),(2,True))]; P(f"   even medium: T1 with Mb in full e^{pm[0]:.2f}, with Mb less the mean e^{pm[1]:.2f}, T2 e^{pm[2]:.2f} (Newton's is e^2)")
P("   size in the universe, extra force over Newton's on ripples of height e = 0.3 x 10/(1+z), at most 0.3 (all matter), canonical / alt; Mb in full:"); big=0
for z in (1000.,100.,30.,10.,3.,1.,0.):
    e=min(3/(1+z),.3); row=[]
    for L_ in (1e3,1e4,1e5):
        c=[]
        for f in FOOT:
            a0=AK[f]; k=2*np.pi/L_; t=sum((medium(1.02*e,k,z,w)-medium(.98*e,k,z,w))/(.04*e) for w in (1,2)); c.append(t/(6*np.pi*Gk*(RA*(1+z)**3)**2*e/(k*(1+z))**2))
        row.append("/".join(f"{100*q:.2g}" for q in c)); big=max(big,*(c if z>=10 else [0]))
    P(f"      z {z:.0f}, e {e:.4f}: waves of 1, 10, 100 Mpc (comoving): "+", ".join(row)+" per cent")
o.row("R6c",min(ps,pt,*pm)>=2,f"sheet e^{ps:.2f}, thread e^{pt:.2f}, medium e^{pm[0]:.2f} (e^{pm[1]:.2f} if Mb is counted less the mean): below e^2, so these states have no ordinary small ripple. From z 1000 to 10 the size is at most {100*big:.1f} per cent of Newton's, at 1 Mpc (line of growth 2)")
o.end()
