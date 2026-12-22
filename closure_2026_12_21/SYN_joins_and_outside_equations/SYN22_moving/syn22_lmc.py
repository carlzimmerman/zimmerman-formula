"""SYN22 D: the drift of the Milky Way's disc against far halo stars, caused by the Magellanic Clouds, under the peaks law with ordinary matter only.
python3 -B syn22_lmc.py table <footing> <row>   field of the pair on a grid of distances ($SYN22_SCRATCH)
python3 -B syn22_lmc.py run <footing> <row> <what>   what: main, slow, fast (today's speed -+ 24 km/s), beta (radial orbits), early (one turn earlier), seed2
python3 -B syn22_lmc.py control ; python3 -B syn22_lmc.py show -> syn22_lmc.out
Inputs are RFX1's. Places in the Galaxy's frame, stars have no mass. kappa = 1/2 FITTED; footings never pooled."""
import sys,json,os; arg=sys.argv[1:]
import numpy as np, syn22_few as F
from scipy.optimize import nnls
from scipy.interpolate import CubicSpline,RegularGridInterpolator
SC=os.environ["SYN22_SCRATCH"]; H=F.HERE; TU=977.7922                                    # Myr per kpc/(km/s)
XL=np.array([-0.5929,-41.3,-27.0]); VL=np.zeros(3)                                       # replaced below
def today():
    import astropy.units as u; from astropy.coordinates import SkyCoord,Galactocentric,CartesianDifferential
    f=Galactocentric(galcen_distance=8.122*u.kpc,z_sun=20.8*u.pc,galcen_v_sun=CartesianDifferential([12.9,245.6,7.78]*u.km/u.s)); c=SkyCoord(ra=78.76*u.deg,dec=-69.19*u.deg,distance=49.59*u.kpc,pm_ra_cosdec=1.910*u.mas/u.yr,pm_dec=.229*u.mas/u.yr,radial_velocity=262.2*u.km/u.s,frame="icrs").transform_to(f)
    return np.array([c.x.to_value(u.kpc),c.y.to_value(u.kpc),c.z.to_value(u.kpc)]),np.array([c.v_x.to_value(u.km/u.s),c.v_y.to_value(u.km/u.s),c.v_z.to_value(u.km/u.s)])
ML=4.07e9; ROW=dict(main=(ML,1.,None),cloud_hi=(ML*1.25,1.,None),cloud_lo=(ML*.75,1.,None),mw_hi=(ML,1.1,None),mw_lo=(ML,.9,None),alone=(3.2e9,1.,None),stream=(6.73e9,1.,None),rc=(ML,1.,"rc"))
def milky(ft,f,kind):
    """Milky Way as round Gaussian balls: mass inside each radius of the census (discs of 2.5, 3.0 and gas, bulge)"""
    r=np.geomspace(.3,60,60); disc=lambda m,h:m*(1-(1+r/h)*np.exp(-r/h)); st=1. if kind is None else {"canonical":7.08e10,"alt":6.42e10}[ft]/5.4838e10
    M=f*(st*(disc(3.52e10+0.,2.5)+disc(1.0484e10,3.02)+9.23e9*r*r/(r+.7)**2)+disc(1.1883e10,7.5)); from scipy.special import erf
    V=np.geomspace(.15,900,14); A=np.array([erf(r/np.sqrt(2*v))-np.sqrt(2/np.pi/v)*r*np.exp(-r*r/2/v) for v in V]).T; c,_=nnls(A/M[:,None],np.ones(len(r))); k=c>0; T=f*(st*5.4838e10+1.1883e10); m=c[k]*T/c[k].sum(); return m,V[k],abs((A[:,k]@m)/M-1)[r>2].max()
def pair(ft,row): ml,f,kind=ROW[row]; m,V,e=milky(ft,f,kind); B=F.Bodies(np.append(m,[ml*.6,ml*.4]),np.append(V,[1.,9.]),[0]*len(m)+[1,1],a0=F.A0[ft],far=1500.); B.fit=e; return B
DG=np.geomspace(38.,330.,26); PG=np.sinh(np.linspace(-np.arcsinh(12*4),np.arcsinh(12*4),61))/4; QG=np.sinh(np.linspace(0,np.arcsinh(12*4),34))/4      # along (from the Milky Way, in distances) and across
if arg[0]=="table":
    ft,row=arg[1:3]; B=pair(ft,row); lone0=F.Bodies(B.m[B.own==0],B.V[B.own==0],B.own[B.own==0],a0=B.a0,far=1500.); lone1=F.Bodies(B.m[B.own==1],B.V[B.own==1],B.own[B.own==1]*0,a0=B.a0,far=1500.)
    r=np.geomspace(.05,1400,260); Y=np.stack([r,0*r,0*r],1); g0=-lone0.pull(Y,np.zeros((1,3)))[:,0]; g1=-lone1.pull(Y,np.zeros((1,3)))[:,0]; s0,s1=[CubicSpline(np.log(r),np.log(g)) for g in (g0,g1)]
    f=np.zeros(len(DG)); C=np.zeros((len(DG),len(PG),len(QG),2)); P,Q=np.meshgrid(PG,QG,indexing="ij")
    for i,d in enumerate(DG):
        X=np.array([[0,0,0],[d,0,0]],float); f[i]=B.solve(X)[1][0,0]; Y=np.stack([P.ravel()*d+1e-6,Q.ravel()*d,0*P.ravel()],1); g=B.pull(Y,X); 
        for j,s in ((0,s0),(1,s1)): b=Y-X[j]; q=np.maximum(np.sqrt((b*b).sum(1)),.05); g+=(np.exp(s(np.log(q)))/q)[:,None]*b
        C[i]=g[:,:2].reshape(P.shape+(2,))*d
    np.savez(f"{SC}/lmc_{ft}_{row}.npz",f=f,C=C,r=r,g0=g0,g1=g1,M=B.M,fit=B.fit); print(ft,row,"fit of the mass inside r",round(B.fit,4),"force on the Milky Way times d / M:",(f*DG/B.M[0])[::5].round(1),"V^2 far",(g0*r)[-1].round(0))
def setup(ft,row):
    z=np.load(f"{SC}/lmc_{ft}_{row}.npz"); lr=np.log(z["r"]); s0,s1=[CubicSpline(lr,np.log(z[k])) for k in ("g0","g1")]; fs=CubicSpline(np.log(DG),z["f"]*DG); I=RegularGridInterpolator((np.log(DG),np.arange(len(PG)),np.arange(len(QG))),z["C"],bounds_error=False,fill_value=None); u=np.arcsinh(12*4)
    def force(d): return float(fs(np.log(d)))/d
    def pull(Y,X0,X1):
        e=X1-X0; d=np.sqrt(e@e); e=e/d; o=np.zeros_like(Y)
        for X,s in ((X0,s0),(X1,s1)): b=Y-X; q=np.clip(np.sqrt((b*b).sum(1)),.05,1400); o-=(np.exp(s(np.log(q)))/q)[:,None]*b
        b=Y-X0; p=b@e; c=b-p[:,None]*e; q=np.sqrt((c*c).sum(1)); g=I(np.stack([np.full(len(Y),np.log(d)),np.clip((np.arcsinh(p/d*4)+u)/(2*u)*(len(PG)-1),0,len(PG)-1),np.clip(np.arcsinh(q/d*4)/u*(len(QG)-1),0,len(QG)-1)],1))/d; return o+g[:,:1]*e+(g[:,1]/np.maximum(q,1e-9))[:,None]*c
    return force,pull,z["M"],float(np.sqrt(z["g0"][150]*z["r"][150])),s0
def orbit(force,M,vs=1.,turns=1,dt=1.):
    """relative path run back to the last farthest point; returns places and speeds of both, Milky Way at rest today"""
    x,v=today(); v=v*vs; h=-dt/TU; q=1/M[0]+1/M[1]; a=lambda x:(lambda d:-abs(force(d))*q*x/d)(np.sqrt(x@x)); A=a(x); R=[np.sqrt(x@x)]; S=[(x,v)]; seen=0
    for k in range(9000):
        v=v+h/2*A; x=x+h*v; A=a(x); v=v+h/2*A; S.append((x,v)); R.append(np.sqrt(x@x))
        if len(R)>3 and R[-2]>R[-1] and R[-2]>R[-3]: seen+=1
        if seen==turns: break
    return S[:-1],R[:-1]
def stars(n,seed,V,s0,beta=0.):
    """settled halo stars: density r^-4 between 12 and 500 kpc, drawn evenly in ln r with weight 1/r; in a field with a flat speed V the speeds are Gaussian of variance V^2/4 (exact). beta: radial orbits, from the balance equation"""
    n//=4; g=np.random.default_rng(seed); r=12*np.exp(g.uniform(size=n)*np.log(500/12)); u=g.normal(size=(n,3)); u/=np.sqrt((u*u).sum(1))[:,None]; q=np.geomspace(8,5000,1500); gq=np.exp(s0(np.log(np.minimum(q,1400))))*np.minimum(1,1400/q); y=q**(2*beta-4)*gq; I=np.concatenate([np.cumsum(((y[1:]+y[:-1])/2*np.diff(q))[::-1])[::-1],[0]])/q**(2*beta-4); sr=np.sqrt(np.interp(r,q,I)); w=g.normal(size=(n,3)); rad=(w*u).sum(1)[:,None]*u; X,V=r[:,None]*u,sr[:,None]*(rad+np.sqrt(1-beta)*(w-rad)); return np.concatenate([X,X,-X,-X]),np.concatenate([V,-V,V,-V]),np.tile(1/r,4)          # each star with its mirror stars: no drift at the start
def measure(X,V,W,lo=40.,hi=120.):
    """fit speeds of the stars against the disc: travel + turning about the axis + moving out + moving over the pole; and from the line of sight alone (seen from the centre)"""
    r=np.sqrt((X*X).sum(1)); k=(r>lo)&(r<hi); X,V,W,r=X[k],V[k],W[k],r[k]; n=X/r[:,None]; ph=np.stack([-n[:,1],n[:,0],0*r],1); th=np.cross(ph,n); A=np.concatenate([np.repeat(np.eye(3)[None],len(X),0),ph[:,:,None],n[:,:,None],th[:,:,None]],2); w=np.sqrt(W); c=np.linalg.lstsq((A*w[:,None,None]).reshape(-1,6),(V*w[:,None]).ravel(),rcond=None)[0]; vl=(V*n).sum(1); B=np.concatenate([np.ones((len(X),1)),n],1); b=np.linalg.lstsq(B*w[:,None],vl*w,rcond=None)[0]; return -c[:3],-b[1:]
def lb(v): return float(np.degrees(np.arctan2(v[1],v[0]))),float(np.degrees(np.arcsin(v[2]/np.sqrt(v@v))))
def forward(S,M,pull,X,V,dt=2.,step=2):
    """both galaxies on their path (centre of mass at rest), stars as specks"""
    f=M[1]/M.sum(); S=S[::-1]; P=[(-f*x,(1-f)*x) for x,_ in S]; U=[-f*v for _,v in S]; X=X+P[0][0]; V=V+U[0]; h=dt/TU; A=pull(X,*P[0])
    for k in range(step,len(S),step): V=V+h/2*A; X=X+h*V; A=pull(X,*P[k]); V=V+h/2*A; last=k
    return X-P[last][0],V-U[last],len(S)-1-last
if arg[0]=="run":
    ft,row,what=arg[1:4]; force,pull,M,Vf,s0=setup(ft,row); vs={"slow":1-24/320.085,"fast":1+24/320.085}.get(what,1.); S,R=orbit(force,M,vs,2 if what=="early" else 1); X,V,W=stars(96000,2 if what=="seed2" else 1,Vf,s0,.5 if what=="beta" else 0.); X1,V1,late=forward(S,M,pull,X,V); full,los=measure(X1,V1,W); f=M[1]/M.sum(); bound=f*np.linalg.norm(S[0][1]-S[-1][1]); r=np.sqrt((X1**2).sum(1)); rows={f"{a}-{b}":np.linalg.norm(measure(X1,V1,W,a,b)[0]) for a,b in ((20,30),(30,40),(40,50),(50,60),(60,80),(80,120),(50,120))}; k=(r>40)&(r<120)
    o=dict(full=np.linalg.norm(full),los=np.linalg.norm(los),toward=lb(full),bound=bound,far=max(R),back=len(R),rows=rows,stars=int(k.sum()),V=Vf,late=late); json.dump(o,open(f"{H}/parts/lmc_{ft}_{row}_{what}.json","w"),default=float); print(ft,row,what,{a:(round(b,1) if not isinstance(b,(dict,tuple)) else b) for a,b in o.items() if a!="rows"},{a:round(float(b),1) for a,b in rows.items()})
if arg[0]=="control":                                          # ordinary gravity with textbook halos (Hernquist balls), the disc carried by its own halo; borrowed, no word
    mM,aM,mL,aL=1e12,35.,1.5e11,17.; G=F.GN; gb=lambda m,a,d:G*m/(d+a)**2; X_,V_=today(); h=-1/TU; x,v=X_,V_; S=[(x,v)]; y,w=np.zeros(3),np.zeros(3); P=[(y,w)]; A=lambda x:(lambda d:(-(gb(mM,aM,d)+gb(mL,aL,d))*x/d,gb(mL,aL,d)*x/d))(np.sqrt(x@x)); a,b=A(x)
    for k in range(2500): v=v+h/2*a; w=w+h/2*b; x=x+h*v; y=y+h*w; a,b=A(x); v=v+h/2*a; w=w+h/2*b; S.append((x,v)); P.append((y,w))
    r=np.geomspace(.05,1400,260); s0=CubicSpline(np.log(r),np.log(gb(mM,aM,r))); X,V,W=stars(96000,1,0,s0); X=X+P[-1][0]; V=V+P[-1][1]
    def pull(Y,c0,c1):
        o=np.zeros_like(Y)
        for c,m,q in ((c0,mM,aM),(c1,mL,aL)): b=Y-c; d=np.sqrt((b*b).sum(1))+1e-9; o-=(gb(m,q,d)/d)[:,None]*b
        return o
    dt=2/TU; K=list(range(len(S)-1,-1,-2)); a=pull(X,P[K[0]][0],P[K[0]][0]+S[K[0]][0])
    for k in K[1:]: V=V+dt/2*a; X=X+dt*V; a=pull(X,P[k][0],P[k][0]+S[k][0]); V=V+dt/2*a
    f,l=measure(X-P[0][0],V-P[0][1],W); o=dict(full=np.linalg.norm(f),los=np.linalg.norm(l),toward=lb(f),distance_at_start=np.linalg.norm(S[-1][0]),rows={f"{a_}-{b_}":np.linalg.norm(measure(X-P[0][0],V-P[0][1],W,a_,b_)[0]) for a_,b_ in ((20,30),(30,40),(40,50),(50,60),(60,80),(80,120),(50,120))}); json.dump(o,open(f"{H}/parts/lmc_control.json","w"),default=float); print("control",o)
