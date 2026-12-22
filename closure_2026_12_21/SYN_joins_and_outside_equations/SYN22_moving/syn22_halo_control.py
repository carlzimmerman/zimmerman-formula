"""SYN22 D, control made fairer after the blind repeat's objection (borrowed, no word, not in the frozen rules): ordinary gravity, textbook halos made of particles that can bend, so forces are equal and opposite.
python3 -B syn22_halo_control.py [short] -> parts/lmc_control_live.json. Milky Way 1e12, Clouds 1.5e11 Msun (Hernquist balls, 35 and 17 kpc, cut at 300 and 100); halo stars without mass, r^-4, settled in the Milky Way's field; the disc = the stars that began within 8 kpc.
The frozen control pulls each centre by the other's pull at that centre. That is the usual shortcut and does not keep momentum."""
import sys,os,json,time; short="short" in sys.argv; sys.argv=["x","none"]
import numpy as np, syn22_live as V_, syn22_lmc as L, syn22_few as F
g=np.random.default_rng(3); TU=977.7922; G=F.GN; mM,aM,mL,aL=1e12,35.,1.5e11,17.; N=(1000000,150000) if not short else (100000,15000); gb=lambda m,a,d:G*m/(d+a)**2
def ball(m,a,cut,n):
    """a settled Hernquist ball, cut at a radius; speeds from round balance (equal in all directions), held below the escape speed"""
    M=lambda r:m*r*r/(r+a)**2; f=M(cut)/m; u=np.sqrt(g.uniform(size=n)*f); r=a*u/(1-u); q=np.geomspace(.05,cut,1500); d=1/(q*(q+a)**3); y=d*G*M(q)/q**2; I=np.concatenate([np.cumsum(((y[1:]+y[:-1])/2*np.diff(q))[::-1])[::-1],[0]])/d; s=np.sqrt(np.interp(r,q,I)); e=g.normal(size=(n,3)); e/=np.sqrt((e*e).sum(1))[:,None]; w=g.normal(size=(n,3))*s[:,None]; v=np.sqrt((w*w).sum(1)); ve=.95*np.sqrt(2*G*m/(r+a)); w*=np.minimum(1,ve/v)[:,None]; return e*r[:,None],w,f*m
def main():
    X_,U_=L.today(); h=-1/TU; x,v=X_,U_; y,w=np.zeros(3),np.zeros(3); A=lambda x:(lambda d:(-(gb(mM,aM,d)+gb(mL,aL,d))*x/d,gb(mL,aL,d)*x/d))(np.sqrt(x@x)); a,b=A(x)
    for k in range(2000): v=v+h/2*a; x=x+h*v; a,b=A(x); v=v+h/2*a                 # back 2 Gyr by the shortcut, only to have a fair start
    X1,W1,m1=ball(mM,aM,300.,N[0]); X2,W2,m2=ball(mL,aL,100.,N[1]); mp=(m1+m2)/(N[0]+N[1]); n1=int(m1/mp); X1,W1=X1[:n1],W1[:n1]; X=np.concatenate([X1,X2+x]); W=np.concatenate([W1,W2+v]); c=np.average(W,0); W-=c; r=np.geomspace(.05,1400,260); s0=L.CubicSpline(np.log(r),np.log(gb(mM,aM,r))); S,T,wt=L.stars(96000,1,0,s0); T=T-c
    Gd=V_.Grid((160,160,160),4.,1.,1.); core=np.flatnonzero((X1**2).sum(1)<64.); P0=mp*W.sum(0); mt=mp*len(X)
    def acc():
        rho=Gd.put(X,mp).copy(); p=Gd.ordinary(rho); com=X.mean(0); out=[]
        for Y in (X,S):
            Y=np.ascontiguousarray(Y); i=np.all(abs(Y)<300,1).astype(np.uint8); a=np.empty_like(Y); q=np.empty(len(Y)); V_.lib.force(len(Y),Y,Gd.n,Gd.h,Gd.o,p,i,a,q); o=i==0; b=Y[o]-com; a[o]=-(G*mt/(b*b).sum(1)**1.5)[:,None]*b; out.append(a)
        return out
    dt=(5. if not short else 10.)/TU; a,b=acc(); R=[]; t0=time.time(); k=0; Tm=2300.
    while k*dt*TU<Tm:
        W+=dt/2*a; T=T+dt/2*b; X+=dt*W; S=S+dt*T; a,b=acc(); W+=dt/2*a; T=T+dt/2*b; k+=1; t=k*dt*TU
        if t>1600 and k%5==0 or k%50==0:
            z,u=np.median(X[core],0),W[core].mean(0); L2=np.median(X[n1:],0); d=float(np.sqrt(((L2-z)**2).sum())); f,l=L.measure(S-z,T-u,wt); R.append(dict(t=t,d=d,full=float(np.linalg.norm(f)),los=float(np.linalg.norm(l)),toward=L.lb(f),far=float(np.linalg.norm(L.measure(S-z,T-u,wt,80,120)[0])),near=float(np.linalg.norm(L.measure(S-z,T-u,wt,40,50)[0])))); print({q:(np.round(e,1).tolist()) for q,e in R[-1].items()},f"{time.time()-t0:.0f} s",flush=True)
            if t>1700 and d>min(q["d"] for q in R)+15: break
    # today the Clouds move outward again, so the row is taken after the closest pass
    P=np.linalg.norm(mp*W.sum(0)-P0)/(mL*300); low=min(range(len(R)),key=lambda j:R[j]["d"]); i=min(range(low,len(R)),key=lambda j:abs(R[j]["d"]-49.6)); json.dump(dict(at_today=R[i],closest=min(q["d"] for q in R),momentum=float(P),rows=R,short=short),open(f"{F.HERE}/parts/lmc_control_live{'_short' if short else ''}.json","w"),default=float); print("at the distance of today:",R[i],"momentum lost",P)
main()
