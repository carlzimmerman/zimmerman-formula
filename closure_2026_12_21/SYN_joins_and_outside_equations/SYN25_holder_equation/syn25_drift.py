"""SYN25 part 3: the drift of the Milky Way's disc with the holder's equation in place of SYN24's return time. Rules ../FROZEN_CRITERIA_SYN25.md.
Held charge (inside R_3) starts at rest on the law and feels: everything except its own halo's pull, the push of its own halo beyond that pull, and the lining-up with its own halo's local mean speed at the rate alpha sqrt(4 pi G rho). Free charge outside starts on round orbits turned at random. Stars, gas and free charge feel gravity only.
The push is the curl-free part of D/(1-D/a0), D = Newton field of the held charge with the sign turned (exact for a round halo, keeps momentum).
SYN23_CHIP=1 python3 -B syn25_drift.py many canonical:a1 alt:a0.3 canonical:free alone:canonical:a1 canonical:a1_half canonical:a1_q
Footings never pooled; kappa = 1/2 FITTED; bodies follow a field component, never a particle."""
import os,sys,json,math,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN23_drift_with_halo")
import numpy as np, mlx.core as mx
import syn23_drift as S, syn23_gpu as C, hub
PARTS=HERE+"/parts"; P23=S.PARTS; A0=dict(canonical=9.3603e-11*3.0856776e19/1e6,alt=1.1312e-10*3.0856776e19/1e6); RIN=(2.5,.5); CAP=.97; NR=C.NR; RN=np.exp(C.S0+C.DS*np.arange(NR))
CUR={}
def law_charge(bar,a0): y=S.G*bar/S.RQ**2; return ((y+np.sqrt(y*y+4*y*a0))/2-y)*S.RQ**2/S.G
def cold(d,m,bar,n,g):
    """held charge at rest inside R_3 (the law for this body), free charge outside on round orbits. Each piece has its mirror image. Held first"""
    j=0 if m[-1]>1.2e12 else 1; R3=CUR["R3"][j]; r=S.RQ; Q=law_charge(bar,CUR["a0"]) if R3>0 else 0*r; Q3=float(np.interp(math.log(R3),S.LQ,Q)) if R3>0 else 0.; m3=float(np.interp(math.log(R3),S.LQ,m)) if R3>0 else 0.
    tot=np.where(r<R3,Q,Q3+m-m3) if R3>0 else m; k=np.concatenate([[True],np.diff(tot)>0]); wt=(r+5)**-.7; dm=np.diff(np.concatenate([[0],tot])); cw=np.cumsum(dm*wt); n=n//2; u=(np.arange(n)+g.uniform(size=n))/n*cw[-1]; q=np.exp(np.interp(u,cw[k],S.LQ[k])); a,b=[(lambda w:w/np.sqrt((w*w).sum(1))[:,None])(g.normal(size=(n,3))) for _ in (0,1)]
    h=q<R3; ma=(q+5)**.7; ma[h]*=Q3/max(ma[h].sum(),1e-9)/2; ma[~h]*=(tot[-1]-Q3)/ma[~h].sum()/2; t=np.cross(a,b); t/=np.sqrt((t*t).sum(1))[:,None]; vc=np.sqrt(S.G*np.interp(np.log(q),S.LQ,tot+bar)/q)*~h; X=q[:,None]*a; V=vc[:,None]*t
    return np.concatenate([X[h],-X[h],X[~h],-X[~h]]),np.concatenate([V[h],-V[h],V[~h],-V[~h]]),np.concatenate([ma[h],ma[h],ma[~h],ma[~h]]),0.
S.settled=cold
# ---- angles for the push's sources
def solid(L,X):
    x,y,z=X.T; r2=(X*X).sum(1); R={(0,0):np.ones(len(X),complex)}
    for m in range(L+1):
        if m: R[m,m]=(2*m-1)*(x+1j*y)*R[m-1,m-1]
        if m<L: R[m+1,m]=(2*m+1)*z*R[m,m]
        for l in range(m+1,L): R[l+1,m]=((2*l+1)*z*R[l,m]-(l+m)*r2*R[l-1,m])/(l-m+1)
    return np.stack([R[l,m] for l in range(L+1) for m in range(l+1)],1)
def angles(L,nt=12,nf=24):
    c,w=np.polynomial.legendre.leggauss(nt); f=(np.arange(nf)+.5)*2*np.pi/nf; n=np.stack([np.outer(np.sqrt(1-c*c),np.cos(f)),np.outer(np.sqrt(1-c*c),np.sin(f)),np.outer(c,0*f+1)],2).reshape(-1,3); w=np.outer(w,0*f+2*np.pi/nf).ravel(); R=solid(L,n); e=1e-3; Gr=np.stack([(8*(solid(L,n+e*I)-solid(L,n-e*I))-(solid(L,n+2*e*I)-solid(L,n-2*e*I)))/12/e for I in np.eye(3)],1); l=np.array([a for a in range(L+1) for _ in range(a+1)]); H=Gr-(2*l+1)*n[:,:,None]*R[:,None,:]
    f=lambda M:np.stack([M.real,M.imag],-1).reshape(3*len(n),-1); return n,l,f(w[:,None,None]*n[:,:,None]*R[:,None,:]),f(w[:,None,None]*Gr),f(w[:,None,None]*H)
class Hold(C.Live):
    alpha=1.; R3=(0.,0.); a0=0.
    def __init__(s,*a,**k): CUR.update(R3=s.R3,a0=s.a0); cold.__name__=f"cold_{s.R3}_{s.a0}"; s.up=False; super().__init__(*a,**k)
    def prepare(s):
        s.nh=[int((np.abs(v).sum(1)==0).sum()) if s.n[j] else 0 for j,(x,v) in enumerate(s.home)]; s.nl=(s.L+1)*(s.L+2)//2; n,l,a,b,h=angles(s.L); s.dirs=n; F=lambda z:mx.array(np.asarray(z,np.float32)); rho=RN/C.UL; ll=np.repeat(l,2)[None]; K=1/(4*np.pi*S.G)/C.MU
        s.Ma,s.Mb,s.Mh=F(a),F(b),F(h); s.wa=F(K*RN[:,None]**2*rho[:,None]**ll); s.wb=F(K*RN[:,None]**3*C.DS*rho[:,None]**(ll-1.)/C.UL); s.wc=F(-K*RN[:,None]**2*rho[:,None]**(-ll-1.)); s.wd=F(K*RN[:,None]**3*C.DS*rho[:,None]**(-ll-2.)/C.UL); s.grid0=F((RN[:,None,None]*n[None]).reshape(-1,3)); s.zero=mx.zeros((len(n)*NR,)); s.B0=mx.zeros_like(s.Bt); s.inn=[]; s.min=[0.,0.]; s.capped=0; s.key=mx.random.key(5); s.rng=np.random.default_rng(5)
        for j in (0,1):
            q=np.sqrt((s.home[j][0][:s.nh[j]]**2).sum(1))<RIN[j]; s.inn.append(F(q)[:,None]); s.min[j]=float(s.m[j][:s.nh[j]][q].sum())
        s.up=True
    def mom(s,a,b,c):
        if b<=a: return mx.zeros((NR,s.nl,2)),mx.zeros((NR,s.nl,2))
        W=s.km(inputs=[s.Y[a:b],s.M[a:b],c],template=[("L",s.L)],grid=(b-a,1,1),threadgroup=(256,1,1),output_shapes=[(NR,s.nl,4)],output_dtypes=[mx.float32],init_value=0)[0]; p,q=W[:,:,:2],W[:,:,2:]; return mx.cumsum(p,axis=0)-.5*p,mx.cumsum(q,axis=0,reverse=True)-.5*q
    def pul(s,Y,M,c,I,O,B): n=Y.shape[0]; return s.kp(inputs=[Y,M,c,mx.stack(I),mx.stack(O),s.NN,mx.ones((2,)),B],template=[("L",s.L)],grid=(n,1,1),threadgroup=(256,1,1),output_shapes=[(n,3),(n,2,3)],output_dtypes=[mx.float32,mx.float32])
    def push(s,c,h,j):
        """sources of the push beyond the halo's own pull, as moments about its galaxy"""
        zz=mx.zeros((NR,s.nl,2)); A,_=s.pul(s.grid0+c,s.zero,mx.concatenate([c,c]),[h[0],zz],[h[1],zz],s.B0); D=-A; d=mx.sqrt((D*D).sum(1))/s.a0; e=mx.minimum(d,CAP); P=(D*(e/(1-e))[:,None]).reshape(NR,-1); s.cap_=mx.sum((d>CAP)&(d<1e6)); a,b,hh=P@s.Ma,P@s.Mb,P@s.Mh; b=b*s.wb; hh=hh*s.wd; I=a*s.wa-(mx.cumsum(b,axis=0)-.5*b); O=a*s.wc-(mx.cumsum(hh,axis=0,reverse=True)-.5*hh); return I.reshape(NR,s.nl,2),O.reshape(NR,s.nl,2)
    def acc(s):
        if not s.ready: return
        if not s.up: s.prepare()
        Cn=mx.array(s.c.astype(np.float32)); cc=Cn.reshape(-1); k=s.k; e=[(k[j],k[j]+s.nh[j],k[j+1]) for j in (0,1)]; H=[s.mom(e[j][0],e[j][1],Cn[j]) for j in (0,1)]; Fr=[s.mom(e[j][1],e[j][2],Cn[j]) for j in (0,1)]; al=[tuple(p+q for p,q in zip(H[j],Fr[j])) for j in (0,1)]; A=[];R=[]
        for j in (0,1):
            if s.nh[j]:
                x=s.push(Cn[j],H[j],j); w=[tuple(p-q for p,q in zip(Fr[j],x)) if i==j else al[i] for i in (0,1)]; a,r=s.pul(s.Y[e[j][0]:e[j][1]],s.M[e[j][0]:e[j][1]],cc,[z[0] for z in w],[z[1] for z in w],s.Bt); A.append(a);R.append(r)
            if e[j][2]>e[j][1]: a,r=s.pul(s.Y[e[j][1]:e[j][2]],s.M[e[j][1]:e[j][2]],cc,[z[0] for z in al],[z[1] for z in al],s.Bt); A.append(a);R.append(r)
        if k[3]>k[2]: a,r=s.pul(s.Y[k[2]:],s.M[k[2]:],cc,[z[0] for z in al],[z[1] for z in al],s.Bt); A.append(a);R.append(r)
        A=mx.concatenate(A); f=-mx.sum(mx.concatenate(R),axis=0); G=[mx.sum((s.M[e[j][0]:e[j][1]][:,None]*s.inn[j])*A[e[j][0]:e[j][1]],axis=0) if s.nh[j] else mx.zeros((3,)) for j in (0,1)]; hub.wait(A,f,*G,s.Y,s.U); f=np.array(f,float)*S.G*C.MU*C.MU/C.UL**2; g=np.array([np.array(q,float) for q in G])*C.MU
        q=s.c[1]-s.c[0]; d=np.sqrt(q@q); q=S.G*np.interp(math.log(d),S.LQ,s.b[0])*s.mb[1]/d**3*q; f[0]+=q; f[1]-=q; s.a=(f+g)/(s.mb+np.array(s.min))[:,None]; Z=[]                # the innermost held charge rides with its disc
        for j in (0,1):
            if s.nh[j]: Z.append(A[e[j][0]:e[j][1]]*(1-s.inn[j])+s.inn[j]*mx.array(s.a[j].astype(np.float32)))
            Z.append(A[e[j][1]:e[j][2]])
        s.A_=mx.concatenate(Z+[A[k[2]:]])
    def extra(s):
        """streams of one halo line up; momentum kept in every cell"""
        if not s.up or not s.alpha: return
        q=s.rng.normal(size=4); q/=np.sqrt(q@q); a,b,c,d=q; Q=mx.array(np.array([[1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],[2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],[2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)]],np.float32)); NB,NZ,NF=28,9,12; l0,dl=math.log(1.),math.log(600.)/28; V=[];p=0
        for j in (0,1):
            n=s.nh[j]
            if not n: continue
            a=s.k[j]; x=(s.Y[a:a+n]-mx.array(s.c[j].astype(np.float32)))@Q; r=mx.sqrt((x*x).sum(1))+1e-6; i=mx.clip(mx.floor((mx.log(r)-l0)/dl),0,NB-1).astype(mx.int32); z=mx.clip(mx.floor((x[:,2]/r+1)/2*NZ),0,NZ-1).astype(mx.int32); f=mx.clip(mx.floor((mx.arctan2(x[:,1],x[:,0])/(2*math.pi)+.5)*NF),0,NF-1).astype(mx.int32); t=(i*NZ+z)*NF+f; m=s.M[a:a+n]*(1-s.inn[j][:,0]); u=s.U[a:a+n]; W=mx.zeros((NB*NZ*NF,)).at[t].add(m); P=mx.zeros((NB*NZ*NF,3)).at[t].add(m[:,None]*u); B=mx.zeros((NB,)).at[i].add(m); vol=mx.array((4*np.pi/3*(np.exp(3*(l0+dl*np.arange(1,NB+1)))-np.where(np.arange(NB)>0,np.exp(3*(l0+dl*np.arange(NB))),0))).astype(np.float32)); g=s.alpha*mx.sqrt(4*math.pi*S.G*C.MU*B/vol); w=(1-mx.exp(-g*s.dt))[i][:,None]*(1-s.inn[j]); V.append((a,n,u+w*(P/mx.maximum(W,1e-12)[:,None])[t]-w*u))
        Z=[]
        for a,n,u in V: Z+=[s.U[p:a],u]; p=a+n
        s.U=mx.concatenate(Z+[s.U[p:]])
def use(ft,tag):
    a,b,rt,cut,R3,r3=S.galaxies(ft,"main",250.); fr=tag=="free"; return type("Hold_"+tag.replace(".","p"),(Hold,),dict(alpha=0. if fr else float(tag[1:]),R3=(0.,0.) if fr else (R3,r3),a0=A0[ft]))
def row(ft,tag,N=420000,nstar=96000):
    base=tag.split("_")[0]; opt=tag.split("_")[1] if "_" in tag else ""; name="halfstep" if opt=="half" else "main"; t0=time.time(); eng=use(ft,base); f=.25 if opt=="q" else 1.
    if opt[:1]=="s": name=f"draw{opt[1:]}"; S.ROWS[name]=dict(seed=int(opt[1:]))
    m=json.load(open(f"{P23}/S_{ft}_main.json")); g=f"{PARTS}/{ft}_{base}.json"; near=json.load(open(g)) if opt and os.path.exists(g) else None; d,v=(near or m)["start"][:2]; J=np.array((near or m)["J"])
    (e,r,s,H,p),J,_=S.search(ft,name,[d,v],J=J,full=(int(N*f),nstar),eng=eng,log=lambda q,**k:print("   ["+tag+"]"+q,flush=True))
    P0=s.mb@np.array([np.zeros(3),[0,p[1],0.]])+s.m[1].sum()*np.array([0,p[1],0.]); X0=(s.mb[1]+s.m[1].sum())*np.array([p[0],0,0.]); dP=float(np.linalg.norm(s.P()-P0)); cm=s.mb@s.c+sum(s.m[j]@s.X[j] for j in (0,1)); dX=float(np.linalg.norm(cm-X0-P0*s.t/S.TU)); x,v=s.rel(); out=S.report(s.S,s.T,s.W,s.c[0],s.u[0],x,v); q=np.sqrt(((s.X[1]-s.c[1])**2).sum(1)); near50=(s.m[1][q<50].sum()+s.mb[1])*324.; q0=np.sqrt(((s.X[0]-s.c[0])**2).sum(1)); h=np.arange(s.n[0])<s.nh[0]; hc=np.arange(s.n[1])<s.nh[1]; mid=lambda X,w,c:float(np.linalg.norm((X*w[:,None]).sum(0)/w.sum()-c)) if w.sum()>0 else 0.
    out.update(footing=ft,tag=tag,start=[p[0],p[1],0.],ends=r,off=[float(z) for z in e],J=J.tolist(),clouds_mass_inside_10_20_50=[float(s.m[1][q<k].sum()+np.interp(math.log(k),S.LQ,s.b[1])) for k in (10,20,50)],mw_mass_inside_10_20_50_100=[float(s.m[0][q0<k].sum()+np.interp(math.log(k),S.LQ,s.b[0])) for k in (10,20,50,100)],held_middle_off_disc=[mid(s.X[0][h],s.m[0][h],s.c[0]),mid(s.X[1][hc],s.m[1][hc],s.c[1])],held_speed=float(np.sqrt((s.m[0][h]*((s.V[0][h]-s.u[0])**2).sum(1)).sum()/max(s.m[0][h].sum(),1e-9))) if h.any() else 0.,momentum=dP/near50,centre_of_mass=dX/(near50*s.t/S.TU),tracers=s.n,held=s.nh,tied=s.min,seconds=time.time()-t0); json.dump(out,open(f"{PARTS}/{ft}_{tag}.json","w"),default=float)
    print("SYN25",ft,tag,"drift",round(out["full"],1),"plain",round(out["plain"],1),"los",round(out["los"],1),"toward",np.round(out["toward"]),"start",np.round(p,1),"off",np.round(e,1),"books",round(out["momentum"],3),round(out["centre_of_mass"],3),{a:round(b,1) for a,b in out["bins"].items()},"held middle off",np.round(out["held_middle_off_disc"],1),flush=True)
def alone(ft,tag,N=420000):
    eng=use(ft,tag); a,b,*_=S.galaxies(ft,"main",300.); z=(np.zeros_like(S.RQ)+1e-3,np.zeros_like(S.RQ),np.zeros_like(S.RQ)); s=eng(a,z,np.array([5000.,0,0]),np.zeros(3),N,nstar=48000); inside=lambda:np.array([s.m[0][((s.X[0]-s.c[0])**2).sum(1)<r*r].sum() for r in (20,50,100,200)]); i0=inside(); drift=[];prof=[]
    while s.t<3000:
        s.step()
        if int(s.t)%300<2: s.back(); f,l=S.measure(s.S-s.c[0],s.T-s.u[0],s.W); drift.append(round(float(np.linalg.norm(f)),2)); prof.append((inside()/i0).round(3).tolist())
    o=dict(footing=ft,tag=tag,drift=drift,mass_ratio=prof,disc_speed=float(np.linalg.norm(s.u[0])),passes=bool(max(drift)<1.5 and abs(np.array(prof)-1).max()<.04)); json.dump(o,open(f"{PARTS}/alone_{ft}_{tag}.json","w")); print("ALONE",o,flush=True)
def test():
    """known answers of the push: a round halo's net pull is the ordinary matter's minus the push (0 at rest); a halo moved off its disc pushes itself with no net force"""
    a,b,rt,cut,R3,r3=S.galaxies("canonical","main",250.); s=use("canonical","a1")(a,b,np.array([250.,0,0]),np.array([0,60.,0]),200000,nstar=0); A=np.array(s.A_,float)[:s.nh[0]]; X=s.X[0][:s.nh[0]]; r=np.sqrt((X*X).sum(1)); y=S.G*np.interp(np.log(r),S.LQ,a[0])/r**2; ar=(A*X).sum(1)/r
    print("net outward pull on held charge over ordinary matter's pull, by radius (Clouds 250 kpc away):",[(f"{p}-{q}",round(float(np.average((ar/y)[(r>p)&(r<q)])),3)) for p,q in ((3,5),(5,10),(10,20),(20,40),(40,70),(70,95))])
    c=mx.array(np.zeros(3,np.float32)); Y=s.Y; off=mx.array(np.array([12.,5,-7],np.float32)); w=mx.array((r>20).astype(np.float32))[:,None]; s.Y=mx.concatenate([Y[:s.nh[0]]+off*w,Y[s.nh[0]:]]); H=s.mom(0,s.nh[0],c); x=s.push(c,H,0); zz=mx.zeros((NR,s.nl,2)); a_,_=s.pul(s.Y[:s.nh[0]],s.M[:s.nh[0]],mx.concatenate([c,c]),[-x[0],zz],[-x[1],zz],s.B0); mx.eval(a_); a_=np.array(a_,float); m=s.m[0][:s.nh[0]]; F=(m[:,None]*a_).sum(0); print("halo beyond 20 kpc moved by 15 kpc: sum of its own push over sum of sizes",np.round(F/(m*np.sqrt((a_**2).sum(1))).sum(),4)); s.Y=Y
if __name__=="__main__":
    if sys.argv[1]=="test": test(); sys.exit()
    J=[]
    for q in sys.argv[2:]: z=q.split(":"); J.append((lambda z=z:alone(z[1],z[2])) if z[0]=="alone" else (lambda z=z:row(z[0],z[1])))
    hub.run(J)
