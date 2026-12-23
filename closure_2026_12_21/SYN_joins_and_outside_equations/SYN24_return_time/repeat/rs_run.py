"""One run. python3 -B rs_run.py name=.. ft=can tau=1 D=.. vt=.. [mode=pair|alone] [read=P|R] [n0=350000 n1=150000 ns=50000] [L=6] [h=1] [seed=1] [T=3]
tau in Gyr (inf: never). read P: a tracer goes home with the galaxy's momentum speed; R: with the rate at which its place changes (shift included); W: as P, but the opposite shift and kick are shared by the whole galaxy, ordinary matter and every tracer of its halo alike.
G: as P, but the opposite shift and kick are taken by the tracers of the same halo that stay in that step; ordinary matter feels gravity only.
M: as G, but only tracers with a home inside R_3 are called back, and only those take the opposite change.
J: as M, but every tracer of the halo that stays in that step takes the opposite change.
PS, WS: as P, W, and the far stars take the Milky Way's shift and kick at every step.
Writes one JSON line to parts/runs.jsonl."""
from rs_lib import *
import json,time
A=dict(a.split("=",1) for a in sys.argv[1:]); g=lambda k,d:type(d)(A.get(k,d))
ft=g("ft","can"); tau=float(A.get("tau","inf")); mode=g("mode","pair"); read=g("read","P"); carry=read.endswith("S"); read=read[0]; L=g("L",6); hM=g("h",1.); seed=g("seed",1); n0,n1,ns=g("n0",350000),g("n1",150000),g("ns",50000); Tmax=g("T",3.); D=g("D",250.); vt=g("vt",50.)
rng=np.random.default_rng(100+seed); reseed(1000+seed); h=hM/TU; pair=mode=="pair"; t0=time.time()
rt=r_tidal(ft,D); xh,vh,mh,_=halo_tracers(ft,0,400.,n0,rng); xs,vs,ws,_=star_tracers(ft,ns,rng)
MT=[MB[0]+mh.sum(),0.]
if pair: xc,vc,mc,_=halo_tracers(ft,1,rt,n1,rng); MT[1]=MB[1]+mc.sum()
else: xc,vc,mc=np.zeros((0,3)),np.zeros((0,3)),np.zeros(0); n1=0
mu=MT[1]/sum(MT); C=[np.array([-mu*D,0,0]),np.array([(1-mu)*D,0,0])]; U=[np.array([0,-mu*vt,0]),np.array([0,(1-mu)*vt,0])]
if not pair: C=[np.zeros(3)]*2; U=[np.zeros(3)]*2
f32=lambda a:mx.array(np.asarray(a,np.float32)); N0,N1=2*n0,2*n1; sl=[slice(0,N0),slice(N0,N0+N1)]; ng=2 if pair else 1
x=f32(np.r_[xh+C[0],xc+C[1],xs+C[0]]); v=f32(np.r_[vh+U[0],vc+U[1],vs+U[0]]); HX=[f32(xh[:n0]),f32(xc[:n1])]; HV=[f32(vh[:n0]),f32(vc[:n1])]; m=[f32(mh),f32(mc)]; mn=[mh,mc]; F=Field(L)
C=[f32(q) for q in C]; U=[f32(q) for q in U]; BLK=g("blk",8)
def pull(x,C):
    """pull on every tracer and star, and on the two balls (the exact opposite of what they do to the tracers)"""
    a=0; B=[]
    for k in range(ng):
        a=a+F.acc(x,C[k],F.tables(x[sl[k]],m[k],C[k])); b=ball_pull(x,C[k],k); a=a+b; B.append(sum((m[j][:,None]*b[sl[j]]).sum(0) for j in range(ng))/(-MB[k]))
    if pair: f=ball_pull(C[0][None],C[1],1)[0]; B[0]=B[0]+f; B[1]=B[1]-f*(MB[0]/MB[1])        # ball on ball, equal and opposite
    return a,B
MS=[MB[k]+(mn[k].sum() if read=="W" else 0.) for k in range(2)]          # who takes the opposite change: the ordinary matter alone, or (W) the whole galaxy
pg=1-math.exp(-hM/1000/tau) if tau<1e8 else 0.
PG=[pg]*2; IN=[1.]*2; share_in=[]
if read in "MJ":          # the holder acts only on tracers whose round orbit of the same energy lies inside R_3
    for k in range(ng):
        i_=round_radius(ft,k,(400.,rt)[k],(xh,xc)[k],(vh,vc)[k])<float(T[f"{ft}_{'mw' if k==0 else 'cl'}_R3"]); PG[k]=f32(pg*i_[:len(i_)//2]); IN[k]=f32(i_)[:,None] if read=="M" else 1.; share_in.append(float(mn[k][i_].sum()/mn[k].sum()))
def rate(x,C):
    """speed from the shifts, its expected value now"""
    return [(m[k][:,None]*(C[k]-x[sl[k]])).sum(0)*(-pg/h/MS[k]) for k in range(ng)]
def goback(x,v,C,U):
    X,V=[],[]; w=rate(x,C) if read=="R" else None; C2,U2=[],[]
    for k in range(ng):
        xo,vo=x[sl[k]],v[sl[k]]; xn,vn=go_home(xo,vo,HX[k],HV[k],C[k],U[k]+(w[k] if read=="R" else 0),PG[k]); sx=(m[k][:,None]*(xn-xo)).sum(0)/MS[k]; sv=(m[k][:,None]*(vn-vo)).sum(0)/MS[k]; W_=read=="W"; X.append(xn-sx if W_ else xn); V.append(vn-sv if W_ else vn); C2.append(C[k]-sx); U2.append(U[k]-sv)
        if read in "GMJ":
            stay=((xn==xo).all(1)&(vn==vo).all(1))[:,None].astype(mx.float32)*IN[k]; ms=(m[k][:,None]*stay).sum(); X[-1]=xn-stay*((m[k][:,None]*(xn-xo)).sum(0)/ms); V[-1]=vn-stay*((m[k][:,None]*(vn-vo)).sum(0)/ms); C2[-1]=C[k]; U2[-1]=U[k]
    X.append(x[N0+N1:]+(C2[0]-C[0] if carry else 0)); V.append(v[N0+N1:]+(U2[0]-U[0] if carry else 0)); return mx.concatenate(X),mx.concatenate(V),C2,U2
def books(x,v,C,U):
    X,V=np.array(x,float),np.array(v,float); p=sum(MB[k]*np.array(U[k],float) for k in range(ng)); q=sum(MB[k]*np.array(C[k],float) for k in range(ng))
    for k in range(ng): p=p+(mn[k][:,None]*V[sl[k]]).sum(0); q=q+(mn[k][:,None]*X[sl[k]]).sum(0)
    return p,q
P0,Q0=books(x,v,C,U); a,B=pull(x,C); mx.eval(a,*B); dmin=1e9; tmin=0; hist=[]; nst=0; pmax=qmax=0.; track=[]; end=False
while not end:
    ST=[]
    for i in range(BLK):
        v=v+.5*h*a; U=[U[k]+.5*h*B[k] for k in range(ng)]; C=[C[k]+h*U[k] for k in range(ng)]; x=x+h*v
        if pg: x,v,C,U=goback(x,v,C,U)
        a,B=pull(x,C); v=v+.5*h*a; U=[U[k]+.5*h*B[k] for k in range(ng)]; ST.append((x,v,C,U))
    mx.eval(ST,a,B)
    for s_ in ST:
        nst+=1; t=nst*hM; c=[np.array(q_,float) for q_ in s_[2]]; d=float(np.linalg.norm(c[1]-c[0])) if pair else 0; track.append((t,*c[0],*c[-1]))
        if pair:
            if d<dmin: dmin,tmin=d,t
            elif d>D0 and t>tmin+10: end=True
            if t>8000: end=True
        elif t>=1000*Tmax: end=True
        if end: x,v,C,U=s_; break
    if (nst//BLK)%12==0: p,q=books(x,v,C,U); pmax=max(pmax,np.linalg.norm(p-P0)); qmax=max(qmax,np.linalg.norm(q-Q0-P0*nst*h)); hist.append([t,round(d,1)])
p,q=books(x,v,C,U); pmax=max(pmax,np.linalg.norm(p-P0)); qmax=max(qmax,np.linalg.norm(q-Q0-P0*nst*h)); w=[np.array(q_,float)*(read not in "GMJ") for q_ in rate(x,C)]; C=[np.array(q_,float) for q_ in C]; U=[np.array(q_,float) for q_ in U]; R=[U[k]+w[k] for k in range(ng)]
o=dict(A,name=g("name",""),ft=ft,tau=tau if pg else 1e9,mode=mode,read=read,L=L,h=hM,seed=seed,n0=N0,n1=N1,ns=2*ns,t=t,MT=[float(z) for z in MT],r_t=rt,share_in=share_in,sec=round(time.time()-t0,1))
X,V=np.array(x[N0+N1:],float)-C[0],np.array(v[N0+N1:],float); rr=np.linalg.norm(X,axis=1); XH=np.linalg.norm(np.array(x[sl[0]],float)-C[0],axis=1); r0=np.linalg.norm(xh,axis=1)
o["mass_ratio"]=[round(float(mh[XH<b].sum()/mh[r0<b].sum()),4) for b in (20,50,100,200)]
if pair:
    dd=C[1]-C[0]; vv=R[1]-R[0]; e=dd/d; vr=vv@e; e3=np.cross(dd,vv); e3/=np.linalg.norm(e3); E=np.stack([e,np.cross(e3,e),e3]); a1=X0/D0; a3=np.cross(X0,V0); a3/=np.linalg.norm(a3); Z=np.stack([a1,np.cross(a3,a1),a3]).T@E
    pv=u_=U[1]-U[0]; o.update(start_vt=vt,d=float(d),vr=float(vr),vt=float(np.linalg.norm(vv-vr*e)),vr_mom=float(pv@e),vt_mom=float(np.linalg.norm(pv-(pv@e)*e)),dmin=float(dmin),tmin=tmin,shift_speed=[float(np.linalg.norm(q_)) for q_ in w])
    XC=np.linalg.norm(np.array(x[sl[1]],float)-C[1],axis=1); o["clouds_left_50"]=float(mc[XC<50].sum()); o["clouds_mom_ref"]=float(MT[1]*np.hypot(vr,np.linalg.norm(vv-vr*e))); X=X@Z.T
else: Z=np.eye(3); o["disc"]=[float(np.linalg.norm(R[0])),float(np.linalg.norm(C[0]))]
tr=np.array(track); k=tr[-1,0]-tr[:,0]<=20; o["place_rate_20Myr"]=[round(float(np.polyfit(tr[k,0]/TU,tr[k,1+i],1)[0]),2) for i in range(3)]; o["rate"]=[round(float(q_),2) for q_ in R[0]]
VV=(V-R[0])@Z.T
if carry: o['read']=A['read']; o['stars_without_shift_in_their_speed']={k:[round(float(q_),2) for q_ in u] for k,u in fits(X,VV,ws).items()}; VV=VV+w[0]@Z.T     # the stars' places are shifted too: their speed is the rate of their places
for nm,lo,hi in (("",40,120),("_40_50",40,50),("_50_60",50,60),("_60_80",60,80),("_80_120",80,120)):
    for kk,u in fits(X,VV,ws,lo,hi).items(): o[kk+nm]=[round(float(np.linalg.norm(u)),2)]+[round(q_,1) for q_ in lb(u)]; o["vec_"+kk+nm]=[round(float(q_),2) for q_ in u]
o["mom_err"]=float(pmax); o["com_err"]=float(qmax); o["hist"]=hist[::5]
os.makedirs(HERE+"/parts",exist_ok=True); open(HERE+"/parts/"+g("out","runs")+".jsonl","a").write(json.dumps(o)+"\n")
print({k:o[k] for k in ("name","ft","tau","read","t","sec","mass_ratio","main","plain","los","mom_err","com_err")},{k:round(o[k],2) for k in ("d","vr","vt","vr_mom","vt_mom","dmin","r_t") if k in o},o.get("disc"),o["rate"],o["place_rate_20Myr"])
