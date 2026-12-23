"""Blind repeat of SYN25, part 3: the drift with the holder's equation. python3 -B ho_run.py name=.. ft=can alpha=1 D=.. vt=.. [mode=pair|alone] [free=1: nothing held] [n's, L, h, seed, T]
Held charge inside R_3 starts at rest on the law for the galaxy's own (extended) ordinary matter; the innermost held charge (4 kpc, Clouds 3) is tied to the ordinary ball. Free charge outside on round orbits turned at random.
Held charge feels: gravity of everything but its own halo's held charge (that is cancelled by the push's plain part), + grad xi, where lap xi = div( D x/(1-x) ), x = |D|/a0 (cap .97), D the turned Newton field of the held charge.
Friction towards the mean speed of the held charge in the same cell (50 shells, 8 x 16 cells on the sphere), rate alpha sqrt(4 pi G rho). Fields, start, stars, fits from SYN24's repeat. Information only."""
import os,sys
HERE_=os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode=True; sys.path.insert(0,HERE_+"/../../SYN24_return_time/repeat")
import rs_lib as RL
from rs_lib import *
from rs_lib import _r as _r_
HERE=HERE_
import json,time
A=dict(a.split("=",1) for a in sys.argv[1:]); g=lambda k,d:type(d)(A.get(k,d))
ft=g("ft","can"); al=g("alpha",1.); mode=g("mode","pair"); read="G"; carry=False; free=g("free",0); L=g("L",6); hM=g("h",1.); seed=g("seed",1); nh0,nf0,nh1,nf1,ns=g("nh0",120000),g("nf0",150000),g("nh1",60000),g("nf1",60000),g("ns",50000); Tmax=g("T",3.); D=g("D",220.); vt=g("vt",76.); tau=1e9
rng=np.random.default_rng(100+seed); h=hM/TU; pair=mode=="pair"; t0=time.time(); ng=2 if pair else 1; a0=dict(can=9.3603e-11,alt=1.1312e-10)[ft]*3.0857e13; TIE=(4.,3.); CAP=.97
rt=r_tidal(ft,D); CUT=(400.,rt); f32=lambda a:mx.array(np.asarray(a,np.float32))
xs,vs,ws,_=star_tracers(ft,ns,rng)
def lawQ(k):
    gN=G*BM[k]/TR**2; Dl=-gN/2+np.sqrt(gN**2/4+gN*a0); return Dl*TR**2/G
def put(M,lo,hi,n,b):
    """n mirror pairs of the mass M(<r) between lo and hi, more of them near the middle"""
    r=np.r_[lo,TR[(TR>lo)&(TR<hi)],hi]; m_=np.interp(r,TR,M); dm=np.maximum(np.diff(m_),0); c=np.r_[0,np.cumsum(dm/(np.sqrt(r[1:]*r[:-1])+b))]; u=(rng.permutation(n)+rng.random(n))/n*c[-1]; x=np.interp(u,c,r); w=x+b; return x,w*(m_[-1]-m_[0])/w.sum()/2
XX=[];VV_=[];MM=[];NH=[];TIED=[]
for k in range(ng):
    H=halo_table(ft,k,CUT[k]); R3=float(T[f"{ft}_{'mw' if k==0 else 'cl'}_R3"]); Q=lawQ(k); n1_,n2_=((nh0,nf0),(nh1,nf1))[k]
    if free: r2,w2=put(H,TIE[k],CUT[k],n1_+n2_,50. if k==0 else 15.); r1,w1=np.zeros(0),np.zeros(0); qt=np.minimum(H,np.interp(TIE[k],TR,H))
    else: r1,w1=put(Q,TIE[k],R3,n1_,10.); r2,w2=put(H,R3,CUT[k],n2_,50.); qt=np.minimum(Q,np.interp(TIE[k],TR,Q))
    TIED.append(qt); X1=r1[:,None]*iso(len(r1),rng); n=iso(len(r2),rng); X2=r2[:,None]*n; e_=np.cross(n,iso(len(r2),rng)); e_/=np.linalg.norm(e_,axis=1)[:,None]; V2=np.sqrt(G*np.interp(r2,TR,BM[k]+H)/r2)[:,None]*e_
    XX.append(np.r_[X1,-X1,X2,-X2]); VV_.append(np.r_[0*X1,0*X1,V2,-V2]); MM.append(np.r_[w1,w1,w2,w2]); NH.append(2*len(r1))
if not pair: XX.append(np.zeros((0,3))); VV_.append(np.zeros((0,3))); MM.append(np.zeros(0)); NH.append(0)
xh,xc=XX; vh,vc=VV_; mh,mc=MM; mn=[mh,mc]; N0,N1=len(xh),len(xc)
BTb=[f32(b*G/(_r_**2+SOFT**2)**1.5) for b in [np.interp(np.log(_r_),LTR,BM[k]) for k in range(2)]]; BTt=[f32(np.interp(np.log(_r_),LTR,TIED[k])*G/(_r_**2+SOFT**2)**1.5) for k in range(ng)]
MB=[RL.MB[k]+(float(TIED[k][-1]) if k<ng else 0.) for k in range(2)]        # what moves with the disc: ordinary matter and the tied held charge
def bp(x,c,tab): RL.BT[0]=tab; return ball_pull(x,c,0)
MT=[MB[0]+mh.sum(),MB[1]+mc.sum() if pair else 0.]; mu=MT[1]/sum(MT); C=[np.array([-mu*D,0,0]),np.array([(1-mu)*D,0,0])]; U=[np.array([0,-mu*vt,0]),np.array([0,(1-mu)*vt,0])]
if not pair: C=[np.zeros(3)]*2; U=[np.zeros(3)]*2
sl=[slice(0,N0),slice(N0,N0+N1)]; sh=[slice(0,NH[0]),slice(N0,N0+NH[1])]; sf=[slice(NH[0],N0),slice(N0+NH[1],N0+N1)]
x=f32(np.r_[xh+C[0],xc+C[1],xs+C[0]]); v=f32(np.r_[vh+U[0],vc+U[1],vs+U[0]]); m=[f32(mh),f32(mc)]; F=Field(L); C=[f32(q) for q in C]; U=[f32(q) for q in U]; BLK=g("blk",8)
# ---- the push out of round: angles, projections, radial sums
nth,nph=10,20; cth,wth=np.polynomial.legendre.leggauss(nth); ph=(np.arange(nph)+.5)*2*np.pi/nph; an=np.array([[np.sqrt(1-c*c)*np.cos(p),np.sqrt(1-c*c)*np.sin(p),c] for c in cth for p in ph]); wa=np.repeat(wth,nph)*2*np.pi/nph
def harm_np():
    """values and slopes on the unit sphere of the harmonics of the chip's kernel, read from the kernel itself"""
    n=len(an); nl=F.nl; Y=np.zeros((n,nl)); dY=np.zeros((n,nl,3)); one=np.zeros((NR,nl),np.float32); X=f32(an)
    for q in range(nl):
        t=one.copy(); t[:,q]=1; z=mx.array(one); T1=mx.array(t); a1=np.array(F.acc(X,mx.zeros(3),(z,T1)),float); a2=np.array(F.acc(X,mx.zeros(3),(T1,z)),float); Y[:,q]=-(a1*an).sum(1); dY[:,q]=-a2
    return Y,dY
Yn,dYn=harm_np(); lq=np.array([l for l in range(L+1) for _ in range(2*l+1)]); ll=lq*(lq+1.); lo_=np.tril(np.ones((NR,NR)),-1)+.5*np.eye(NR); up_=np.triu(np.ones((NR,NR)),1)+.5*np.eye(NR); ds=RN*DL
Ma=[];Mb=[]
for l in lq: Ma.append(lo_*np.minimum(RN[None]/RN[:,None],1)**(l+1.)*ds[None]); Mb.append(up_*np.minimum(RN[:,None]/RN[None],1)**float(l)*ds[None])
Ma,Mb=f32(np.array(Ma)),f32(np.array(Mb)); Ym,dYm=f32(Yn),f32(dYn.transpose(0,2,1).reshape(-1,F.nl)); PY=f32((Yn*wa[:,None]).T); PdY=f32((dYn*wa[:,None,None]).transpose(1,0,2).reshape(F.nl,-1)/np.maximum(ll,1)[:,None]); anm=f32(an); rn=f32(RN); lm=f32(lq); llm=f32(ll)
DT=[f32(G*np.interp(LTR*0+np.log(RN)[:,None].repeat(1,1).ravel() if 0 else np.log(RN),LTR,TIED[k])/RN**2) for k in range(ng)]
def push_tables(tab,k):
    f,fp=tab; na=len(an); Dr=(Ym@fp.T).T+DT[k][:,None]; Dt=(dYm@(f/rn[:,None]).T).T.reshape(NR,na,3)
    Dm=mx.sqrt(Dr*Dr+(Dt*Dt).sum(2)+1e-20); q=Dm/a0; xx=mx.minimum(q,CAP); s_=a0*xx*xx/(1-xx)/Dm; Er=(PY@(Dr*s_).T).T; Et=((Dt*s_[:,:,None]).reshape(NR,-1)@PdY.T)
    a_=lm*Er+llm*Et; b_=(lm+1)*Er-llm*Et; I=(Ma@a_.T[:,:,None])[:,:,0].T; O=(Mb@b_.T[:,:,None])[:,:,0].T; xi=-(O-I)/(2*lm+1); xip=Er-((lm+1)*I+lm*O)/(2*lm+1)/rn[:,None]
    return (-xi,-xip),((q>CAP)*(rn>TIE[k])[:,None]*(rn<100.)[:,None]).sum()
capc=[mx.array(0.)]
def pull(x,C):
    a=[0]*3; B=[]; parts=[x[sl[0]],x[sl[1]],x[N0+N1:]]; ah=[None]*2; tot=0; capn=0; own=[]
    for k in range(ng):
        fr=F.acc(x,C[k],F.tables(x[sf[k]],m[k][NH[k]:],C[k])); b=bp(x,C[k],BTb[k]); t_=bp(x,C[k],BTt[k]); s_=fr+b
        if NH[k]:
            tb=F.tables(x[sh[k]],m[k][:NH[k]],C[k]); e_=F.acc(x,C[k],tb)+t_; pt,cn=push_tables(tb,k); capn=capn+cn; e_h=F.acc(x[sh[k]],C[k],pt); p0=sh[k].start; e_=mx.concatenate([e_[:p0],e_h,e_[sh[k].stop:]]); b2=mx.concatenate([t_[:p0],e_h,t_[sh[k].stop:]])
        else: e_=t_; b2=t_
        tot=tot+s_+e_; b=b+b2; B.append(sum((m[j][:,None]*b[sl[j]]).sum(0) for j in range(ng))/(-MB[k]))
    if pair:
        d1=lambda t:bp(C[0][None],C[1],t)[0]; f=d1(BTb[1])+d1(BTt[1]); B[0]=B[0]+f; B[1]=B[1]-f*(MB[0]/MB[1])
    capc[0]=capc[0]+capn; return tot,B
NCR,NCT,NCP=50,8,16; VOL=f32(np.repeat((np.exp(.3*(np.arange(NCR)+1)/3)**3-np.exp(.3*np.arange(NCR)/3)**3)*8*4*np.pi/3/(NCT*NCP),NCT*NCP))      # shells from 2 kpc, even in log, .1
def friction(x,v,C,h):
    if al==0: return v
    for k in range(ng):
        if not NH[k]: continue
        d=x[sh[k]]-C[k]; w=v[sh[k]]; r=mx.sqrt((d*d).sum(1)+1e-9); i=mx.clip(mx.log(r/2)*10,0,NCR-1).astype(mx.int32); j=mx.clip((d[:,2]/r+1)/2*NCT,0,NCT-1).astype(mx.int32); p=mx.clip((mx.arctan2(d[:,1],d[:,0])/(2*math.pi)+.5)*NCP,0,NCP-1).astype(mx.int32); c=(i*NCT+j)*NCP+p
        q=m[k][:NH[k]]; S0=mx.zeros(NCR*NCT*NCP).at[c].add(q); S1=mx.zeros((NCR*NCT*NCP,3)).at[c].add(q[:,None]*w); vb=S1/mx.maximum(S0,1e-20)[:,None]; fz=1-mx.exp(-h*al*mx.sqrt(4*math.pi*G*S0/VOL)); w=w-(w-vb[c])*fz[c][:,None]; v=mx.concatenate([v[:sh[k].start],w,v[sh[k].stop:]])
    return v
def books(x,v,C,U):
    X,V=np.array(x,float),np.array(v,float); p=sum(MB[k]*np.array(U[k],float) for k in range(ng)); q=sum(MB[k]*np.array(C[k],float) for k in range(ng))
    for k in range(ng): p=p+(mn[k][:,None]*V[sl[k]]).sum(0); q=q+(mn[k][:,None]*X[sl[k]]).sum(0)
    return p,q
P0,Q0=books(x,v,C,U); a,B=pull(x,C); mx.eval(a,*B); dmin=1e9; tmin=0; hist=[]; nst=0; pmax=qmax=0.; track=[]; end=False
while not end:
    ST=[]
    for i in range(BLK):
        v=v+.5*h*a; U=[U[k]+.5*h*B[k] for k in range(ng)]; C=[C[k]+h*U[k] for k in range(ng)]; x=x+h*v
        v=friction(x,v,C,h); a,B=pull(x,C); v=v+.5*h*a; U=[U[k]+.5*h*B[k] for k in range(ng)]; ST.append((x,v,C,U))
    mx.eval(ST,a,B,capc[0])
    for s_ in ST:
        nst+=1; t=nst*hM; c=[np.array(q_,float) for q_ in s_[2]]; d=float(np.linalg.norm(c[1]-c[0])) if pair else 0; track.append((t,*c[0],*c[-1]))
        if pair:
            if d<dmin: dmin,tmin=d,t
            elif d>D0 and t>tmin+10: end=True
            if t>8000: end=True
        elif t>=1000*Tmax: end=True
        if end: x,v,C,U=s_; break
    if (nst//BLK)%12==0: p,q=books(x,v,C,U); pmax=max(pmax,np.linalg.norm(p-P0)); qmax=max(qmax,np.linalg.norm(q-Q0-P0*nst*h)); hist.append([t,round(d,1)])
p,q=books(x,v,C,U); pmax=max(pmax,np.linalg.norm(p-P0)); qmax=max(qmax,np.linalg.norm(q-Q0-P0*nst*h)); w=[np.array(q_,float)*(read not in "GMJ") for q_ in [np.zeros(3)]*ng]; C=[np.array(q_,float) for q_ in C]; U=[np.array(q_,float) for q_ in U]; R=[U[k]+w[k] for k in range(ng)]
o=dict(A,name=g("name",""),ft=ft,alpha=al,free=free,tied=[float(t_[-1]) for t_ in TIED],held=[float(mn[k][:NH[k]].sum()) for k in range(ng)],cap_share=float(capc[0])/(nst*ng*70*200),mode=mode,read=read,L=L,h=hM,seed=seed,n0=N0,n1=N1,nheld=NH,ns=2*ns,t=t,MT=[float(z) for z in MT],r_t=rt,sec=round(time.time()-t0,1))
X,V=np.array(x[N0+N1:],float)-C[0],np.array(v[N0+N1:],float); rr=np.linalg.norm(X,axis=1); XH=np.linalg.norm(np.array(x[sl[0]],float)-C[0],axis=1); r0=np.linalg.norm(xh,axis=1)
o["mass_ratio"]=[round(float(mh[XH<b].sum()/mh[r0<b].sum()),4) for b in (20,50,100,200)]
hr=np.linalg.norm(np.array(x[sh[0]],float)-C[0],axis=1); o["held_quantiles_now"]=[round(float(z),1) for z in np.quantile(hr,(.1,.5,.9,.99))] if NH[0] else []; o["held_quantiles_start"]=[round(float(z),1) for z in np.quantile(r0[:NH[0]],(.1,.5,.9,.99))] if NH[0] else []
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
print({k:o[k] for k in ("name","ft","alpha","cap_share","t","sec","mass_ratio","main","plain","los","mom_err","com_err")},{k:round(o[k],2) for k in ("d","vr","vt","vr_mom","vt_mom","dmin","r_t") if k in o},o.get("disc"),o["rate"],o["place_rate_20Myr"])
