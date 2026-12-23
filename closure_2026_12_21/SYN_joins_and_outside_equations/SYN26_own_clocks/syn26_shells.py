"""SYN26 T2 and T4: halos made of several clocks. Rules ../FROZEN_CRITERIA_SYN26.md.
python3 -B syn26_shells.py known | t2 <footing> <n clocks> <Msun> | t4 <footing> <way B/C/F> <a of exp(-a z)> <main, half, few, draw, sab; no vote: turn = turning motion 0.4 to 0.9, lean = half the charge falls in> <Msun> | share
Footings never pooled; kappa = 1/2 FITTED; shells follow a field component, never a particle."""
import os,sys,json,ctypes as ct,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN25_holder_equation"); os.environ.setdefault("SYN25_SCRATCH",os.environ["SYN26_SCRATCH"]+"/../syn25")
from syn25_shells import G,A0,TU,GAL,matter,law,rest,start
lib=ct.CDLL(os.environ["SYN26_SCRATCH"]+"/"+os.environ.get("SYN26_LIB","shells26b.dylib")); P=np.ctypeslib.ndpointer(float,flags="C"); PI=np.ctypeslib.ndpointer(np.int32,flags="C"); D=ct.c_double; I=ct.c_int
lib.run.argtypes=[I,P,P,P,P,PI,P,D,D,D,D,I,D,D,D,D,I,I,P,P,D,I,P]
def go(r,u,J,m,c,ts,M,ft,alpha,way,t0,tend,R,out=.1,H=20,eta=.03,sgn=1.,seed=1):
    a,_=matter(M,GAL[M][0]); R=np.ascontiguousarray(R,float); nr=len(R); O=np.zeros((int((tend-t0)/out)+3,2*nr+5)); z=[np.ascontiguousarray(q,float).copy() for q in (r,u,J,m)]; c=np.ascontiguousarray(c,np.int32).copy(); L=np.zeros(4*len(r)); k=lib.run(len(r),*z,c,np.ascontiguousarray(ts,float)/TU,M,a,A0[ft],alpha,way,sgn,t0/TU,tend/TU,out/TU,H,nr,R,O.ravel()if 0 else O.reshape(-1),eta,seed,L); O=O[:k]; O[:,0]*=TU; return O,z,c,L.reshape(-1,4)
def pull(M,ft,R,Q): Mb=matter(M,GAL[M][0])[1](R); y=G*Mb/R**2; return np.log10(G*(Mb+Q)/R**2/law(y,A0[ft]))
def judge(O,M,ft,R,last=1.):
    k=O[:,0]>O[-1,0]-last-1e-6; d=pull(M,ft,R,O[k,1:9]); return np.log10((10**d).mean(0)),np.ptp(d,axis=0)/2
def t2(ft,n,Ms=GAL,N=1500,H=20):
    if n==10: N,H=3000,10
    out=[]
    for M in Ms:
        for k in "AC":
            r,u,J,m,re=start(k,M,ft,N); R=np.geomspace(2.,.8*re,8); O,*_=go(r,u,J,m,np.arange(N)%n,0*r,M,ft,10.,0,0.,8.,R,H=H); d,s=judge(O,M,ft,R); ok=bool(abs(d).max()<=.1 and s.max()<=.1); K=.5*(m*(u*u+(J/r)**2)).sum(); e=O[:,17]+O[:,18]; out.append(dict(M=M,start=k,n=n,ok=ok,d=d.round(3).tolist(),swing=s.round(3).tolist(),energy_miss=float(abs(e-e[0]).max()/K))); print("T2",ft,"clocks",n,f"{M:.0e}",k,"LAW" if ok else "no",d.round(2),"swing",s.max().round(2),"energy",f"{out[-1]['energy_miss']:.1e}",flush=True)
    json.dump(out,open(f"{HERE}/parts/t2_{ft}_{n}_{format(list(Ms)[0],'.0e')}.json","w"))
def cosmic(z,H0=70.,Om=.3): return 2/(3*np.sqrt(1-Om))*np.arcsinh(np.sqrt((1-Om)/Om)*(1+z)**-1.5)*977.7922/H0
SHARE={1e9:60.,2e10:39.,1e11:39.}
def t4(ft,way,a=.75,opt="",N=1500,Ms=(1e9,2e10,1e11)):
    out=[]; eta=.015 if opt=="half" else .03; N=N//2 if opt=="few" else N
    for M in Ms:
        Qt=SHARE[M]*M*(.5 if opt=="lean" else 1.); q=(np.arange(N)+.5)/N; tc=cosmic(np.log(1/q)/a); tta=tc/2/TU; Mi=M+q*Qt; rta=(8*G*Mi*tta**2/np.pi**2)**(1/3); g=np.random.default_rng(3 if opt!="draw" else 4); lam=g.uniform(*((.4,.9) if opt=="turn" else (.05,.4)),N); J=lam*np.sqrt(G*Mi*rta); m=np.full(N,Qt/N); c=np.where(np.arange(N)<max(.01*N,8),0,-1); re=rest(M,GAL[M][0],GAL[M][1]*M,A0[ft],N)[1]; R=np.geomspace(2.,.8*re,8); t0=float(tta[0]*TU)*.99; T=float(cosmic(0.))
        O,z,c2,L=go(rta,0*rta,J,m,c,tta*TU,M,ft,10.,dict(B=0,C=1,F=2)[way],t0,T,R,eta=eta,sgn=-1. if opt=="sab" else 1.); d,s=judge(O,M,ft,R); Qa,Qj=O[-5:,1:9].mean(0),O[-5:,9:17].mean(0); L=L[L[:,0]>0]; K=G*M*M*GAL[M][1]/rest(M,GAL[M][0],GAL[M][1]*M/2,A0[ft],N)[1]; e=O[:,17]+O[:,18]-O[:,19]; ok=bool(abs(d).max()<=.1 and s.max()<=.1)
        out.append(dict(M=M,way=way,a=a,opt=opt,R=R.round(2).tolist(),law=ok,d=d.round(3).tolist(),swing=s.round(3).tolist(),joined_over_matter=float(O[-1,20]/M),loose_inside_over_matter=((Qa-Qj)/M).round(3).tolist(),joined_inside_over_matter=(Qj/M).round(3).tolist(),lost_erg=float(O[-1,18]*1.989e43),supplied_erg=float(O[-1,19]*1.989e43),books=float(abs(e-e[0]).max()/max(O[-1,18],O[-1,19],K)),within_068=bool(abs(d).max()<=.068)))
        x=out[-1]; print("T4",ft,way,a,opt,f"{M:.0e}","LAW" if ok else "no",d.round(2),"swing",s.max().round(2),"joined/matter",round(x["joined_over_matter"],1),"loose inside/matter",np.round(x["loose_inside_over_matter"],1),"lost %.1e supplied %.1e erg"%(x["lost_erg"],x["supplied_erg"]),"books",round(x["books"],3),flush=True)
    json.dump(out,open(f"{HERE}/parts/t4_{ft}_{way}_{a}{opt}{'_' + format(Ms[0],'.0e') if len(Ms)==1 else ''}.json","w"))
def known():
    for ft in A0:                                                   # a loose shell falling from rest round a point-like mass takes the textbook time
        M=2e10; r0=100.; z=np.zeros(1); a,_=matter(M,GAL[M][0]); f=lambda t:lib
        r=np.array([r0]); O,q,c,L=go(r,z,z,np.array([1.]),np.array([-1]),z,M,ft,0.,0,0.,8.,np.geomspace(2,80,8),out=.001); y=O[:,1:9]; tt=[float(O[np.flatnonzero(y[:,j]>.5)[0],0]) for j in (7,5,3)]; R=np.geomspace(2,80,8)[[7,5,3]]; x=np.linspace(0,np.pi/2,20001); pred=[]
        for b in R: s=np.linspace(0,1,200001)[1:]; rr=r0-(r0-b)*s*s; v=np.sqrt(2*G*M*(1/(rr+a)-1/(r0+a))); pred.append(float(((r0-b)*2*s/v).mean()*TU))
        print("FALL",ft,np.round(tt,3),"textbook",np.round(pred,3),"PASS" if max(abs(np.array(tt)/pred-1))<.01 else "FAIL",flush=True)
def share():
    """how much charge of another clock may lie inside before the pull leaves the law by 0.068 dex: held charge rests on the law for matter + foreign charge"""
    out={}
    for ft in A0:
        for y in (.003,.01,.03,.1,.3,1.):
            f=np.linspace(0,3,30001); d=np.log10(law(y*(1+f),1.)/law(y,1.)); k=int(np.searchsorted(d,.068)); X=law(y,1.)/y-1; out[f"{ft} {y}"]=(float(f[k]),float(X),float(f[k]/(X+f[k]))); print("SHARE",ft,"ordinary pull/a0",y,"foreign charge over matter at most",round(f[k],2),"law's own charge over matter",round(X,1),"share",round(f[k]/(X+f[k]),3))
    json.dump(out,open(f"{HERE}/parts/share.json","w"))
if __name__=="__main__":
    a=sys.argv[1:]
    if a[0]=="known": known()
    if a[0]=="share": share()
    if a[0]=="t2": t2(a[1],int(a[2]),(float(a[3]),))
    if a[0]=="t4": t4(a[1],a[2],float(a[3]),"" if a[4]=="main" else a[4],Ms=(float(a[5]),))
    if a[0]=="books":                                                # everything in one clock from the start, no lining-up: energy kept (own field below a0 at the start)
        for ft in A0:
            for M in GAL:
                r,u,J,m,re=start("C",M,ft,1500); O,*_=go(r,u,J,m,np.zeros(1500,int),0*r,M,ft,0.,0,0.,4.,np.geomspace(2.,.8*re,8)); K=.5*(m*(u*u+(J/r)**2)).sum(); d=float(abs(O[:,17]-O[0,17]).max()/K); print("KEPT",ft,f"{M:.0e}","largest change of energy over heat",f"{d:.1e}","PASS" if d<.02 else "FAIL",flush=True)
