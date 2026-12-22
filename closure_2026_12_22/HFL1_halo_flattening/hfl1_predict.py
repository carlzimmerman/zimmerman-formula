"""HFL1: predicted flattening f per bin, brackets, words P1 and P2. python3 hfl1_predict.py cache/tables.npz"""
import sys,os,json,warnings; warnings.filterwarnings("ignore")
import numpy as np
import hfl1_template as TP, hfl1_tables as TB
HERE=os.path.dirname(os.path.abspath(__file__)); Z=np.load(sys.argv[1]); X=Z["X"]; lX=np.log(X); h=.67; LAW={"FLAT-A":0,"FLAT-Q":1,"ROUND":2}
SZ=dict(red=[(.14,.63,2.1,10.2,.15),(.10,.63,1.9,10.3,.17),(.10,.67,2.0,10.5,.19)],blue=[(.17,.62,5.4,10.6,.17),(.18,.39,5.3,10.6,.17),(.16,.27,4.9,10.7,.17)]); VDW=dict(red=[(.60,.75),(.51,.73),(.44,.714)],blue=[(.852,.247),(.82,.235),(.788,.223)])  # HSC Table 5; vdW14 Table 1 (z = 0.25 and 0.75) brought to z = 0.3, 0.5, 0.7
ED=dict(red=[10,10.5,11,11.5],blue=[9.5,10,10.5,11]); MH={}
for l in open(os.path.join(HERE,"masses.tsv")):
    if l[0]!="#": q=l.split(); MH.setdefault((q[0],int(q[1])),[]).append((float(q[2]),float(q[3])))
def hist(t,z,m,shift=0):
    a=np.array(MH[t,z]); a=a[(a[:,0]>=ED[t][m])&(a[:,0]<ED[t][m+1])]; ok=np.isfinite(a[:,1])&(a[:,1]>0); v=np.interp(a[:,0],a[ok,0],a[ok,1]); return a[:,0]+shift,v/v.sum()
def size(t,z,lm,mode):
    if mode=="vdw": a,b=VDW[t][z]; return 10**(a+b*(lm-np.log10(5e10)))
    a,b,rp,mp,_=SZ[t][z]; x=10**(lm-mp); return rp*x**a*(.5*(1+x**6))**((b-a)/6)
def tab(name,n,qs):
    return np.array([[Z[f"{name}|{i}|{q}"] for q in qs] for i in range(n)])          # t, q, law, (A, DeltaSigma), X
QF=[.25,.4,.55,.7,.85]; RT={v:tab(f"red|{v}",8,QF if v=="base" else [.4,.7]) for v in ("base","n6","n2.5","out1.5","out0.7","efe")}; BT={v:tab(f"blue|{v}",6,[.2]) for v in [a+str(c) for a in ("base","long","nogas","efe","out1.5","out0.7") for c in range(3)]}
gx,gw=np.polynomial.hermite_e.hermegauss(7); gw=gw/gw.sum(); q_=np.linspace(.03,.99,193); eps=(1-q_)/(1+q_); cut=(eps>=.05)&(eps<=.95); ci=(np.arange(400)+.5)/400; qi=np.sqrt(ci**2+.04*(1-ci**2)); ei=(1-qi)/(1+qi); cb=(ei>=.05)&(ei<=.95)
def model(t,z,m,foot,r,ups=1.,var="base",dsize=0.,mode="hsc",qm=.68,dm=0.):
    """r in kpc/h -> r S and r DeltaSigma (1e6 Msun/pc) of the galaxy's own mass, for the three laws"""
    sg=TB.SIG[foot]; lm,w=hist(t,z,m,dm); rp=np.asarray(r)/h*1e3; o=np.zeros((3,2,len(rp))); sc=SZ[t][z][4]
    if t=="red":
        T=RT[var]; qs=np.array(QF if var=="base" else [.4,.7]); P=np.exp(-.5*((q_-qm)/.18)**2)*cut; B=T[:,:,:,0]/(1-qs**2)[None,:,None,None]; c=np.array([np.interp(q_,qs,np.eye(len(qs))[j]) for j in range(len(qs))]); W=(c*(P*eps*(1-q_**2))).sum(1)/(4*(P*eps**2).sum()); Aq=np.einsum("tqlx,q->tlx",B,W); D=T[:,-1 if var!="base" else 3,:,1]; lt=np.log(TB.TR); fg=0.
    else:
        T=BT[var+str(m)]; W=((1-ci**2)*ei*cb).sum()/(4*(ei**2*cb).sum()); Aq=T[:,0,:,0]*W; D=T[:,0,:,1]; lt=np.log(TB.TB); fg=0. if var=="nogas" else TB.FG[m]
    for a,b in zip(lm,w):
        Mb=10**a*ups*(1+fg) if t=="red" else 10**a*(ups+fg); rM=np.sqrt(Mb/sg); x=np.log(rp/rM)
        for g,v in zip(gx,gw):
            y=np.clip(np.log(size(t,z,a-dm*0,mode)*10**(sc*g+dsize)*1e3/rM),lt[0],lt[-1]); i=min(np.searchsorted(lt,y,"right")-1,len(lt)-2); u=(y-lt[i])/(lt[i+1]-lt[i])
            for l in range(3):
                for j,Q in ((0,Aq),(1,D)):
                    f0,f1=np.interp(x,lX,Q[i,l]),np.interp(x,lX,Q[i+1,l]); o[l,j]+=b*v*(np.sign(f0)*np.exp((1-u)*np.log(abs(f0)+1e-30)+u*np.log(abs(f1)+1e-30)) if (f0*f1>0).all() else (1-u)*f0+u*f1)
    return o*sg*rp/1e6
NAMES=["10.2-10.5","10.5-10.8","10.8-11.1","11.1-11.4"]; CEN=np.array([10.31,10.63,10.95,11.25])
def seen(z,m,foot,r):
    """own light as measured around isolated red galaxies, same flattening at all radii"""
    sg=TB.SIG[foot]; lm,w=hist("red",z,m); rp=np.asarray(r)/h*1e3; P=np.exp(-.5*((q_-.68)/.18)**2)*cut; qs=np.array([.4,.7]); c=np.array([np.interp(q_,qs,np.eye(2)[j]) for j in range(2)]); W=(c*(P*eps*(1-q_**2))).sum(1)/(4*(P*eps**2).sum()); o=np.zeros((3,len(rp)))
    V=[]
    for n,a in zip(NAMES,CEN): T=np.array([Z[f"seen|{n}|{foot}|{q}"] for q in (.4,.7)])[:,:,0]/(1-qs**2)[:,None,None]; V.append(np.einsum("qlx,q->lx",T,W)*np.sqrt(1.)); 
    for a,b in zip(lm,w):
        i=int(np.clip(np.searchsorted(CEN,a)-1,0,2)); u=(a-CEN[i])/(CEN[i+1]-CEN[i])
        for l in range(3):
            f=[np.interp(np.log(rp/np.sqrt(10**CEN[k]/sg)),lX,V[k][l]) for k in (i,i+1)]; o[l]+=b*np.exp((1-u)*np.log(abs(f[0])+1e-30)+u*np.log(abs(f[1])+1e-30))
    return o*sg*rp/1e6
if __name__=="__main__":
    B=TP.load(); PR=TP.PR; OUT={}
    for foot in ("canonical","alt"):
        print("=== footing",foot); F={}
        for (t,z,m),b in B.items():
            r=b["r"]; R={}; base=model(t,z,m,foot,r); fb=np.array([TP.fit(b,base[l,0])[0] for l in range(3)]); V={}
            V["mass"]=(dict(ups=1.7),dict(ups=.8)); V["size"]=(dict(dsize=.1),dict(dsize=-.1)); V["light"]=((dict(var="n6"),dict(var="n2.5")) if t=="red" else (dict(var="long"),dict(var="nogas"))); V["outer"]=(dict(var="out1.5"),dict(var="out0.7")); V["shape"]=((dict(qm=.60),dict(qm=.75)) if t=="red" else (dict(),dict())); V["bin"]=(dict(dm=.1),dict(dm=-.1)); V["efe"]=(dict(),dict(var="efe"))
            up=np.zeros(3); dn=np.zeros(3); L={}
            for k,(a,c) in V.items():
                q=[np.log(np.array([TP.fit(b,model(t,z,m,foot,r,**s)[l,0])[0] for l in range(3)])/fb) if s else np.zeros(3) for s in (a,c)]
                if k=="size": q[0]=np.maximum(q[0],np.log(np.array([TP.fit(b,model(t,z,m,foot,r,mode="vdw")[l,0])[0] for l in range(3)])/fb))
                if k=="light" and t=="red": s=np.log(np.array([TP.fit(b,seen(z,m,foot,r)[l])[0] for l in range(3)])/fb); L["seen light"]=s; q[0]=np.maximum(q[0],s)
                L[k]=q; up+=np.maximum(np.maximum(q[0],q[1]),0)**2; dn+=np.minimum(np.minimum(q[0],q[1]),0)**2
            F[t,z,m]=dict(f=fb,hi=fb*np.exp(np.sqrt(up)),lo=fb*np.exp(-np.sqrt(dn)),L=L,base=base)
            print(f"{t:4s} z{z} m{m}: measured {PR[t][z][m][0]:+.3f} +- {PR[t][z][m][1]:.3f} |"," | ".join(f"{n} {fb[l]:.4f} [{F[t,z,m]['lo'][l]:.4f}, {F[t,z,m]['hi'][l]:.4f}]" for n,l in LAW.items()),"| brackets FLAT-A"," ".join(f"{k} {np.exp(v[0][0]):.2f}/{np.exp(v[1][0]):.2f}" if isinstance(v,list) else f"{k} {np.exp(v[0]):.2f}" for k,v in L.items()))
        for t in ("red","blue"):
            for lab,cells in [(f"column {m} (log M* {ED[t][m]}-{ED[t][m+1]})",[(z,m) for z in range(3)]) for m in range(3)]+[("all",[(z,m) for z in range(3) for m in range(3)])]+([("all, z >= 0.4",[(z,m) for z in (1,2) for m in range(3)])] if t=="blue" else []):
                p=np.array([PR[t][z][m] for z,m in cells]); w=1/p[:,1]**2; fo=(w*p[:,0]).sum()/w.sum(); e=w.sum()**-.5
                for n,l in LAW.items():
                    g=[(w*np.array([F[t,z,m][k][l] for z,m in cells])).sum()/w.sum() for k in ("f","lo","hi")]; d=(fo-g[2])/e; u=(g[1]-fo)/e
                    word="SHORT" if d>=3 else "SHORT, FRAGILE" if d>=2 else "TOO FLAT" if u>=3 else "TOO FLAT, FRAGILE" if u>=2 else "ENOUGH"
                    OUT[f"{foot}|{t}|{lab}|{n}"]=dict(obs=fo,err=e,pred=g[0],lo=g[1],hi=g[2],word=word); print(f"P1 {foot} {t} {lab:32s} {n:7s} measured {fo:.3f} +- {e:.3f}, law {g[0]:.4f} [{g[1]:.4f}, {g[2]:.4f}], short by {(fo-g[0])/e:+.1f} errors, at the top of the bracket {d:+.1f}: {word}")
        # radial shape, red
        for n,l in list(LAW.items())[:2]:
            tot=[0,0]; 
            for m in range(3):
                S,T,s,e=[np.concatenate([x[B["red",z,m]["ok"]] for z,x in zip(range(3),v)]) for v in ([F["red",z,m]["base"][l,0] for z in range(3)],[B["red",z,m]["T"] for z in range(3)],[B["red",z,m]["s"] for z in range(3)],[B["red",z,m]["e"] for z in range(3)])]
                c=[(((s-(s*U/e**2).sum()/(U**2/e**2).sum()*U)/e)**2).sum() for U in (S,T)]; al=(s*S/e**2).sum()/(S**2/e**2).sum(); ae=(S**2/e**2).sum()**-.5; tot[0]+=c[0]; tot[1]+=c[1]; print(f"shape {foot} {n} column {m}: chi2 law's profile {c[0]:.1f}, template {c[1]:.1f}, points {len(s)}; law's profile wants height {al:.1f} +- {ae:.1f} times the prediction")
            d=tot[0]-tot[1]; print(f"shape {foot} {n} all red: law {tot[0]:.1f}, template {tot[1]:.1f}:","FALLS LIKE THE LAW" if d<=-4 else "FLATTER IN RADIUS THAN THE LAW" if d>=4 else "NOT SETTLED")
    json.dump(OUT,open(os.path.join(HERE,"hfl1_predict.json"),"w"),indent=0)
