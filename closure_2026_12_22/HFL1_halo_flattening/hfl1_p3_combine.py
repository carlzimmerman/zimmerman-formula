"""HFL1 P3, last step: checks, the neighbours' part, words, and the shape of what is left. python3 hfl1_p3_combine.py cache/tables.npz cache/kernels.npz cache/align.npz cache/counts.npz [OUT.json]"""
import sys,os,json,warnings; warnings.filterwarnings("ignore")
import numpy as np; np.seterr(all="ignore")
TAB,KER,AL,CT=sys.argv[1:5]; JS=sys.argv[5] if len(sys.argv)>5 else None; sys.argv=[sys.argv[0],TAB]
import hfl1_template as TP, hfl1_predict as PD, hfl1_rest as RS
K=np.load(KER); A=np.load(AL); N=np.load(CT); H,NL,NS,EE,ME,DE=[A[k] for k in ("H","NL","NS","EE","ME","DE")]; VAR=list(A["VAR"]); H=H.astype("f8"); NP=int(A["NP"]); h=.67; DD,RO,MJ=K["DD"],K["RO"],K["MJ"]; dc=np.sqrt(DE[1:]*DE[:-1]); MC=.5*(ME[1:]+ME[:-1]); NM=len(MC); ar=(DE[1:]**2-DE[:-1]**2)/(2500.**2-1500.**2)
q=PD.q_; P=np.exp(-.5*((q-.68)/.18)**2)*PD.cut; e_=PD.eps; ib=np.clip(np.digitize(e_,EE)-1,0,len(EE)-2); GB=np.bincount(ib,P*e_,len(EE)-1)/(4*(P*e_**2).sum())                 # weight of an ellipticity bin: P eps / (4 <eps^2>) for the Euclid lenses
s95=(DE[:-1]>=90)&(DE[1:]<=760); X,Hc,Rc=N["X"],N["H"],N["R"]; hi=MC>11                                                                                                                                 # MC is baryons; blue neighbours carry gas only below 10^11 stars
def keep(c,t): return np.where(hi,{1:.90,4:.81,5:.94}[t],X[c,t][:,s95].sum(1)/X[c,0][:,s95].sum(1))
KEEP={"standard":1,"flip":1,"shuffle":1,"narrow":4,"wide":5}
def Wmat(c,var,sel=slice(None),stat=0):
    """per lens, in ellipticity bins: sum of cos 2(angle), corrected for the shear of unrelated foreground galaxies, divided by the kept share"""
    v=VAR.index(var); n=(NS if var=="shuffle" else NL)[c,sel].sum(0); w=H[v,stat,c][sel].sum(0)
    if stat==0 and var!="shuffle": w=w+H[v if var in ("narrow","wide") else 0,3,c][sel].sum(0)*np.clip(Rc[c,3][:,None]*ar/np.maximum(Hc[c,3],1e-9),0,1)[None]
    return w/n[:,None,None]/keep(c,KEEP[var])[None,:,None]
RF_=RO; RO=np.geomspace(30,420,100); XO=K["XO"]; SUBD=(np.arange(7)+.5)/7-.5; SUBR=((np.arange(5)+.5)/5-.5)*.174                                   # averages over the distance bin and over the paper's radial bin (its points are 0.174 apart in ln r)
def table(foot,rd,c):
    """K averaged over each distance bin and each radial bin; interpolated in ln d at fixed r / d, where it is smooth"""
    o=[]; rr=np.exp(np.log(RO)[None]+SUBR[:,None]).ravel(); lx=np.log(XO)
    for m in range(len(MJ)):
        v=np.array([K[f"{foot}|{c if rd=='SHARED FIELD' else -1}|{m}|{i}"].mean(0)*DD[i] for i in range(len(DD))]).astype("f8"); t=np.zeros((len(dc),2,len(RO)))
        for k in range(len(dc)):
            for u in SUBD:
                d=dc[k]*(DE[1]/DE[0])**u; i=int(np.clip(np.searchsorted(DD,d)-1,0,len(DD)-2)); w=(np.log(d)-np.log(DD[i]))/np.log(DD[i+1]/DD[i])
                for a in (0,1): t[k,a]+=((1-w)*np.interp(np.log(rr/d),lx,v[i,a])+w*np.interp(np.log(rr/d),lx,v[i+1,a])).reshape(len(SUBR),-1).mean(0)/d/len(SUBD)
        if rd=="SHARED FIELD": t[:,1]-=np.interp(np.log(RO),np.log(RF_),K[f"iso|{foot}|{c}"])
        o.append(t/10**(MJ[m]/2))
    return np.array(o)
TB={(f,rd,c):table(f,rd,c) for f in ("canonical","alt") for rd in ("SHARED FIELD","OWN HALOS") for c in range(3)}
def at(T,shift=0.,gas=0.):
    o=[]
    for m in MC: x=np.clip(m+shift+(gas if m>11 else 0.),MJ[0],MJ[-1]); i=min(int(np.searchsorted(MJ,x,"right"))-1,len(MJ)-2); u=(x-MJ[i])/(MJ[i+1]-MJ[i]); o.append(((1-u)*T[i]+u*T[i+1])*10**(x/2))
    return np.array(o)                                                                                                                                                               # mass, distance, (A, DeltaSigma), r
B=TP.load(); PR=TP.PR; rS=lambda b,s: np.interp(np.log(b["r"]/h),np.log(RO),s)*b["r"]/h*1e3/1e6; WT=np.array([[1/PR["red"][z][m][1]**2 for z in range(3)] for m in range(3)])
def fmat(c,T): return np.array([[[TP.fit(B["red",z,c],rS(B["red",z,c],T[m,d,0]))[0] for d in range(len(dc))] for m in range(NM)] for z in range(3)])                                          # the paper's fit is linear in the signal
def fnb(F,c,W): return np.einsum("b,bmd,zmd->z",GB,W,F)                                                                                                                             # one number per redshift bin
def over(F,var,stat=0,sel=slice(None),fac=None): v=np.array([fnb(F[c],c,Wmat(c,var,sel,stat)*(1 if fac is None else fac[c][None,:,None])) for c in range(3)]); col=(WT*v).sum(1)/WT.sum(1); return np.r_[col,(WT*v).sum()/WT.sum()]
def jk(f): v=np.array([f(np.arange(NP)!=p) for p in range(NP)]); return np.sqrt((NP-1)*v.var(0))
LAB=["column 0 (log M* 10-10.5)","column 1 (log M* 10.5-11)","column 2 (log M* 11-11.5)","all"]; ok=True
if __name__=="__main__":
    OUT={}; say=lambda n,g,t: (print(n,"PASS" if g else "FAIL",t),g)[1]; print("lenses",NL.sum((1,2)).astype(int),"patches",NP,"ellipticity weights",np.round(GB,3)); print("kept shares"); [print("  column",c,{v:np.round(keep(c,KEEP[v]),2).tolist() for v in ("standard","narrow","wide")}) for c in range(3)]
    nx=np.array([X[c,0] for c in range(3)]); al=[]                                                                                                                                        # alignment per true neighbour, for information
    for c in range(3):
        w=(H[0,0,c].sum((0,1))/NL[c].sum())/keep(c,1)[:,None]; g=(DE[:-1]>=40)&(DE[1:]<500); f_=(H[0,3,c].sum((0,1))*np.clip(Rc[c,3][:,None]*ar/np.maximum(Hc[c,3],1e-9),0,1)/NL[c].sum())/keep(c,1)[:,None]; ej=np.array([(np.delete(H[0,0,c],p,0).sum((0,1))/np.delete(NL[c],p,0).sum())[:,g].sum(1) for p in range(NP)]); ej=np.sqrt((NP-1)*ej.var(0))/keep(c,1)
        print(f"column {c}, 40 to 500 kpc, by neighbour mass {MC}: sum of cos 2(angle) per lens",np.round(w[:,g].sum(1),3),"+-",np.round(ej,3),"; shear term added",np.round(f_[:,g].sum(1),4),"; true neighbours per lens",np.round(nx[c][:,g].sum(1),2))
        a,b=w[:5,g].sum(),nx[c][:5,g].sum(); print(f"   all below 10^11.5: {a:.3f} for {b:.2f} neighbours, mean cos 2(angle) {a/b:.3f}, mean angle {45-18.24*2*a/b:.1f} degrees")
    F={(f,rd):[fmat(c,at(TB[f,rd,c])) for c in range(3)] for f in ("canonical","alt") for rd in ("SHARED FIELD","OWN HALOS")}
    # checks
    pl=A["PL"]; m=pl[:,0]/pl[:,1]; s=np.sqrt((pl[:,2]/pl[:,1]-m**2)/pl[:,1]); ok&=say("A4 planted 0.2:",np.all(abs(m-.2)<3*s),"returned "+", ".join(f"{a:.4f} +- {b:.4f}" for a,b in zip(m,s)))
    a5=A["A5"]; an=lambda v,k=slice(None): 45-18.24*2*a5[k,v,0].sum()/(a5[k,v,1].sum()-a5[k,v,2].sum())
    for v,n in ((0,"A5 mean angle of fainter neighbours"),(1,"   mutation, sign of e2 flipped")):
        g=an(v); e=np.sqrt((NP-1)*np.var([an(v,np.arange(NP)!=p) for p in range(NP)])); r=say(n,40<g<43.5,f"{g:.2f} +- {e:.2f} degrees"); ok&=(r if v==0 else not r)
    for rd in ("SHARED FIELD","OWN HALOS"):
        f=F["canonical",rd]; x=over(f,"standard",1); ex=jk(lambda k: over(f,"standard",1,k)); ok&=say(f"A2 cross, {rd}:",np.all(abs(x)<3*ex),"; ".join(f"{a:+.4f} +- {b:.4f}" for a,b in zip(x,ex)))
        x=over(f,"shuffle"); ex=jk(lambda k: over(f,"shuffle",0,k)); ok&=say(f"A3 shuffled shapes, {rd}:",np.all(abs(x)<3*ex),"; ".join(f"{a:+.4f} +- {b:.4f}" for a,b in zip(x,ex)))
        b0=over(f,"standard")
        for v in ("narrow","wide"): x=over(f,v); ex=jk(lambda k: over(f,v,0,k)-over(f,"standard",0,k)); ok&=say(f"A6 {v} window, {rd}:",np.all((abs(x-b0)<2*ex)|(abs(x/b0-1)<.15)),"; ".join(f"{a:.4f} against {b:.4f} (+- {c:.4f})" for a,b,c in zip(x,b0,ex)))
        x=over(f,"flip"); print(f"   for information, sign of e2 flipped, {rd}:",np.round(x,4))
    print("CHECKS",("ALL PASS" if ok else "NOT ALL PASS: no word counts")); OUT["checks"]=bool(ok)
    # neighbours' part and words
    own=json.load(open(os.path.join(PD.HERE,"hfl1_predict.json"))); miss=[]
    for c in range(3): n=nx[c][:,s95].sum(1); t=np.where(MC<10,n[2]*10**(-.3*(MC-MC[2])),n); miss.append(np.maximum(t/np.maximum(n,1e-6),1.) if True else 1)
    print("missing faint neighbours, factor by mass bin",[np.round(m,2).tolist() for m in miss]); NBR={}
    for foot in ("canonical","alt"):
        for rd in ("SHARED FIELD","OWN HALOS"):
            f0=F[foot,rd]; f=over(f0,"standard"); e=jk(lambda k: over(f0,"standard",0,k)); V={n:over([fmat(c,at(TB[foot,rd,c],s,g)) for c in range(3)],"standard") for n,s,g in (("stars x1.7",np.log10(1.7),0),("stars x0.8",np.log10(.8),0),("hot gas",0,np.log10(2.5)))}; V["missing"]=over(f0,"standard",fac=miss)
            up=np.sqrt(np.log(1.3)**2+np.log(1/.85)**2+sum(np.log(np.maximum(V[n]/f,1))**2 for n in ("stars x1.7","hot gas","missing"))); dn=np.sqrt(np.log(.7)**2+np.log(1.15)**2+np.log(np.minimum(V["stars x0.8"]/f,1))**2); fh,fl=f*np.exp(up),f*np.exp(-dn); NBR[foot,rd]=(f,e)
            for n in range(4):
                print(f"NEIGHBOURS {foot} {rd:12s} red {LAB[n]:26s} f_nb {f[n]:+.4f} +- {e[n]:.4f} [{fl[n]:+.4f}, {fh[n]:+.4f}] | "+", ".join(f"{k} {v[n]/f[n]:.2f}" for k,v in V.items()))
                for law in ("FLAT-A","ROUND"):
                    o=own[f"{foot}|red|{LAB[n]}|{law}"]; ol=o["pred"]*np.exp(-np.hypot(np.log(o["pred"]/o["lo"]),np.log(.8))); t=o["pred"]+f[n]; T=t+np.hypot(o["hi"]-o["pred"],fh[n]-f[n]); l=t-np.hypot(o["pred"]-ol,f[n]-fl[n]); ee=np.hypot(o["err"],e[n]); D=(o["obs"]-t)/ee; a,b=(o["obs"]-T)/ee,(l-o["obs"])/ee
                    word="NO POWER" if e[n]>.05 else "ON THE NUMBER" if abs(D)<2 else "STILL SHORT" if a>=3 else "STILL SHORT, FRAGILE" if a>=2 else "TOO MUCH" if b>=3 else "TOO MUCH, FRAGILE" if b>=2 else "WITHIN THE BRACKETS"
                    head="*" if (law,rd) in (("FLAT-A","SHARED FIELD"),("ROUND","OWN HALOS")) else " "; OUT[f"{foot}|{rd}|{LAB[n]}|{law}"]=dict(obs=o["obs"],eobs=o["err"],own=o["pred"],nb=f[n],enb=e[n],lo=l,hi=T,word=word); print(f" {head} P3 {foot} {law:6s} + {rd:12s} red {LAB[n]:26s} measured {o['obs']:.3f} +- {o['err']:.3f}; own {o['pred']:.3f} + neighbours {f[n]:.3f} = {t:.3f} [{l:.3f}, {T:.3f}]; measured minus sum {D:+.1f} errors -> {word}")
    # what is left
    RF,L=RS.RF,RS.L
    for foot in ("canonical","alt"):
        for law,rd in (("FLAT-A","SHARED FIELD"),("ROUND","OWN HALOS")):
            T_=[at(TB[foot,rd,c]) for c in range(3)]; SM=[np.einsum("b,mdr->bmdr",GB,T_[c][:,:,0]) for c in range(3)]; own_={(z,c):PD.model("red",z,c,foot,RF) for z in range(3) for c in range(3)}; Do={}
            nc=[np.where(hi[:,None],X[c,1]/.90,X[c,0]) for c in range(3)]; DN=[np.einsum("md,mdr->r",nc[c],T_[c][:,:,1]) for c in range(3)]; TX={}
            for z in range(3):
                for c in range(3):
                    b=B["red",z,c]; a=b["all"]; k=(a[:,0]>28)&(a[:,0]<800); cf=np.polyfit(np.log(a[k,0]),np.log(a[k,3]),4); lo=np.log(31.); sl=np.polyval(np.polyder(cf),lo); d_=np.exp(np.where(L>lo,np.polyval(cf,L),np.polyval(cf,lo)+sl*(L-lo))); pf=np.polyfit(np.log(RO/100),DN[c]*RO/100,5); dn=np.polyval(pf,np.log(np.clip(RF/h,RO[0],RO[-1])/100))/np.clip(RF/h,RO[0],RO[-1])*100*np.minimum(1,(RF/h/RO[0])**2)/h; do=own_[z,c][0,1]/RF*1e3; dx=d_-do-dn; dx=np.where(RF<31,np.maximum(dx,0),dx); TX[z,c]=(np.interp(np.log(b["r"]),L,RS.T_of(dx))*b["r"]/1e3,[float(np.interp(np.log(r),L,y/d_)) for r in (50.,100.,180.) for y in (do,dn)])
            def left(sel):
                r=[]
                for c in range(3):
                    s=np.einsum("bmd,bmdr->r",Wmat(c,"standard",sel),SM[c])
                    for z in range(3): b=B["red",z,c]; S=b["s"]-np.interp(np.log(b["r"]),L,own_[z,c][PD.LAW[law],0])-rS(b,s); w=b["ok"]/b["e"]**2; S=np.where(b["ok"],S,0); t=TX[z,c][0]; n=(w*t**2).sum(); r.append(((w*S*t).sum()/n,n**-.5))
                r=np.array(r).reshape(3,3,2); w=1/r[...,1]**2; return np.r_[(w*r[...,0]).sum(1)/w.sum(1),(w*r[...,0]).sum()/w.sum()],np.r_[w.sum(1)**-.5,w.sum()**-.5]
            f,e=left(slice(None)); ej=jk(lambda k: left(k)[0]); et=np.hypot(e,ej)
            for n in range(4): word="NO POWER" if et[n]>.1 else "ELONGATED" if f[n]-.1>=3*et[n] else "ELONGATED, FRAGILE" if f[n]-.1>=2*et[n] else "ROUND ENOUGH" if f[n]-.1<=et[n] else "NOT SETTLED"; OUT[f"left|{foot}|{law}|{rd}|{LAB[n]}"]=dict(f=f[n],e=et[n],word=word); print(f"   LEFT {foot} {law} + {rd} red {LAB[n]:26s} f_x {f[n]:+.2f} +- {et[n]:.2f} -> {word}"+("" if n==3 else " | own / neighbours share of the round signal at 50, 100, 180 kpc/h: "+"; ".join("z%d "%z+" ".join(f"{TX[z,n][1][2*i]:.2f}/{TX[z,n][1][2*i+1]:.2f}" for i in range(3)) for z in range(3))))
    if JS: json.dump(OUT,open(JS,"w"),indent=0)
