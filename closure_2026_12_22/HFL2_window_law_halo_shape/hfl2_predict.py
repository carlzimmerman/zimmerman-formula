"""HFL2: predicted flattening per bin under the window law, brackets, words. python3 hfl2_predict.py TABLES.npz OUT.json
Everything but the law is HFL1's (masses, sizes, profiles, gas, tilts, estimator, brackets 1 to 6); the arithmetic of the averages is written out again here for five laws."""
import sys,os,json; import hfl2_window as W
import numpy as np, hfl1_template as TP, hfl1_tables as TB; TP.MUT=""
D1=os.path.join(W.HERE,"../HFL1_halo_flattening"); Z=np.load(sys.argv[1]); lX=np.log(Z["X"]); h=.67; LAW=["P","T(5.55)","T(178)","S-gauss","S-poisson"]; NL=len(LAW)
SZ=dict(red=[(.14,.63,2.1,10.2,.15),(.10,.63,1.9,10.3,.17),(.10,.67,2.0,10.5,.19)],blue=[(.17,.62,5.4,10.6,.17),(.18,.39,5.3,10.6,.17),(.16,.27,4.9,10.7,.17)]); VDW=dict(red=[(.60,.75),(.51,.73),(.44,.714)],blue=[(.852,.247),(.82,.235),(.788,.223)]); ED=dict(red=[10,10.5,11,11.5],blue=[9.5,10,10.5,11]); MH={}
for l in open(os.path.join(D1,"masses.tsv")):
    if l[0]!="#": q=l.split(); MH.setdefault((q[0],int(q[1])),[]).append((float(q[2]),float(q[3])))
def hist(t,z,m,dm=0): a=np.array(MH[t,z]); a=a[(a[:,0]>=ED[t][m])&(a[:,0]<ED[t][m+1])]; ok=np.isfinite(a[:,1])&(a[:,1]>0); v=np.interp(a[:,0],a[ok,0],a[ok,1]); return a[:,0]+dm,v/v.sum()
def size(t,z,lm,mode):
    if mode=="vdw": a,b=VDW[t][z]; return 10**(a+b*(lm-np.log10(5e10)))
    a,b,rp,mp,_=SZ[t][z]; x=10**(lm-mp); return rp*x**a*(.5*(1+x**6))**((b-a)/6)
QF=[.25,.4,.55,.7,.85]; tab=lambda name,n,qs: np.array([[Z[f"{name}|{i}|{q}"] for q in qs] for i in range(n)]); RT={v:tab(f"red|{v}",8,QF if v=="base" else [.4,.7]) for v in ("base","n6","n2.5","out1.5","out0.7")}; BT={v:tab(f"blue|{v}",6,[.2]) for v in [a+str(c) for a in ("base","long","nogas","out1.5","out0.7") for c in range(3)]}
gx,gw=np.polynomial.hermite_e.hermegauss(7); gw=gw/gw.sum(); q_=np.linspace(.03,.99,193); eps=(1-q_)/(1+q_); cut=(eps>=.05)&(eps<=.95); ci=(np.arange(400)+.5)/400; qi=np.sqrt(ci**2+.04*(1-ci**2)); ei=(1-qi)/(1+qi); cb=(ei>=.05)&(ei<=.95)
def weights(qm,qs):
    """average over seen axis ratios of A * ellipticity / (4 <ellipticity^2>), with A between the tabulated axis ratios taken as 1 - q^2 times a slowly changing factor"""
    P=np.exp(-.5*((q_-qm)/.18)**2)*cut; c=np.array([np.interp(q_,qs,np.eye(len(qs))[j]) for j in range(len(qs))]); return (c*(P*eps*(1-q_**2))).sum(1)/(4*(P*eps**2).sum())/(1-np.array(qs)**2)
def mix(f0,f1,u): return np.sign(f0)*np.exp((1-u)*np.log(abs(f0)+1e-30)+u*np.log(abs(f1)+1e-30)) if (f0*f1>0).all() else (1-u)*f0+u*f1
def model(t,z,m,foot,r,ups=1.,var="base",dsize=0.,mode="hsc",qm=.68,dm=0.):
    """r in kpc/h -> r S and r DeltaSigma (1e6 Msun/pc) of the galaxy with its halo, for each law"""
    sg=TB.SIG[foot]; lm,w=hist(t,z,m,dm); rp=np.asarray(r)/h*1e3; o=np.zeros((NL,2,len(rp)))
    if t=="red": qs=QF if var=="base" else [.4,.7]; Aq=np.einsum("tqlx,q->tlx",RT[var][:,:,:,0],weights(qm,qs)); D=RT[var][:,-1 if var!="base" else 3,:,1]; lt=np.log(TB.TR); g_=0.
    else: Aq=BT[var+str(m)][:,0,:,0]*((1-ci**2)*ei*cb).sum()/(4*(ei**2*cb).sum()); D=BT[var+str(m)][:,0,:,1]; lt=np.log(TB.TB); g_=0. if var=="nogas" else TB.FG[m]
    for a,b in zip(lm,w):
        Mb=10**a*(ups+g_); rM=np.sqrt(Mb/sg); x=np.log(rp/rM)
        for g,v in zip(gx,gw):
            y=np.clip(np.log(size(t,z,a,mode)*10**(SZ[t][z][4]*g+dsize)*1e3/rM),lt[0],lt[-1]); i=min(np.searchsorted(lt,y,"right")-1,len(lt)-2); u=(y-lt[i])/(lt[i+1]-lt[i])
            for l in range(NL):
                for j,Q in ((0,Aq),(1,D)): o[l,j]+=b*v*mix(np.interp(x,lX,Q[i,l]),np.interp(x,lX,Q[i+1,l]),u)
    return o*sg*rp/1e6
NM=["10.2-10.5","10.5-10.8","10.8-11.1","11.1-11.4"]; CE=np.array([10.31,10.63,10.95,11.25])
def seen(z,m,foot,r):
    """own light as measured around isolated red galaxies, the same flattening at all radii"""
    sg=TB.SIG[foot]; lm,w=hist("red",z,m); rp=np.asarray(r)/h*1e3; W_=weights(.68,[.4,.7]); V=[np.einsum("qlx,q->lx",np.array([Z[f"seen|{n}|{foot}|{q}"] for q in (.4,.7)])[:,:,0],W_) for n in NM]; o=np.zeros((NL,len(rp)))
    for a,b in zip(lm,w):
        i=int(np.clip(np.searchsorted(CE,a)-1,0,2)); u=(a-CE[i])/(CE[i+1]-CE[i])
        for l in range(NL): o[l]+=b*mix(*[np.interp(np.log(rp/np.sqrt(10**CE[k]/sg)),lX,V[k][l]) for k in (i,i+1)],u)
    return o*sg*rp/1e6
def word(fo,e,f,lo,hi):
    s,t=(fo-hi)/e,(lo-fo)/e; return "ON THE NUMBER" if abs(fo-f)<2*e else "SHORT" if s>=3 else "SHORT, FRAGILE" if s>=2 else "TOO FLAT" if t>=3 else "TOO FLAT, FRAGILE" if t>=2 else "WITHIN THE BRACKETS"
if __name__=="__main__":
    B=TP.load(); PR=TP.PR; OUT={}
    for foot in ("canonical","alt"):
        print("=== footing",foot); F={}
        for (t,z,m),b in B.items():
            r=b["r"]; base=model(t,z,m,foot,r); fit=lambda o:np.array([TP.fit(b,o[l])[0] for l in range(NL)]); fb=fit(base[:,0]); red=t=="red"
            V=dict(mass=(dict(ups=1.7),dict(ups=.8)),size=(dict(dsize=.1),dict(dsize=-.1)),light=(dict(var="n6"),dict(var="n2.5")) if red else (dict(var="long"),dict(var="nogas")),outer=(dict(var="out1.5"),dict(var="out0.7")),bin=(dict(dm=.1),dict(dm=-.1)))
            if red: V["shape"]=(dict(qm=.60),dict(qm=.75))
            up=np.zeros(NL); dn=np.zeros(NL); du=np.zeros(NL); dd=np.zeros(NL); bad=np.zeros(NL,bool); L={}
            for k,v in V.items():
                lg=lambda f: np.where(f*fb>0,np.log(np.maximum(f/fb,1e-9)),0); q_l=[fit(model(t,z,m,foot,r,**s)[:,0]) for s in v]; q=[lg(f) for f in q_l]; df=[f-fb for f in q_l]
                if k=="size": f=fit(model(t,z,m,foot,r,mode="vdw")[:,0]); q[0]=np.maximum(q[0],lg(f)); df[0]=np.maximum(df[0],f-fb)
                if k=="light" and red: f=fit(seen(z,m,foot,r)); q[0]=np.maximum(q[0],lg(f)); df[0]=np.maximum(df[0],f-fb)
                bad|=np.any([f*fb<=0 for f in q_l],axis=0); du+=np.maximum(np.maximum(df[0],df[1]),0)**2; dd+=np.minimum(np.minimum(df[0],df[1]),0)**2
                L[k]=q; up+=np.maximum(np.maximum(q[0],q[1]),0)**2; dn+=np.minimum(np.minimum(q[0],q[1]),0)**2
            F[t,z,m]=dict(f=fb,hi=np.where(bad,fb+np.sqrt(du),fb*np.exp(np.sqrt(up))),lo=np.where(bad,fb-np.sqrt(dd),fb*np.exp(-np.sqrt(dn))),base=base)          # where a variant changes sign, differences in place of ratios
            print(f"{t:4s} z{z} m{m}: measured {PR[t][z][m][0]:+.3f} +- {PR[t][z][m][1]:.3f} |"," | ".join(f"{n} {fb[l]:.3f} [{F[t,z,m]['lo'][l]:.3f}, {F[t,z,m]['hi'][l]:.3f}]" for l,n in enumerate(LAW)),"| brackets of P"," ".join(f"{k} {np.exp(v[0][0]):.2f}/{np.exp(v[1][0]):.2f}" for k,v in L.items()),"| round signal over measured, P at 60 kpc/h: %.2f"%np.interp(60,r,base[0,1]/b["D"]*1.))
        for t in ("red","blue"):
            for lab,cells in [(f"column {m} (log M* {ED[t][m]}-{ED[t][m+1]})",[(z,m) for z in range(3)]) for m in range(3)]+[("all",[(z,m) for z in range(3) for m in range(3)])]+([("all, z >= 0.4",[(z,m) for z in (1,2) for m in range(3)])] if t=="blue" else []):
                p=np.array([PR[t][z][m] for z,m in cells]); w=1/p[:,1]**2; fo=(w*p[:,0]).sum()/w.sum(); e=w.sum()**-.5
                for l,n in enumerate(LAW):
                    g=[(w*np.array([F[t,z,m][k][l] for z,m in cells])).sum()/w.sum() for k in ("f","lo","hi")]; wd=word(fo,e,*g); OUT[f"{foot}|{t}|{lab}|{n}"]=dict(obs=fo,err=e,pred=g[0],lo=g[1],hi=g[2],word=wd)
                    print(f"HFL2 {foot} {t} {lab:32s} {n:9s} measured {fo:.3f} +- {e:.3f}, law {g[0]:.3f} [{g[1]:.3f}, {g[2]:.3f}], measured minus law {(fo-g[0])/e:+.1f} errors, minus top of bracket {(fo-g[2])/e:+.1f}: {wd}")
        for l,n in enumerate(LAW):
            tot=[0,0]
            for m in range(3):
                S,T,s,e=[np.concatenate([x[B["red",z,m]["ok"]] for z,x in zip(range(3),v)]) for v in ([F["red",z,m]["base"][l,0] for z in range(3)],[B["red",z,m]["T"] for z in range(3)],[B["red",z,m]["s"] for z in range(3)],[B["red",z,m]["e"] for z in range(3)])]
                c=[(((s-(s*U/e**2).sum()/(U**2/e**2).sum()*U)/e)**2).sum() for U in (S,T)]; tot[0]+=c[0]; tot[1]+=c[1]; print(f"shape {foot} {n} column {m}: chi2 law's profile {c[0]:.1f}, template {c[1]:.1f}, points {len(s)}; law's profile wants height {(s*S/e**2).sum()/(S**2/e**2).sum():.2f} +- {(S**2/e**2).sum()**-.5:.2f} times the prediction")
            d=tot[0]-tot[1]; print(f"shape {foot} {n} all red: law {tot[0]:.1f}, template {tot[1]:.1f}:","FALLS LIKE THE LAW" if d<=-4 else "FLATTER IN RADIUS THAN THE LAW" if d>=4 else "NOT SETTLED")
    json.dump(OUT,open(sys.argv[2],"w"),indent=0)
