"""Second program, step 4: made-up skies. Hidden stars of the record's population, light centre followed over each star's own visits, own finder, real noise (block sign turns). No real bend or real speed is read here.
 python3 -B s2_sky.py ruwe | python3 -B s2_sky.py KIND first last      KIND none C slow30 LO HI   -> sky_KIND_first.npz
Choices: noise turned by blocks is short of bend power (it lost 9 numbers), so a random bend is added until the middle D of the sky is that of the real stars; Gaia's RUWE from my own scatter of single CCD positions, tied to the real RUWE by a slope per brightness (s2_ruwe.py)."""
from s2_lib import *
sys.path.insert(0,os.path.join(ROOT,"closure_2026_12_05/DR4RW1_ruwe_model_recalibrated_on_dr4")); sys.path.insert(0,os.path.join(ROOT,"closure_2026_12_24/WBM11_what_makes_them_fast"))
import rw1_comp as R, wbm11_lib as WL
A=load(); X=design(A); G=A["S_phot_g_mean_mag"]; b=bins(G); n,m=A["ok"].shape; I,J_=A["i"],A["j"]; S={k:v for k,v in np.load(os.path.join(OUT,"stars.npz")).items() if k in ("s","use","r","cb","k","kt","S2med","own")}
def slopes():
    """(RUWE^2 - 1) against (own^2 - 1), by brightness: slope through the middles of stars with a large own scatter"""
    x,y=S["own"]**2-1,A["S_ruwe"]**2-1; return np.array([np.sum(x[q]*y[q])/np.sum(x[q]**2) for q in [(b==i)&(x>.3)&(x<2) for i in range(10)]])
if sys.argv[1]=="ruwe": print("slope of Gaia's RUWE^2 on own scatter^2 by brightness",np.round(slopes(),2)); sys.exit()
SL=np.load(os.path.join(OUT,"ruwe_slope.npy"))[b]; P=WL.load("U"); pr=A["pair"]; P={k:v[pr] for k,v in P.items() if isinstance(v,np.ndarray) and len(v)==7386}; sky=np.load(os.path.join(ROOT,"_external_data/wbm5/sky_nohidden.npz")); POOL={k:sky["U|"+k][:,pr].astype(float) for k in ("N","B_canonical","B_alt")}
dist=np.zeros(n); sep=np.zeros(n)
for x in (I,J_): dist[x]=P["d"]; sep[x]=P["sep"]*1e3
MG=G-5*np.log10(dist/10); IV=S["use"]/(A["e"]**2+S["s"][:,None]**2); Nc=(A["n"]*A["ok"]).sum(1); cores=[A["S_ruwe"][(b==i)&(A["S_ruwe"]<np.quantile(A["S_ruwe"][b==i],.9))] for i in range(10)]; LB=np.linalg.cholesky(S["cb"])
_g=np.linspace(-1,16,1701); _x=np.log(np.geomspace(.08,3,2000)); _mg=R.mg_of_mass_ext(np.exp(_x)); _o=np.argsort(_mg); mass=lambda M:np.exp(np.interp(M,_mg[_o],_x[_o]))

def wobble(C,q):
    """light centre's offsets along the scan for orbit size 1, stars q, at their own visits; and separation at the middle"""
    e,ci,Om,om,M0,Pp=(C[k] for k in ("e","ci","Om","om","M0","Pyr")); a1=np.cos(om)*np.cos(Om)-np.sin(om)*np.sin(Om)*ci; b1=np.cos(om)*np.sin(Om)+np.sin(om)*np.cos(Om)*ci; f1=-np.sin(om)*np.cos(Om)-np.cos(om)*np.sin(Om)*ci; g1=-np.sin(om)*np.sin(Om)+np.cos(om)*np.cos(Om)*ci
    def at(t):
        M=np.mod(M0[:,None]+2*np.pi*t/Pp[:,None]+np.pi,2*np.pi)-np.pi; E=M+e[:,None]*np.sin(M)/(1-np.sin(M+e[:,None])+np.sin(M))
        for _ in range(8): E=E-np.clip((E-e[:,None]*np.sin(E)-M)/(1-e[:,None]*np.cos(E)),-1,1)
        x,y=np.cos(E)-e[:,None],np.sqrt(1-e[:,None]**2)*np.sin(E); return b1[:,None]*x+g1[:,None]*y,a1[:,None]*x+f1[:,None]*y
    x,y=at(A["t"][q]); u,v=at(np.zeros((len(q),1))); return np.where(A["ok"][q],x*A["s"][q]+y*A["c"][q],0),np.hypot(u,v)[:,0]

def draw(q,g,pop,slow):
    """hidden stars for the stars q: along-scan path (mas), false motion, true mass / mass from light, RUWE, caught"""
    N=len(q); ml=mass(MG[q]); C=R.draw_companions(ml,sep[q],g,pop); has=C["has"]&((C["Pyr"]>30) if slow else True); core=np.array([g.choice(cores[i]) for i in b[q]]); o=dict(has=has,P=np.where(has,C["Pyr"],0),up=ml.copy(),mu=np.zeros((N,2)),ruwe=core.copy(),bad=np.zeros(N,bool),W=np.zeros((N,m),np.float32),ml=ml); h=np.flatnonzero(has)
    if not len(h): return o
    C={k:v[h] for k,v in C.items()}; p=q[h]; W,rho=wobble(C,p); am=C["a"]*1e3/dist[p]; rho=rho*am/1e3; res=rho>=1.2; M1=MG[p].copy(); r=C["q"]
    for _ in range(12):
        m1=mass(M1); l=10**(-.4*(R.mg_of_mass_ext(r*m1)-M1)); l=np.where(res|~np.isfinite(l),0,l); M1=MG[p]+2.5*np.log10(1+l)
    m1=mass(M1); mg2=R.mg_of_mass_ext(r*m1); amp=am*(l/(1+l)-r/(1+r)); W=W*amp[:,None]; Y=X[p][...,:5]*IV[p][...,None]; K=np.matmul(np.swapaxes(Y,1,2),X[p][...,:5])+1e-12*np.eye(5); z=np.linalg.solve(K,np.einsum("nvi,nv->ni",Y,W)[...,None])[...,0]; rs=np.where(A["ok"][p],W-np.einsum("nvi,ni->nv",X[p][...,:5],z),0)
    o["mu"][h]=z[:,2:4]; o["up"][h]=m1*(1+r); o["ruwe"][h]=np.sqrt(core[h]**2+SL[p]*(A["n"][p]*rs**2).sum(1)/(Nc[p]-5)/S["S2med"][p]); G2=mg2+5*np.log10(dist[p]/10); o["bad"][h]=(o["ruwe"][h]>1.4)|((rho>=.15)&~res&(G2-G[p]<4))|(res&(G2<20.7)); o["W"][h]=W; return o

def one(kind,k,ratio):
    g=np.random.default_rng([15,{"none":0,"C":1,"slow30":2,"LO":3,"HI":4}[kind],k]); pop=R.pop_of(kind if kind in ("LO","HI") else "C"); np_=len(pr); O=dict(s=np.zeros((3,np_)),has=np.zeros((np_,2),bool),P=np.zeros((np_,2)),ruwe=np.zeros((np_,2))); W=np.zeros((n,m),np.float32); todo=np.arange(np_); first=0
    for it in range(30):
        q=np.r_[I[todo],J_[todo]]; t=len(todo); o=draw(q,g,pop,kind=="slow30")
        if kind=="none": o.update(has=o["has"]&False,P=0*o["P"],mu=0*o["mu"],bad=o["bad"]&False,W=0*o["W"],up=o["ml"])
        up=np.sqrt((o["up"][:t]+o["up"][t:])/(o["ml"][:t]+o["ml"][t:])); an=g.random(t)*2*np.pi; kk=k%128 if it==0 else g.integers(0,128,t); d=(o["mu"][t:]-o["mu"][:t])*P["u"][todo][:,None]; ax=P["axis"][todo]; dx,dy=d[:,0]*np.cos(ax)+d[:,1]*np.sin(ax),-d[:,0]*np.sin(ax)+d[:,1]*np.cos(ax); s=[]
        for name in POOL: v=POOL[name][kk,todo]*up; x,y=v*np.cos(an)+dx,v*np.sin(an)+dy; s.append(np.hypot(x,y)); (al:=np.sqrt((x*P["long"][todo])**2+(y*P["short"][todo])**2)/np.maximum(s[-1],1e-9)) if name=="N" else None; al0=al if name=="N" else al0
        ok=~o["bad"][:t]&~o["bad"][t:]&(s[0]<P["lim"][todo]+2*al0); first=ok.mean() if it==0 else first; w=todo[ok]; h=np.flatnonzero(ok); O["s"][:,w]=np.array(s)[:,ok]; W[I[w]]=o["W"][h]; W[J_[w]]=o["W"][h+t]
        for a in ("has","P","ruwe"): O[a][w]=np.stack([o[a][h],o[a][h+t]],1)
        todo=todo[~ok]
        if not len(todo): break
    sg=np.take_along_axis(g.choice([-1.,1.],(n,m)),A["blk"],1); more=np.sqrt(np.maximum(S["k"]*ratio-S["kt"],0))[b]; z=np.einsum("nij,nj->ni",LB,g.standard_normal((n,2)))*more[:,None]; w=np.where(A["ok"],S["r"]*sg+W+A["t"]**2/2*(z[:,:1]*A["s"]+z[:,1:]*A["c"]),0); f=go(A,X,w); q=middle(f["D"],b); D=f["D"]/q[b]; kc=np.array([np.median(f["Dc"][b==i])/3.3567 for i in range(10)]); Dc=f["Dc"]/kc[b]; fi=firm(X,w,A["e"],f,A["blk"],np.flatnonzero(D>LINE),q[b]); O.update(D=np.stack([D[I],D[J_]],1),Dc=np.stack([Dc[I],Dc[J_]],1),firm=np.stack([fi[I],fi[J_]],1),mid=q/S["k"],first=first); return O
if __name__=="__main__":
    kind,a,z=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); R0=float(sys.argv[4]) if len(sys.argv)>4 else 1.
    r=[one(kind,k,R0) for k in range(a,z)]; np.savez(os.path.join(OUT,"sky_%s_%d.npz"%(kind,a)),**{k:np.array([x[k] for x in r]) for k in r[0]}); o=r[0]; D=np.array([x["D"].max(1) for x in r])
    print(kind,a,z,"pairs with a hidden star %.3f, first try passes %.3f, middle over real %.3f, fast %.1f, D 13.8-30 %.1f, >30 %.1f, >100 %.1f"%(np.mean([x["has"].any(1).mean() for x in r]),np.mean([x["first"] for x in r]),np.mean([x["mid"] for x in r]),np.mean([(x["s"][0]>1.2).sum() for x in r]),((D>LINE)&(D<30)).sum(1).mean(),(D>30).sum(1).mean(),(D>100).sum(1).mean()),flush=True)
