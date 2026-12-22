# SPARC under the spread-window law: rings coarsened only where the window is much wider than their spacing; clusters' cut; UGC02953 repaired; non-positive points counted
from spread import *
import time
from winlib import Q8,A,FOOT,NODES
from multiprocessing import Pool
from sp import annuli
import scipy.sparse.linalg as spla
from spread_test_law import Old
from scipy.optimize import lsq_linear
from scipy.interpolate import PchipInterpolator as PC
Z=np.load("laws.npz"); Z2=np.load("laws2.npz"); LAB=["spread2","spread3","old3"]; LW=[Law2(2,Z2["2"]),Law2(3,Z2["3"]),Old(3,Z["3"])]; AK=[A.a0_kpc(a) for a in FOOT.values()]; CUT=.0866; OUT="sp4b_parts"; DL=.0175
src=open("fix.py").read(); ns=dict(globals()); exec(src[src.index("def robust"):src.index("Mg,x,fit=")],ns)
def fine(a,m):
    o=np.argsort(a); a,m=a[o],m[o]; ed=np.concatenate([[a[0]*.5],np.sqrt(a[1:]*a[:-1]),[a[-1]*1.035]]); f=PC(np.log(ed),np.concatenate([[0],np.cumsum(m)])); lv=[]
    for dl in (DL,2*DL,4*DL,8*DL): e=np.exp(np.arange(math.log(ed[0]),math.log(ed[-1]),dl)); d=np.maximum(np.diff(f(np.log(e))),0); r=np.sqrt(e[1:]*e[:-1]); k=d>0; lv.append((dl,r[k],d[k]*m.sum()/d[k].sum()))
    return lv
def pull(comps,wts,R0,G,a0s,smin,smax,dls=.12,step=.3,eps=.02):
    a=np.concatenate([R0*(1-eps),R0*(1+eps)]); n=len(R0); out=np.zeros((len(LW),len(wts),len(a0s),n)); Rm=max(c[1][0][1].max() if c[0]=='disc' else c[1].max() for c in comps)
    for rs in np.exp(np.arange(math.log(smin)+dls/2,math.log(smax),dls)):
        s=rs*rs; st=step*rs; rho=(np.arange(int((a.max()+7*rs)/st)+1)+.5)*st; rho=rho[np.abs(rho[:,None]-a[None,:]).min(1)<7*rs]; z=(np.arange(int(7/step)+1)+.5)*st; F=[]
        for c in comps:
            if c[0]=='disc':
                l=[x for x in c[1] if x[0]*min(Rm,a.max()+7*rs)<.6*rs] or [c[1][0]]; _,rr,mm=l[-1]; K,KL,KD=k2g(rho,rr,s); m=mm/(2*math.pi); v=s+c[2]**2; N,N2=nz(z,v); Sg=K@m; F.append(np.array([Sg[:,None]*N,(KL@m)[:,None]*N+Sg[:,None]*N2,(KD@m)[:,None]*N,Sg[:,None]*(-z/v*N)]))
            else: F.append(np.array(ballg(rho[:,None],z[None,:],c[1],c[2],s)))
        K,KL,_=k2g(a,rho,s); _,_,KD=k2g(rho,a,s); KD=KD.T; N,N2=nz(z,s); w=rho*st*st*2; K=K*w; KL=KL*w; KD=KD*w
        for iw,W_ in enumerate(wts):
            f=sum(x*y for x,y in zip(W_,F)); p=f[2]**2+f[3]**2
            for ia,a0 in enumerate(a0s):
                for il,law in enumerate(LW):
                    Fr,Fq,Fp=law.fields(f[0],f[1],p,s,G,a0); ph=-(K@(Fr@N+Fq@N2-(Fp*f[3])@(z/s*N))+KL@(Fq@N)+KD@((Fp*f[2])@N))*2*s*dls; out[il,iw,ia]+=(ph[n:]-ph[:n])/(2*eps*R0)
    return out
def one(gi):
    f=f"{OUT}/{gi:03d}.npz"
    if os.path.exists(f): return gi
    q=Q8.load_sparc()[gi]; g=Q8.grid_for(q,Q8.GRID); dep=Q8.Dep(g); C=Q8.components(q,g,dep); R0=np.asarray(q["R"],float)
    if q["name"]=="UGC02953":
        ns["y"]=np.sign(q["Vgas"])*q["Vgas"]**2; M,_,_=ns["robust"](q,g,dep); lu=spla.splu(A.assemble(g,np.zeros((g.nr,g.nt)),1.,True).tocsc()); C["Mg"]=M; C["v2"]["gas"]=Q8.vc2(g,lu.solve(4*math.pi*A.G*M.ravel()).reshape(g.nr,g.nt),R0)
    r=np.exp(g.xc); t=.5*(g.tf[1:]+g.tf[:-1]); X=r[:,None]*np.sin(t)[None,:]; e=np.exp(np.arange(math.log(r[0]*.5),math.log(r[-1]*1.1),.07)); comps=[];sel=[]
    for k,h in (("Mg",Q8.ZG),("Md",C["zd"])):
        a,m=annuli(2*C[k],X,e); ok=m>1e-7*max(m.sum(),1e-30)
        if ok.sum()>3: comps.append(("disc",fine(a[ok],m[ok]),h)); sel.append(k)
    mb=2*C["Mb"].sum(1); ok=mb>1e-7*max(mb.sum(),1e-30)
    if mb.sum()>0: comps.append(("ball",r[ok],mb[ok])); sel.append("Mb")
    w=[[{"Mg":1.,"Md":U,"Mb":1.4*U}[k] for k in sel] for U in NODES]; o=pull(comps,w,R0,A.G,AK,CUT,200*R0[-1]); d={}; bad={}
    for ia,ft in enumerate(FOOT):
        for il,m in enumerate(LAB):
            Tt=np.zeros((len(NODES),len(R0))); b=0
            for iu,U in enumerate(NODES):
                gN=(C["v2"]["gas"]+U*C["v2"]["disk"]+1.4*U*C["v2"]["bul"])/R0; gx=gN+o[il,iu,ia]; ok=(gN>0)&(gx>0); b+=int((~ok).sum()); Tt[iu]=np.where(ok,np.log10(np.where(ok,gx,1)/np.where(ok,Q8.nu(gN/AK[ia])*gN,1)),0.)
            d[f"{ft}_{m}"]=Tt; bad["bad_"+m]=b
    np.savez(f,**d,**bad); return gi
if __name__=="__main__":
    os.makedirs(OUT,exist_ok=True); n=len(Q8.load_sparc()); t=time.time(); L=[int(x) for x in sys.argv[1].split(",")] if len(sys.argv)>1 else list(range(n))
    with Pool(5) as p:
        for k,i in enumerate(p.imap_unordered(one,L),1):
            if k%25==0 or len(L)<20: print(k,i,round(time.time()-t),flush=True)
    if len(L)==n:
        import spd1 as SP
        G=Q8.load_sparc(); Zs=[np.load(f"{OUT}/{i:03d}.npz") for i in range(n)]; gi=[i for i,q in enumerate(G) if q["name"]=="UGC02953"][0]
        for m in LAB: print("points not positive, set to 0:",m,{G[i]["name"]:int(z["bad_"+m]) for i,z in enumerate(Zs) if z["bad_"+m]>0})
        for ft,a0 in FOOT.items():
            for m in LAB:
                for lab,S in (("all",list(range(n))),("without UGC02953",[i for i in range(n) if i!=gi])):
                    r=SP.grade_set([G[i] for i in S],[Zs[i][f"{ft}_{m}"] for i in S],a0,range(len(S)),False,np.random.default_rng(SP.SEED)); print(ft,m,lab,"rms %.4f U %.2f tilt %+.2f +- %.2f"%(r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"],r["sd_ex"]),"G10a",SP.sline(r["S_ex"]),"G10b",abs(r["t_ex"])<=SP.LINE_T,flush=True)
