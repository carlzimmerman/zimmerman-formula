"""variants of the factor D: power q of det, width s = r^2/f; law alone and joined with the counted cold halo"""
from ball import *
import pickle
RG=pickle.load(open(os.path.join(HERE,"rings.pkl"),"rb")); GG=Q8.load_sparc()
def pulls2(rr,mr,hz,R,a0,cold,q,f,varD=True):
    r=np.exp(np.arange(math.log(max(.03,.2*R.min())),math.log(30*R.max()),.03)); o=np.argsort(rr); a,m,z=rr[o],mr[o],hz[o]; Mc=np.interp(np.log(r),np.log(a),np.cumsum(m)-m/2,left=0,right=m.sum()); gb=G*Mc/r**2; c=G*cold(r)/r**2; E,p=V(gb,c,r,a0)
    s=r*r/f; w=s[:,None]/(s[:,None]+z[None,:]**2); e=np.exp(-a[None,:]**2/(2*s[:,None]))*np.sqrt(w); S0=np.maximum((m*e).sum(1),1e-300); A2=(m*e*a**2).sum(1)/S0; X=np.maximum(1-A2/(2*s),1e-6); Z=np.maximum((m*e*w).sum(1)/S0,1e-9); D=(X*X*Z)**q
    out=np.interp(np.log(R),np.log(r),D*p)
    if varD:
        dr=r*.03; eps=.01; k=[]
        for a1 in (R*(1-eps),R*(1+eps)): ee=np.exp(-a1[:,None]**2/(2*s[None,:])); k.append((E*dr*ee/S0*D*q*(2/X*(a1[:,None]**2-A2)/(2*s)*(X>2e-6))).sum(1))
        out=out+(k[1]-k[0])/(2*eps*R)
    return out,np.interp(np.log(R),np.log(r),c)
def run(v):
    q,f=v; T={(ft,k):[] for ft in FOOT for k in ("law","max")}
    for d in RG:
        R=d["R"]; tt={k:np.zeros((len(NODES),len(R))) for k in T}
        for iu,U in enumerate(NODES):
            w={"Mg":1.,"Md":U,"Mb":1.4*U}; rr=np.concatenate([d["r"]]*3); mr=np.concatenate([w[k]*d["m"][k] for k in w]); zz=np.concatenate([np.full(len(d["r"]),d["h"][k]) for k in w]); gN=(d["v2"]["gas"]+U*d["v2"]["disk"]+1.4*U*d["v2"]["bul"])/R; M2=L6.m200(mr.sum()); cold=lambda x: L6.coldin(M2,x,0.)
            for ft,a0 in AK.items():
                L=Q8.nu(np.maximum(gN,1e-9)/a0)*np.maximum(gN,1e-9)
                for k,cc in (("law",lambda x:0*x),("max",cold)): p,c=pulls2(rr,mr,zz,R,a0,cc,q,f); g=gN+p+c; ok=(gN>0)&(g>0); tt[ft,k][iu]=np.where(ok,np.log10(np.where(ok,g,1)/L),0)
        for k in T: T[k].append(tt[k])
    o=[]
    for (ft,k),t in T.items(): r=SP.grade_set(GG,t,FOOT[ft],range(len(GG)),False,np.random.default_rng(SP.SEED)); o.append("det^%.2f s=r^2/%g %-9s %-3s rms %.4f U %.2f tilt %+.2f +- %.2f"%(q,f,ft,k,r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"],r["sd_ex"]))
    return "\n".join(o)
if __name__=="__main__":
    from multiprocessing import Pool
    with Pool(5) as P:
        for x in P.imap(run,[(1,5),(.5,5),(.5,3),(.5,2),(.25,5)]): print(x,flush=True)
