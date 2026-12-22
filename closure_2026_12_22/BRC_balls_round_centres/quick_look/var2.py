"""SPARC: ball law beside counted halos with the lone-body law restored (H solved so that a point mass gives the law with the centre factor's own push counted), letting go at X times the mean; far law on all matter beside it"""
from ball import *
import pickle
from multiprocessing import Pool
RG=pickle.load(open(os.path.join(HERE,"rings.pkl"),"rb")); GG=Q8.load_sparc(); q,f=.5,3.
# solve H(y): H + q d/dx Int dr W/m (x^2/s) e^{-x^2/2s} = h, a0 = G = m = 1, y = 1/r^2
ly=np.arange(math.log(1e-9),math.log(1e6),.05); y=np.exp(ly); r=y**-.5; htrue=h(y,1.); H=htrue.copy()
def push(H):
    I=np.concatenate([[0],np.cumsum((H[1:]*y[1:]+H[:-1]*y[:-1])/2*.05)])+2/3*H[0]*y[0]; W=I/y; s=r*r/f; dr=r*.025; x=r[:,None]; t=x*x/s[None,:]
    return q*(W*dr*np.exp(-t/2)*(2*x/s[None,:])*(1-t/2)).sum(1)
for k in range(200):
    n=htrue-push(H); d=np.abs(n-H)/htrue; H=.5*H+.5*n
    if d[60:-60].max()<1e-6: break
print("lone body with the centre factor: law held to %.1e after %d steps; H/h at y=1e-4,1e-2,1,100:"%(d[60:-60].max(),k),np.interp(np.log([1e-4,1e-2,1,100]),ly,H/htrue).round(3)); H[:60]=htrue[:60]*H[60]/htrue[60]; H[-60:]=htrue[-60:]*H[-61]/htrue[-61]; H=np.maximum.accumulate(H)
HI=np.concatenate([[0],np.cumsum((H[1:]*y[1:]+H[:-1]*y[:-1])/2*.05)])+2/3*H[0]*y[0]
def VV(gb,c,r,a0): t=c/a0; g1=np.where(t<H[-1],np.interp(t,H,y),np.inf); yb=gb/a0; op=yb>g1; g1=np.where(op&(c>0),g1,0.); I=np.interp(yb,y,HI)-np.where(g1>0,np.interp(g1,y,HI),0)-t*(yb-g1); return np.where(op,I,0)*a0*a0*r*r/G,np.where(op,np.interp(yb,y,H)*a0-c,0.)
def pulls3(rr,mr,hz,R,a0,cold,X_):
    r=np.exp(np.arange(math.log(max(.03,.2*R.min())),math.log(30*R.max()),.03)); o=np.argsort(rr); a,m,z=rr[o],mr[o],hz[o]; Mc=np.interp(np.log(r),np.log(a),np.cumsum(m)-m/2,left=0,right=m.sum()); gb=G*Mc/r**2; c=G*cold(r)/r**2; E,p=VV(gb,c,r,a0)
    s=r*r/f; w=s[:,None]/(s[:,None]+z[None,:]**2); e=np.exp(-a[None,:]**2/(2*s[:,None]))*np.sqrt(w); S0=np.maximum((m*e).sum(1),1e-300); A2=(m*e*a**2).sum(1)/S0; X=np.maximum(1-A2/(2*s),1e-6); Z=np.maximum((m*e*w).sum(1)/S0,1e-9); b=S0*(2*math.pi*s)**-1.5; fg=b/(b+6.7*X_); D=(X*X*Z)**q*fg**(3*q); out=np.interp(np.log(R),np.log(r),D*p); dr=r*.03; eps=.01; k=[]
    for a1 in (R*(1-eps),R*(1+eps)): ee=np.exp(-a1[:,None]**2/(2*s[None,:])); k.append((E*dr*ee/S0*D*q*(2/X*(a1[:,None]**2-A2)/(2*s)*(X>2e-6)-3*(1-fg))).sum(1))
    # psi = -Int E dD/dm ; pull = dpsi/dR ; the 3(1-fg) part had the wrong sign until lane BRC2 found it (12-22)
    return out-(-(k[1]-k[0])/(2*eps*R)),np.interp(np.log(R),np.log(r),c)
def run(v):
    X_,sg=v; T={(ft,k):[] for ft in FOOT for k in ("law","max")}
    for d in RG:
        R=d["R"]; tt={k:np.zeros((len(NODES),len(R))) for k in T}
        for iu,U in enumerate(NODES):
            w={"Mg":1.,"Md":U,"Mb":1.4*U}; rr=np.concatenate([d["r"]]*3); mr=np.concatenate([w[k]*d["m"][k] for k in w]); zz=np.concatenate([np.full(len(d["r"]),d["h"][k]) for k in w]); gN=(d["v2"]["gas"]+U*d["v2"]["disk"]+1.4*U*d["v2"]["bul"])/R; M2=L6.m200(mr.sum()); cold=lambda x: L6.coldin(M2,x,0.)
            for ft,a0 in AK.items():
                L=Q8.nu(np.maximum(gN,1e-9)/a0)*np.maximum(gN,1e-9)
                for k,cc in (("law",lambda x:0*x),("max",cold)):
                    p,c=pulls3(rr,mr,zz,R,a0,cc,X_); g=gN+p+c
                    if sg and k=="max": N_=gN+c; g=np.maximum(g,Q8.nu(np.maximum(sg*N_,1e-9)/a0)*sg*N_)
                    ok=(gN>0)&(g>0); tt[ft,k][iu]=np.where(ok,np.log10(np.where(ok,g,1)/L),0)
        for k in T: T[k].append(tt[k])
    o=[]
    for (ft,k),t in T.items(): r_=SP.grade_set(GG,t,FOOT[ft],range(len(GG)),False,np.random.default_rng(SP.SEED)); o.append("lets go at %gx, far law %.2f: %-9s %-3s rms %.4f U %.2f tilt %+.2f +- %.2f"%(X_,sg,ft,{"law":"law alone","max":"with halo"}[k],r_["S_ex"]["rms"],r_["S_ex"]["U_median"],r_["t_ex"],r_["sd_ex"]))
    return "\n".join(o)
if __name__=="__main__":
    with Pool(3) as P:
        for x in P.imap(run,[(1,0),(100,0),(100,.05)]): print(x,flush=True)
