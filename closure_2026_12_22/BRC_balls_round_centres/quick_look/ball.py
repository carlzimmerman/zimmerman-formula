"""Quick look at 'balls round the centre': extra energy W = -Int dr D(r) V(r) for each peak of the ordinary matter,
V = Int_0^Mb [h(m,r) - G C/r^2]_+ dm, Mb and C = ordinary and cold matter in the sharp ball of radius r round the peak, h = the law's extra pull.
So the stronger pull wins at each radius. D = det(-s Hess rho_s/rho_s) at the peak, s = r^2/5 (the Gaussian as wide as the ball); D = 1 for a lone body."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); C22=os.path.join(HERE,"..",".."); W=os.path.join(C22,"PKW_peaked_windows","quick_look"); sys.path[:0]=[HERE,W,os.path.join(C22,"BLW_window_law","BLW6_with_cold")]
import math,numpy as np
from winlib import Q8,A,FOOT,NODES
import spd1 as SP, blw6_lib as L6, scipy.sparse.linalg as spla
from scipy.optimize import lsq_linear
from scipy.interpolate import PchipInterpolator as PC
ns=dict(globals()); src=open(os.path.join(W,"fix.py")).read(); exec(src[src.index("def robust"):src.index("Mg,x,fit=")],ns)
G=A.G; AK={k:A.a0_kpc(a) for k,a in FOOT.items()}
h=lambda g,a0: g*(np.sqrt(.25+a0/np.maximum(g,1e-300))-.5)
YG=np.geomspace(1e-14,1e8,60000); HY=np.concatenate([[0],np.cumsum((h(YG,1.)[1:]+h(YG,1.)[:-1])/2*np.diff(YG))])+2/3*YG[0]**1.5
def V(gb,c,r,a0):
    """energy density in r, and [h-c]_+"""
    t=c/a0; g1=np.where(t<1,t*t/np.maximum(1-t,1e-12),np.inf); y=gb/a0; op=y>g1; g1=np.where(op,g1,0.); I=np.interp(y,YG,HY)-np.where(g1>0,np.interp(g1,YG,HY),0)-t*(y-g1); return np.where(op,I,0)*a0*a0*r*r/G, np.where(op,h(gb,a0)-c,0.)
def pulls(rr,mr,hz,R,a0,cold,useD=True,varD=True):
    """rings (rr, mr, thickness hz) seen from the centre; extra pull at R in the plane; cold(r) = cold mass inside r"""
    r=np.exp(np.arange(math.log(max(.03,.2*R.min())),math.log(60*R.max()),.02)); o=np.argsort(rr); a,m,z=rr[o],mr[o],hz[o]; Mc=np.interp(np.log(r),np.log(a),np.cumsum(m)-m/2,left=0,right=m.sum()); gb=G*Mc/r**2; c=G*cold(r)/r**2; E,p=V(gb,c,r,a0)
    s=r*r/5; e=np.exp(-a[None,:]**2/(2*s[:,None]))*(s[:,None]/(s[:,None]+z[None,:]**2))**.5; S0=(m*e).sum(1); S0=np.maximum(S0,1e-300); A2=(m*e*a**2).sum(1)/S0; X=np.maximum(1-A2/(2*s),0); zz=s[:,None]/(s[:,None]+z[None,:]**2); Z=(m*e*zz).sum(1)/S0; D=X*X*Z if useD else np.ones_like(X)
    out=np.interp(np.log(R),np.log(r),D*p)
    if varD and useD:
        dr=r*.02; eps=.01; q=[]
        for a1 in (R*(1-eps),R*(1+eps)): ee=np.exp(-a1[:,None]**2/(2*s[None,:])); q.append((E*dr*ee/S0*(2*X*Z/(2*s)*(a1[:,None]**2-A2))).sum(1))
        out=out+(q[1]-q[0])/(2*eps*R)
    return out,np.interp(np.log(R),np.log(r),D),np.interp(np.log(R),np.log(r),c)
if __name__=="__main__":
    GG=Q8.load_sparc(); modes=["law","law no D","law D frozen","max","hand law","hand max"]; T={(f,m):[] for f in FOOT for m in modes}; bad={m:0 for m in modes}; Dm=[]
    for q in GG:
        g=Q8.grid_for(q,Q8.GRID); dep=Q8.Dep(g); C=Q8.components(q,g,dep); R=np.asarray(q["R"],float)
        if q["name"]=="UGC02953":
            ns["y"]=np.sign(q["Vgas"])*q["Vgas"]**2; M,_,_=ns["robust"](q,g,dep); lu=spla.splu(A.assemble(g,np.zeros((g.nr,g.nt)),1.,True).tocsc()); C["Mg"]=M; C["v2"]["gas"]=Q8.vc2(g,lu.solve(4*math.pi*A.G*M.ravel()).reshape(g.nr,g.nt),R)
        r=np.exp(g.xc); ms={k:2*C[k].sum(1) for k in ("Mg","Md","Mb")}; hz={"Mg":Q8.ZG,"Md":C["zd"],"Mb":0}; tt={k:np.zeros((len(NODES),len(R))) for k in T}
        for iu,U in enumerate(NODES):
            w={"Mg":1.,"Md":U,"Mb":1.4*U}; rr=np.concatenate([r]*3); mr=np.concatenate([w[k]*ms[k] for k in ms]); zz=np.concatenate([np.full(len(r),hz[k] if np.ndim(hz[k])==0 else float(np.mean(hz[k]))) for k in ms]); gN=(C["v2"]["gas"]+U*C["v2"]["disk"]+1.4*U*C["v2"]["bul"])/R; Mt=mr.sum(); M2=L6.m200(Mt); cold=lambda x: L6.coldin(M2,x,0.)
            for f,a0 in AK.items():
                L=Q8.nu(np.maximum(gN,1e-9)/a0)*np.maximum(gN,1e-9); hr={}
                p,D,_=pulls(rr,mr,zz,R,a0,lambda x:0*x); hr["law"]=gN+p; hr["law no D"]=gN+pulls(rr,mr,zz,R,a0,lambda x:0*x,False)[0]; hr["law D frozen"]=gN+pulls(rr,mr,zz,R,a0,lambda x:0*x,True,False)[0]; p,_,c=pulls(rr,mr,zz,R,a0,cold); hr["max"]=gN+p+c; hr["hand law"]=L; hr["hand max"]=np.maximum(L,gN+G*cold(R)/R**2)
                for k in modes: ok=(gN>0)&(hr[k]>0); bad[k]+=int((~ok).sum()); tt[f,k][iu]=np.where(ok,np.log10(np.where(ok,hr[k],1)/L),0)
        for k in T: T[k].append(tt[k])
    print("points not positive:",bad)
    for f,a0 in FOOT.items():
        for k in modes:
            t=np.concatenate([x[2] for x in T[f,k]]); r=SP.grade_set(GG,T[f,k],a0,range(len(GG)),False,np.random.default_rng(SP.SEED)); print("%-9s %-13s rms %.4f U %.2f tilt %+.2f +- %.2f"%(f,k,r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"],r["sd_ex"]),"G10a",SP.sline(r["S_ex"]),"G10b",abs(r["t_ex"])<=SP.LINE_T," over the hand law, dex, 5/50/95 per cent:",np.round(np.percentile(t,[5,50,95]),3),flush=True)
