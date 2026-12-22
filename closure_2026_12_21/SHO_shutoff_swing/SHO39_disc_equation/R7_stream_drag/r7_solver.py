"""R7 check: the tipped cloud through the finite-volume solver of SHO23 (mass put into the grid, Newton's equation solved), independent of the ring sums in r7_core.py. Set A only, no speeds.
r7_solver.py make PROCS | compare | score PROCS"""
import os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[H,L]; os.chdir(L); sys.dont_write_bytecode=True
import s39_try as Y, s39_fit as F
def eq(x0=.02):
    def f(g,M,a0):
        import sho23_solver as S
        Mb=np.concatenate([[0],2*M.sum(1).cumsum()]); rf=g.rf; gs=S.G*np.maximum(Mb[1:],1e-9)/rf[1:]**2; nu=S.nu_s(gs/a0); Mc=np.concatenate([[0],(nu-1)*Mb[1:]]); dM=np.maximum(np.diff(Mc),0); t=2*np.pi*rf[1:]/np.sqrt(rf[1:]*nu*gs)*67.4/1e3; u=(t/x0)**2; s=np.clip(u/(1+u),.02,1)
        s=np.sqrt(s*np.concatenate([[s[0]],s[:-1]])); c=np.cos(g.tf); lo,hi=c[1:],c[:-1]; fr=np.clip(np.minimum(hi[None],s[:,None])-lo[None],0,None)/s[:,None]; return g.newton(M+dM[:,None]/2*fr)
    return f
if __name__=="__main__":
    if sys.argv[1]=="make": Y.tables("tip02",eq(),procs=int(sys.argv[2]))
    elif sys.argv[1]=="compare":
        import r7_core as K; t=Y.load("tip02"); b=K.belt("orb",.02,"sq"); d=[]; w=[]
        for n in F.names("A"):
            x=F.NM[n]; k=F.C.used(x)
            if k.any(): z=(t(x)-b(x))[1:4,1:4][:,:,k]; d.append(np.abs(z).max()); w.append(np.sqrt((z**2).mean())); 
        i=np.argsort(d)[::-1][:5]; N=[n for n in F.names("A") if F.C.used(F.NM[n]).any()]; print(f"ln g, solver minus ring sums, {len(d)} galaxies: median rms {np.median(w):.4f}, worst rms {max(w):.4f}, worst point {max(d):.4f}; largest:",[(N[j],round(float(d[j]),3)) for j in i])
    else: Y.score("tipped cloud 0.02 (solver)",Y.load("tip02"),"R7 drag of the disc","0.02 as frozen",log="R7",procs=int(sys.argv[2]))
