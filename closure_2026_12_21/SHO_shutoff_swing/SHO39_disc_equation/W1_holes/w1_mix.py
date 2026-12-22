"""W1: two energies of the same theory class added with weights (1 - l) and l (each keeps the round law outside a point mass): g = (1 - l) g_quasi-linear + l g_companion. python3 w1_mix.py THETAKEY L [L ...]"""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import w1_score as Q; W,Y,np=Q.W,Q.Y,Q.np
if __name__=="__main__":
    k=sys.argv[1]; b=Y.tables("W1_ql",lambda g,M,a0:g.qumond(M,a0),procs=1); c=Y.tables("W1_"+k,Q.fresh(Q.EQ[k][0]),procs=1)
    for l in map(float,sys.argv[2:]):
        tab=lambda x,l=l:np.log(np.maximum((1-l)*np.exp(b(x))+l*np.exp(c(x)),.05)); r=Y.score(f"W1_mix_{k}_{l:g}",tab,"companion, weighted",constants=f"weight {l:g}, FITTED",log="W1",procs=1); print("   clean, three largest gains:",sorted(((round(v,1),n) for n,v in r["clean"]["each"].items()),reverse=True)[:3],flush=True)
