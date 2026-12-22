"""set A scores of the anisotropic members. Run: python3 e1_anscore.py C sK [gam0]"""
import os,sys,numpy as np; import e1_lib, s39_try as Y
Q=Y.load("E1_Q"); BAD={}
def tab(c,k):
    def f(x):
        e=np.load(os.path.join(e1_lib.L,"cache",f"e1an_{c:g}_{x['n']}.npz"))["t"]; r=np.exp(Q(x))+k*e; u=Y.C.used(x); b=((~(r>.02))&u[None,None]).any((0,1)).sum()
        if b: BAD[x["n"]]=int(b)
        return np.log(np.maximum(np.nan_to_num(r,nan=1.),.02))
    return f
if __name__=="__main__":
    c,k=float(sys.argv[1]),float(sys.argv[2]); g0=len(sys.argv)>3; kw=dict(gam=0.) if g0 else {}
    r=Y.score(f"E1_aniso c{c:g}"+(" gam0" if g0 else ""),tab(c,k),"E1",constants=f"c = {c:g}, sig K = {k:g}",log="E1",procs=1,**kw); print("   radii floored:",BAD)
    for z in ("clean","clean inside","beyond"):
        e=sorted(r[z]["each"].items(),key=lambda t:-t[1]); print(f"   {z}: three largest gains {[(n,round(float(v),1)) for n,v in e[:3]]}, gain without them {r[z]['gain']-sum(v for _,v in e[:3]):+.1f}; galaxies better {sum(v>0 for _,v in e)} of {len(e)}")
