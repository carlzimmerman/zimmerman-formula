"""set A scores. sK on five values per form at most (0 = quasi-linear, logged once). Run: python3 e1_score.py FORM sK [gam0]"""
import sys,numpy as np; import e1_lib, s39_try as Y
Q=Y.load("E1_Q"); BAD={}
def tab(form,k):
    X=Y.load("E1_"+form)
    def f(x):
        a=Q(x)
        if k==0: return a
        e=(np.exp(X(x))-np.exp(a))/10.; r=np.exp(a)+k*e; u=Y.C.used(x); b=((r<.02)&u[None,None]).any((0,1)).sum()
        if b: BAD[x["n"]]=int(b)
        return np.log(np.maximum(r,.02))
    return f
if __name__=="__main__":
    form,k=sys.argv[1],float(sys.argv[2]); g0=len(sys.argv)>3; kw=dict(gam=0.) if g0 else {}
    nm="quasi-linear" if k==0 else f"E1_{form}"; r=Y.score(nm+(" gam0" if g0 else ""),tab(form,k),"E1",constants="none" if k==0 else f"sig K = {k:g} ({'limit' if k<-30 else 'inside limit'} of positive response)",log="E1",procs=1,**kw)
    print("   radii with pull below 2 per cent of round, floored:",BAD)
    for z in ("clean","beyond"):
        e=sorted(r[z]["each"].items(),key=lambda t:-t[1]); print(f"   {z}: three largest gains {[(n,round(float(v),1)) for n,v in e[:3]]}, gain without them {r[z]['gain']-sum(v for _,v in e[:3]):+.1f}")
