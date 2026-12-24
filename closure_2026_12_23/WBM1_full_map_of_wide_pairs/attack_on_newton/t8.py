import sys
src=open("t6.py").read().split("\nmx=M2(s,foot)")[0]; exec(src)
# WBJ1 pipeline gamma for factor and orbit skies
H.models(); n1=len(cat(s)["d_pc"]); K_=len(sk)//n1; rng=np.random.default_rng(8); f=.179
def gam(v,w,al=1.0):
    out=[]
    hid=rng.random(len(sk))<f; x=v+D["rest"]+D["kick"]*hid[:,None]; x=np.hypot(*x.T); ww=w*(1+al)/2*np.maximum(P["e"],.02)**(al-1)
    p=ww/ww.max(); keep=(x<D["lim"])
    ix=np.flatnonzero(keep); pr=ww[ix]/ww[ix].sum()
    for k in range(16):
        j=rng.choice(ix,n1,p=pr); out.append(H.gamma_fit(D["gN"][j],x[j].astype(float),foot,np.random.default_rng(100+k))[0])
    return np.mean(out),np.std(out)/4
for nm,v,w in(("Newton",vN,one:=np.ones(len(sk))),("factor",vF,one),("orbit",vO,wt)):
    for al in((1.0,1.5) if nm!="orbit" else (1.0,)): g=gam(v,w,al); print(s,foot,nm,"al",al,"gamma %.4f +- %.4f"%g,flush=True)
