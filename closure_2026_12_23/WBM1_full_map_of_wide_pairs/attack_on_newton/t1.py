from lib import *
import time
s,foot=sys.argv[1:3]
t=time.time(); D=draws(s); n0=None
base=M2(s,foot); n=rdata(base,s); print(s,foot,"real",summ(base,n),f"{time.time()-t:.0f}s",flush=True)
N=n.sum(1)
# slow kicks, hidden masses
c=cat(s); K=int(D["n_draws"]); tl=lambda a:np.tile(a,K); rng=np.random.default_rng(5)
Mt=tl(c["M1_msun"]+c["M2_msun"]); sep=tl(c["sep_kAU"])
for f in(1.15,1.3,1.5):
    m=M2(s,foot,rest=f); print("real, noise x",f,summ(m,n),flush=True)
# kick arrays from my own copy keeping a_inn, q
def kicks():
    px,py,d=X.TL.triple_perturbation(rng,sep*H.KAU,Mt); P=np.sqrt((d["a_inn"]/X.TL.AU)**3/(Mt*0.6)); return np.stack([px,py],1)/1e3*D["ku"][:,None],d,P
k,d,P=kicks()
for _ in range(12):
    j=P<30
    k2,d2,P2=kicks(); k[j]=k2[j]; d["q"][j]=d2["q"][j]; P[j]=P2[j]
print("slow frac",(P>30).mean())
m=M2(s,foot,kick=k.astype(np.float32)); print("real, slow kicks",summ(m,n),flush=True)
# hidden mass: companion of star 2, M3=q*M2, light L~M^4 -> mass from light M2*(1+q^4)^(1/4); true 1+q ; M2 share mean .39
q=rng.uniform(.02,1,len(Mt)); q21=rng.uniform(.3,1,len(Mt)); w=q21/(1+q21); hf=np.sqrt(1-w+w*(1+q)/(1+q**4)**.25)
m=M2(s,foot,hidfac=hf); print("real, hidden mass added (mean fac %.3f)"%hf.mean(),summ(m,n),flush=True)
np.save(f"slow_{s}.npy",k.astype(np.float32)); np.save(f"hf_{s}.npy",hf)
