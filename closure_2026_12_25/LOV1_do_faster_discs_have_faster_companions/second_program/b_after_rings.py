# after the reading: where the link sits
import sys; from b_core import *
ft=sys.argv[1]; L=leftovers(ft); T,P,o=sky(L,beam=100.); X=design(T,P); h=P["h"]; z=zscore(T["d"],T["s"]); s0=width(T["mb"][h],P["R"],ft); N=near()["N"]; Da=T["D"]/(1+T["cz"]/C); sep=P["R"]/Da[h]/1e3*ARC/60
def go(k,t):
    Y={a:(b[k] if isinstance(b,np.ndarray) else b) for a,b in X.items()}; q=fit(P["dv"][k],s0[k],z[h][k],Y,T["d"][h][k],800.,full=True); print("  %-34s b %+.2f +- %.2f (fit's own) n %d"%(t,q["b"],q["eb"],k.sum()))
print(ft)
for a,b in ((30,100),(100,150),(150,200),(200,300)): go((sep>3)&(P["R"]>=a)&(P["R"]<b),"R %d to %d kpc, beyond 3 arcmin"%(a,b))
for a,b in ((1.7,3),(3,4),(4,5),(5,8),(8,60)): go((sep>=a)&(sep<b),"%g to %g arcmin"%(a,b))
go((sep>3)&(P["R"]<200)&(sep>4),"R below 200, beyond 4 arcmin"); go((sep>3)&(P["R"]<200)&(sep>5),"R below 200, beyond 5 arcmin")
