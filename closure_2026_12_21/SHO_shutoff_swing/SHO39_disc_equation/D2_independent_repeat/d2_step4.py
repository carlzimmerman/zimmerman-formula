from d2_core import *
import sys
G=load(); z=np.load(os.path.join(H,"d2_gas_cache.npz")); dv={g["nm"]:z["nu|"+g["nm"]+"|d"] for g in G}; s2={g["nm"]:z["nu|"+g["nm"]+"|s2"] for g in G}
kw=dict(dvg=dv,s2=s2)
for s in ("out","clean","in_lo","in_hi"):
    show("base",s,run(G,s,**kw))
    show("+grad.03",s,run(G,s,grad=.03,**kw)); show("-grad.03",s,run(G,s,grad=-.03,**kw))
    for f in (.75,.5,.25,0.): show("ripple %.2f"%f,s,run(G,s,f=f,wid=.3,**kw))
