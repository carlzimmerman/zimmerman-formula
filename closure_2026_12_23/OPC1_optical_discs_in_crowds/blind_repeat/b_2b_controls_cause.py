"""Why plants shrink: planted before the clean-up with and without the 3-spread cut, and planted after the clean-up. Shuffled misses only."""
from b_common import *
import sys
foot=sys.argv[1]; a0=A0[foot]; Q=samples(); base={nm:prep(nm,q["t"],raw(nm,q["t"],a0)) for nm,q in Q.items()}
def run(when,cut,seed):
    rng=np.random.default_rng(seed); f0={}
    for nm,q in Q.items():
        o=base[nm]; use=q["use"]; y=np.where(use,q["y"],0); c=(q["comp"]&use)*1.; p=shuf(decile(o.D),rng); fake=o.fit+o.sig*(o.r/o.sig)[p]; v=[]
        for pl in (0*y,(F_OPT if nm=="optical" else F_RAD)*y,-0.02*c):
            s=prep(nm,q["t"],fake+(pl if when=="before" else 0))
            if when=="after": s.m=s.m+pl
            if not cut: s.keep=np.ones(len(y),bool)
            v.append([fit(s,use&q["lone"],[y],None,0).val[0],fit(s,use&(q["lone"]|q["comp"]),[c,y],None,0).val[0]])
        v=np.array(v); F=F_OPT if nm=="optical" else F_RAD; f0[nm]=[(v[1,0]-v[0,0])/F,(v[2,1]-v[0,1])/-0.02]
    return [f0[n] for n in Q]
for when,cut in (("before",True),("before",False),("after",True)):
    R=np.array([run(when,cut,100+i) for i in range(20)]).mean(0)
    print(foot,"planted",when,"the clean-up, cut","on " if cut else "off","| back/planted (no-plant run taken off):"," ".join(f"{n} slope {r[0]:.3f} step {r[1]:.3f};" for n,r in zip(Q,R)))
