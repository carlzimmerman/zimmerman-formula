from hps1b import *
S={s['name']:s for s in satellites()}
for f in A0:
    o=run(S['draco_1'],f,host=False,Talone=.3,sign=-1.); ok=abs(o['R']/o['R0']-1)<.1 and abs(o['S']/o['S0']-1)<.1
    print(f,'a push that pulls: size',round(o['R']/o['R0'],3),'spread',round(o['S']/o['S0'],3),'NOT CAUGHT' if ok else 'REFUSED'); bad=ok
sys.exit(0 if bad else 1)
