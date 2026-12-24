"""known answer 2 again for body L, for the gift as an own a0 (G) and for stars at half size"""
from hps1b import *
S={s['name']:s for s in satellites()}
for n,k,sm in (('draco_1','L',0),('ursa_major_1','L',0),('draco_1','G',0),('coma_berenices_1','G',0),('draco_1','H',1)):
    o=run(S[n],'canonical',kind=k,small=bool(sm),host=False,Talone=.5)
    print(n,k,'half size' if sm else '',f"size {o['R']/o['R0']:.3f} spread {o['S']/o['S0']:.3f} start/measured {o['R0']/S[n]['Rh']:.2f} {o['S0']/S[n]['sig']:.2f} left {o['left']:.3f} it {o['its']:.1f}",flush=True)
