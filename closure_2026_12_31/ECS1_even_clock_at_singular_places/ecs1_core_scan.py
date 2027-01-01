"""ECS1: strong point (self-similar, n = 3 type) inside a nearly even cloud: which are met, and which of those are hidden from far though light leaves p?"""
import warnings; warnings.filterwarnings('ignore')
from ecs1_core import *; from ecs1_scan import touching, ray
for A,B in ((50,.006),(50,.003),(20,.01),(200,.001)):
    for b in (8,9,10,11,12,13,14,16,18):
        cl=Cloud(3,b,(A,B)); p=touching(cl); q=ray(cl); m,_,dts,_=cl.shell(np.log(b*1e-9))
        print("core A = %g, B = %g, b = %g: eta %.0f  met %s  light %s"%(A,B,b,dts/m,'yes T_p = %.3f'%p['T'] if p['ok'] else 'no','gets out' if q and q>2 else 'falls back' if q is not None else 'none leaves'))
