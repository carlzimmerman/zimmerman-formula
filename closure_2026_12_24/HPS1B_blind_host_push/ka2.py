from hps1b import *
import time
foot=sys.argv[1]; sign=float(sys.argv[2]) if len(sys.argv)>2 else 1.; S={s['name']:s for s in satellites()}
for n in ('draco_1','segue_1','bootes_1','sextans_1','carina_1'):
    t=time.time(); o=run(S[n],foot,host=False,Talone=1.,Tcap=.25 if n=='segue_1' else 1.,sign=sign); ok=abs(o['R']/o['R0']-1)<.1 and abs(o['S']/o['S0']-1)<.1
    print(foot,'sign',sign,n,f"t {o['tmesh']:.2f} size {o['R']/o['R0']:.3f} spread {o['S']/o['S0']:.3f} (start/measured {o['R0']/S[n]['Rh']:.2f} {o['S0']/S[n]['sig']:.2f}) left {o['left']:.3f} it {o['its']:.1f} dt {o['dt']*1000:.2f} Myr",'OK' if ok else 'REFUSED',f"{time.time()-t:.0f}s",flush=True)
