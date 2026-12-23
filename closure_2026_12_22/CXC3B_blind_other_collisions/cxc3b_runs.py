"""CXC3B run list. python3 cxc3b_runs.py [clock|bodies|more|third|bodies2.2|NAME:mg=1e12|NAME:gas=0.12|NAME:fine=1.5 ...]   five processes at most; a finished run is not done again."""
from cxc3b_lib import *
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
import sys, time
SETS={'A':(2.55,2.55),'B':(5.7,1.2),'C':(3.5,2.3)}
def name(kind,R,off,v,m,mg=3e12,gas=.17,fine=1): return f'{kind}_R{R}_o{off}_v{v}_{m}'+('' if mg==3e12 else f'_g{mg:.0e}'.replace('+',''))+('' if gas==.17 else f'_S{gas}')+('' if fine==1 else f'_F{fine}')
def one(j):
    kind,R,off,v,m,mg,gas,fine=(tuple(j)+(.17,1))[:8]; nm=name(*j); f=f'{BIG}/{nm}'
    if os.path.exists(f+'.txt') and '\nE ' in open(f+'.txt').read(): return nm,0
    t=time.time(); M=SETS[m]; info=scene(f+'.ic',R,off,v,M[0]*1e4,M[1]*1e4,bodies=kind=='bodies',mgal=mg/1e10,gasf=gas,Nc=int(60000*fine**3),Ng=int(30000*fine**3))
    run(f+'.ic',f+'.part',tend=6,theta=.75,hmin=40/fine,cour=.4,bodies=int(kind=='bodies'))
    with open(f+'.part','a') as g: g.write(f'# v0 {info["v0"]:.1f} Mtot {info["Mtot"]:.1f}\n')
    os.replace(f+'.part',f+'.txt'); os.remove(f+'.ic'); return nm,time.time()-t
def jobs(w):
    if w=='clock': return [('clock',R,o,v,m,3e12) for v in(1,2.2,4.5) for R in(300,500,1000) for m in'AB' for o in(0,150,300)]
    if w=='more': return [('clock',R,o,v,m,3e12) for v,Rs in((1.5,(1000,500,300)),) for R in Rs for m in'AB' for o in(0,150,300)]
    if w=='bodies2.2': return [('bodies',R,o,2.2,m,3e12) for R in(300,500) for m in'AB' for o in(0,300)]
    if w=='bodies': return [('bodies',R,o,v,m,3e12) for v in(1,1.5) for R in(300,500) for m in'AB' for o in(0,300)]
    if w=='third': return [('clock',R,o,v,'C',3e12) for v in(1,2.2,4.5) for R in(300,500,1000) for o in(0,150,300)]
    n,q=w.split(':'); k,R,o,v,m=n.split('_'); q,x=q.split('='); x=float(x)
    return [(k,int(R[1:]),int(o[1:]),float(v[1:]) if '.' in v else int(v[1:]),m,x if q=='mg' else 3e12,x if q=='gas' else .17,x if q=='fine' else 1)]
if __name__=='__main__':
    J=[j for w in sys.argv[1:] for j in jobs(w)]; t=time.time()
    with ThreadPoolExecutor(5) as ex:
        for nm,s in ex.map(one,J): print(f'{nm} {s:.0f} s, all {time.time()-t:.0f} s',flush=True)
