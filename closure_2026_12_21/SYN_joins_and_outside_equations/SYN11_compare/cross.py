# SYN11: are the two lanes' well numbers different because of their inputs or their equations? Each lane's own code is given the other's cluster. python3 -B cross.py canonical (or alt)
# Compared: the largest n(n+1)/2 xi k^(n-2) eta^2 in the well (limit 2/3) and the smallest eta mass over its cosmic value. SYN11B prints the first as a share of the limit.
import os, sys, math, io, contextlib
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
import numpy as np
np.seterr(all='ignore'); H=os.path.dirname(os.path.abspath(__file__)); f=sys.argv[1]; bad=0
A={'__file__':os.path.join(H,'..','SYN11A_join','syn11a_wells.py'),'__name__':'liba'}; s=open(A['__file__']).read(); av=sys.argv; sys.argv=['x',f]; exec(compile(s[:s.index('WELLS = ((')],'syn11a_wells.py','exec'),A); sys.argv=av
sys.path.insert(0,os.path.join(H,'..','SYN11B_blind')); import wells as B
class ABeta(A['Well']):                                    # SYN11B's cluster (flat core, cut at R200) in SYN11A's code
    def __init__(s,f,n,z,rc,R): s.rc,s.R=rc,R; super().__init__(f,n,z,1e14,0.1)
    def Mb(s,r): m=lambda x: x-np.arctan(x); return 1e14*m(np.minimum(r,s.R)/s.rc)/m(s.R/s.rc)
def runA(w): w.solve(); K=w.K(w.eta); return w.crit()[0], w.nsol
def runB(M,z,n,r0,r1):
    t=B.Term(n,B.XI[f][n],z); w=B.Well(M,t,B.AU[f],r0,r1); eta=np.full_like(w.r,t.eb); ok=True
    for q in np.linspace(0,1,41)[1:]:
        e,c,_=w.newton(eta if q>.03 else w.free(q)*.3,q)
        if not c: e,c,_=w.newton(w.free(q),q)
        ok&=c; eta=e
    S=t(eta); return S[3].max()*n*(n+1)/2, ok
print(f'[{f}] largest n(n+1)/2 xi k^(n-2) eta^2, limit 0.667')
for z in (1.,2.5):
    R=B.R200(6.41e14,z)
    for n in (6,8,10):
        a1,ns1=runA(A['Well'](f,n,z,1e14,.1)); b1,o1=runB(B.hern(1e14,.1),z,n,1e-4,20.)
        a2,ns2=runA(ABeta(f,n,z,.1*R,R)); b2,o2=runB(B.beta(1e14,.1*R,R),z,n,1e-4,20.)
        d1,d2=a1/b1-1,a2/b2-1; bad+=abs(d1)>.2 or abs(d2)>.2 or not (o1 and o2) or ns1!=1 or ns2!=1
        print(f'  z {z:g} n {n:2d}: dense cluster (Hernquist, 100 kpc): A {a1:.4f} B {b1:.4f} ({d1:+.1%}) | flat core ({100*R:.0f} kpc, cut at {1000*R:.0f} kpc): A {a2:.4f} B {b2:.4f} ({d2:+.1%})')
print('cells apart by more than 20 per cent, or not converged:',bad,'of 6'); sys.exit(1 if bad else 0)
