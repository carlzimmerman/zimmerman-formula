"""Made-up clusters whose LISTED masses and sizes are off at random: what slope with size comes back? (after the reading)"""
import s_madeup as M
from s_common import *
c=M.c.copy(); des0=M.des
def noisy(A,sm,sr,seed,fast=None):
    g=np.random.default_rng(seed); q=c.copy()   # q = true places; c = listed
    # shrink the listed spread so that true + noise has the listed spread
    for col,sd in(('MassJ',sm),('r50Jpc',sr)):
        l=np.log10(c[col]); f=1-(sd/l.std())**2; q[col]=10**(l.mean()+f*(l-l.mean())+g.normal(0,sd*np.sqrt(max(f,0)),len(c)))
    M.c=q; M.preds={a:pred(c,a) for a in T.A0}; M.des=design(c); MP={a:pred(q,a) for a in T.A0}
    print(f'listed mass off by {sm}, size by {sr} dex: ',end=''); M.run(A,seed,fast=fast)
for A in('newton','half','law'):
    for sm,sr in((.2,.05),(.2,.08),(.2,.11)): noisy(A,sm,sr,3)
