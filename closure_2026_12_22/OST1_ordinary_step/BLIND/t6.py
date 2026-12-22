import os,sys,json,math
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(k,'1')
import warnings; warnings.filterwarnings('ignore')
import numpy as np
sys.path.insert(0,'given')
import omw1_lib as L
GPF=json.load(open('t5.json')); EPS,TAU=2.4332892894744873,.04851975440979005
class DataG(L.Data):
    """rings and the two rows at 20 kpc share one table of errors: listed + sg^2 exp(-|dlnr|/lam) V V"""
    def __init__(s,sg,lam,rows20=True,**kw):
        super().__init__(eps=0.,**kw); s.rows20=rows20
        use=[] if 'D1' in s.drop else list(range(17))
        if 'D2' not in s.drop: use.append(17)
        if 'D3' not in s.drop: use.append(18)
        s.use=np.array(use,int); R=L.RD; V=np.concatenate([s.V,[s.d23[0],s.d23[1]]]); s.Vall=V
        K=sg**2*np.exp(-abs(np.log(R)[:,None]-np.log(R)[None,:])/lam)*np.outer(V,V)
        s.LL={}
        for sd,e3 in ((-1,3.4),(1,3.6)):
            C=np.zeros((19,19)); C[:17,:17]=L.C1; C[17,17]=2.8**2+9; C[18,18]=e3**2+9; C=C+K
            s.LL[sd]=np.linalg.inv(np.linalg.cholesky(C[np.ix_(s.use,s.use)])) if len(use) else None
    def res(s,mod):
        o=super().res(mod); [o.pop(k,None) for k in ('D1','D2','D3')]
        if len(s.use):
            d=(s.Vall-mod[0]); o['D1']=s.LL[-1 if d[18]<0 else 1]@d[s.use]
        return o
def summ(q): return '%-15s s %.3f chi2 %.2f N %d p %.4g %s | b %+.4f+-%.4f (%.1f) lnA %+.4f+-%.4f (%.1f)'%(q['word'],q['s'],q['chi2'],q['N'],q['p'],q['overall'],q['b'],q['eb'],q['nb'],q['lnA'],q['elnA'],q['nl'])
def rival(q,n): d=q['chi2']-(n[2]+4); return d,('LEVEL WITH IT' if abs(d)<=6 else ('WORSE' if d>6 else 'BETTER'))
out={}
for f in L.FT:
    O={}; D0=L.Data(eps=EPS,tau=TAU); q=L.lane(D0,f); n=L.fitN(D0,f); O['frozen']=dict(q,rival=rival(q,n),chi_nfw=n[2]); print('==',f,'frozen rule:',summ(q),rival(q,n),'NFW',round(n[2],2))
    m=GPF[f]['main']; sg,lam=m['sigma'],m['lam']
    def run(nm,D,**kw):
        q=L.lane(D,f,**kw); n=L.fitN(D,f); r=rival(q,n); O[nm]=dict(q,rival=r,chi_nfw=n[2],s_nfw=float(n[0][0])); print('  %-12s'%nm,summ(q),'%.1f %s NFW %.2f'%(r[0],r[1],n[2])); return q
    q=run('main',DataG(sg,lam,tau=TAU)); print('     rows',{k:round(v,2) for k,v in q['rows'].items()})
    for d in L.DN: run('drop '+d,DataG(sg,lam,tau=TAU,drop=(d,)))
    run('tau0',DataG(sg,lam,tau=0.)); run('tau x2',DataG(sg,lam,tau=2*TAU)); run('H6 131',DataG(sg,lam,tau=TAU,k6=(131.,13.))); run('PD',DataG(sg,lam,tau=TAU),reading='PD')
    # size and length moved along and off their ridge
    for nm,a,b in (('len0.5 rate',sg*math.sqrt(.5/lam),.5),('len1 rate',sg*math.sqrt(1/lam),1.),('size-1e',sg*math.exp(-m['els']),lam*math.exp(-m['ell']*m['corr'])),('size+1e',sg*math.exp(m['els']),lam*math.exp(m['ell']*m['corr'])),('rate/2',sg/math.sqrt(2),lam),('rate/4',sg/2,lam),('plus eps2.4',None,None)):
        if a is None:
            D=DataG(sg,lam,tau=TAU); E=np.zeros((19,19)); E[:17,:17]=np.eye(17)*EPS**2
            for k in (-1,1): iL=np.linalg.inv(D.LL[k]); D.LL[k]=np.linalg.inv(np.linalg.cholesky(iL@iL.T+E))
            run(nm,D)
        else: run(nm,DataG(a,b,tau=TAU))
    out[f]=O
json.dump(out,open('t6.json','w'),default=float)
