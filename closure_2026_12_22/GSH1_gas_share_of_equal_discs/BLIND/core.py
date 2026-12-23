import sys; sys.path.insert(0,'BLIND_FOLDER/work')
from lib import *
import warnings; warnings.filterwarnings('ignore')
LEAN=W['lean']; P0=W['p0']; P1=W['p1']; L150=np.log10(150.)
def rule_speed(w,inc,P,p0=P0,p1=P1):
    return L150+p0+(p1+P['dslope'])*(np.log10(w/(2*np.sin(np.radians(inc))))-L150)
class Sample:
    """ms,mg measured; sg = gas error; w,inc ; pool = masses that give the density"""
    def __init__(s,ms,mg,sg,w,inc,pool_ms=None,pool_mg=None,p0=P0,p1=P1,lean=LEAN,logv=None,edges=EDG,hf=.8,sel=None):
        s.ms,s.mg,s.sg,s.w,s.inc=[np.asarray(a,float) for a in(ms,mg,sg,w,inc)]
        s.p0,s.p1,s.lean,s.logv,s.edges=p0,p1,lean,logv,edges
        a=s.ms if pool_ms is None else np.asarray(pool_ms); b=s.mg if pool_mg is None else np.asarray(pool_mg)
        s.g=dens_grad(s.ms,s.mg,a,b,hf)
    def masses(s,P):
        ms=s.ms+P['ems']**2*s.g[:,0]; mg=s.mg+s.sg**2*s.g[:,1]
        mt=np.log10(10**ms+10**mg)
        ms=ms+P['ds']+P['drift']*(mt-10)+2*P['dD']; mg=mg+P['dg']+2*P['dD']
        if P['h2kind'] is not None: ms=P['h2kind'](ms,mg)
        return ms,mg
    def arrays(s,model,foot,P):
        ms,mg=s.masses(P); mt=np.log10(10**ms+10**mg); x=mg-ms-usual(mt)
        v=s.logv if s.logv is not None else rule_speed(s.w,s.inc,P,s.p0,s.p1)
        v=v+P['uselean']*(s.lean+P['dlean'])*x
        return mt,x,v-forecast(model,foot,ms,mg,x,P)
    def beta(s,model,foot,P=None,idx=None,full=False,**kw):
        P={**DEF,**(P or {}),**kw}; mt,x,y=s.arrays(model,foot,P)
        if idx is not None: mt,x,y=mt[idx],x[idx],y[idx]
        A,k=design(mt,x,s.edges); b,r,ww,sc=huber(A,y)
        if full: return b[-1],mt,x,y,A,b,r,sc
        return b[-1]
    def boot(s,model,foot,P=None,n=200,seed=1,**kw):
        P={**DEF,**(P or {}),**kw}; mt,x,y=s.arrays(model,foot,P); rg=np.random.default_rng(seed); o=[]
        for _ in range(n):
            i=rg.integers(0,len(x),len(x)); A,k=design(mt[i],x[i],s.edges); o.append(huber(A,y[i],it=12)[0][-1])
        return np.std(o)
    SY=[('star scale','ds',.10),('drift','drift',.03),('gas scale','dg',.06),('distance','dD',.02),('width slope','dslope',.016),('lean','dlean',W['elean']),('ring','dring',.05),('ring lean','rlean',.03),('gas layout lean','layg',.025),('star layout lean','lays',.01)]
    def syst(s,model,foot,P=None,skip=()):
        P={**DEF,**(P or {})}; b0=s.beta(model,foot,P); o={}
        sy=list(s.SY)+([('halo mass','dmh',.10),('concentration','dc',.05)] if (model not in('law','newton')) else [])
        for n,k,d in sy:
            if k in skip: continue
            up=s.beta(model,foot,{**P,k:P[k]+d}); dn=s.beta(model,foot,{**P,k:P[k]-d}); o[n]=(up-dn)/2
        o['star-mass error']=(s.beta(model,foot,{**P,'ems':P['ems']+.04})-s.beta(model,foot,{**P,'ems':P['ems']-.04}))/2
        return b0,o
def word(z): return 'HOLDS' if abs(z)<=2 else 'STRAINED' if abs(z)<=3 else 'BREAKS'
LW={'HOLDS':'EQUAL MASS, EQUAL SPEED','STRAINED':'LEANS','BREAKS':'GAS SHARE MATTERS, THE LAW BREAKS'}
def load(**k):
    n=pd.read_pickle('BLIND_FOLDER/work/sample_all.pkl'); return n
def main_cut(n,nb=False): return ((n.mt>9)&(n.mt<11.5)&(True if nb else ~n.nb)).values
def mk(n,m,**kw):
    """density from all galaxies passing the cuts except the mass range"""
    lo=n.ms.values;hi=n.mg.values
    return Sample(lo[m],hi[m],np.hypot(n.mass_err.values[m],.05),n.W_50.values[m],n.s_inc.values[m],**kw)
