import json, warnings; warnings.filterwarnings('ignore')
from choices import *
R=json.load(open('main.json')); PEN={'canonical':np.array(R['canonical']['law']['pene']),'alt':np.array(R['alt']['law']['pene']),'simba':np.array(R['canonical']['simba']['pene']),'um':np.array(R['canonical']['um']['pene'])}
out={}
def build(D,sb,um=None):
    M={'canonical':Model(D,'law',A0['canonical']),'alt':Model(D,'law',A0['alt']),'simba':Model(D,'simba',sky=sb)}
    if um is not None: M['um']=Model(D,'um',sky=um)
    for m in M.values(): m.sm={e:np.zeros(len(D.ib)) for e in ES}; m.bias=m.sm; m.n0=list(m.names)
    return M
def go(name,D,M,add=None,rm=(),pen=True,emin=0.04,**kw):
    C={};E={};K={}
    for k,m in M.items():
        m.names=[n for n in m.n0 if n not in rm]
        for a,(lev,slo) in (add or {}).items():
            for e in ES: m.dF[e][a]=lev+slo*(D.c.lb.values-10.5)
            m.names.append(a)
        r=evalC(D,m,D.lv,1.0,True,**kw); c=np.array(r['linee'])+(PEN[k] if pen else 0); ok=ES>=emin-1e-9; i=np.argmin(np.where(ok,c,9e9)); C[k]=round(float(c[i]),2);E[k]=float(ES[i]);K[k]=round(r['cost'],1)
    g={k+'_'+f:round(C[k]-C[f],1) for k in M if k in('simba','um') for f in('canonical','alt')}
    out[name]={'C':C,'e':E,'G':g,'cost':K}; json.dump(out,open('fast.json','w'),indent=1); print('%-34s'%name,'C',C,'G',g,'cost',K,flush=True)
D=Discs(); SB=Simba(); UU=UM(); M=build(D,SB,UU)
go('as graded',D,M)
go('line only',D,M,pen=False)
go('level free',D,M,add={'lev':(0.3,0)})
go('slope free',D,M,add={'slo':(0,0.3)})
go('level and slope free',D,M,add={'lev':(0.3,0),'slo':(0,0.3)})
go('no shared errors but width',D,M,rm=('star','drift','gas','dist','mass','conc'))
go('star scale and drift fixed',D,M,rm=('star','drift'))
go('star scale prior only 0.05',D,M,rm=()) if False else None
go('e at least 0.10',D,M,emin=0.10); go('e at least 0.15',D,M,emin=0.15)
go('no 0.008 per step',D,M,floor=0.0)
D25=withpkl('sample_q0.25.pkl'); go('q0 0.25 (line, law and Simba)',D25,build(D25,SB),pen=False)
M2=build(D,SimbaLin()); go('Simba neighbours moved to disc',D,M2,pen=False)
print('DONE')
