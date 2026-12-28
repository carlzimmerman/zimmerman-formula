"""How sharp a test with curves would be: made-up speeds only. python3 sharp.py <scatter in dex>"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; S = str(H.parents[8] / '_external_data' / 'virgo_curves') + '/'; D = str(H.parent)
# how sharp would curves be? no speed is used: only masses, distances along the slit, and the action's loss of pull at those distances
import json, re, sys
S_ = float(sys.argv[1])
sys.path[:0]=[D]; sys.argv=['x','none']
from discs import *
KPC=16.5e3/206265; M=pd.read_csv(S+'match.csv').fillna(''); full=pd.read_csv(S+'discs55.csv').set_index('AGC'); J=json.load(open(S+'reach.json')); rows={r.split(',')[0]:r.strip().split(',') for r in open(S+'rubin_rows.csv')}
def radii(name):
    p=J[name][0]; X,T=np.array([q[0] for q in p['tick']],float),np.array([q[1] for q in p['tick']],float); a,b=np.polyfit(X,T,1); return np.sort(np.abs(a*np.array(p['x'])+b))*KPC
def loss(prog,f,mb,r):
    """change of log speed at radii r for the six distances (half the change of log pull), mean over the points"""
    t=np.array([np.load(W/f'vir_{prog}_{f}_main_{x:g}.npz')['each'] for x in X]); t=np.where(np.isfinite(t),t,0.); r=np.clip(np.atleast_1d(r),2,30)
    return np.array([.5*RI((X,np.log(RAD)),t[:,n])(np.c_[np.full(len(r),np.clip(mb,9,11)),np.log(r)]).mean() for n in range(len(DS))])
def way(m,Rp,how):
    z=(np.arange(60)+.5)/60*2500; r=np.sqrt(Rp**2+z**2); rc,part=(500.,.75) if how=='PLAIN' else (1500.,.5); w=(1+(r/rc)**2)**-1.5*(r<2500); return np.interp(r,DS[::-1],m[::-1]),w/w.sum(),part
def odds(e,W_,s,out):
    b=lambda q:(1-out)*np.exp(-.5*(q/s)**2)/(s*2.5066)+out*np.exp(-.5*(q/.4)**2)/(.4*2.5066); off=np.linspace(-.06,.06,13); pr=-.5*(off/.02)**2
    L0=np.log(b(e[None]-off[:,None])).sum(1)+pr; m,w,p=W_; q=(b(e[None,:,None]-off[:,None,None]-m[None])*w[None]).sum(2); return (L0.max()-(np.log((1-p)*b(e[None]-off[:,None])+p*q).sum(1)+pr).max())
tab=[]
for v in M.itertuples():
    n=v.names.split(); a=[k for k in n if k in J]; r=radii(a[0]) if a else np.array([]); o=dict(AGC=v.AGC,name=n[0],mb=v.mb,Rp=v.Rp,Rh=v.Rh,sets=v.sets,pts=len(r),far=round(r.max(),1) if len(r) else 0,pts1=int((r>1).sum()),rf=rows[a[0]][3] if a else '')
    for f in ('canonical',):
        o['opt']=loss('two',f,v.mb,r[r>1]) if (r>1).sum()>2 else None; rh=np.linspace(max(1.5,.4*v.Rh),v.Rh,8); o['hi']=loss('two',f,v.mb,rh)
    tab.append(o)
T=pd.DataFrame(tab); sh=lambda q,i:None if q is None else round(float(q[i]),2)
P=T[T.pts>0].copy(); P['at1250'],P['at900'],P['at600']=[[sh(q,i) for q in P.opt] for i in (2,3,4)]; print(P.drop(columns=['opt','hi']).to_string(index=False))
g=np.random.default_rng(3); have=lambda k:T[T.sets.str.contains(k)]
B={'Rubin, 55 only':(T[(T.pts1>2)],'opt'),'VIVA, 55 only':(have('VIVA'),'hi'),'small discs only (<10^9.7), hydrogen maps of all':(T[T.mb<9.7],'hi'),'all 55 with hydrogen maps (MeerKAT)':(T,'hi')}
both=T.copy(); both['best']=[h if 'VIVA' in s else o for h,o,s in zip(T.hi,T.opt,T.sets)]; B['Rubin or VIVA together']=(both[both.best.notna()],'best')
for k,(q,c) in B.items():
    for s in (S_,):
        res={}
        for h in ('KIND','PLAIN'):
            z=[way(m,R,h) for m,R in zip(q[c],q.Rp)]; res[h]=(np.array([a[0] for a in z]),np.array([a[1] for a in z]),z[0][2])
        out={}
        for world in ('law','KIND','PLAIN'):
            x=[]
            for _ in range(400):
                N=len(q); e=np.where(g.random(N)<.05,g.normal(0,.4,N),g.normal(0,s,N))+g.normal(0,.02)
                if world!='law': m,w,p=res[world]; j=np.array([g.choice(60,p=y) for y in w]); e=e+(g.random(N)<p)*m[np.arange(N),j]
                x.append((odds(e,res['KIND'],s,.05),odds(e,res['PLAIN'],s,.05)))
            out[world]=np.array(x)
        print(f'{k} ({len(q)}), scatter {s}: if the law is kept, ln odds over KIND {np.round(np.quantile(out["law"][:,0],[.05,.5,.95]),1)}, over 4.5 in {np.mean(out["law"][:,0]>4.5):.2f}; over PLAIN {np.round(np.median(out["law"][:,1]),1)}, over 4.5 in {np.mean(out["law"][:,1]>4.5):.2f}; if KIND is right {np.round(np.quantile(out["KIND"][:,0],[.05,.5,.95]),1)}',flush=True)
