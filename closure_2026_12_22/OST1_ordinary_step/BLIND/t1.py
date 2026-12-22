from lib import *
import lib,time
T=curves(table()); rng=np.random.default_rng(7); out={}
f='canonical'; base=[(g,)+windows(g['R'],4.5*g['Rd']) for g in select(T)]
base=[(g,i,o) for g,i,o,u in base if i.sum()>1 and o.sum()>1]
def err(g,i,o):
    e=g['eV']/g['V']; return math.sqrt((e[i]**2).sum()/i.sum()**2+(e[o]**2).sum()/o.sum()**2)
E_=np.array([err(*b) for b in base]); print('n',len(E_),np.percentile(E_,[0,5,10,50,90,95,100]))
for nm,s0 in (('K1',.04),('K2',0.)):
    r=np.array([ml(rng.normal(0,np.sqrt(s0**2+E_**2)),E_)[:3] for _ in range(200)])
    out[nm]=dict(mean_sigma=r[:,1].mean(),med_sigma=np.median(r[:,1]),sd_sigma=r[:,1].std(),mean_mu=r[:,0].mean(),sem_mu=r[:,0].std()/math.sqrt(200),pull_sd=(r[:,0]/r[:,2]).std())
    print(nm,out[nm])
t=time.time()
def mock(s0,mu=0.,fit=True):
    rows=[]
    for g,i,o in base:
        lu=rng.normal(0,SD); L=rng.normal(0,g['sL']); X=4.5*g['Rd']; st=rng.normal(mu,s0) if s0 else mu
        v=np.sqrt(np.maximum(g['R']*law(gN_of(g,lu),A0[f]),1))*np.exp(L+np.where(g['R']>X,.5,-.5)*st)
        v=v*(1+rng.normal(0,1,len(v))*g['eV']/np.maximum(g['V'],1))
        rows.append((st,step_sparc(g,X,A0[f],fit=fit,V=np.maximum(v,1.))))
    return rows
for fit in (True,False):
    q=[]
    for _ in range(25):
        r=mock(.04,fit=fit); q.append(ml([x[1]['S'] for x in r],[x[1]['e'] for x in r])[:2]+(np.polyfit([x[0] for x in r],[x[1]['S'] for x in r],1)[0],))
    q=np.array(q); out['chain_fit%s'%fit]=dict(sigma=q[:,1].mean(),mu=q[:,0].mean(),semmu=q[:,0].std()/5,slope=q[:,2].mean()); print('chain fit',fit,out['chain_fit%s'%fit])
rows=[]
for g,i,o in base:
    v=np.sqrt(np.maximum(g['R']*law(gN_of(g,0.),A0[f]),1)); rows.append(step_sparc(g,4.5*g['Rd'],4*A0[f],V=v))
m=ml([x['S'] for x in rows],[x['e'] for x in rows]); print('M1 on made-up exact curves: mu/emu',m[0]/m[2],m); out['M1_mock']=m[0]/m[2]
V0=MV.copy(); Lc=np.linalg.cholesky(MC)
for fT in FT:
    for pl in (0,.06,.15):
        S=[]
        for _ in range(150):
            s=rng.normal(1,.105); lib.MV=(mw_model(fT,s)+Lc@rng.normal(0,1,17))*np.where(MR>11.5,math.exp(pl/2),math.exp(-pl/2)); S.append(mw_step(fT)['S'])
        out['MWmock_%s_%s'%(fT,pl)]=(np.mean(S),np.std(S)); print('MW mock',fT,pl,np.mean(S),np.std(S))
lib.MV=V0; print(time.time()-t)
json.dump(out,open('t1.json','w'),default=float)
