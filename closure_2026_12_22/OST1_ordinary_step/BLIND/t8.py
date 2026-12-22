import warnings; warnings.filterwarnings('ignore')
from lib import *
from scipy.stats import gamma,shapiro
T=curves(table()); t3=json.load(open('t3.json')); out={}
uq=(np.arange(400)+.5)/400
def tfit(S,e,mw,nu):
    W=1/gamma.ppf(uq,nu/2,scale=2/nu); em=1/math.sqrt((1/(ml(S,e)[1]**2+e**2)).sum())
    def nll(p):
        vv=np.exp(2*p[1])*W[None,:]+e[:,None]**2; return -np.log((np.exp(-.5*(S-p[0])[:,None]**2/vv)/np.sqrt(vv)).mean(1)).sum()
    q=min((minimize(nll,[0.,l],method='Nelder-Mead') for l in (-4.8,-3.8)),key=lambda q:q.fun); sc=math.exp(q.x[1])
    return round(float(q.fun),2),round(sc,4),round(float((2*norm.sf(abs(mw['S']-q.x[0])/np.sqrt(sc**2*W+mw['e']**2+em**2))).mean()),4)
for f in FT:
    O={}; nf_=sample(T,f,fit=False); m1=mw_step(f,fit=False); jr=t3[f]['joint_rows']; jm=t3[f]['joint']; jm=dict(S=jm['S_mw'],e=jm['e_mw'],s=jm['s_mw'])
    for nm,rows,m in (('fitted (frozen)',sample(T,f),mw_step(f)),('not fitted',nf_,m1),('joint',jr,jm)):
        S=np.array([r['S'] for r in rows]);e=np.array([r['e'] for r in rows]); mu,sg,emu,L0=ml(S,e); z=(S-mu)/np.sqrt(sg**2+e**2)
        o=dict(mu=mu,emu=emu,sigma=sg,shapiro=float(shapiro(z)[1]),mad_e003=float(1.4826*np.median(abs(S[e<=.03]-np.median(S[e<=.03])))),t={nu:tfit(S,e,m,nu) for nu in (2,3,5)},normal_nll=round(L0,2))
        sd=o['mad_e003']; o['p_mad']=float(2*norm.sf(abs(m['S']-mu)/math.sqrt(sd**2+m['e']**2+emu**2)))
        a=sorted(rows,key=lambda r:-abs(r['S']-mu)/math.sqrt(sg**2+r['e']**2)); o['drop_k']=[(k,round(verdict(a[k:],m)['p'],4),round(verdict(a[k:],m)['sigma'],4)) for k in (1,2,3,5,8)]; o['dropped']=[r['name'] for r in a[:8]]
        ok=(e>=.015)&(e<.03); v=verdict([r for r,q in zip(rows,ok) if q],m); o['mid_errors']=(int(ok.sum()),v['p'],v['sigma'])
        O[nm]=o; print(f,nm,json.dumps(o,default=float))
    out[f]=O
json.dump(out,open('t8.json','w'),default=float)
J=lambda n:json.load(open(n)); r=dict(lane='OST1 blind second reading',a0_ms2={'canonical':9.36e-11,'alt':1.13e-10},checks_madeup=J('t1.json'),
 K3=dict(sd_dex_simple_law_errV_below_10pc=.1326,mad=.1169,sd_all_points=.1770),section3_4=J('t2.json'),extras_attack=J('t3.json'),section5_size_length=J('t5.json'),section5_refit=J('t6.json'),attack_star_mass=J('t7.json'),attack_robust=J('t8.json'))
json.dump(r,open('blind_result.json','w'),indent=1,default=float)
