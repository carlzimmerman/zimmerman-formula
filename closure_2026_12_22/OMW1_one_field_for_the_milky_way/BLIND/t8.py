import lib as L, math, json
from lib import *
ET=json.load(open(WK+'epstau.json')); E,T=ET['eps'],ET['tau']; D=Data(E,T); dR=abs(R1[:,None]-R1[None,:])
fits=json.load(open(WK+'fits.json'));kn=json.load(open(WK+'known.json'));me=json.load(open(WK+'mend.json'));A=json.load(open(WK+'attack_a.json'));B=json.load(open(WK+'attack_b.json'))
DD=Data(0,T,C=C1+B['amp_exp']**2*np.exp(-dR/2.)); ex={}
for f in FT:
    for nm,kw in (('direct',dict(wk='direct')),('PD',dict(reading='PD'))):
        r=lane(DD,f,**kw); print(f,nm,'solved stream',{k:r[k] for k in ('s','chi2','p','nb','nl','word')}); ex['%s %s solved stream'%(f,nm)]=r
    n=fitN(D,f); mo=nfw(f,*n[0]); print('  NFW2 halo V',np.exp(mo[1]).round(0),'plane 8.5/12.5/17.4',mo[0][[0,3,16]].round(1))
    # size of the disagreement ring to ring vs halo
    r=fits[f]['var']['base']; print('  halo rows sum %.1f, plane rows sum %.1f'%(sum(v for k,v in r['rows'].items() if k[0]=='H'),sum(v for k,v in r['rows'].items() if k[0]=='D')))
res=dict(eps=E,tau=T,free=ET['free'],free_err=ET['free_err'],main={f:fits[f] for f in FT},known=kn,mend=me,attack_rings=A,attack_other=B,extra=ex,
 table_finding='sealed RM-v plane V^2 = law(V_disc^2)+V_disc^2-V_round^2 within 0.7 to 1.8 km/s beyond 11 kpc (2.8 at 8 kpc); the reading described in the task (law of the round matter) is the sealed RM-phi; W extracted as told is 17 to 24 pct above a direct disc integral')
json.dump(res,open(WK+'blind_result.json','w'),indent=1)
