import sys; from rev_lib import *
import json, itertools
S=sparc(); print(len(S),'galaxies')
ok=[s['e']/s['V']<0.1 for s in S]
def stars(s,U): return U*(s['L']-s['Lb'])+1.4*U*s['Lb']
def bars(s,U): return s['vg2']+U*s['vd2']+1.4*U*s['vb2']
res=[]; H={}; C={c:cmodel(c) for c in CSC}
for c in C: print(c,'c at 1e11,12,13',10**np.interp([11,12,13],lm,C[c]))
for rel in list(REL)+['mandelbaum16_blue']:
    for how in ('count','mean'):
        if rel.startswith('mand') and how=='mean': continue
        H[rel,how]=halo_of_star(rel,how); print('%-18s %-5s'%(rel,how),'log Mh at log M* 8,9,10,10.5,11,11.3:',np.round(np.interp([8,9,10,10.5,11,11.3],sgrid,H[rel,how][0]),2),'spread',np.round(np.interp([8,10,11],sgrid,H[rel,how][1]),2))
def slope(dl,lMb):   # per-galaxy a0 against ordinary mass
    m=np.isfinite(dl); return np.polyfit(lMb[m],dl[m],1)[0]
obs={}
def gal_a0(b,g):     # per-galaxy a0, mean of log g offsets turned into a0: one fit per galaxy
    return np.log10(fit_a0(b,g)[0])
for U in (.4,.5,.6):
    B=[bars(s,U)[o]/s['r'][o]*ACC for s,o in zip(S,ok)]; Go=[s['V'][o]**2/s['r'][o]*ACC for s,o in zip(S,ok)]
    good=[b>0 for b in B]; B=[b[k] for b,k in zip(B,good)]; Go=[b[k] for b,k in zip(Go,good)]
    W=np.concatenate([np.ones(len(b))/max(len(b),1) for b in B]); b=np.concatenate(B); g=np.concatenate(Go)
    lMb=np.array([np.log10(1e9*(stars(s,U)+1.33*s['MHI'])) for s in S]); use=[len(x)>=3 for x in B]
    ga=np.array([gal_a0(x,y) if k else np.nan for x,y,k in zip(B,Go,use)])
    a,r=fit_a0(b,g); aw,rw=fit_a0(b,g,W); 
    obs[U]=(a,aw); print('SKY U=%.1f points %d a0 %.3e rms %.3f | equal galaxies %.3e rms %.3f | slope with mass %+.3f'%(U,len(b),a,r,aw,rw,slope(ga,lMb)))
    for (rel,how),c,con in itertools.product(H,C,(0,1)):
        gh=[]
        for s,o,k in zip(S,ok,good):
            r_=s['r'][o][k]; vb=bars(s,U)[o][k]; lM=np.interp(np.log10(1e9*stars(s,U)),sgrid,H[rel,how][0]); lc=np.interp(lM,lm,C[c])
            gh.append((vb+vh2(r_,lM,lc,vb,con))/r_*ACC)
        x=np.concatenate(gh); a_,r_=fit_a0(b,x); aw_,rw_=fit_a0(b,x,W)
        gg=np.array([gal_a0(p,q) if k else np.nan for p,q,k in zip(B,gh,use)])
        res.append(dict(U=U,rel=rel,how=how,c=c,con=con,a0=a_,a0w=aw_,rms=r_,slope=slope(gg,lMb),rms_sky=float(np.sqrt(np.mean(np.log10(x/g)**2))),bias=float(np.mean(np.log10(x/g))),ratio=a_/a,ratiow=aw_/aw))
json.dump(res,open('rev1.json','w'),indent=0)
print('\nU=0.5: a0/1e-10 (points) ; ratio to sky; slope; rms of halos against sky')
for con in (0,1):
    for (rel,how) in H:
        print('%-18s %-5s con %d '%(rel,how,con)+' | '.join('%.2f %.2f %+.2f %.3f'%(q['a0']*1e10,q['ratio'],q['slope'],q['rms_sky']) for q in res if (q['rel'],q['how'],q['con'],q['U'])==(rel,how,con,.5)))
def rng(f,k='a0'): 
    v=np.array([q[k] for q in res if f(q)]); return 'n %d min %.3g p16 %.3g med %.3g p84 %.3g max %.3g sd(log) %.3f'%(len(v),v.min(),*np.percentile(v,[16,50,84]),v.max(),np.std(np.log10(v)) if v.min()>0 else 0)
for k in ('a0','ratio','a0w','ratiow'):
    print(k,'all          ',rng(lambda q:1,k)); print(k,'count, U .5  ',rng(lambda q:q['how']=='count' and q['U']==.5,k))
    print(k,'count .5 nocon',rng(lambda q:q['how']=='count' and q['U']==.5 and not q['con'],k)); print(k,'count .5 con  ',rng(lambda q:q['how']=='count' and q['U']==.5 and q['con'],k))
    print(k,'late types    ',rng(lambda q:q['how']=='count' and q['rel'] in('behroozi19_sf','puebla15_blue','mandelbaum16_blue'),k))
print('EMG-like choice moster13/dutton14/none/.5:',[(q['how'],round(q['a0']*1e10,3),round(q['ratio'],2)) for q in res if q['rel']=='moster13' and q['c']=='dutton14' and not q['con'] and q['U']==.5])
