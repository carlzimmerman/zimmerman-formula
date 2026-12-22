from lib import *
T=curves(table()); out={}
def gmw(R): return float(np.interp(R,np.sort(MR),((MS+MG)/MR)[np.argsort(MR)]))
GX=gmw(11.5); print('MW ordinary pull at 11.5 kpc km2/s2/kpc',GX,'m/s2',GX/CONV)
def X10(g):
    gn=gN_of(g,0.); r=g['R']; k=np.where((gn[:-1]>=GX)&(gn[1:]<GX))[0]
    if len(k)==0: return None
    j=k[-1]; t=(math.log(gn[j])-math.log(GX))/(math.log(gn[j])-math.log(gn[j+1])); return math.exp(math.log(r[j])+t*math.log(r[j+1]/r[j]))
for f in FT:
    mw=mw_step(f,full=True); mwr=mw_step(f,'rmv',full=True); R={}
    head=sample(T,f); R['main']=verdict(head,mw)
    R['v1']=verdict(sample(T,f,fit=False),mw_step(f,fit=False))
    R['v2']=verdict(sample(T,f,4.0),mw); R['v3']=verdict(sample(T,f,5.0),mw)
    R['v4']=verdict(sample(T,f,vmin=150),mw)
    R['v5']=verdict(sample(T,f,shared=True),mw); R['v6']=verdict(head,mw,nosub=True)
    R['v7']=verdict(sample(T,f,qmax=1),mw); R['v8']=verdict(sample(T,f,imin=40,imax=80),mw)
    R['v9']=verdict(sample(T,f,smooth=True),mw); R['v10']=verdict(sample(T,f,Xof=X10),mw)
    R['v11']=verdict(head,mwr)
    R['ktg1_3.6pc']=verdict(head,mw,extra=.036)
    R['M1']=verdict(sample(T,f,a=4*A0[f]),mw_step(f,a=4*A0[f]))
    R['M2']=verdict(head,mw_step(f,plant=.15))
    R['M3']=verdict(sample(T,f,swap=True),mw_step(f,swap=True))
    for x in (4.0,5.0): R['side_MWX_%s'%x]=verdict(sample(T,f,x),mw_step(f,X=x*2.55)) if min(mw_step(f,X=x*2.55)['ni'],mw_step(f,X=x*2.55)['no'])>=2 else None
    w=R['main']['word']; R['moves']=[k for k in ('v1','v2','v3','v4','v5','v6','v7','v8','v9','v10','v11') if R[k]['word']!=w]
    R['mw']=mw; R['mw_rmv']=mwr; R['rows']=head; out[f]=R
    print('=====',f,'MW',{k:v for k,v in mw.items() if k!='ering'}); print('ring e',np.round(mw['ering'],3))
    for k,v in R.items():
        if isinstance(v,dict) and 'word' in v: print('%-12s %-9s %s p %.4f p_raw %.3f(%d/%d) S %.4f+-%.4f mu %.4f+-%.4f(%.1f) sig %.4f %s n %d'%(k,v['word'],'CONT' if v['contested'] else '    ',v['p'],v['p_raw'],v['k'],v['nraw'],v['S_mw'],v['e_mw'],v['mu'],v['e_mu'],v['t_mu'],v['sigma'],v['tilt'],v['n']))
    print('moves',R['moves'])
    for r in sorted(head,key=lambda r:-r['S']): print('  %-10s S %+.4f e %.4f lu %+.2f L %+.3f chi %.1f n %d (%d,%d) V %.0f T %d Q %d inc %.0f'%(r['name'],r['S'],r['e'],r['lu'],r['L'],r['chi'],r['n'],r['ni'],r['no'],T[r['name']]['Vf'],T[r['name']]['T'],T[r['name']]['Q'],T[r['name']]['inc']))
json.dump(out,open('t2.json','w'))
