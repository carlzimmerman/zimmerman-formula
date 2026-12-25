"""Controls 2 to 4, outside errors and the words, by the letter of BRIEF.md and PLAN.md. Written before any real fit."""
import json,os,numpy as np,load as ld
c1=json.load(open('out_control1.json')); assert c1['pass']
x=c1['AC']['extra']; cal=max(.034,x); own=np.sqrt(cal**2+.0125**2+.020**2); com=np.sqrt(.018**2+.025**2)
def F(ft,row,w):
    p=os.path.join(ld.WORK,f'fit_{ft}_{row}_{w}.json'); return json.load(open(p)) if os.path.exists(p) else None
def word(ft,row):
    a,c,j=[F(ft,row,w) for w in ('A','C','AC')]
    if None in (a,c,j): return dict(word='MISSING')
    ha,hc=a['half'],c['half']; wa=hc**2/(ha**2+hc**2); r=np.hypot(wa,1-wa)
    jc=max(cal*r,x); out=np.sqrt(jc**2+(.0125**2+.020**2)*r**2+com**2); d=a['q'][2]-c['q'][2]; ed=np.sqrt(ha**2+hc**2+2*own**2)
    up=j['q'][2]+np.hypot(j['q'][4]-j['q'][2],1.96*out); lo=j['q'][2]-np.hypot(j['q'][2]-j['q'][0],1.96*out)
    w='TWO ANSWERS' if abs(d)>2*ed else ('LOW' if up<-.10 else 'REACHES THE LINE')
    g=lambda f,o:dict(middle=f['q'][2],fit68=[f['q'][1],f['q'][3]],half=f['half'],total=float(np.hypot(f['half'],o)),rhat=f['rhat'],ess=f['ess'])
    return dict(word=w,A=g(a,np.hypot(own,com)),C=g(c,np.hypot(own,com)),AC=g(j,out),diff=d,diff_error=float(ed),sigmas=float(abs(d)/ed),lower95=float(lo),upper95=float(up),outside_joint=float(out))
ROWS=['f1','q0_02','q0_05','nochance','sig10','nosupport','err0','err6']; R=dict(calibration=cal,own=float(own),common=float(com))
m=F('canonical','main','AC'); C={}
def ctl(n,row,lo,hi):
    f=F('canonical',row,'AC')
    if f and m: s=f['q'][2]-m['q'][2]; C[n]=dict(shift=s,ok=bool(lo<=s<=hi))
    else: C[n]=dict(shift=None,ok=False)
ctl('2 fineness','fine',-.03,.03); ctl('3 a0 x 10','a0x10',-.65,-.35); ctl('4 seeds','seed2',-.03,.03); R['controls']=C; R['control1']=c1['pass']; good=c1['pass'] and all(v['ok'] for v in C.values())
bad=[]
for f in sorted(os.listdir(ld.WORK)):
    if f.startswith('fit_') and f.endswith('.json') and not json.load(open(os.path.join(ld.WORK,f)))['ok']: bad.append(f)
R['fits_not_converged']=bad
print('controls',C,'| not converged:',bad)
for ft in ld.A0:
    a=word(ft,'main'); rows={r:word(ft,r) for r in ROWS}; ch=[r for r in ROWS if rows[r]['word']!=a['word']]; nb=F(ft,'nobright','AC')
    R[ft]=dict(main=a,rows=rows,changing_or_missing=ch,verdict=(a['word']+(', FRAGILE' if ch else '')) if good and a['word']!='MISSING' else 'NO WORD: a control is not passed or a fit is missing',nobright=nb and dict(q=nb['q'],half=nb['half'],n=nb['n']),pars={w:F(ft,'main',w) and F(ft,'main',w)['pars'] for w in ('AC','A','C')})
    print('\n==',ft,'==',R[ft]['verdict'],'| rows that change it:',ch)
    for r,z in [('main',a)]+list(rows.items()):
        if z['word']=='MISSING': print('  %-10s MISSING'%r); continue
        print('  %-10s %-17s'%(r,z['word']),' '.join('%s %+.3f +- %.3f (all %.3f)'%(w,z[w]['middle'],z[w]['half'],z[w]['total']) for w in ('A','C','AC')),'| A-C %+.3f, %.1f errors | joint 95: %+.3f to %+.3f'%(z['diff'],z['sigmas'],z['lower95'],z['upper95']))
    if nb: print('  without the bright of C (beside, no word): %+.3f +- %.3f, n'%(nb['q'][2],nb['half']),nb['n'])
json.dump(R,open('out_real.json','w'),indent=1)
