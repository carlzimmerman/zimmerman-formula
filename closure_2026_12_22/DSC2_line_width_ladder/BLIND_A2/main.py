import sys, time, json
from core import *
np.set_printoptions(precision=3,suppress=True,linewidth=170)
t0=time.time(); SB=Simba(); UU=UM(); print('simba',SB.n,'um',UU.n,'c below 2.16',UU.lowc,'um set sizes at 9..12',UU.cnt[[80,130,180,205,220]],'%.0fs'%(time.time()-t0),flush=True)
def words(g,sk,lw):
    a=np.percentile(sk,97.5); b=np.percentile(lw,2.5)
    return ('LAW NEARER' if g>10 and g>a else 'HALO NEARER' if g<-10 and g<b else 'CANNOT TELL'),float(a),float(b)
def run(name,D,sb,um,free=1.0,sperr=1.0,K=40,Ks=30,foot=('canonical','alt'),verbose=True,seed=11,full=False,**kw):
    rng=np.random.default_rng(seed); out={'n':D.n,'name':name}
    S={'simba':Model(D,'simba',sky=sb,free=free).smin(Ks,rng),'um':Model(D,'um',sky=um,free=free).smin(Ks,rng)}
    R={k:evalC(D,m,D.lv,sperr,True,**kw) for k,m in S.items()}
    MS={k:mocks(D,m,R[k],K,rng) for k,m in S.items()}; CS={k:{k2:evalC(D,S[k2],MS[k],sperr,**kw)[0] for k2 in [k]} for k in S}
    for f in foot:
        L=Model(D,'law',A0[f]).smin(Ks,rng); rl=evalC(D,L,D.lv,sperr,True,**kw)
        ML=mocks(D,L,rl,K,rng); cl=evalC(D,L,ML,sperr,**kw)[0]
        o={'law':rl,'pfit_law':float((cl<rl['C']).mean())}
        for k in S:
            g=R[k]['C']-rl['C']; sk=CS[k][k]-evalC(D,L,MS[k],sperr,**kw)[0]; lw=evalC(D,S[k],ML,sperr,**kw)[0]-cl
            w,a,b=words(g,sk,lw); o[k]=dict(R[k]); o[k].update(G=float(g),word=w,p975_sky=a,p025_law=b,sky_range=[float(x) for x in np.percentile(sk,[2.5,50,97.5])],law_range=[float(x) for x in np.percentile(lw,[2.5,50,97.5])],pfit=float((CS[k][k]<R[k]['C']).mean()))
        ws=[o['simba']['word'],o['um']['word']]
        o['lane']='LAW AHEAD OF BOTH SKIES' if ws==['LAW NEARER']*2 else 'A SKY IS AHEAD' if 'HALO NEARER' in ws else 'NO CHOICE'
        out[f]=o
        if verbose:
            print('== %s %s n %d: %s  | law C %.1f (line %.1f) e %.2f pfit %.2f'%(name,f,D.n,o['lane'],rl['C'],rl['line'],rl['e'],o['pfit_law']))
            for k in S: q=o[k]; print('   %-5s G %+7.1f %-11s C %.1f line %.1f pen %.1f e %.2f pfit %.2f | sky-true %s law-true %s'%(k,q['G'],q['word'],q['C'],q['line'],q['pen'].sum(),q['e'],q['pfit'],np.round(q['sky_range'],1),np.round(q['law_range'],1)),flush=True)
            if full:
                print('   bins',D.bc,D.nb)
                for k in ['law','simba','um']:
                    q=o[k]; print('   %-5s med %s\n         s   %s\n         smin%s\n         pen %s\n         left%s\n         bias%s'%(k,q['med'],q['s'],q['smin'],q['pen'],q['left'],q['bias'])); print('         shifts',{a:round(b,2) for a,b in q['shifts'].items()},'cost %.1f'%q['cost']); print('         C(e)',np.round(q['Ce'],1)); print('         line(e)',np.round(q['linee'],1)); print('         pen(e)',np.round(q['pene'],1),flush=True)
    if full: out['S']=S
    return out
def clean(o):
    if isinstance(o,dict): return {k:clean(v) for k,v in o.items() if k!='S'}
    if isinstance(o,np.ndarray): return [round(float(x),4) for x in o]
    if isinstance(o,float): return round(o,4)
    if isinstance(o,list): return [clean(x) for x in o]
    return o
if __name__=='__main__':
    D=Discs(); r=run('main',D,SB,UU,full=True); json.dump(clean(r),open('main.json','w'),indent=1); print('%.0fs'%(time.time()-t0))
