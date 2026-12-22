import warnings; warnings.filterwarnings('ignore')
from lib import *
import lib
T=curves(table()); rng=np.random.default_rng(3); out={}
GPF=json.load(open('t5.json'))
def base():
    B_=[]
    for g in select(T):
        i,o,u=windows(g['R'],4.5*g['Rd'])
        if i.sum()>1 and o.sum()>1: B_.append((g,i,o,u))
    return B_
BB=base()
def step_floor(g,a,fl):          # star mass fitted with a further error per point, S and its error as frozen
    ev0=g['eV'].copy(); g['eV']=np.hypot(ev0,fl*g['V']); r=step_sparc(g,4.5*g['Rd'],a); g['eV']=ev0
    q=step_sparc(g,4.5*g['Rd'],a); r['e']=q['e']; return r
def mw_floor(f,fl):
    C=MC+(fl*np.diag(MV))**2; Ci=np.linalg.inv(C)
    s=minimize_scalar(lambda s:(MV-mw_model(f,s))@Ci@(MV-mw_model(f,s))+((s-1)/.105)**2,bounds=(.3,2),method='bounded').x
    m=mw_step(f,fit=False); i,o,u=windows(MR,11.5); e=np.log(MV/mw_model(f,s)); return dict(S=float(e[o].mean()-e[i].mean()),e=m['e'],s=float(s))
for f in FT:
    O={}; head=sample(T,f); mw=mw_step(f); lu=np.array([r['lu'] for r in head]); e=np.array([r['e'] for r in head]); S=np.array([r['S'] for r in head]); S1=np.array([r['S'] for r in sample(T,f,fit=False)])
    O['lu']=dict(sd=float(lu.std()),beyond2=int((abs(lu)>2*SD).sum()),beyond3=int((abs(lu)>3*SD).sum())); print('==',f,'ln star mass moves: sd %.2f (prior %.2f), beyond 2 prior errors %d, beyond 3 %d'%(lu.std(),SD,O['lu']['beyond2'],O['lu']['beyond3']))
    sl=[(step_sparc(dict(g,V2d=g['V2d']*math.exp(.1),V2b=g['V2b']*math.exp(.1)),4.5*g['Rd'],A0[f],fit=False)['S']-step_sparc(dict(g,V2d=g['V2d']*math.exp(-.1),V2b=g['V2b']*math.exp(-.1)),4.5*g['Rd'],A0[f],fit=False)['S'])/.2 for g,_,_,_ in BB]; O['dSdlu']=(float(np.median(sl)),float(np.std(sl))); print('  dS/dln(star mass): middle %.3f sd %.3f; MW'%O['dSdlu'],mw_step(f,full=True)['dSds']); print('  spread of S from prior star mass alone',SD*float(np.sqrt(np.mean(np.square(sl)))))
    print('  biggest movers', [(r['name'],round(r['lu'],2),round(r['S'],3),round(a,3)) for r,a in sorted(zip(head,S1),key=lambda t:-abs(t[0]['lu']))[:9]])
    for nm,ok in (('e<.015',e<.015),('.015-.03',(e>=.015)&(e<.03)),('e>=.03',e>=.03)):
        m=ml(S[ok],e[ok]); m1=ml(S1[ok],e[ok]); O['sig_'+nm]=(int(ok.sum()),m[1],m1[1]); print('  width for',nm,'n',ok.sum(),'fitted %.4f  not fitted %.4f'%(m[1],m1[1]))
    for fl in (.01,.02,.03,.05):
        rows=[step_floor(g,A0[f],fl) for g,_,_,_ in BB]; m=mw_floor(f,fl); v=verdict(rows,m); O['fitfloor%s'%fl]={k:v[k] for k in ('word','p','p_raw','sigma','mu','e_mu','S_mw')}; O['fitfloor%s'%fl]['lu_sd']=float(np.std([r['lu'] for r in rows])); print('  star mass fitted with %.0f%% per point:'%(100*fl),{k:(round(x,4) if isinstance(x,float) else x) for k,x in O['fitfloor%s'%fl].items()})
    rows=[]
    for g,_,_,_ in BB:                     # star mass held to 2 prior errors
        r=step_sparc(g,4.5*g['Rd'],A0[f])
        if abs(r['lu'])>2*SD:
            q=math.exp(math.copysign(2*SD,r['lu'])); r=dict(step_sparc(dict(g,V2d=g['V2d']*q,V2b=g['V2b']*q),4.5*g['Rd'],A0[f],fit=False))
        rows.append(r)
    v=verdict(rows,mw); O['clip2']={k:v[k] for k in ('word','p','p_raw','sigma')}; print('  star mass held within 2 prior errors',O['clip2'])
    # what true width gives the frozen width? steps planted, whole chain
    def chain(s0,n=20):
        q=[]
        for _ in range(n):
            Sx=[];ex=[]
            for g,i,o,u in BB:
                X=4.5*g['Rd']; st=rng.normal(0,s0) if s0 else 0
                v=np.sqrt(np.maximum(g['R']*law(gN_of(g,rng.normal(0,SD)),A0[f]),1))*np.exp(rng.normal(0,g['sL'])+np.where(g['R']>X,.5,-.5)*st)
                r=step_sparc(g,X,A0[f],V=np.maximum(v+rng.normal(0,1,len(v))*g['eV'],1.)); Sx.append(r['S']);ex.append(r['e'])
            q.append(ml(Sx,ex)[1])
        return float(np.mean(q)),float(np.std(q))
    G_=(.015,.02,.025,.03,.035,.04); C=[chain(s) for s in G_]; sf=verdict(head,mw)['sigma']; st=float(np.interp(sf,[c[0] for c in C],G_)); O['transfer']=dict(true=G_,fitted=C,true_for_real=st)
    print('  planted width -> width read:',[(a,round(c[0],4),round(c[1],4)) for a,c in zip(G_,C)],' real',round(sf,4),'<- true',round(st,4))
    # and the same for the Milky Way: how much of a planted step is read
    V0=lib.MV.copy(); r=[]
    for pl in (.03,.08): lib.MV=mw_model(f,1.)*np.where(MR>11.5,math.exp(pl/2),math.exp(-pl/2)); r.append(mw_step(f)['S'])
    lib.MV=V0; k=(r[1]-r[0])/.05; b=ml(S,e); zc=(mw['S']/k)/math.sqrt(st**2+(mw['e']/k)**2+(b[2]*st/sf)**2); O['mw_keep']=float(k); O['p_transfer']=float(2*norm.sf(zc)); print('  Milky Way keeps',round(k,3),'of a planted step; p with both undone',O['p_transfer'])
    # misfits of section 5 put through the frozen chain
    sg,lam=GPF[f]['main']['sigma'],GPF[f]['main']['lam']; i,o,u=windows(MR,11.5); w=np.where(o,1/o.sum(),0)-np.where(i,1/i.sum(),0); K=sg**2*np.exp(-abs(np.log(MR)[:,None]-np.log(MR)[None,:])/lam); sw=math.sqrt(w@K@w); O['gp_step_sd_mw']=sw
    ws=[]
    for g,ii,oo,uu in BB:
        lr=np.log(g['R']); wg=np.where(oo,1/oo.sum(),0)-np.where(ii,1/ii.sum(),0); ws.append(math.sqrt(wg@(sg**2*np.exp(-abs(lr[:,None]-lr[None,:])/lam))@wg))
    O['gp_step_sd_gal']=float(np.median(ws)); L=np.linalg.cholesky(K+1e-12*np.eye(17)); Lc=np.linalg.cholesky(MC); q=[]
    for _ in range(600): lib.MV=mw_model(f,rng.normal(1,.105))*np.exp(L@rng.normal(size=17))+Lc@rng.normal(size=17); q.append(mw_step(f)['S'])
    lib.MV=V0; q=np.array(q); O['gp_mock_mw']=dict(sd=float(q.std()),p=float((abs(q)>=mw['S']).mean())); print('  size+length: spread of a step (MW rings) %.4f, galaxies %.4f; mock Milky Ways through frozen chain: sd %.4f, share with |S| as large %.3f'%(sw,O['gp_step_sd_gal'],q.std(),O['gp_mock_mw']['p']))
    qs=[]
    for _ in range(20):
        Sx=[];ex=[]
        for g,i_,o_,u_ in BB:
            lr=np.log(g['R']); n=len(lr); Lg=np.linalg.cholesky(sg**2*np.exp(-abs(lr[:,None]-lr[None,:])/lam)+1e-10*np.eye(n)); v=np.sqrt(np.maximum(g['R']*law(gN_of(g,rng.normal(0,SD)),A0[f]),1))*np.exp(rng.normal(0,g['sL'])+Lg@rng.normal(size=n)); r=step_sparc(g,4.5*g['Rd'],A0[f],V=np.maximum(v+rng.normal(0,1,n)*g['eV'],1.)); Sx.append(r['S']);ex.append(r['e'])
        qs.append(ml(Sx,ex)[1])
    O['gp_through_chain_sigma']=(float(np.mean(qs)),float(np.std(qs))); print('  made-up galaxies with that size+length read through frozen chain: width %.4f+-%.4f (real %.4f)'%(np.mean(qs),np.std(qs),sf))
    # remove worst / kinds
    G_={r['name']:T[r['name']] for r in head}
    for nm,t in (('no edge-on >80',lambda g:g['inc']<=80),('no big spirals T<=2',lambda g:g['T']>2),('T>=3,V>=120',lambda g:g['T']>=3 and g['Vf']>=120),('V 180-280',lambda g:180<=g['Vf']<=280),('no gross star mass |lu|>.5',lambda g:abs([r for r in head if r['name']==g['name']][0]['lu'])<=.5),('accurate distance',lambda g:g['fD'] in (2,3,5))):
        r=[q for q in head if t(G_[q['name']])]; r1=[q for q in sample(T,f,fit=False) if t(G_[q['name']])]; v=verdict(r,mw); v1=verdict(r1,mw_step(f,fit=False)); O['cut_'+nm]=dict(n=len(r),word=v['word'],p=v['p'],sigma=v['sigma'],p_nofit=v1['p'],sigma_nofit=v1['sigma'],word_nofit=v1['word']); print('  cut %-28s n %d %s p %.4f sig %.4f | star mass not fitted %s p %.3f sig %.4f'%(nm,len(r),v['word'],v['p'],v['sigma'],v1['word'],v1['p'],v1['sigma']))
    out[f]=O
json.dump(out,open('t7.json','w'),default=float)
