from bl import *
import sys, warnings, time, pickle
from multiprocessing import get_context
warnings.filterwarnings('ignore',category=RuntimeWarning)
_B=None
LINKS=('link0','sfr','link42'); NDR=6
def zscore(v):
    from scipy.special import ndtri
    r=np.empty(len(v)); r[np.argsort(v)]=np.arange(len(v)); return ndtri((r+.5)/len(v))
def labels(B,o,share,kind,rg,flip=0.):
    """blue lone hosts of the box: the sky's share of blue among lone hosts, by fine star mass"""
    g=o['g']; bl=np.zeros(len(g),bool); logm=np.log10(np.where(B['upid'][g]==-1,B['m'][g],B['mp'][g])); sf=B['obs_sfr'][g]
    for f in range(NF):
        q=np.flatnonzero(o['lone']&(o['fine']==f)); 
        if len(q)==0: continue
        e=rg.normal(0,1,len(q)); x={'link0':lambda: e,'sfr':lambda: -zscore(sf[q]+1e-9*rg.random(len(q))),'link42':lambda: .42*zscore(logm[q]+1e-6*e)+np.sqrt(1-.42**2)*e}[kind]()
        n=int(round(share[f]*len(q))); bl[q[np.argsort(x)[:n]]]=True
    if flip>0:
        q=np.flatnonzero(o['lone']); bl[q]^=rg.random(len(q))<flip
    return bl
def job(a):
    global _B
    ax,cum,c,share,want=a
    if _B is None: _B=loadbox()
    B=_B; lm=boxmass(B,cum,c); O=box(B,lm,ax,c); rg=np.random.default_rng([c['seed'],ax,99]); res=dict(all=np.zeros((3,27,2,NF,NB)),n=[],nh=[])
    if want>=2: r3,mi=satstars(B,lm); res['law']={}; res['own']=[]
    for s,o in enumerate(O):
        res['all'][s]=bhist(o,s)[:,0]; res['nh'].append(np.bincount(o['fine'][o['lone']],minlength=NF)); res['n'].append(len(o['I']))
        for k in (LINKS if want>=1 else ()):
            nd=1 if k=='sfr' else NDR; res.setdefault(k,np.zeros((3,27,2,2,NF,NB)))[s]=sum(bhist(o,s,colour=~labels(B,o,share[s],k,rg,c['flip'])) for _ in range(nd))/nd
        if want>=2:
            for ft in ACK:
                for iN,N in enumerate(NLAW): dv,own,f=lawdv(B,lm,o,r3,mi,N,ft); res['law'].setdefault((ft,N),np.zeros((3,27,2,NF,NB)))[s]=bhist(o,s,dv=dv)[:,0]
            res['own'].append((own.mean(),(B['upid'][o['g'][o['I']]]!=-1).mean()))
    return res
def boxall(pool,cum,c,share,want):
    rs=pool.map(job,[(ax,cum,c,share,want) for ax in range(3)]); out={}
    for k in rs[0]:
        if k=='law': out[k]={q:sum(r[k][q] for r in rs) for q in rs[0][k]}
        elif k in ('n','nh'): out[k]=np.array([r[k] for r in rs])
        elif k=='own': out[k]=np.array([r[k] for r in rs])
        else: out[k]=sum(r[k] for r in rs)
    return out
def skyall(D,which,c):
    S=sky(D,which,c); H=skyhist(S); share=np.array([[ (~S['red'])[S['lone']&(S['sh']==s)&(S['fine']==f)].mean() if (S['lone']&(S['sh']==s)&(S['fine']==f)).any() else 0 for f in range(NF)] for s in range(3)]); return S,H,share
def pulls(HS,HB,rb=None):
    """sigma^2 in nine classes: sky [41,3,3], box [28,3,3]; HS [40,2,2,3,NF,NB]; HB [3,27,2,NF,NB]"""
    pick=(lambda x,a: x.sum(a)) if rb is None else (lambda x,a: x.take(rb,a)); s=leave(pick(HS.sum(1),1)); b=leave(np.moveaxis(pick(HB,2),0,1)); t=s[0].sum(-1)
    s3=fitw(three(s).sum(-2)); b3=fitw(wmatch(three(b),t.reshape(3,3,3))); return s3,b3,t.reshape(3,3,3).sum(-1)
def meanf(s3,b3,t,nmin=30,w=None,mask=None):
    f=s3[0]/b3[0]; es=jk(s3)/s3[0]; eb=jk(b3)/b3[0]; re=np.sqrt(es**2+eb**2); ok=(t>=nmin)&np.isfinite(f)&(re>0)
    if mask is not None: ok&=mask
    if w is None: w=np.where(ok,1/np.where(ok,re,1)**2,0)
    w=w/w.sum(); m=lambda s,b: np.nansum(w*s/b,axis=(-1,-2)); F=m(s3[0],b3[0]); e=np.hypot(jk(m(s3,b3[:1])),jk(m(s3[:1],b3))); chi=np.nansum(np.where(ok,((f-F)/(re*f))**2,0)); return dict(f=F,e=e,cls=f,ecls=re*f,w=w,chi=chi,dof=int(ok.sum())-1,es=es*f,eb=eb*f)
def colratio(HS,HB):
    """blue over red pull, sky over box, six classes; HB [3,27,2(colour),2,NF,NB]"""
    s=leave(HS.sum(2)); b=leave(HB.sum(3).transpose(1,2,0,3,4)); t=s[0,0].sum(-1)          # target: pairs of the sky's blue hosts, by shell and fine mass
    q=lambda x: fitw(wmatch(three(x),t.reshape(3,3,3)))[...,:2]                      # two lighter classes
    sb,sr=q(s[:,0]),q(s[:,1]); bb,br=q(b[:,0]),q(b[:,1]); raw=sb/sr; bx=bb/br; er=jk(raw)/raw[0]; eb=jk(bx)/bx[0]; w=1/(er**2+eb**2); w/=w.sum(); m=lambda a,b: (w*a/b).sum((-1,-2)); mr=lambda a: (w*a).sum((-1,-2))
    # joint fit: one ratio for all six, floors free
    def joint(x,bxr):
        P0=prof(wmatch(three(x[0]),t.reshape(3,3,3))[:,:2].reshape(6,NB)); P1=prof(wmatch(three(x[1]),t.reshape(3,3,3))[:,:2].reshape(6,NB)); lR=np.linspace(np.log(.2),np.log(3),141); ls=np.log(SG); LL=np.zeros(len(lR))
        for k in range(6):
            sh=lR/2+np.log(bxr.reshape(6)[k])/2; LL+=np.array([(P1[k]+np.interp(ls+d,ls,P0[k])).max() for d in sh])
        i=np.clip(LL.argmax(),1,139); y=LL[i-1:i+2]; d=.5*(y[0]-y[2])/(y[0]-2*y[1]+y[2]); return np.exp(lR[i]+d*(lR[1]-lR[0]))
    J=np.array([joint(x,bx[0]) for x in s]); Jb=np.array([joint(b[0],np.ones((3,2)))])
    return dict(raw=mr(raw[0]),eraw=jk(mr(raw)),box=mr(bx[0]),r=m(raw[0],bx[0]),e=np.hypot(jk(m(raw,bx[:1])),jk(m(raw[:1],bx))),cls=raw[0]/bx[0],ecls=np.sqrt(er**2+eb**2)*raw[0]/bx[0],rawcls=raw[0],boxcls=bx[0],n=t.reshape(3,3,3).sum(-1)[:,:2],joint=J[0],ej=np.hypot(jk(J),J[0]*jk(mr(bx))/mr(bx[0])),jbox=Jb[0])
def word_all(f,e,fl):
    """fl: law pull at N 1.15 .. 2 as function"""
    E=np.hypot(e,.06); f2=fl(2.); g=np.array([fl(n) for n in np.linspace(1.15,2,18)])
    if .85<=f<=1.15 and (f-f2)>=5*E: return 'ORDINARY HALOS AGAIN'
    if f<.75 and np.min(np.abs(f-g))<=2*E: return 'THE LAW ON STARS'
    if abs(f-1)>=3*E and not .85<=f<=1.15: return 'NEITHER'
    return 'CANNOT TELL'
def word_col(rs,sysm=.06):
    E=[np.hypot(r['e'],sysm) for r in rs]
    if all((1-r['r'])>=3*e for r,e in zip(rs,E)): return 'BLUE PULLS LESS AGAIN'
    if all(abs(1-r['r'])<=2*e and r['r']-.61>=2*e for r,e in zip(rs,E)): return 'DOES NOT REPEAT'
    return 'CANNOT TELL'
def analyse(which,c,pool,D,want=2,verbose=True,pr=print):
    S,HS,share=skyall(D,which,c); cum=cumul(D,which,c); bx=boxall(pool,cum,c,share,want); s3,b3,t=pulls(HS,bx['all']); M=meanf(s3,b3,t); hn=np.array([np.bincount(S['fine'][S['lone']&(S['sh']==s)],minlength=NF) for s in range(3)]); cs=HS.sum((0,1,2,5))/np.maximum(hn,1); cb=bx['all'].sum((1,2,4))/np.maximum(bx['nh'].sum(0),1); rich=np.array([[(hn[s,3*i:3*i+3]*cs[s,3*i:3*i+3]).sum()/(hn[s,3*i:3*i+3]*cb[s,3*i:3*i+3]).sum() for i in range(3)] for s in range(3)]); R=dict(M=M,sky=s3,box=b3,t=t,share=share,rich=rich); A2=lambda a: np.array2string(np.asarray(a),precision=2,suppress_small=True,max_line_width=200).replace('\n','')
    if verbose:
        L_=S['lone']; mc=np.clip(S['fine']//3,0,2)
        for s in range(3): pr(' shell',SH[s],'lone red',np.bincount(mc[L_&S['red']&(S['sh']==s)],minlength=3),'blue',np.bincount(mc[L_&~S['red']&(S['sh']==s)],minlength=3),'| companions red',HS[:,1,:,s].sum((0,1,3)).reshape(3,3).sum(1).astype(int),'blue',HS[:,0,:,s].sum((0,1,3)).reshape(3,3).sum(1).astype(int),'| box lone per line',bx['nh'][:,s].reshape(3,3,3).sum(2).mean(0).round(0),'companions',(bx['all'][s].sum((0,1,3)).reshape(3,3).sum(1)/3).round(0))
        pr(' number per 1000 Mpc3 above 9.8 10 10.5 11 11.5:',A2([1000*np.interp(-x,-cum[0],cum[1]) for x in (9.8,10,10.5,11,11.5)]))
        if want>=2: pr(' companions that sit in the host\'s own halo, hosts that are not centrals (by shell):',A2(bx['own'].mean(0)))
        pr(' speeds sky (km/s) [shell][mass]',A2(np.sqrt(s3[0])),' box',A2(np.sqrt(b3[0])))
        pr(' nine classes f',A2(M['cls']),'+-',A2(M['ecls']),'\n   weights',A2(M['w']))
    pr(' ALL GALAXIES f = %.3f +- %.3f (with 0.06: %.3f); chi2 %.1f for %d'%(M['f'],M['e'],np.hypot(M['e'],.06),M['chi'],M['dof']))
    if verbose:
        for nm,ax in (('by shell',0),('by star mass',1)):
            q=[]
            for i in range(3):
                mk=np.zeros((3,3),bool); mk[(i,slice(None)) if ax==0 else (slice(None),i)]=True; m=meanf(s3,b3,t,mask=mk); q.append('%.3f +- %.3f'%(m['f'],m['e']))
            pr(' ',nm,' | '.join(q))
    pr('  companions per lone host, sky over box at equal star mass [shell][mass]:',A2(rich),' all %.3f'%((HS.sum())/(hn*cb).sum()))
    io=[]
    for rb in (0,1): m=meanf(*pulls(HS,bx['all'],rb)); io.append(m); R['in' if rb==0 else 'out']=m
    pr('  inside 150 kpc %.3f +- %.3f; outside %.3f +- %.3f; inside over outside %.3f +- %.3f'%(io[0]['f'],io[0]['e'],io[1]['f'],io[1]['e'],io[0]['f']/io[1]['f'],io[0]['f']/io[1]['f']*np.hypot(io[0]['e']/io[0]['f'],io[1]['e']/io[1]['f'])))
    if want>=2:
        R['law']={}; R['need']={}; R['word']={}
        for ft in ACK:
            v=[]
            for N in NLAW:
                b=np.moveaxis(bx['law'][(ft,N)].sum(2),0,1).sum(0); l3=fitw(wmatch(three(b),HS.sum((0,1,2)).sum(-1).reshape(3,3,3))); v.append(np.nansum(M['w']*l3/b3[0]))
            v=np.array(v); fl=lambda n,v=v: np.interp(np.log(n),np.log(NLAW),v); inv=lambda f,v=v: float(np.exp(np.interp(f,v,np.log(NLAW),left=-np.inf,right=np.inf))); E=np.hypot(M['e'],.06); R['law'][ft]=v; R['need'][ft]=(inv(M['f']),inv(M['f']-E),inv(M['f']+E)); R['word'][ft]=word_all(M['f'],M['e'],fl)
            pr('  law',ft,'pull over halos at N = 1, 1.15, 1.5, 2, 2.5, 3, 4, 5, 7, 10, 14:',A2(v),'needs N = %.1f (%.1f to %.1f); short of f at N 2 by %.1f errors'%(*R['need'][ft],(M['f']-fl(2.))/E),' WORD:',R['word'][ft])
    if want>=1:
        R['col']={}
        for k in LINKS:
            r=colratio(HS,bx[k]); R['col'][k]=r; pr('  blue over red, box by %-6s: sky raw %.3f +- %.3f, box %.3f, ratio %.3f +- %.3f (with 0.06: %.3f); one joint fit %.3f +- %.3f'%(k,r['raw'],r['eraw'],r['box'],r['r'],r['e'],np.hypot(r['e'],.06),r['joint'],r['ej']))
            if verbose: pr('     six classes',A2(r['cls']),'+-',A2(r['ecls']),'blue companions',A2(r['n']))
        R['wcol']=word_col([R['col']['link0'],R['col']['sfr']]); pr('  WORD blue against red:',R['wcol'],'; without the 0.06:',word_col([R['col']['link0'],R['col']['sfr']],0.))
    sys.stdout.flush(); return R
