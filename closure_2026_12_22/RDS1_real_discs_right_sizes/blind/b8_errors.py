"""How much of a true A = 1 is still found when the tables carry errors.  usage: b8_errors.py footing seed n"""
from b7_fit import *
name=sys.argv[1]; c=list(A0).index(name); rng=np.random.default_rng(int(sys.argv[2])); N=int(sys.argv[3]); g=Geo(); t=time.time()
D0=d['dA'][:,:,c]; me=D0.mean(1); n=len(me); T={}; dead=me==0
Bt={h:B[name+'_'+h]*d['ob'] for h in('rigid','live')}; k0=keepmask(c); res={}
def table(q):
    """bends and pull limit from a table q with errors"""
    Rd,M2,R2,rs,au=prep(q); r=solve(g,np.clip(au/A0[name],1e-3,560),M2,R2,rs,gauge='strict')
    return {h:r[h]/au*q['ob'] for h in('rigid','live')},r['keep']*au*(1+1/M2)/2
def add(key,v): res.setdefault(key,[]).append(v)
for it in range(N):
    z=lambda s:10**(s*rng.standard_normal(n)); q=dict(d)
    q['Mb']=d['Mb']*z(.2); q['th']=d['th']*z(.1); q['lgV']=d['lgV']+.2/3*rng.standard_normal(n); q['lgrs']=d['lgrs']+.1*rng.standard_normal(n)
    Bo,keep=table(q); dr=D0[np.arange(n),rng.integers(24,size=n)]; big=z(.3); sg=rng.choice([-1,1],n)
    # truth, table: (a) table = truth x 0.3 dex, truth = one draw; (b) the draw scatter also moves the table; (c) no pull error; (d) 0.3 dex the other way (truth scatters about the table)
    for lab,truth,F,BB in(('all, table scatters about truth',dr,D0*big[:,None],Bo),('all, draws move the table too',me,(D0+(dr-me)[:,None])*big[:,None],Bo),
                      ('disc and halo errors only',dr,D0,Bo),('pull 0.3 dex only',dr,D0*big[:,None],Bt),('all, truth scatters about table',dr*big,D0,Bo)):
        kk=np.median(abs(F),1)<=(keep if BB is Bo else B['keep'])
        kk&=np.abs(truth)<=B['keep']
        for h in('rigid','live'):
            FF=(F*BB[h][:,None])[kk]; f=FF.mean(1); s2=FF.var(1)
            if lab.startswith('all, table') or it<3: add((lab,h),fit((d['w']*sg+truth*Bt[h])[kk],d['e'][kk],f,s2,strength(f),h=False)[0][0])
    print(it,'%.0fs'%(time.time()-t),end=' ',flush=True)
print()
for k,v in res.items(): print(name,k,'share %.3f, scatter %.3f, n %d'%(np.mean(v),np.std(v),len(v)))
