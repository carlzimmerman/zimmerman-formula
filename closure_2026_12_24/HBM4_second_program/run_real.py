"""Real fits. Refuses to start unless control 1 has passed.
usage: run_real.py tables NAME | run_real.py fit k n   (every n-th job from k). Restartable: one file per fit."""
import sys,os,json,time
import load as ld,lines as ln,model as md,sky,numpy as np
if not (os.path.exists('out_control1.json') and json.load(open('out_control1.json'))['pass']): sys.exit('control 1 has not passed')
TAB=dict(main={},err0=dict(err=0.),err6=dict(err=.06),nok=dict(k=0.),fine=dict(sp='fine'))
def tab(name,data):
    o=TAB[name]; G=md.Grid(o.get('sp','std')); T={}
    for s in 'AC':
        k=os.path.join(ld.WORK,f'K_{name}_{s}.npy'); x=os.path.join(ld.WORK,f'X_{name}_{s}.npy')
        if not os.path.exists(x):
            g,K,X=sky.tables(G,data[s],k=o.get('k'),err=o.get('err',.03),which=s,progress=True)
            np.save(k,K); np.save(x+'.tmp.npy',X); os.replace(x+'.tmp.npy',x)
        T[s]=(data[s],np.ascontiguousarray(np.load(k,mmap_mode='r')),np.ascontiguousarray(np.load(x)))
    return G,T
ROWS={'main':('main',{}),'f1':('main',dict(f1=True)),'q0_02':('main',dict(q0=.2)),'q0_05':('main',dict(q0=.5)),'nochance':('main',dict(nochance=True)),'sig10':('main',dict(sig0c=10.)),
  'nosupport':('nok',{}),'err0':('err0',{}),'err6':('err6',{})}
JOBS=[('canonical','fine','AC','fine',{},1),('canonical','a0x10','AC','main',{},1),('canonical','seed2','AC','main',{},2)]
JOBS=[(ft,'main',w,'main',{},1) for ft in ld.A0 for w in ('AC','A','C')]+JOBS+[(ft,'nobright','AC','main',{},1) for ft in ld.A0]+[(ft,r,w,t,o,1) for r,(t,o) in ROWS.items() if r!='main' for ft in ld.A0 for w in ('AC','A','C')]
if __name__=='__main__':
    data=ld.load()
    if sys.argv[1]=='tables': tab(sys.argv[2],data); print('done',sys.argv[2]); sys.exit()
    k,n=int(sys.argv[2]),int(sys.argv[3]); cur=None
    for ft,row,w,t,o,seed in JOBS[k::n]:
        fn=os.path.join(ld.WORK,f'fit_{ft}_{row}_{w}.json')
        if os.path.exists(fn): continue
        if cur!=t: T=None; G,T=tab(t,data); cur=t
        dd={s:T[s] for s in w}
        if row=='nobright':
            g,K,X=T['C']; b=ld.sn(g,g['W50'])<40; g2={a:([z for z,c in zip(v,b) if c] if a=='spec' else np.asarray(v)[b]) for a,v in g.items()}; dd['C']=(g2,K[b],X[b])
        t0=time.time(); f,x=(md.fit_long if w=='AC' else md.fit)(md.Model(G,dd,ld.A0[ft]*(10 if row=='a0x10' else 1),**o),seed); f.update(footing=ft,row=row,sample=w,seconds=time.time()-t0,n={s:len(dd[s][0]['q']) for s in w})
        json.dump(f,open(fn+'.tmp','w'),indent=1); os.replace(fn+'.tmp',fn); print('done',ft,row,w,round(f['rhat'],3),round(f['ess']),flush=True)
    print('all done',k)
