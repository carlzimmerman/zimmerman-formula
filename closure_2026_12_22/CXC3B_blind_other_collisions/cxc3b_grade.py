"""CXC3B grader. Reads the runs once into cxc3b_lags.npz (per run and moment: galaxies' distance, gas lag, lens lag), then grades from the table file cxc3_data.json.
python3 cxc3b_grade.py [--sabotage]"""
import numpy as np, json, os, sys, glob
from scipy.stats import chi2
from cxc3b_lib import BIG, ROOT
HERE=os.path.dirname(os.path.abspath(__file__)); DATA=os.path.join(ROOT,'closure_2026_12_22','CXC3_other_collisions','cxc3_data.json')
SM=('M50','M100','M150'); THR=((.1,0),(0.,0),(.1,2))  # least standing-out; least height in units of the peak the galaxy point makes alone (third entry: own extra row)
def lag(g,X,M,thr,hmin):
    """gas lag s and lens lag x along the line to the gas for one galaxy point; the highest peak always counts"""
    X=X[X[:,3]>=thr]; M=M[(M[:,3]>=thr)&(M[:,2]>=min(hmin,M[:,2].max()))]
    d=X[:,:2]-g; i=np.argmin((d**2).sum(1)); d=d[i]; s=np.hypot(*d); e=M[:,:2]-g; j=np.argmin((e**2).sum(1)); return s,(e[j]@d/s if s>0 else 0.),(abs(e[j][0]*d[1]-e[j][1]*d[0])/s if s>0 else 0.)
def read(fn):
    mg=300. if '_g' not in os.path.basename(fn) else float(os.path.basename(fn)[:-4].split('_g')[1])/1e10; rows=[];ph=0;cur=None;meta={}
    for l in open(fn):
        w=l.split()
        if w[0]=='P': ph=int(w[1])
        elif w[0]=='L': cur=dict(t=float(w[1]),D=float(w[2]),g=np.array([[float(w[4]),float(w[5])],[float(w[6]),float(w[7])]]),ph=ph)
        elif w[0] in SM+('X30',):
            cur[w[0]]=np.array([[float(q) for q in p.split(',')] for p in w[1:]])
            if w[0]=='X30':
                r=[cur['ph'],cur['t'],cur['D']]
                for thr,hf in THR:
                    for sm in SM:
                        for h in(0,1): r+=list(lag(cur['g'][h],cur['X30'],cur[sm],thr,hf*mg*12.5**2/(2*np.pi*float(sm[1:])**2)))
                rows.append([q for i,q in enumerate(r) if i<3 or (i-3)%3<2]+[q for i,q in enumerate(r) if i>=3 and (i-3)%3==2])
        elif w[0]=='E': meta.update(why=w[1:w.index('t')],mass=float(w[w.index('mass')+1]),dP=float(w[w.index('dP')+1]),wall=float(w[w.index('wall')+1]),steps=int(w[w.index('steps')+1]),tend=float(w[w.index('t')+1]))
        elif w[0]=='#' and w[1]=='v0': meta.update(v0=float(w[2]),Mtot=float(w[4]))
        elif w[0]=='#': meta['sumP']=float(w[2])
    return np.array(rows,np.float32),meta
def collect():
    z={};info={}
    for fn in sorted(glob.glob(BIG+'/clock_*.txt')+glob.glob(BIG+'/bodies_*.txt')):
        if '\nE ' not in open(fn).read(): continue
        n=os.path.basename(fn)[:-4]; z[n],info[n]=read(fn)
    np.savez_compressed(HERE+'/cxc3b_lags.npz',**z); json.dump(info,open(HERE+'/cxc3b_runs.json','w'),indent=0)
def kindest(runs,cl,sm='M100',thr=0,tilt=45,err=1.,sdrop=False,phases=(1,2),strict=False):
    """smallest c of one cluster over all runs, moments, tilts and both ways round"""
    best=(1e9,); D,dD=cl['D'],cl['dD']; H=list(cl['halves'].values()); cs=np.cos(np.radians(np.linspace(0,tilt,46)))
    for n,a in runs.items():
        a=a[np.isin(a[:,0],phases)]
        if not len(a): continue
        k=3+thr*12+SM.index(sm)*4; Dp=a[:,2,None]*cs; ok=np.abs(Dp/D-1)<=dD
        if not ok.any(): continue
        for w in(0,1):
            c=np.zeros_like(Dp)
            for q,h in enumerate(H):
                o=(w+q)%2; s=a[:,k+2*o,None]*cs; x=np.maximum(a[:,k+2*o+1,None],0)*cs; X=max(h['x'],0)
                if strict: c+=((a[:,k+2*o+1,None]*cs-h['x'])**2+(a[:,39+thr*6+SM.index(sm)*2+o,None]*cs)**2)/(h['e']**2+400)/err**2
                else: c+=np.maximum(0,x-X)**2/(h['e']**2+400)/err**2
                c+=np.where(s>=100,0,1e9) if sdrop else (s-h['s'])**2/(h['es']**2+(.2*h['s'])**2)/err**2
            c=np.where(ok,c,1e9); i=np.unravel_index(np.argmin(c),c.shape)
            if c[i]<best[0]: 
                r=a[i[0]]; best=(float(c[i]),n,int(r[0]),float(r[2]),float(np.degrees(np.arccos(cs[i[1]]))),[(round(float(r[k+2*((w+q)%2)]*cs[i[1]])),round(float(r[k+2*((w+q)%2)+1]*cs[i[1]]))) for q in range(len(H))])
    return best
def word(X,nu): p=chi2.sf(X,nu); return 'SHUT' if p<5.7e-7 else 'WINDOW' if p>2.7e-3 else 'CANNOT TELL'
def total(runs,cl,**k):
    b={c:kindest(runs,v,**k) for c,v in cl.items()}; return sum(q[0] for q in b.values()),sum(len(v['halves']) for v in cl.values()),b
def main(sab):
    out=[]
    def say(s): print(s); out.append(s)
    dat=json.load(open(DATA)); cl=dat['count']; z=np.load(HERE+'/cxc3b_lags.npz'); A={n:z[n] for n in z.files}
    clock={n:a for n,a in A.items() if n.startswith('clock') and n.count('_')==4}; bod={n:a for n,a in A.items() if n.startswith('bodies') and n.count('_')==4}; heavy={n:a for n,a in A.items() if '_g' in n}
    if sab: clock=bod
    say(f'runs: clock {len(clock)}, bodies {len(bod)}, other galaxy masses {len(heavy)}'+('   SABOTAGE: bodies graded as if they were the clock' if sab else ''))
    def line(lab,runs,cl,W2=True,**k):
        X,nu,b=total(runs,cl,**k); t=f'{lab:46s} X {X:8.2f} nu {nu:2d} W1 {word(X,nu):12s}'
        if W2: t+=f' W2 {X+72.5:7.1f} {word(X+72.5,nu+4):12s} (Bullet 49.0: {word(X+49,nu+4)})'
        say(t); return X,nu,b
    X,nu,b=line('PAGE',clock,cl)
    say('kindest: cluster, c, run, phase (1 out, 2 back), distance, tilt, (gas lag, lens lag) seen for each half')
    for c,q in b.items(): say(f'   {c:11s} {q}')
    if sab: open(HERE+'/cxc3b_grade_SABOTAGE.out','w').write('\n'.join(out)+'\n'); sys.exit(1 if word(X,nu)=='WINDOW' else 0)
    say('X for each R (one clock for all clusters):')
    for R in(300,500,1000): line(f'   R {R}',{n:a for n,a in clock.items() if f'_R{R}_' in n},cl)
    say('control, bodies:'); line('   bodies',bod,cl,W2=False)
    say('FRAGILE rows:')
    for sm in('M50','M150'): line(f'   maps smoothed by {sm[1:]} kpc',clock,cl,sm=sm)
    line('   every local maximum a peak',clock,cl,thr=1); line('   tilt up to 60',clock,cl,tilt=60)
    for c in cl: line(f'   without {c}',clock,{k:v for k,v in cl.items() if k!=c})
    line('   errors 1.5 times larger',clock,cl,err=1.5); line('   s term dropped',clock,cl,sdrop=True); line('   after the second meeting too',clock,cl,phases=(1,2,3,4))
    def swap(key):
        d=json.loads(json.dumps(cl)); [d[c]['halves'].update(v) for c,v in dat[key].items()]; return d
    line('   brightest galaxy everywhere',clock,swap('row_brightest_galaxy'))
    if heavy:
        for g in sorted({n.split('_g')[1] for n in heavy}): line(f'   galaxies {g} added, kindest runs',{**clock,**{n:a for n,a in heavy.items() if n.endswith('_g'+g)}},cl); line(f'   galaxies {g} alone, those runs only',{n:a for n,a in heavy.items() if n.endswith('_g'+g)},cl)
    for q,lab in(('_S0.12','gas share 0.12'),('_S0.22','gas share 0.22'),('_F1.5','1.5 times finer')):
        r=[n[:-len(q)] for n in A if n.endswith(q)]
        if r: line(f'   {lab}: {len(r)} kindest runs replaced',{**{n:a for n,a in clock.items() if n not in r},**{n+q:A[n+q] for n in r}},cl); line('       those runs alone, as they were',{n:clock[n] for n in r},cl); line('       those runs alone, changed',{n+q:A[n+q] for n in r},cl)
    say('printed, no vote:'); line('   own row: galaxies\' own mass is no lens peak',clock,cl,thr=2)
    line('   own row, bodies',bod,cl,W2=False,thr=2)
    q=line('   own row: lens peak must BE there (both sides)',clock,cl,strict=True)[2]; [say(f'        {c:11s} {v}') for c,v in q.items()]
    line('   the same, own mass no peak',clock,cl,strict=True,thr=2); line('   the same, start speeds up to 2.2',{n:a for n,a in clock.items() if '_v4.5' not in n and '_v3.2' not in n},cl,strict=True); line('   the same, bodies',bod,cl,W2=False,strict=True)
    line('   on the way out only',clock,cl,phases=(1,)); line('   three distances',clock,swap('row_three_distances')); line('   Abell 56 N counted',clock,swap('row_with_A56_N')); line('   start speeds up to 2.2',{n:a for n,a in clock.items() if '_v4.5' not in n and '_v3.2' not in n},cl)
    line('   the three speeds of the brief only',{n:a for n,a in clock.items() if '_v1.5' not in n and '_v3.2' not in n},cl)
    for m in 'ABC': 
        r={n:a for n,a in clock.items() if n.endswith('_'+m)}
        if r: line(f'   mass set {m} only',r,cl)
    say('smallest lag f = lens lag / gas lag, gas lag at least 100 kpc, first pass to second meeting, page peaks:')
    def small(runs,lab,k0,o1=(1,2)):
        f=[]
        for n,a in runs.items():
            for h in(0,1):
                q=a[np.isin(a[:,0],o1)]; s=q[:,k0+2*h]; x=q[:,k0+2*h+1]; k=s>=100
                f+=[(max(x_,0)/s_,n,h,int(p),float(D),round(float(s_)),round(float(x_))) for x_,s_,p,D in zip(x[k],s[k],q[k,0],q[k,2])]
        f.sort(key=lambda r:r[0]); v=np.array([r[0] for r in f]); say(f'   {lab}: moments {len(v)}, smallest {v[0]:.3f} at {f[0][1:]}; share below 0.3: {np.mean(v<.3):.3f}, 0.5: {np.mean(v<.5):.3f}; median {np.median(v):.2f}'); return f
    for i,sm in enumerate(SM): small(clock,f'clock, {sm[1:]} kpc',3+4*i)
    for R in(300,500,1000): small({n:a for n,a in clock.items() if f'_R{R}_' in n},f'clock, 100 kpc, R {R}',7)
    small(clock,'clock, 100 kpc, own row (galaxies\' own mass no peak)',31); small(bod,'bodies, 100 kpc',7)
    I=json.load(open(HERE+'/cxc3b_runs.json')); r=[(I[n]['dP']/I[n]['sumP'],abs(I[n]['mass']/(I[n]['Mtot']-2*(300 if '_g' not in n else float(n.split('_g')[1])/1e10))-1),n) for n in I]
    say(f'(d) all {len(r)} runs: largest change of momentum over the sum of all momenta {max(r)[0]:.4f} ({max(r)[2]}); of mass {max(q[1] for q in r):.1e} '+('PASS' if max(r)[0]<.01 else 'FAIL'))
    open(HERE+'/cxc3b_grade.out','w').write('\n'.join(out)+'\n')
if __name__=='__main__':
    if '--sabotage' not in sys.argv and '--saved' not in sys.argv: collect()
    main('--sabotage' in sys.argv)
