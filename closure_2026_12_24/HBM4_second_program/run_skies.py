"""Control 1: planted skies. usage: run_skies.py first last ; one output file per sky, restartable."""
import sys,os,json,time,numpy as np,load as ld,model as md,sky
data=ld.load(); G=md.Grid('std'); a0=ld.A0['canonical']
for n in range(int(sys.argv[1]),int(sys.argv[2])):
    fn=os.path.join(ld.WORK,f'sky_{n:02d}.json')
    if os.path.exists(fn): continue
    D=0. if n%2==0 else -.5; t=time.time(); P,d=sky.plant(G,data,D,7000+n,a0); T={s:sky.tables(G,*P[s],which=s) for s in 'AC'}; print(n,'tables',time.time()-t,flush=True)
    r=dict(sky=n,D=D,truth=d,fits={})
    for w in ('AC','A','C'):
        t=time.time(); f,x=md.fit(md.Model(G,{s:T[s] for s in w},a0),50+n); f['seconds']=time.time()-t; r['fits'][w]=f; print(n,w,json.dumps(f),flush=True)
    json.dump(r,open(fn+'.tmp','w'),indent=1); os.replace(fn+'.tmp',fn)
