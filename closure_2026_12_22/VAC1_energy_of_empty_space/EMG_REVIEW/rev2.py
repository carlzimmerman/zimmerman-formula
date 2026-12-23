import json,sys,time; from multiprocessing import Pool; from lik import *
S=sparc(); 
J={}
J['law canonical']=(dict(k='law',a=np.log10(CAN)),[],[],.5); J['law alt']=(dict(k='law',a=np.log10(ALT)),[],[],.5)
J['law free']=(dict(k='law'),['a'],[-10.],.5); J['law free+spread']=(dict(k='law'),['a','s'],[-10.,.1],.5)
J['usual law free']=(dict(k='law',rar=1),['a'],[-9.95],.5)
for r in list(REL)+['mandelbaum16_blue']:
    for con in (0,1):
        t='%s con%d'%(r,con); m=dict(k='halo',rel=r,con=con)
        J[t]=(m,[],[],.5); J[t+' shift']=(m,['sh'],[0.],.5)
        if r in('moster13','behroozi13','puebla15_blue'): J[t+' shift+spread']=(m,['sh','sm'],[0.,1.],.5)
for r in ('moster13','behroozi13','puebla15_blue','girelli20'):
    m=dict(k='halo',rel=r,dc=1); J[r+' DC14']=(m,[],[],.5); J[r+' DC14 shift']=(m,['sh'],[0.],.5)
for c in('dutton14','ishiyama21'): J['moster13 con0 '+c]=(dict(k='halo',rel='moster13',c=c),[],[],.5)
def go(k):
    m,fr,x0,U=J[k]; t=time.time(); o=fit(S,m,fr,x0,U); o['t']=time.time()-t; return k,o
if __name__=='__main__':
    out={}
    with Pool(12) as p:
        for k,o in p.imap_unordered(go,list(J)):
            out[k]=o; print('%-38s lnL %.1f floor %.3f'%(k,o['lnL'],o['x'][0]),np.round(o['x'][1:],3),'%.0fs'%o['t'],flush=True)
    json.dump(dict(n=[s['n'] for s in S],fit=out),open('rev2.json','w'))
