"""as rev2 with errors that go together along a curve, fitted in both sides (fc). Second argument: a cut of the sample."""
import json,sys,time; from multiprocessing import Pool; from lik import *
cut=sys.argv[1] if len(sys.argv)>1 else 'all'
S=sparc()
S={'all':S,'q1':[s for s in S if s['Q']==1],'nobulge':[s for s in S if s['Lb']==0],'ladder':[s for s in S if s['fD'] in(2,3,5)],'outer':[dict(s,**{k:s[k][s['r']>=np.median(s['r'])] for k in('r','V','e','vg2','vd2','vb2')}) for s in S],
 'loose':[dict(s,eD=max(1.5*s['eD'],.1*s['D']),ei=1.5*s['ei'],su=1.6) for s in S],'light04':S,'light06':S}[cut]
UU={'light04':.4,'light06':.6}.get(cut,.5)
J={}
B=dict(fc=.05)
def add(t,m,fr,x0): J[t]=(m,['fc']+fr,[.06]+x0)
add('law canonical',dict(k='law',a=np.log10(CAN)),[],[]); add('law alt',dict(k='law',a=np.log10(ALT)),[],[])
add('law free',dict(k='law'),['a'],[-10.]); add('law free+spread',dict(k='law'),['a','s'],[-10.05,.3]); add('usual law free',dict(k='law',rar=1),['a'],[-9.95])
rr=list(REL)+['mandelbaum16_blue']
if cut!='all': rr=['moster13','behroozi13','behroozi19_sf','puebla15_blue']
for r in rr:
    for t,x in(('none',{}),('squeezed',dict(con=1)),('DC14',dict(dc=1))):
        m=dict(k='halo',rel=r,**x); add('%s %s'%(r,t),m,[],[])
        if cut=='all': add('%s %s shift'%(r,t),m,['sh'],[0.])
def go(k):
    m,fr,x0=J[k]; return k,fit(S,m,fr,x0,UU)
if __name__=='__main__':
    out={}
    if len(sys.argv)>2:
        for k in list(J):
            if sys.argv[2] not in k: del J[k]
    with Pool(12) as p:
        for k,o in p.imap_unordered(go,list(J)):
            out[k]=o; print('%-34s lnL %.1f floor %.3f'%(k,o['lnL'],o['x'][0]),np.round(o['x'][1:],3),flush=True)
    json.dump(dict(n=[s['n'] for s in S],fit=out),open('rev2b_%s.json'%cut,'w'))
