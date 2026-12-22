"""WFI3 second program: Simba with the errors of real star masses, with blue star masses shifted, and how often a word comes by luck."""
from sp_attack_common import *
w=np.linalg.solve(Cs[:9,:9],np.ones(9)); w/=w.sum()
def go(lab,f,ns=4):
    X=[]
    for q in range(ns):
        rg=np.random.default_rng(300+q); s=load_simba(C); f(s,rg); b=build(s,sky,nkeep=2,seed=70+q); L=colour(b,-s.gr); a=row('',s,b,L,quiet=True,nd=80); X.append((a['x'],a['e'],a['S'][:9]@w,a['S'][9:]@w,a['V'][18:].mean()))
    X=np.array(X); print('%-48s x'%lab,np.round(X[:,0],2),'mean %.2f own error %.2f | mean speed offset %+.3f place %+.3f ln company %+.2f'%tuple(X.mean(0)),flush=True)
def shake(sg):
    def f(s,rg): s.m=s.m+sg*rg.normal(size=len(s.m))
    return f
def shift(d):
    def f(s,rg):
        blue=np.zeros(len(s.m),bool); u=np.where(s.m>9.3)[0]; o=sky['far']; mm=massmap(s.m,s.V,(o['grid'],o['n'])); blue[u]=top_share(-s.gr[u],mm[u],share_fn(o)); s.m=s.m+d*blue
    return f
go('as it is',shake(0.)); go('star masses with 0.15 dex errors',shake(.15)); go('blue star masses 0.1 dex up',shift(.1)); go('blue star masses 0.1 dex down',shift(-.1))
BX=pickle.load(open(C+'/boxes.pkl','rb')); rng=np.random.default_rng(1); 
X=BX['light halos'][0]; print('\nif the box were as the sky (boxes of the first simulation moved by the distance line to sky, sky noise 0.15 added): share of each word')
for nm,m0 in (('as the sky',0.),('as the light-halo line',1.),('half way',.5)):
    x=X[:,0]-X[:,0].mean()+m0; wd=[word(a+.15*rng.normal(),e) for _ in range(400) for a,e in zip(x,X[:,1])]; print('   %-24s'%nm,{k:round(wd.count(k)/len(wd),3) for k in ('FITS SKY','CANNOT TELL','BETWEEN','AS FIRST SIM')})
