"""WFI3 second program, attack rows in Simba: masses, hosts, depth, blue share, errors, galaxies without light."""
from sp_attack_common import *
si=load_simba(C); cf=C+'/bs.pkl'
if os.path.exists(cf): B=pickle.load(open(cf,'rb'))
else: B=build(si,sky,nkeep=4); pickle.dump(B,open(cf,'wb'))
print('sky: mean y %+.3f p %+.3f, line: mean y %+.3f p %+.3f (sky errors)'%(W(v[:9],Cs[:9,:9])[0],W(v[9:18],Cs[9:,9:])[0],W(Lf[:9],Cs[:9,:9])[0],W(Lf[9:],Cs[9:,9:])[0]))
lab=colour(B,-si.gr); M=row('main: bluest in g-r, 27 cells',si,B,lab)
print('-- (f) errors'); row('64 cells',si,B,lab,mode=4); row('125 cells',si,B,lab,mode=5); row('8 cells',si,B,lab,mode=2); H_=row('galaxies redrawn (lines of sight kept together)',si,B,lab,mode='hosts')
print('   mean error of a speed offset / place: 27 cells %.3f / %.3f, galaxies redrawn %.3f / %.3f, sky %.3f / %.3f'%(np.sqrt(np.diag(M['Cb']))[:9].mean(),np.sqrt(np.diag(M['Cb']))[9:].mean(),np.sqrt(np.diag(H_['Cb']))[:9].mean(),np.sqrt(np.diag(H_['Cb']))[9:].mean(),np.sqrt(np.diag(Cs))[:9].mean(),np.sqrt(np.diag(Cs))[9:].mean()))
for los in range(3): row('line of sight %d alone'%los,si,[{**b,**dict(zip(('g','pi','R','dv','dz','cj'),(lambda k,kp:(b['g'][k],(np.cumsum(k)-1)[b['pi'][kp]],b['R'][kp],b['dv'][kp],b['dz'][kp],b['cj'][kp]))(b['los']==los,(b['los']==los)[b['pi']])))} for b in B],[l for l in lab])
print('-- galaxies whose light is missing (g = r = 100), n %d above 10^9.5'%(si.nolight&(si.m>9.5)).sum())
s2=load_simba(C,nolight='blue'); row('counted as g - r = 0, so bluest of all',s2,B,colour(B,-s2.gr))
row('left out of the hosts',si,B,lab,sel=None) if False else None
print('-- (e) which are blue'); row('highest star formation per star mass',si,B,colour(B,si.ssfr))
print('   blue share of hosts, Simba (sky in brackets):',end=' ')
for (n,*_),b,l in zip(SAMPLES,B,lab):
    t=skt[n,.15]
    for a,c in BLUE:
        k=(b['m'][b['g']]>a)&(b['m'][b['g']]<=c); q=(t['hm']>a)&(t['hm']<=c); print('%.2f (%.2f)'%(l[b['g']][k].mean(),t['blue'][q].mean()),end=' ')
print()
# share matched among hosts: rank only inside the host list
def hostshare(sc):
    out=[]
    for (n,*_),b in zip(SAMPLES,B):
        t=skt[n,.15]; mm=np.arange(10.3,11.71,.1); sh=np.array([t['blue'][(t['hm']>a)&(t['hm']<=a+.1)].mean() for a in mm[:-1]]); g=np.unique(b['g']); bl=np.zeros(len(b['m']),bool)
        bl[g]=top_share(sc[g],b['m'][g],lambda m:np.interp(m,mm[:-1]+.05,sh)); out.append(bl)
    return out
row('share matched among the hosts, g-r',si,B,hostshare(-si.gr)); row('share matched among the hosts, star formation',si,B,hostshare(si.ssfr))
row("own division: star formation above 10^-11 a year",si,B,[si.ssfr>-11]*3)
use=si.m>9.5; e0=.0
def dip(m): return np.interp(m,[9.5,10,10.5,11,11.5],[.53,.55,.57,.6,.62])
row('own division: g-r below a line 0.53 to 0.62',si,B,[si.gr<dip(si.m)]*3)
row('youngest stars (mass-weighted age)',si,B,colour(B,-si.age))
rg=np.random.default_rng(8); print('-- colours by light halos inside Simba itself (its motions, not its colours)')
Hh=halo_score(si,B,rg)
for m_ in (0,.36,.54,.72): 
    q=[row('',si,B,link_labels(si,B,sky,rg,m_,Hh),quiet=True,nd=60) for _ in range(6)]; print('   link %.2f: x %s mean %.2f | mean y %+.3f p %+.3f ln company %+.2f'%(m_,np.round([a['x'] for a in q],2),np.mean([a['x'] for a in q]),np.mean([W(a['S'][:9],Cs[:9,:9])[0] for a in q]),np.mean([W(a['S'][9:],Cs[9:,9:])[0] for a in q]),np.mean([a['V'][18:].mean() for a in q])))
print('-- the line read at Simba\'s own ratio of company instead of the sky\'s'); 
rs=M['V'][18:]; L2=read_line(P1[None],rs); print('   ln company Simba',F(rs),'sky',F(r)); print('   line at Simba ratio y',F(L2[:9]),'p',F(L2[9:])); print('   Simba (full scale)  y',F(M['S'][:9]),'p',F(M['S'][9:]))
i=np.arange(9); print('   Simba less line at its own ratio: speed %+.3f +- %.3f, place %+.3f +- %.3f'%(W((M['S']-L2)[:9],M['Cb'][:9,:9])+W((M['S']-L2)[9:],M['Cb'][9:,9:])))
print('-- leave one out'); 
def sub(S,Cb,k): return xfit((S-v[:18])[k],(Lf-v[:18])[k],(Cs+Cb)[np.ix_(k,k)])
for n_,k in [('without near',[0,1,2]),('without far',[3,4,5]),('without deep',[6,7,8]),('without 10.6-10.9',[0,3,6]),('without 10.9-11.2',[1,4,7]),('without 11.2-11.7',[2,5,8])]:
    k=np.setdiff1d(np.arange(18),np.r_[k,np.array(k)+9]); print('   %-20s x %.2f +- %.2f'%((n_,)+sub(M['S'],M['Cb'],k)))
