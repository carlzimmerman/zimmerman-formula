"""WFI3 second program: why the word turns when star mass is taken within 30 kpc."""
from sp_attack_common import *
si=load_simba(C); s3=load_simba(C,mass='ms30'); nk=3
def show(lab,s,B,L):
    a=row(lab,s,B,L); T=a['T']; print('     y raw',F(a['V'][:9]),' p',F(a['V'][9:18]),' ln company',F(a['V'][18:]))
    for t,(n,*_) in zip(T,SAMPLES):
        o=numbers(t,full=True); c=o[2][0]; S_=np.exp(o[1][0,:,0]); print('      %-5s blue company'%n,np.round(c[:3],3),'speeds',np.round(S_[:3]).astype(int),'| red company',np.round(c[3:],2),'speeds',np.round(S_[3:]).astype(int),'floor share blue',np.round(o[1][0,:3,1],2),'red',np.round(o[1][0,3:,1],2))
    return a
B=build(si,sky,nkeep=nk); A=show('galaxy mass',si,B,colour(B,-si.gr))
B3=build(s3,sky,nkeep=nk); A3=show('mass within 30 kpc',s3,B3,colour(B3,-s3.gr))
# swap one thing at a time: companions / isolation by one mass, hosts by the other is not possible in one table, so swap the red curve and the blue points
print('blue classes shared: share of blue hosts (30 kpc) that are blue hosts of the same class by galaxy mass')
for b,b3,(n,*_) in zip(B,B3,SAMPLES):
    l,l3=colour([b]*3,-si.gr)[0],colour([b3]*3,-s3.gr)[0]
    for a,c_ in BLUE:
        g=set(b['g'][(b['m'][b['g']]>a)&(b['m'][b['g']]<=c_)&l[b['g']]]); g3=set(b3['g'][(b3['m'][b3['g']]>a)&(b3['m'][b3['g']]<=c_)&l3[b3['g']]]); print('   %s %.1f-%.1f: %d and %d galaxies, common %d'%(n,a,c_,len(g),len(g3),len(g&g3)))
# red curve of one with blue points of the other
def curve(a):
    out=[]
    for t in a['T']:
        o=numbers(t,full=True); c=o[2][0]; s=o[1][0,:,0]; W_=o[3][0].sum(1); k=(np.arange(NC)>=3)&(c>.02)&(W_>5); out.append((np.polyfit(np.log(c[k]),s[k],2,w=np.sqrt(W_[k])),np.log(c[:3]),s[:3]))
    return out
c1,c3=curve(A),curve(A3); f=lambda red,blue:np.concatenate([b[2]-np.polyval(q[0],b[1]) for q,b in zip(red,blue)])
w=np.linalg.solve(Cs[:9,:9],np.ones(9)); w/=w.sum()
print('mean speed offset (weights of the sky, no correction): blue and red by galaxy mass %+.3f; both by 30 kpc %+.3f; blue galaxy mass on red 30 kpc %+.3f; blue 30 kpc on red galaxy mass %+.3f'%(w@f(c1,c1),w@f(c3,c3),w@f(c3,c1),w@f(c1,c3)))
print('jitter: the same Simba, star masses shaken by a little'); 
for sg in (0.,.02,.05):
    X=[]
    for q in range(8):
        rg=np.random.default_rng(100+q); s=load_simba(C); s.m=s.m+sg*rg.normal(size=len(s.m)); b=build(s,sky,nkeep=2,seed=50+q); a=row('',s,b,colour(b,-s.gr),quiet=True,nd=60); X.append((a['x'],(a['S'][:9]@w),a['S'][9:]@w))
    X=np.array(X); print('   shaken by %.2f dex (and new 80 per cent draws): x'%sg,np.round(X[:,0],2),'mean %.2f scatter %.2f | mean speed offset %+.3f scatter %.3f | mean place %+.3f scatter %.3f'%(X[:,0].mean(),X[:,0].std(ddof=1),X[:,1].mean(),X[:,1].std(ddof=1),X[:,2].mean(),X[:,2].std(ddof=1)),flush=True)
