import sys
from an import *
from pairs import R as RP
from scipy.stats import chi2
z=np.load(RP+'fsk1/sky.npz');U=np.unpackbits(z['U'])[:12500*1400].reshape(12500,1400).astype(bool)
u=lambda ra,de:U[np.floor((ra-120)*100).astype(int),np.floor((de+7)*100).astype(int)]
OK=u(p['raA'],p['deA'])&u(p['raB'],p['deB'])
print('sample',np.bincount(G[OK]),OK.sum(),'dropped for a member in a hole',(~OK).sum())
x=errs(OK,c=1);print('alpha_x',np.round(x,3));cc=sum(((lambda q:(q[0]/q[1])**2)(prof(g,np.where(OK&(G==g))[0],c=1))).sum() for g in range(3));print('cross chi2 33',round(cc,1),chi2.sf(cc,33).round(3))
M=np.load('s_MUTATE.npy').reshape(6,5,2*n,11);r=[alpha(OK,P=fold(M[:,s]))[0] for s in range(5)];print('MUTATE',np.round(r,3),np.mean(r).round(3),'+-',(np.std(r,ddof=1)/5**.5).round(3))
if len(sys.argv)<2: sys.exit()
def row(nm,sel,**kw):
    a,e,b,j=errs(sel,**kw);kk={k:v for k,v in kw.items()}
    m=[alpha(sel,mode=q,**kk)[0] for q in ('main','c9','hosts','trunc','own')]
    st=max(b,j);tot=np.sqrt(st**2+(.03*a)**2+((max(m[:3])-min(m[:3]))/2)**2)
    print('%-26s n=%4d alpha %.3f shape %.3f boot %.3f jack %.3f TOTAL %.3f | c9 %.3f hosts %.3f trunc %.3f own %.3f'%(nm,(sel&np.isin(G,kw.get('groups',(0,1,2)))).sum(),a,e,b,j,tot,*m[1:]))
    return a
print('rings',edges.round(0))
for g in range(3):
    k=np.where(OK&(G==g))[0];y,e,b=prof(g,k);print('group',g,'\n  y    ',y.round(1),'\n  err  ',e.round(1),'\n  model',T(OK&(G==g)).round(1))
# combined profile
w=[1/prof(g,np.where(OK&(G==g))[0])[1]**2 for g in range(3)];Y=sum(w[g]*prof(g,np.where(OK&(G==g))[0])[0] for g in range(3))/sum(w);Tm=sum(w[g]*T(OK&(G==g)) for g in range(3))/sum(w);Er=1/np.sqrt(sum(w))
print('ALL y',Y.round(1),'\nerr',Er.round(1),'\nmodel',Tm.round(1),'\nratio',(Y/Tm).round(2))
row('all',OK);a0=alpha(OK)[0];print('chi2 11 rings y vs alpha*T',(((Y-a0*Tm)/Er)**2).sum().round(1),'vs T',(((Y-Tm)/Er)**2).sum().round(1))
row('near',OK,groups=(0,));row('mid',OK,groups=(1,));row('far',OK,groups=(2,));row('near+mid',OK,groups=(0,1))
hi=[i for i in range(11) if edges[i+1]<=260];lo=[i for i in range(11) if edges[i]>=155];print(edges[[hi[-1]+1,lo[0]]])
row('rings < 250',OK,rings=hi);row('rings > 160',OK,rings=lo)
row('distance < 200',OK&(p['R']<200));row('distance > 200',OK&(p['R']>=200))
rr=(p['qA']>0)&(p['qB']>0);row('both red',OK&rr);row('not both red',OK&~rr)
row('sources z+0.3 (rand z+0.2)',OK,P=P3,boost=False)
md=np.median(lt[OK]);row('light half',OK&(lt<md));row('heavy half',OK&(lt>=md));row('fresh sky',OK&p['fresh']);row('old sky',OK&~p['fresh'])
row('ALL incl. holes',ALL);row('ALL incl. holes, no boost',ALL,boost=False);row('no boost',OK,boost=False)
