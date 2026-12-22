from lib import *; import glob, csv
from astropy.io import fits
from scipy.spatial import cKDTree
l=dict(np.load(D+'lens.npz')); n=len(l['ra'])
u=lambda ra,dec: np.c_[np.cos(np.radians(dec))*np.cos(np.radians(ra)),np.cos(np.radians(dec))*np.sin(np.radians(ra)),np.sin(np.radians(dec))]
x=u(l['ra'],l['dec']); zl=l['z']
# (a) X-ray
e=fits.getdata(R+'real_research/data/erass1cl_primary_v3.2.fits',1); era,ede,ez=[np.asarray(e[k]).astype('f8') for k in('RA','DEC','BEST_Z')]
f=[r.split('\t') for r in open(R+'real_research/data/efeds_bahar2022_table2.tsv') if r[:1]!='#' and r.strip()]
hd=[h.strip() for h in f[0]]; row=[r for r in f[1:] if r[0].strip().isdigit()]; ir,idd,iz=hd.index('RAJ2000'),hd.index('DEJ2000'),hd.index('z')
fr,fd,fz=[np.array([float(r[i]) for r in row]) for i in (ir,idd,iz)]
print('eRASS1',len(era),'eFEDS',len(fr),'z range',fz.min(),fz.max())
def near(cr,cd,cz,dzf=.05):
    ok=np.isfinite(cz)&(cz>0); T=cKDTree(u(cr[ok],cd[ok])); cz=cz[ok]; out=np.zeros(n,bool); th=1/Da(zl)
    for i,js in enumerate(T.query_ball_point(x,2*np.sin(th/2))):
        if js and np.any(np.abs(cz[js]-zl[i])<dzf*(1+zl[i])): out[i]=True
    return out
A1=near(era,ede,ez); A2=near(fr,fd,fz); a=A1|A2
# (b) spectroscopic
ra=[];de=[];z=[];src=[]
for q in sorted(glob.glob(R+'_external_data/sls4_desi_dr1_kidsn_2026_11_20/desi_dr1_zpix_*.csv')):
    d=np.genfromtxt(q,delimiter=',',skip_header=1,usecols=(1,2,3)); ra.append(d[:,0]);de.append(d[:,1]);z.append(d[:,2]);src.append(np.full(len(d),0))
def rd(p,c3,tag):
    with open(p) as fh:
        r=csv.DictReader(fh); d=np.array([[float(t[k]) for k in c3] for t in r]); ra.append(d[:,0]);de.append(d[:,1]);z.append(d[:,2]);src.append(np.full(len(d),tag)); print(p.split('/')[-1],len(d))
rd(R+'campaign_fresh_gravity/_external_data/cfg471/G3CGalv10.csv',('RA','Dec','Z'),1); rd(R+'_external_data/sls3_gama_g23_2026_11_20/gkv_stellarmass_g23.csv',('RA','DEC','redshift'),2)
ra,de,z,src=map(np.concatenate,(ra,de,z,src)); k=np.isfinite(z)&(z>.005)&(z<1.)&np.isfinite(ra); ra,de,z,src=ra[k],de[k],z[k],src[k]
X=u(ra,de); T=cKDTree(X); pr=T.query_pairs(np.radians(1/3600),output_type='ndarray'); print('spec',len(ra),'pairs within 1 arcsec',len(pr))
keep=np.ones(len(ra),bool); keep[pr.max(1)]=False; ra,de,z,src=ra[keep],de[keep],z[keep],src[keep]; print('distinct',len(ra),np.bincount(src.astype(int)))
T=cKDTree(u(ra,de)); d,j=T.query(x,distance_upper_bound=np.radians(1/3600)); has=np.isfinite(d); i=np.where(has)[0]
dz=(zl[i]-z[j[i]])/(1+z[j[i]]); print('lenses with zspec',len(i),'red %.3f blue %.3f'%(has[l['red']].mean(),has[~l['red']].mean()),'dz med %.4f nmad %.4f'%(np.median(dz),1.4826*np.median(np.abs(dz-np.median(dz)))),'|dz|>.05: %.3f'%(np.abs(dz)>.05).mean())
c=Cat(ra,de); N=np.zeros(n,'i8'); N[i]=specn(c,np.ascontiguousarray(z[c.o]),ra[j[i]],de[j[i]],z[j[i]]); b=N>=4
cc=np.load(D+'counts.npz')['nb']>=7
np.savez(D+'flags.npz',a=a,b=b,c=cc,A1=A1,A2=A2,has=has,nspec=N)
rm=a|b|cc
for q,s in (('red',l['red']),('blue',~l['red'])): print(q,s.sum(),'a %d b %d c %d any %d left %d (%.4f removed)'%(a[s].sum(),b[s].sum(),cc[s].sum(),rm[s].sum(),(s&~rm).sum(),rm[s].mean()),'erass %d efeds %d'%(A1[s].sum(),A2[s].sum()))
print('b among those with zspec: red %.3f blue %.3f'%(b[has&l['red']].mean(),b[has&~l['red']].mean()),' c finds of a: %.3f, of b %.3f'%(cc[a].mean(),cc[b].mean()))
