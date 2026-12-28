"""Small discs with a Rubin curve that the list of 55 leaves out."""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; S = str(H.parents[8] / '_external_data' / 'virgo_curves') + '/'; D = str(H.parent)
# small discs with a Rubin curve that the list of 55 leaves out, and why (no speeds)
import json, re, sys
sys.path[:0]=[D]; sys.argv=['x','none']
from discs import *

def rdv(n): l=[x.rstrip('\n').split('\t') for x in open(S+n) if not x.startswith('#') and x.strip()]; return pd.DataFrame([r for r in l[3:] if len(r)==len(l[0])],columns=l[0]).map(str.strip)
E=rdv('evcc.txt'); R=rdv('rc3.txt'); h=lambda s:sum(float(x)/60**i for i,x in enumerate(s.replace('+','').split()))
P={}
for q in R.itertuples():
    p=(15*h(q.RA2000),h(q.DE2000))
    for a in (q.name,q.altname):
        m=re.match(r'(NGC|UGC)\s*(\d+)',a); P.update({m[1][0]+m[2]:p}) if m else None
for q in E.itertuples():
    p=(float(q.RAJ2000),float(q.DEJ2000)); P.update({'V'+q.VCC:p}) if q.VCC else None; P.setdefault('N'+q.NGC,p) if q.NGC else None
a,b,c=rd('alfalfa_a100_haynes2018.tsv'),rd('alfalfa_sdss_durbala2020_t1.tsv'),rd('alfalfa_sdss_durbala2020_t2.tsv'); d=a.drop(columns=['W50','W20','e_W50','SNR']).merge(b[['AGC','RAJ2000','DEJ2000','b/a']],on='AGC',how='inner').merge(c[['AGC','logMsT']],on='AGC',how='left')
rows={r.split(',')[0]:r.strip().split(',') for r in open(S+'rubin_rows.csv')}; J=json.load(open(S+'reach.json')); mine=set(' '.join(pd.read_csv(S+'match.csv').names).split()); m87=xyz(*[np.array([q]) for q in M87])[0]; o=[]
for n in J:
    if n in mine: continue
    if n not in P: o.append((n,'no place')); continue
    ra,de=P[n]; u=xyz(np.array([ra]),np.array([de]))[0]; Rp=np.radians(1)*np.degrees(np.arccos(np.clip(u@m87,-1,1)))*16500; k=3600*np.hypot((d.RAJ2000-ra)*np.cos(np.radians(de)),d.DEJ2000-de)
    q=d.loc[k.idxmin()] if k.min()<45 else None; up=0 if q is None else 2*np.log10(16.5/q.Dist); mb=None if q is None else round(float(np.log10(10**(q.logMsT+up)+1.33*10**(q.logMHI+up))),2)
    p=J[n][0]; X_,T_=np.array([z[0] for z in p['tick']],float),np.array([z[1] for z in p['tick']],float); A,B_=np.polyfit(X_,T_,1); r=np.abs(A*np.array(p['x'])+B_)*.08
    o.append((n,rows[n][1],'tilt '+rows[n][2],f'Rp {Rp:.0f} kpc','log mass',mb,'survey distance',None if q is None else q.Dist,'code',None if q is None else q.HI,'curve to',round(float(r.max()),1),int((r>1).sum())))
small=[x for x in o if len(x)>5 and (x[5] is None or x[5]<9.8)]; print(len(o),'not in the 55;',len(small),'small or of unknown mass'); [print(*x) for x in sorted(small,key=lambda x:(x[5] is None,x[5]))]
