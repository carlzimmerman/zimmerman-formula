"""Which of the 55 discs have a curve or a gas map: Rubin 1999, VIVA (Chung 2009), Chemin 2006."""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; S = str(H.parents[8] / '_external_data' / 'virgo_curves') + '/'; D = str(H.parent)
import sys, numpy as np, pandas as pd, re
V=pd.read_csv(S+'discs55.csv')
def rd(n): l=[x.rstrip('\n').split('\t') for x in open(S+n) if not x.startswith('#') and x.strip()]; return pd.DataFrame([r for r in l[3:] if len(r)==len(l[0])],columns=l[0]).map(str.strip)
E=rd('evcc.txt'); E['ra'],E['de']=E.RAJ2000.astype(float),E.DEJ2000.astype(float)
R=rd('rc3.txt'); h=lambda s:sum(float(x)/60**i for i,x in enumerate(s.replace('+','').split())); R['ra'],R['de']=[15*h(x) for x in R.RA2000],[h(x) for x in R.DE2000]
RUB='N4064 U7181 N4165 U7209 N4178 U7216 N4189 N4192 U7249 U7259 N4206 N4212 N4216 N4237 N4293 N4294 N4298 N4303 N4307 N4312 N4321 N4343 N4351 N4374 N4380 N4383 U7513 U7518 N4388 N4396 N4402 N4413 N4419 N4420 N4424 N4435 N4438 U7590 N4450 N4451 U7602 N4459 N4469 U7623 N4477 N4480 N4498 N4501 N4502 U7676 N4506 N4519 N4522 N4523 N4526 N4527 N4532 N4535 N4536 N4548 N4550 N4567 N4568 U7784 N4569 N4571 N4579 N4580 N4584 N4586 N4595 N4606 N4633 N4639 N4647 N4651 N4654 U7932 N4689 N4694 N4698 N4710 N4713 N4808 N4866 V567 V841 V1313 V1725 V1941'.split()
VIVA='N4064 N4189 N4192 N4216 N4222 N4254 N4293 N4294 N4298 N4299 N4302 N4321 N4330 N4351 N4380 N4383 N4388 N4394 N4396 N4402 N4405 N4419 N4424 N4450 N4457 N4501 N4522 N4532 N4533 N4535 N4536 N4548 N4561 N4567 N4568 N4569 N4579 N4580 N4606 N4607 N4651 N4654 N4689 N4694 N4698 N4713 N4772 N4808 V945 V1126 V1217 V1581 V2062'.split()
CHE='N4189 N4212 N4237 N4254 N4294 N4298 N4321 N4351 N4405 N4438 N4450 N4457 N4498 N4501 N4519 N4532 N4535 N4536 N4548 N4567 N4568 N4569 N4571 N4579 N4580 N4639 N4654 N4689 V567 V1686'.split()
SH='N4351 N4376 N4380 N4390 N4402 N4405'.split()
o=[]
for v in V.sort_values('mb').itertuples():
    f=lambda T:(3600*np.hypot((T.ra-v.RAJ2000)*np.cos(np.radians(v.DEJ2000)),T.de-v.DEJ2000))
    e,r=f(E),f(R); n=set()
    if v.AGC<13000: n.add(f'U{v.AGC}')
    if e.min()<40: q=E.loc[e.idxmin()]; n|={f'V{q.VCC}'} if q.VCC else set(); n|={f'N{q.NGC}'} if q.NGC else set()
    if v.AGC<13000:
        k=R[[f'UGC{v.AGC}'==re.sub(r'\s+','',a) for a in R.altname]]
        for q in k.itertuples(): m=re.match(r'(NGC|IC)\s*(\d+)',q.name if isinstance(q.name,str) else ''); n|={m[1][0]+m[2]} if m else set()
    o.append(dict(AGC=v.AGC,mb=round(v.mb,2),Rp=round(v.Rp),Rh=round(v.Rh,1),inc=round(v.inc),names=' '.join(sorted(n)),sets=' '.join(k for k,L in (('RUBIN',RUB),('VIVA',VIVA),('CHEMIN',CHE)) if n&set(L)))); 
o=pd.DataFrame(o); o.to_csv(S+'match.csv',index=False); print(o.to_string(index=False)); print({k:int(o.sets.str.contains(k).sum()) for k in('RUBIN','VIVA','CHEMIN')},'any',int((o.sets!='').sum()))
