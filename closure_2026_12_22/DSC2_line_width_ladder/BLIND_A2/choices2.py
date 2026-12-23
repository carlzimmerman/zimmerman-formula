import json, warnings; warnings.filterwarnings('ignore')
from choices import *
SB=Simba(); UU=UM(); D=Discs(); out={}
import sys
def go(name,*a,**k):
    r,M=G0(name,*a,**k); out[name]={'C':{q:round(r[q]['C'],2) for q in r},'e':{q:r[q]['e'] for q in r},'pen':{q:round(float(r[q]['pen'].sum()),2) for q in r},'cost':{q:round(r[q]['cost'],2) for q in r}}
    json.dump(out,open('choices2.json','w'),indent=1)
go('as graded',D,SB,UU)
go('level free (0.3 dex)',D,SB,UU,extra=level(0.3))
go('no spread term',D,SB,UU,nospread=True)
go('no shared errors but width',D,SB,UU,extra=drop(['star','drift','gas','dist','mass','conc']))
go('level and slope free',D,SB,UU,extra=lambda D,m:(level(0.3)(D,m),tilt(0.3)(D,m)))
go('simba moved to masses',D,SimbaLin(),UU)
go('q0 0.25',withpkl('sample_q0.25.pkl'),SB,UU)
go('q0 0.15',withpkl('sample_q0.15.pkl'),SB,UU)
go('width / (1+z)',Discs(zcorr=True),SB,UU)
go('simba star-forming',D,Simba(ssfr=-11.),UU)
print('DONE')
