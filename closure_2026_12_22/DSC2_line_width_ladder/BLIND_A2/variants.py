import main as m, sys, json, os
from core import *
SB,UU=m.SB,m.UU
V={
'u1':lambda: (Discs(),Simba(krot=0.5),UU,{}),
'u2':lambda: (Discs(),SB,UM(ssfr=-10.5),{}),
'u3':lambda: (Discs(),SB,UU,dict(free=0.0)),
'u4':lambda: (Discs(),SB,UU,dict(free=2.0)),
'u5':lambda: (Discs(bmin=10.0),SB,UU,{}),
'u6':lambda: (Discs(sm='logMsM'),SB,UU,{}),
'u7':lambda: (Discs(ring=0.7),SB,UU,{}),
'u8':lambda: (Discs(ring=1.4),SB,UU,{}),
'u9':lambda: (Discs(),Simba(ap=30*0.8389059983807089),UU,{}),
'u10':lambda: (Discs(tilt=4.0),SB,UU,{}),
'u11':lambda: (Discs(),SB,UU,dict(sperr=2.0)),
'c_deconv':lambda: (Discs(prior='deconv'),SB,UU,{}),
'c_zcorr':lambda: (Discs(zcorr=True),SB,UU,{}),
'c_mean':lambda: (Discs(),Simba(mid='mean'),UM(mid='mean'),{}),
'c_sfsimba':lambda: (Discs(),Simba(ssfr=-11.),UU,{}),
'c_hi30':lambda: (Discs(),Simba(mhcol='masses.HI_30kpc'),UU,{}),
'c_ms30':lambda: (Discs(),Simba(mscol='masses.stellar_30kpc'),UU,{}),
'c_nn100':lambda: (Discs(),Simba(nn=100),UU,{}),
'c_seed2':lambda: (Discs(),SB,UU,dict(seed=77)),
'c_obs':lambda: (Discs(),SB,UM(smcol=4),{}),
'c_e_lumpy':lambda: (Discs(prior='flat'),SB,UU,{}),
}
for v in sys.argv[1:]:
    D,sb,um,kw=V[v](); r=m.run(v,D,sb,um,full=True,**kw); json.dump(m.clean(r),open('var_%s.json'%v,'w'),indent=1)
print('DONE')
