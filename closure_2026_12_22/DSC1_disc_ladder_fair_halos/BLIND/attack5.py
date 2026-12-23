from ext import *
R={}
def pr(k,v): R[k]=v; print(k,v,flush=True)
gl=np.arange(6.0,12.6,0.01)
REL={'moster':mean_halo(ms_moster,0.15,'log'),'behroozi':mean_halo(ms_behroozi,0.218,'log'),'lensing':(gl,lM_lens(gl,'log'))}
def mods(log,nu):
    o={}
    for m in MODELS[1:]:
        if m=='count' or not log: o[m]=XModel(m,core='nu',p=dict(nu=nu)) if nu else mk(m,'')
        else: o[m]=XModel(m,rel=REL[m],core='nu',p=dict(nu=nu)) if nu else XModel(m,rel=REL[m],p={})
    return o
S=load_S();P=load_P();A=load_A(); fz=pd.concat([S,P,A],ignore_index=True); cl=fz[fz.name!='AHCJ021623.5+320013'].reset_index(drop=True)
# repaired light of UGC1750 from the atlas's own Tractor fluxes
n=pd.read_csv('sga_near2.csv'); u=n[(n.AWES=='AHCJ021623.5+320013')&(n.galaxy=='UGC01750')].iloc[0]
rm=22.5-2.5*np.log10(u.flux_r)-2.165*u.ebv; gm=22.5-2.5*np.log10(u.flux_g)-3.214*u.ebv
rp=fz.copy(); i=rp.index[rp.name=='AHCJ021623.5+320013'][0]; D=rp.D[i]
ms=0.5*10**(LJ['fr']['c0']+0.4*(22.5-rm)+LJ['fr']['c1']*(gm-rm-0.6))*D*D; rp.loc[i,'ms']=ms; rp.loc[i,'b_disc']=v2_expdisc(ms,rp.Rd[i],rp.R[i])
print('UGC1750 repaired log star mass',round(np.log10(ms),2),'was',round(np.log10(fz.ms[i]),2),'law miss now',round(np.log10(rp.V[i])-mk('law','canonical').logV(rp.loc[[i]].reset_index(drop=True))[0],3),'Moster',round(np.log10(rp.V[i])-mk('moster','').logV(rp.loc[[i]].reset_index(drop=True))[0],3))
P1=load_P(40,80,None); P1=P1[~P1.name.isin(['AHCJ021623.5+320013','AHCJ123406.9+353058'])]
cases=[('repaired light',rp,{},False,0),('clean, mean log M',cl,{},True,0),('clean, mean log M, contraction 0.8',cl,{},True,0.8),('clean, floor 7 km/s',cl,dict(vfloor=7),False,0),('clean, floor 7, mean log M',cl,dict(vfloor=7),True,0),('clean, no SPARC',cl[cl.rung!='S'].reset_index(drop=True),{},False,0),('clean, no SPARC, mean log M',cl[cl.rung!='S'].reset_index(drop=True),{},True,0),
 ('clean P alone, mean log M',cl[cl.rung=='P'].reset_index(drop=True),{},True,0),('clean, all APF1, mean log M',pd.concat([S,P1,A],ignore_index=True),{},True,0),('clean, S quality 1, mean log M',cl[~((cl.rung=='S')&(cl.Q==2))].reset_index(drop=True),{},True,0)]
gn=cl.copy(); k=gn.rung=='P'; gn.loc[k,'b_gas']=gn.b_gas[k]*gn.mg[k]/gn.mgp[k]; cases.append(('clean, gas profile raised to the total mass',gn,{},False,0))
for tag,d,kw,log,nu in cases:
    b=budget(d,**kw)
    for f in A0:
        o={};ws=[]
        for m,M in mods(log,nu).items():
            g,hi,lo,w,rl,rh,L,H,_=ladders(b,mk('law',f),M,n=40,seed=9); o[m]=(round(g,1),round(hi,1),w); ws.append(w)
        o['lane']=lane(ws); o['law_rungs']={r:(v['miss'],v['own'],v['word']) for r,v in L.rungs_table(rl).items()}; pr(tag+' | '+f,o)
json.dump(R,open('attack5.json','w'),indent=0,default=float)
