from lib import *
T=curves(table()); print(len(T))
S=select(T); print('passing cuts',len(S))
n=0;es=[]
for g in S:
    i,o,u=windows(g['R'],4.5*g['Rd'])
    if i.sum()>=2 and o.sum()>=2:
        n+=1; e=g['eV']/g['V']; es.append(math.sqrt((e[i]**2).sum()/i.sum()**2+(e[o]**2).sum()/o.sum()**2))
print(n,min(es),np.median(es),max(es))
print(RMV['canonical'].shape,Sg)
x=mw_model('canonical',1.,'rmv')/mw_model('canonical',1.); print(np.round(x,4))
# K3
for nm,fn in (('simple',lambda g:law(g,1.2e-10*CONV)),('rar',lambda g:g/(1-np.exp(-np.sqrt(np.maximum(g,1e-9)/(1.2e-10*CONV)))))):
  for cut in (.1,9):
    d=[]
    for g in T.values():
        if g['Q']>2 or g['inc']<30: continue
        ok=(g['eV']/np.maximum(g['V'],1e-9)<cut)&(gN_of(g,0.)>0)&(g['V']>0); d+=list(np.log10(g['V'][ok]**2/g['R'][ok]/fn(gN_of(g,0.)[ok])))
    d=np.array(d); print('K3',nm,cut,len(d),'mean',d.mean(),'sd',d.std(),'mad',1.4826*np.median(abs(d-np.median(d))))
