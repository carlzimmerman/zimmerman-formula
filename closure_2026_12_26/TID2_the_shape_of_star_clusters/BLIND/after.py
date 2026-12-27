"""WRITTEN AFTER THE READING, no vote. usage: after.py groups | after.py strangers
groups: the share of stars listed at each distance is found apart for four groups of spread, instead of once for all
strangers: 4 in 100 strangers, laid on top of the main shares, which are not worked out again"""
import sys; from core import *
z=pickle.load(open(EXT+'/read.pkl','rb')); Y,V=z['Y'],z['V']; c,P=clusters(); v=c.vote.values; Y,V,c,P=Y[v],V[v],c[v].reset_index(drop=True),P[v]; o=pd.read_pickle(EXT+'/open.pkl'); o=o[o.id.isin(c.id)]; rh=hists(o.id.values,o.r.values,c); q=pd.qcut(c.rh,4,labels=False).values; way='far'; out=[]
for kind in('newton','lawc'):
    L=Lib(kind); A=np.full((len(c),len(STATS)),np.nan); S=A.copy(); main=np.load(EXT+'/ask_%s_far_main.npz'%kind)['cw']
    if sys.argv[1]=='strangers': A,S,_=ask(L,c,P,main,way,K=8,nd=6,strangers=.04)
    else:
        for g in range(4):
            i=np.flatnonzero(q==g); d=c.iloc[i].reset_index(drop=True); cw=np.ones(len(CC))
            for k in range(4):
                _,_,h=ask(L,d.iloc[::3].reset_index(drop=True),P[i][::3],cw,way,K=5,nd=2,seed=70+k,hist=True); f=rh[i][::3].sum(0)/np.maximum(h.sum(0),1e-9)
                if k==0: print(kind,'spread group',g,'real over made-up, by distance, before any weights:',f.round(2),flush=True)
                f=np.convolve(np.r_[f[0],f,f[-1]],[.2,.6,.2],'valid'); cw=np.clip(cw*f,.02,None); cw/=cw[:5].mean()
            A[i],S[i],_=ask(L,d,P[i],cw,way,K=8,nd=6); print('   share listed',cw.round(2),flush=True)
    out.append(smooth(c,A,S))
print(sys.argv[1],end=': '); words(c,Y,V,{way:tuple(out)})
for g in range(4): print('   spread group',g,end=': '); words(c,Y,V,{way:tuple(out)},q==g,need=3.)
