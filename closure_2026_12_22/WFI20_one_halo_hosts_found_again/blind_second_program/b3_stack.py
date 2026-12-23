"""WFI20 blind, step 3: find the lone hosts for one way and one raise, and stack them.
Everything is summed per class and per one of 27 cells of the box, over the three axes.
usage: b3_stack.py WAY U [U ...]      WAY = A, C, or K (as C, but the lone rule sees all raised
galaxies, none taken out: hosts keep their loneliness; an extra, no vote)"""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.abspath(os.path.join(HERE,'..','..','..','_external_data','wfi20_blind'))
CL=np.array([10.6,10.9,11.2,11.7]); LIM=[9.5,10.0,10.3,9.8,10.3,10.5]; NB=60; NSH=22
g=np.load(os.path.join(OUT,'gal.npz')); M=g['M']; cen=g['cen']; orp=g['orp']; lm=np.log10(g['m'].astype(float))
cell=np.minimum(np.floor(np.mod(g["pos"][:,:3],250.)/(250/3.)),2).astype(int)@np.array([9,3,1])

def keep(u):
    """share of the raised galaxies left in, by raised star mass, so that the count above any mass is the sky's.
    What a bin lacks is carried to the next lighter bin."""
    ed=np.arange(12.6,8.5,-0.05); p=np.zeros(len(ed)-1); up=M+u; kept=0.
    s0=np.sort(M); s1=np.sort(up); cnt=lambda s,x:len(s)-np.searchsorted(s,x)
    for b in range(len(p)):
        av=cnt(s1,ed[b+1])-cnt(s1,ed[b]); want=cnt(s0,ed[b+1])-kept
        p[b]=min(1.,max(0.,want/av)) if av>0 else 1.; kept+=p[b]*av
    i=np.clip(((ed[0]-up)/0.05).astype(int),0,len(p)-1)
    return p[i],p,ed

def share0():
    """star masses of the lone hosts at u = 0, bins of 0.05"""
    f=os.path.join(OUT,'share0.npy')
    if os.path.exists(f): return np.load(f)
    s=run('A',0.,None)['nb']; np.save(f,s); return s

def run(way,u,sh):
    Mh=M+u; Mn=M+u if way!='A' else M
    p=keep(u)[0] if way!='A' else np.ones(len(M))
    W=[];tot=np.zeros(NSH)
    P=[np.load(os.path.join(OUT,'pairs%d.npz'%a)) for a in range(3)]; P=[{k:q[k] for k in 'HCRD'} for q in P]
    inc=(Mh>=CL[0])&(Mh<CL[3])
    b=np.clip(np.floor((Mh-CL[0])/0.05+1e-9).astype(int),0,NSH-1)
    for q in P:
        br=Mn[q['C']]>Mh[q['H']]-0.15
        pp=p[q['C'][br]] if way=='C' else np.ones(br.sum())
        with np.errstate(divide='ignore'): l=np.log1p(-pp)
        w=np.exp(np.bincount(q['H'][br],l,len(M)))*inc
        W.append(w); tot+=np.bincount(b[inc],w[inc],NSH)
    if sh is None: return dict(nb=tot)
    f=np.where(tot>0,sh/np.maximum(tot,1e-9),0)
    k=np.digitize(Mh,CL)-1; K=np.clip(k,0,2)*27+cell
    r=dict(hist=np.zeros((3,27,6,2,2,NB)),num=np.zeros((3,27,6,2,2)),w=np.zeros((3,27)),wc=np.zeros((3,27)),mc=np.zeros((3,27)),
       light=np.zeros((2,3,27,7)),lightc=np.zeros((3,27,7)),nb=tot)
    S=lambda i,x,s:np.bincount(i,x,int(np.prod(s))).reshape(s)
    for a,(q,w) in enumerate(zip(P,W)):
        w=w*f[b]*inc; h=np.where(w>0)[0]
        r['w']+=S(K[h],w[h],(3,27)); hc=h[cen[h]]; r['wc']+=S(K[hc],w[hc],(3,27)); r['mc']+=S(K[hc],w[hc]*lm[hc],(3,27))
        L=np.load(os.path.join(OUT,'light%d.npz'%a)); H=L['hosts']; ww=w[H]; s=np.where(ww>0)[0]
        for n,nm in enumerate(('main','cut')):
            e=L['own_'+nm][s].astype(float)+L['oth_'+nm][s]+10**Mh[H[s]][:,None]*L['point']
            for j in range(7):
                r['light'][n,:,:,j]+=S(K[H[s]],ww[s]*e[:,j],(3,27))
                if n==0: r['lightc'][:,:,j]+=S(K[H[s]],ww[s]*e[:,j]*cen[H[s]],(3,27))
        for il,lim in enumerate(LIM):
            mc=Mn[q['C']]; ok=(w[q['H']]>0)&(mc>lim)&(mc<=Mh[q['H']]-0.15)
            i,j,R,D=[q[x][ok] for x in 'HCRD']; wp=w[i]*p[j]; o=orp[j].astype(int)
            z=(R>=30)&(R<500); r['num'][:,:,il,:,0]+=S(K[i[z]]*2+o[z],wp[z],(3,27,2))
            z=(R>=700)&(R<1000); r['num'][:,:,il,:,1]+=S(K[i[z]]*2+o[z],wp[z],(3,27,2))
            z=(R>=30)&(R<300); d=np.minimum((D[z]/25).astype(int),NB-1); rb=(R[z]>=150).astype(int)
            r['hist'][:,:,il]+=S(((K[i[z]]*2+o[z])*2+rb)*NB+d,wp[z],(3,27,2,2,NB))
    return r
if __name__=='__main__':
    sh=share0()
    for u in sys.argv[2:]:
        np.savez(os.path.join(OUT,'st_%s_%+.3f.npz'%(sys.argv[1],float(u))),**run(sys.argv[1],float(u),sh)); print(sys.argv[1:2],u,flush=True)
