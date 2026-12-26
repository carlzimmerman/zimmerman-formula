# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import pickle,numpy as np
o=pickle.load(open('own4.pkl','rb')); ids=np.array([x[0] for x in o],dtype=np.int64); A=np.array([x[1:] for x in o],float)
N='n D l b M R RJ NJ age seen rv erv f gll ell glb gbb ebb gbl vl vb na la ba nt lt vr ra dec'.split(); d={k:A[:,i] for i,k in enumerate(N)}
z=np.load(os.path.join(ROOT_,'_external_data','tid1','flow_read.npz')); ix={int(i):j for j,i in enumerate(z['id'])}; J=[ix[int(i)] for i in ids]
print('own vs lane slopes: median diff',1e3*np.median(d['gll']-z['G'][J,0]),'robust scatter',1e3*1.48*np.median(abs(d['gll']-z['G'][J,0])),'corr clipped',np.corrcoef(np.clip(d['gll'],-.1,.1),np.clip(z['G'][J,0],-.1,.1))[0,1],'med err',1e3*np.median(d['ell']))
rvd=np.nan_to_num(d['erv'],nan=5.)/d['D']; f=d['f']
eps=.35  # own stretch guess: far-near elongation along the centre line
H=-(d['vl']/d['D'])*(eps*d['na']*d['la'])/(1+eps*d['la']**2)
def rob(X,y,e,w=None,own=None):
    ow=.004
    for _ in range(8):
        q=(1 if w is None else w)/(e**2+ow**2); k=np.ones(len(y))
        for _ in range(15):
            C=np.linalg.pinv((X*(q*k)[:,None]).T@X); b=C@((X*(q*k)[:,None]).T@y); r=y-X@b; u=abs(r)/np.sqrt(e**2+ow**2); k=np.where(u<2.5,1,2.5/np.maximum(u,1e-9))
        if own is None: ow=np.sqrt(np.clip((1.4826*np.median(abs(r)/np.sqrt(e**2+ow**2)))**2*(np.median(e**2)+ow**2)-np.median(e**2),1e-6,.03**2))
        else: break
    return b,ow
def ax(b,i=1): return .5*np.degrees(np.arctan2(b[i+1],b[i])),1e3*np.hypot(b[i],b[i+1])
def go(lab,cols,y,e,k=None,n=200,show=()):
    k=np.ones(len(y),bool) if k is None else k; X=np.stack(cols,1)[k]; y,e=y[k],e[k]; b,ow=rob(X,y,e); g=np.random.default_rng(1); m=len(y); B=[]
    for _ in range(n): i=g.integers(0,m,m); B.append(rob(X[i],y[i],e[i],own=1)[0] if False else rob(X[i],y[i],e[i])[0])
    B=np.array(B); a0=ax(b)[0]; da=((np.array([ax(x)[0] for x in B])-a0+90)%180)-90
    print(f"{lab:46s} n {m:4d} P {1e3*b[1]:+5.1f}+-{1e3*B[:,1].std():.1f} Q {1e3*b[2]:+5.1f}+-{1e3*B[:,2].std():.1f} axis {a0:+5.1f}+-{1.48*np.median(abs(da)):.1f} growth {1e3*b[0]:+.1f}"+''.join(f' | c{j} {b[j]:+.4f}+-{B[:,j].std():.4f}' for j in show),flush=True); return b
one=np.ones(len(f)); base=[one,np.cos(2*f),np.sin(2*f)]; e=np.hypot(d['ell'],rvd); y=d['gll']
if __name__=='__main__':
    go('own: growth free, no stretch term',base,y,e)
    go('own: + own stretch',base+[H],y,e,show=(3,))
    lb=abs(d['b'])<30; go('  |b|<30',base+[H],y,e,lb,show=(3,))
    for lab,k in (('erv<0.5',d['erv']<.5),('seen',d['seen']==1),('not seen',d['seen']==0),('NJ<=250 not seen',(d['NJ']<=250)&(d['seen']==0))): go(lab,base+[H],y,e,k,show=(3,))
