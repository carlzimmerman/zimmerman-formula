# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import pickle,numpy as np
o=pickle.load(open('own.pkl','rb')); ids=np.array([x[0] for x in o],dtype=np.int64); A=np.array([x[1:] for x in o],float)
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
    r=np.radians; l,b=r(d['l']),r(d['b'])
    go('+ cos l, sin l /D (Sun motion left over)',base+[H,np.cos(l)/d['D']*1e3,np.sin(l)/d['D']*1e3],y,e,show=(4,5))
    go('+ sin 2l (field shear)',base+[H,np.sin(2*l)],y,e,show=(4,))
    go('+ cos 2l',base+[H,np.cos(2*l)],y,e,show=(4,))
    ec=np.arcsin(np.sin(r(d['dec']))*np.cos(r(23.44))-np.cos(r(d['dec']))*np.sin(r(23.44))*np.sin(r(d['ra'])))
    go('+ sin^2 ecliptic lat, D',base+[H,np.sin(ec)**2,d['D']/1e3-1.2],y,e,show=(4,5))
    go('+ vr/D (distance scale / mean RV zero)',base+[H,d['vr']/d['D'],d['vl']/d['D']],y,e,show=(4,5))
    F0=lambda s:s
    for lab,k in (('erv<0.5',d['erv']<.5),('seen',d['seen']==1),('not seen',d['seen']==0),('NJ<=250',d['NJ']<=250),('NJ<=250 not seen',(d['NJ']<=250)&(d['seen']==0)),('NJ>250',d['NJ']>250),('D<800',d['D']<800),('800-1400',(d['D']>=800)&(d['D']<1400)),('1400-2000',d['D']>=1400),('D>1000 not seen',(d['D']>1000)),('n 20-40',d['n']<40),('n 40-100',(d['n']>=40)&(d['n']<100)),('n>100',d['n']>=100),('l 0-90',(d['l']%360<90)),('l 90-180',(d['l']%360>=90)&(d['l']%360<180)),('l 180-270',(d['l']%360>=180)&(d['l']%360<270)),('l 270-360',d['l']%360>=270)):
        go(lab,base+[H],y,e,k,n=80)
    w=1/(e**2+.008**2)*np.cos(2*f)**2; k=np.ones(len(f),bool); k[np.argsort(-w)[:100]]=False; go('without the 100 weightiest',base+[H],y,e,k)
    # scan axis: replace f by l-based phases
    print('corr of cos2f with cos2l',np.corrcoef(np.cos(2*f),np.cos(2*l))[0,1])
    # b slope: tide should not stream out of the disc
    print('b slope weighted median-ish'); X=np.stack([one],1); bb,_=rob(X,d['gbb'],np.hypot(d['ebb'],rvd)); print('b growth',1e3*bb)
