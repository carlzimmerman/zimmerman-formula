from fit import *
import sys
def go(dn,sn,vc=1000.,nb=500,sel=None,sels=None,seed=9,verbose=True):
    d=dict(np.load('dp_%s.npz'%dn));s=np.load('sp_%s.npy'%sn)
    if sel is not None: k=sel(d);d={a:b[k] for a,b in d.items()}
    if sels is not None: s=s[sels(s)]
    rng=np.random.default_rng(seed);w=weights(s[:,2],d['mt'])
    A=rings(d['R'],d['dv'],d['mt'],None,vc);B=rings(s[:,0],s[:,1],s[:,2],w,vc)
    ba,bb=[],[]
    # sim: resample unique 3D pairs so the three lines of sight move together
    u,inv=np.unique(s[:,6]*1e7+s[:,7],return_inverse=True)
    for _ in range(nb):
        i=rng.integers(0,len(d['R']),len(d['R']));ba.append(rings(d['R'][i],d['dv'][i],d['mt'][i],None,vc)[:,0])
        c=np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u))[inv];k=c>0
        bb.append(rings(s[k,0],s[k,1],s[k,2],(w*c)[k],vc)[:,0])
    q=lambda x:(np.percentile(np.log(x),84,axis=0)-np.percentile(np.log(x),16,axis=0))/2
    ea,eb=q(ba),q(bb);D=A[:,0]/B[:,0];e=np.hypot(ea,eb)
    n=np.histogram(d['R'],ED)[0]
    if verbose:
        print('==',dn,sn);print('N desi',n,'sim/3',np.round(np.histogram(s[:,0],ED)[0]/3))
        print('s desi',np.round(A[:,0],1),'+-',np.round(A[:,0]*ea,1),'floor',np.round(A[:,1],3));print('s sim ',np.round(B[:,0],1),'+-',np.round(B[:,0]*eb,1),'floor',np.round(B[:,1],3))
        print('D',np.round(D,3),'+-',np.round(D*e,3),'ln err',np.round(e,3),flush=True)
    return D,e,A,B
def grade(D,e,p,sA=.12):
    y=np.log(D)-np.log(p);s2=e**2+.05**2
    a=np.sum(y/s2)/(np.sum(1/s2)+1/sA**2);return np.sqrt(np.sum((y-a)**2/s2)+a*a/sA**2),a
if __name__=='__main__':
    D,e,A,B=go('main','main');np.savez('D_main.npz',D=D,e=e,A=A,B=B)
    print('no push S,lnA',grade(D,e,np.ones(4)))
