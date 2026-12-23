"""DWP1 blind second program: speed curves, likelihoods, power. No real speed is read.
usage: dwpb_score.py TAG [seed] [ln-r window] [null size] [first|second = use half of the orbits]"""
import sys, numpy as np
from dwpb_pull import *
TAG=sys.argv[1]; SEED=int(sys.argv[2]) if len(sys.argv)>2 else 1; WIN=float(sys.argv[3]) if len(sys.argv)>3 else 0.06
NN=int(sys.argv[4]) if len(sys.argv)>4 else 20000; HALF=sys.argv[5] if len(sys.argv)>5 else ''
GAM=1.8; NX=4000; FH=700.; DV=1.0; BIN=2.5; ND=200000
SA={'L0':.06,'L1':.06,'N':.06,'B':.10,'H':.20}; SI={'L0':.06,'L1':.06,'N':.06,'B':.10,'H':.25}
D=links(); rng=np.random.default_rng(SEED)
E=np.arange(-FH,FH+DV/2,DV); BE=np.arange(-250,250+BIN/2,BIN); NB=len(BE)-1
gh,gw=np.polynomial.hermite_e.hermegauss(9); gw=gw/gw.sum()
ka=np.linspace(-3.2,3.2,25); KA=np.exp(-ka**2/2); KA/=KA.sum(); FF=np.linspace(0,.5,26); WF=np.ones(26); WF[[0,-1]]=.5; WF/=WF.sum()
_z=np.linspace(-1000,1000,20001)
def draw(m,foot):
    """noise-free line-of-sight speeds of ND made-up pairs per link, without strangers"""
    q=np.load('%s/orb_%s_%s_%s.npz'%(SCR,TAG,m,foot if m in('L0','L1','B') else 'any')); O=q['O'].astype(float); W=q['W']; V=np.zeros((33,ND)); eff=np.zeros(33)
    if HALF: n=O.shape[1]//2; s=slice(0,n) if HALF=='first' else slice(n,None); O=O[:,s]; W=W[:,s]
    for i in range(33):
        Rp=D['Rp_kpc'][i]; p=(Rp**2+_z**2)**(-GAM/2)*(Rp**2+_z**2<=1e6)
        if np.isfinite(D['dD_kpc'][i]): p=p*np.exp(-0.5*((_z-D['dD_kpc'][i])/D['sig_dD_kpc'][i])**2)
        c=np.cumsum(p); z=np.interp((np.arange(ND)+rng.random())/ND*c[-1],c,_z)+0.05*rng.random(ND); r=np.sqrt(Rp**2+z**2)
        k=np.argsort(O[i,:,0]); ro=np.log(O[i,k,0]); w=W[i,k]; C=np.concatenate([[0],np.cumsum(w)])
        a=C[np.searchsorted(ro,np.log(r)-WIN)]; b=C[np.searchsorted(ro,np.log(r)+WIN)]; ok=b>a
        j=np.searchsorted(C,a+rng.random(ND)*(b-a),side='right')-1; j=np.clip(j,0,len(k)-1)
        if not ok.all(): jj=np.clip(np.searchsorted(ro,np.log(r[~ok])),0,len(ro)-1); j[~ok]=jj
        n=np.bincount(j,minlength=len(k)); eff[i]=ND**2/np.sum(n.astype(float)**2)
        o=O[i,k[j]]; V[i]=o[:,1]*z/r+o[:,2]*Rp/r*np.cos(2*np.pi*rng.random(ND))
    return V,eff
class Model:
    def __init__(s,m,foot,scale=1.):
        s.m,s.scale=m,scale; s.V,s.eff=draw(m,foot); s.V=s.V*scale; s.sa=SA[m]; s.si=SI[m]; s.P=np.zeros((25,33,NB))
        for i in range(33):
            cdf=np.interp(E,np.sort(s.V[i])[::20],(np.arange(ND)[::20]+.5)/ND,left=0,right=1); e=D['err_dV'][i]
            for a in range(25):
                A=np.exp(ka[a]*s.sa); F=np.zeros(len(E))
                for g,w in zip(gh,gw): F+=w*np.interp(E/(A*np.exp(g*s.si)),E,cdf,left=0,right=1)
                pd=np.diff(F); h=int(4*e/DV)+1; x=np.arange(-h,h+1)*DV; k=np.exp(-0.5*(x/e)**2); k/=k.sum(); pd=np.convolve(pd,k)[h:-h]
                cc=np.concatenate([[0],np.cumsum(pd)]); q=np.diff(np.interp(BE,E,cc)); s.P[a,i]=q/q.sum()/BIN
    def lnZ(s,B):
        """B: (samples,33) bin numbers -> ln likelihood averaged over A and f"""
        n=len(B); T=np.empty((n,25,len(FF)))
        for a in range(25):
            p=s.P[a][np.arange(33)[None,:],B]
            for j,f in enumerate(FF): T[:,a,j]=np.log((1-f)*p+f/500.+1e-300).sum(1)
        t=T.max((1,2)); return t+np.log(np.einsum('naj,a,j->n',np.exp(T-t[:,None,None]),KA,WF))
    def sample(s,n,null,fs=.1,em=1.):
        A=np.exp(s.sa*rng.standard_normal(n)) if null else np.ones(n); f=.3*rng.random(n) if null else np.full(n,fs)
        dv=np.full((n,33),999.); todo=np.ones((n,33),bool)
        while todo.any():                       # the model's own curve is cut at 250 km/s, then the strangers are added
            a,i=np.nonzero(todo); v=s.V[i,rng.integers(0,ND,len(i))]*A[a]*np.exp(s.si*rng.standard_normal(len(i)))+em*D['err_dV'][i]*rng.standard_normal(len(i))
            dv[a,i]=v; todo[a,i]=np.abs(v)>=250
        st=rng.random((n,33))<f[:,None]; dv[st]=500*rng.random(st.sum())-250
        return np.clip(((dv+250)/BIN).astype(int),0,NB-1)
MEMO={}
def Z(m,b):
    k=(id(m),id(b))
    if k not in MEMO: MEMO[k]=(np.concatenate([m.lnZ(b[i:i+2000]) for i in range(0,len(b),2000)]),m,b)
    return MEMO[k][0]
def power(X,Y,bx,by):
    g0=2*(Z(X,by)-Z(Y,by)); g1=2*(Z(X,bx)-Z(Y,bx)); q3,q2=np.quantile(g0,[1-.00135,1-.023]); return np.mean(g1>q3),np.mean(g1>q2),q3,np.median(g0),np.median(g1)
if __name__=='__main__':
    print('TAG',TAG,'seed',SEED,'window',WIN,'null',NN,HALF)
    word={}
    for ft in('canonical','alt'):
        MEMO.clear(); M={m:Model(m,ft) for m in('L0','L1','B','H','N')}
        print('\n==',ft,'==')
        Rp=D['Rp_kpc']; print('expected rms dV without strangers, |dV|<250 (noise-free / with scatter and errors), links at projected')
        for m in M:
            t=[]
            for lo,hi in((0,30),(30,100),(100,250),(250,700)):
                s=(Rp>=lo)&(Rp<hi); v=M[m].V[s]; v=v[np.abs(v)<250]; c=0.5*(BE[1:]+BE[:-1]); t.append('%5.1f /%5.1f'%(np.sqrt(np.mean(v**2)),np.sqrt((M[m].P[12][s]*c**2*BIN).sum(1).mean())))
            print('  %-2s'%m,'   '.join(t),'  effective orbits per link min/median %.0f/%.0f'%(M[m].eff.min(),np.median(M[m].eff)))
        print('  number of links',[int(((Rp>=lo)&(Rp<hi)).sum()) for lo,hi in((0,30),(30,100),(100,250),(250,700))])
        print('  mean G per sample expected at A = 1, f = 0.1, by projected distance (0-30, 30-100, 100-250, 250-700; good distances on both sides / without)')
        gd=np.isfinite(D['dD_kpc'])
        for X,Y in(('L1','H'),('H','L1'),('L0','H'),('H','L0'),('L1','B'),('B','L1')):
            a,b=(.9*M[m].P[12]+.1/500 for m in(X,Y)); k=2*(a*np.log(a/b)).sum(1)*BIN
            print('    %s from %s '%(Y,X),' '.join('%5.2f'%k[(Rp>=lo)&(Rp<hi)].sum() for lo,hi in((0,30),(30,100),(100,250),(250,700))),' | %5.2f %5.2f'%(k[gd].sum(),k[~gd].sum()))
        S1={m:M[m].sample(NX,False) for m in M}; S0={m:M[m].sample(NN,True) for m in M}
        best=0
        for X,Y in(('L1','H'),('H','L1'),('L0','H'),('H','L0'),('L1','B'),('B','L1'),('B','H'),('H','B'),('L0','L1'),('L0','N'),('L1','N')):
            p=power(M[X],M[Y],S1[X],S0[Y]); v=(X,Y) in(('L1','H'),('H','L1'),('L0','H'),('H','L0'),('L1','B'),('B','L1')); best=max(best,p[0] if v else 0)
            print('  %s %-2s over %-2s  P3 %.3f  P2 %.3f   line %.2f, median G null %.2f, from X %.2f'%('VOTES ' if v else 'report',X,Y,*p),flush=True)
        X2=Model('L1',ft,2.); b=X2.sample(NX,False); p=power(X2,M['L1'],b,S0['L1']); print('  sabotage: L1 doubled over L1  P3 %.3f  P2 %.3f'%p[:2])
        for t,kw in(('errors doubled too',dict(em=2.)),('no strangers in the doubled samples',dict(fs=0.)),('strangers 0.3',dict(fs=.3))): print('     same, %-38s P3 %.3f  P2 %.3f'%((t,)+power(X2,M['L1'],X2.sample(NX,False,**kw),S0['L1'])[:2]))
        nf=M['L1'].sample(NN,False); print('     same, null with A = 1 and f = 0.1            P3 %.3f  P2 %.3f'%power(X2,M['L1'],b,nf)[:2],flush=True)
        word[ft]=best; print('  largest voting P3 %.3f'%best)
    print('\nWORD:', 'NO POWER' if max(word.values())<.5 else 'SEPARABLE '+str({k:v>=.5 for k,v in word.items()}))
