from replay import *
from D import grade
P=np.load('P.npy',allow_pickle=True).item();D=dirs(len(P['x']),12);f=np.load('D_main.npz')
swap=P['M2']>P['M1'];Mh=np.maximum(P['M1'],P['M2']);Ml=np.minimum(P['M1'],P['M2']);rh=np.where(swap,P['r2'],P['r1']);sg2=G*Mh/2/rh
def runf(S,mu,dt=.004):
    x,v=P['x'].copy(),P['v'].copy();h=dt*GYR;dm=np.full(len(x),9e9)
    for _ in range(int(4.2/dt)):
        g=acc(x,P,S,mu,'can',None);d=np.sqrt((x**2).sum(1)+1e-6);y=9*d/rh
        rho=np.where(d<rh,Mh/(4*np.pi*(rh/9)**3*(np.log(10)-.9))/y/(1+y)**2,0)
        k=4*np.pi*G*G*Menc(np.minimum(d,rh),Ml,rh)*rho*2.5/((v**2).sum(1)+2*sg2)**1.5
        v=(v+h*g)*np.exp(-k*h)[:,None];x+=h*v;dm=np.minimum(dm,(x**2).sum(1))
    return x,v,np.sqrt(dm)
a=runf(0,0.)
for mu in (0.,.95):
    b=runf(1,mu)
    for c in (0,.03):
        W=lambda r:widths(r[0][r[2]>c],r[1][r[2]>c],P['mt'][r[2]>c],P['w'][r[2]>c],D[:,r[2]>c])
        (B,nb),(A,na)=W(b),W(a);p=B[:,0]/A[:,0];print('friction mu',mu,'merge cut',c,'s0',np.round(A[:,0]),'p',np.round(p,3),'N',np.round(nb/na,2),'S %.2f lnA %.2f'%grade(f['D'],f['e'],p),flush=True)
