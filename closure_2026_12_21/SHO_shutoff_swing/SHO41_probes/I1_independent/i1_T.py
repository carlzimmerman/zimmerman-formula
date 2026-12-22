"""I1: the action's field for 3 galaxies on a finer and wider grid of SHO23's solver (own mass model from the cached light), against cached T. python3 -I i1_T.py dir"""
import sys,os; H=sys.argv[1]; sys.path[:0]=[H,H+'/../../SHO23_disc_field_kappa']; sys.dont_write_bytecode=True; os.chdir(H)
import numpy as np,pickle,sho23_solver as Q
np.set_printoptions(precision=3,suppress=True,linewidth=170)
S={g['n']:g for g in pickle.load(open('../cache/sample.pkl','rb'))}; X=np.linspace(.1,6,60); k=[2,4,9,14,19,29,39,49]
print('lengths',X[k])
for n in ('2MASXJ01280350-0143135','NGC5115','UGC01622'):
    g=S[n]; rd=g['rd']; b=np.load(f'../cache/fields/{n}.npz'); c=g['m_g']-g['m_r']; R=g['R']; ok=np.isfinite(c)&(R>1.2)&(R<3*g['Rd']); u=np.linspace(R[ok][0],R[ok][-1],200); y=np.interp(u,R[ok],c[ok]); K=np.exp(-.5*((u[:,None]-u)/(.25*g['Rd']))**2); cs=np.interp(R,u,K@y/K.sum(1))
    r=g['r']; sg=g['I']*10**cs; f=lambda q:np.where(q<=r[-1],np.interp(q,r,sg),sg[-1]*np.exp(-(q-r[-1])/rd)); q=np.linspace(1e-4,r[-1],20000); sg=sg*g['L']/(2*np.pi*np.trapz(f(q)*q,q)*1e6)
    h=.196*rd**.633; RH=float(b['RH']); hg=.3; v=np.linspace(1e-4,4*RH,20000); w=lambda q:np.exp(-((q/RH-.39)/.35)**2/2); ng=1.33*10**g['lHI']/(2*np.pi*np.trapz(w(v)*v,v))
    G=Q.Grid(.01*rd,1500*rd,320,96); Ms=G.mass(lambda q,z:f(q)*1e6*np.exp(-z/h)/2/h*(q<r[-1]+8*rd)); Mg=G.mass(lambda q,z:ng*w(q)/(2*hg*np.cosh(np.clip(z/hg,0,60))**2)*(q<4*RH))
    M=.5*Ms+Mg; a0=.9e-10; P,res,_=G.aqual(M,a0/Q.ACC); x=X*rd; gN=G.gplane(G.newton(M),x); ga=G.gplane(P,x); gr=Q.nu_s(gN/(a0/Q.ACC))*gN
    print(n,'leftover %.0e'%res); print('  own   ',np.log(ga/gr)[k]); print('  cached',b['T'][1,1][k]); print('  Newton own/cached',(gN/(.5*b['gs']+b['gg']))[k],flush=True)
