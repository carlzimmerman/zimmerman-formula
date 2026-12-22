# is sqrt(M_law/M_halo) at the companion's own distance the right step? spherical Jeans, isotropic, companions follow r^-2.5 or the halo, line-of-sight speed averaged over 30 to 300 kpc
from bl import *
def s2los(M,r,nu,lo=30,hi=300):
    P=np.array([np.trapz((nu*GG*M/r**2)[i:],r[i:]) for i in range(len(r))]); s2=P/nu; w=nu*r**2*np.where(r<lo,0,1)   # mass-weighted 1-D speed for projected shells ~ global
    R=np.geomspace(lo,hi,40); num=den=0
    for x in R:
        k=r>x*1.0001; y=np.sqrt(r[k]**2-x*x); num+=x*x*np.trapz(nu[k]*s2[k],y); den+=x*x*np.trapz(nu[k],y)
    loc=0
    return num/den
if __name__=='__main__':
    r=np.geomspace(5,1500,900)
    for lmst,Mv,Rv,Vm in ((10.75,2e12,310,220),(11.05,5e12,420,290),(11.3,2e13,670,430)):
        nu=np.where(r<Rv,1/((r/ (Rv/4))*(1+r/(Rv/4))**2),1e-9/((r/ (Rv/4))*(1+r/(Rv/4))**2)); Mh=nfwmass(r,Mv,Rv,Vm)
        for N in (2.,7.):
            for ft in ACK:
                Ml=lawM(r,N*10**lmst*np.ones_like(r),ACK[ft]); full=s2los(Ml,r,nu)/s2los(Mh,r,nu)
                P=np.array([np.trapz((nu*GG*Mh/r**2)[i:],r[i:]) for i in range(len(r))])/nu
                num=den=0
                for x in np.geomspace(30,300,40):
                    k=r>x*1.0001; y=np.sqrt(r[k]**2-x*x); num+=x*x*np.trapz((nu*P*Ml/Mh)[k],y); den+=x*x*np.trapz((nu*P)[k],y)
                print('star mass %.2f halo %.0e N %.0f %-9s speed squared over halo: Jeans %.3f, step used %.3f'%(lmst,Mv,N,ft,full,num/den))
