from core import *
n=load(); nn=(~n.nb).values; z=n.z_opt.values; gr=n.s_gr.values
kg=np.clip(z*(.6+2.9*gr),0,.4); kr=np.clip(z*(.3+1.1*gr),0,.2)   # rough K-corrections of ordinary discs: about 0.11 in g, 0.045 in r at z 0.05, g-r 0.55
n['ms2']=n.ms+(kr)/2.5*(1) - .7547*(kg-kr)   # brighter rest-frame r (K_r>0), bluer rest-frame colour
n['mg2']=n.mg-np.log10(1+z)
def go(lab,ms='ms',mg='mg',wz=False,dterm=False,ft='canonical',q=None):
    mt=np.log10(10**n[ms]+10**n[mg]).values; m=nn&(mt>9)&(mt<11.5); 
    if q is not None: m&=q
    w=n.W_50.values/(1+z if wz else 1)
    S=Sample(n[ms].values[m],n[mg].values[m],np.hypot(n.mass_err,.05).values[m],w[m],n.s_inc.values[m],pool_ms=n[ms].values[nn],pool_mg=n[mg].values[nn])
    b,mt_,x,y,A,bb,r,sc=S.beta('law',ft,full=True); ld=np.log10(n.distance.values[m])-2
    Z=np.c_[A[:,:-1],ld,A[:,-1:]]; b2=huber(Z,y)[0]
    # distance as free steps
    e=np.r_[0,40,70,100,130,160,200,250,1e3]; k=np.digitize(n.distance.values[m],e)-1; DD=np.zeros((len(k),8)); DD[np.arange(len(k)),k]=1; Z3=np.c_[A[:,:-1],DD[:,1:],A[:,-1:]]; b3=huber(Z3,y)[0][-1]
    print('%-46s %s n %d beta %.4f | own level per distance step %.4f | distance term %.3f, beta %.4f'%(lab,ft[:3],m.sum(),b,b3,b2[-2],b2[-1]),flush=True)
for ft in A0:
    go('as frozen',ft=ft); go('K-corrected starlight',ms='ms2',ft=ft); go('K-corr + HI (1+z) + width/(1+z)',ms='ms2',mg='mg2',wz=True,ft=ft)
go('known redshift, close match',q=(n.knownz&(n.sep<1)).values)
