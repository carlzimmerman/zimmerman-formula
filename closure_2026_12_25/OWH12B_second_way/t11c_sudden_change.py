"""B5: calm charge changes its amount in one place (1 per cent of a lump) within a time tau so short that nothing moves.
The conditions must be met before and after: H x = - (change of the conditions).  x holds the change of lapse, flux, Y and the stretch s = helper div L x tau.
Energy kept overall: ordinary matter gains evenly, so that Int [ (N E + Y) d rho_calm + N E d rho_ordinary ] = 0.  Momentum per volume is kept in place."""
from t11_box import *
from t11b_all_conditions import solve
import sys
def change(tag,b,part=.01):
    v,sl=solve(b); H=b.hess(v); s=b.sl; n=b.n; T=lambda q:torch.as_tensor(np.asarray(q)); i,j=np.unravel_index(np.argmax(b.rc),b.rc.shape); bump=np.exp(4*(np.cos(b.x-b.x[i,j])+np.cos(b.z-b.z[i,j])-2)); dc=-part*b.rc*bump; do=np.ones_like(dc)*np.abs(dc).mean()
    def slope(rc,ro): w=v.clone().requires_grad_(True); return torch.autograd.grad(b.G(w,rc=T(rc.ravel()),ro=T(ro.ravel()),Jfix=True),w)[0].numpy()
    e=1e-2; dr=lambda a,c:(slope(b.rc+e*a,b.ro+e*c)-slope(b.rc-e*a,b.ro-e*c))/(2*e); rc_,ro_=dr(dc,0*do),dr(0*dc,do)
    z=np.zeros(len(v)); z[s["N"]]=b.N.ravel(); z[s["Y"]]=b.y.ravel()*b.a; z[s["c"]]=b.c; z[s["sig"]]=b.sig*b.a if b.bg is not None else 0
    al=-(z@rc_)/(z@ro_); r=rc_+al*ro_; f=lambda r:np.linalg.lstsq(H,-r,rcond=1e-11)[0]
    x=f(r); xb=f(rc_); miss=lambda x,r:np.abs(H@x+r).max()/np.abs(r).max(); st=x[s["s"]]; dN=x[s["N"]]/b.N.ravel()-np.average(x[s["N"]]/b.N.ravel()); ref=np.abs(dc).max()
    print(f"{tag}: lump loses {-dc.sum()/ (b.rc*bump).sum()*100:.1f} per cent ({-dc.sum()/b.rc.sum()*100:.2g} per cent of all calm charge), ordinary gains {al*do.sum()/-dc.sum():.3f} of it")
    print(f"   energy kept: conditions left unmet {miss(x,r):.0e} of the change;  energy NOT kept: {miss(xb,rc_):.0e} unmet")
    print(f"   helper: div L x tau rms {np.sqrt((st**2).mean()):.3g}, largest {np.abs(st).max():.3g}; over (4 pi G x largest change of density, k = 1): {np.abs(st).max()/ref:.3g};  lapse changes by at most {np.abs(dN).max():.3g}, flux (D) by {np.sqrt(np.concatenate([x[s['P0']],x[s['P1']]])**2).max()/b.a:.3g}",flush=True)
    return x,b
if __name__=="__main__":
    n=12
    change("closed box, flat by hand",Box(n,1,2,1)); change("closed box, expanding k=1",Box(n,1,2,1,k=1.)); change("true state, k=3.6",Box(n,1,2,1,k=3.6,true=True)); change("closed box, no push to speak of",Box(n,1,2,1,f=1e-6))
    x,b=change("sizes of patch i, even flux",Box(n,6.1e-9,5.1e-8,3.3e-3,bg=(.5,.3)))
    kpc=3.0856776e19; unit=10*kpc/(2*np.pi)/299792458/3.156e7; m=np.abs(x[b.sl["s"]]).max()
    print(f"   there one unit of time is {unit:.3g} yr: for tau = 1 Myr the helper is {m/1e6:.2g} per yr, against H0 = 7e-11 per yr; for tau = 1 yr {m:.2g} per yr")
