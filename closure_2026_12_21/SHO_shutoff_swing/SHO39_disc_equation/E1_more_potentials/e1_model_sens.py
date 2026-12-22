"""how much the extra term (sig K = -12) depends on grid, gas rings and thickness in SHO23's mass model: seven set-A galaxies, middle nodes. Run: python3 e1_model_sens.py"""
from e1_aniso import *; import s39_try as Y, sho23_field as SF
np.seterr(all="ignore"); N=Y.F.names("A")[::8][:7]; mod={x["name"]:x for x in SF.used(SF.rows())}
def D(x,c,**k):
    m=SF.Model(x,**k); U=SF.UN[2]; a0=SF.AN[2]/S.ACC; M=m.Mg+U*m.Md+1.4*U*m.Mb; q=m.g.gplane(m.g.qumond(M,a0),m.R); e=m.g.gplane(extra_c(m.g,m.g.newton(M),a0,c,tol=1e-6,it=80)[0],m.R); return .5*np.log(np.maximum(1-12*e/q,.02))
for n in N:
    if n not in mod: continue
    x=mod[n]; z=x["R"]/x["Rd"]; s=f"{n:12s}"
    for c in (0.,30.):
        d=D(x,c); s+=f" | c {c:g}: rms effect in {np.sqrt((d[z<2]**2).mean()) if (z<2).any() else 0:.3f} out {np.sqrt((d[z>=2]**2).mean()) if (z>=2).any() else 0:.3f}; change with"
        for lab,k in (("grid 320x96",dict(nr=320,nt=96)),("smoother gas",dict(smooth=.3)),("stars 1.5 x thicker",dict(fzs=1.5))):
            h=D(x,c,**k)-d; s+=f" {lab} {np.sqrt((h[z<2]**2).mean()) if (z<2).any() else 0:.3f}/{np.sqrt((h[z>=2]**2).mean()) if (z>=2).any() else 0:.3f}"
    print(s,flush=True)
